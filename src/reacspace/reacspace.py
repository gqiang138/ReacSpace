"""reacspace.py: Module for reaction space analysis.

Simplified version - no SDF generation, no unnecessary parameters.
"""

import warnings

warnings.filterwarnings("ignore")
import re
import time
from collections import Counter, defaultdict
from multiprocessing import Pool, cpu_count, freeze_support

import pandas as pd
from rdkit import Chem

from .utils import merge_list, molecular_weight, smile2formula


def filter_excessive_bonds(dfbonds, dfdump, bondslimit, framelist):
    """Filter out excessive bonds that exceed bondslimit for each element type.

    Parameters
    ----------
    dfbonds : pd.DataFrame
        DataFrame containing bond information
    dfdump : pd.DataFrame
        DataFrame containing dump information
    bondslimit : dict
        Dictionary mapping element to maximum bond count
    framelist : list
        List of frame numbers

    Returns
    -------
    pd.DataFrame
        Filtered bonds DataFrame with excessive bonds removed

    """
    dflimit = (
        dfdump[dfdump["frame"] == framelist[0]]
        .set_index("id")["element"]
        .map(bondslimit)
        .reset_index(name="limit")
    )
    dfcheck = (
        dfbonds[["frame", "id1", "type1"]]
        .groupby(["frame", "id1", "type1"])
        .size()
        .reset_index(name="count")
    )
    dfcheck = dfcheck.merge(dflimit, left_on="id1", right_on="id", how="left")
    dfcheck = (
        dfcheck[dfcheck["count"] > dfcheck["limit"]]
        .sort_values(["frame", "id1", "type1"])
        .reset_index(drop=True)
    )
    dfcheck["check"] = "check"
    dfbonds = dfbonds.merge(dfcheck[["frame", "id1", "check"]], on=["frame", "id1"], how="left")
    dfbonds0 = dfbonds[dfbonds["check"] == "check"].copy()
    min_indices = dfbonds0.groupby(["frame", "id1", "type1"])["bo"].idxmin()
    dfdel = dfbonds0.loc[min_indices].reset_index(drop=False)
    dfdel["del"] = "del"
    dfbonds = dfbonds.merge(dfdel[["frame", "ids", "del"]], on=["frame", "ids"], how="left")
    result = dfbonds[dfbonds["del"] != "del"].copy()
    result.drop(columns=["check", "del"], inplace=True)
    return result


def readbonds(dfbonds, dfdump, bondslimit):
    """Process bond data from DataFrame and apply cutoff filtering.

    Parameters
    ----------
    dfbonds : pd.DataFrame
        DataFrame containing bond information
    dfdump : pd.DataFrame
        DataFrame containing dump information
    bondslimit : dict
        Dictionary mapping element to maximum bond count

    Returns
    -------
    tuple
        (dfbonds: Filtered bonds DataFrame,
         framelist: List of unique frame numbers,
         atoms: Dictionary mapping atom ID to element symbol)

    """
    framelist = dfbonds["frame"].unique()
    dfbonds = dfbonds[dfbonds["bo"] >= dfbonds["bocutoff"]]
    dfbonds["ids"] = dfbonds.apply(lambda x: tuple(sorted([x["id1"], x["id2"]])), axis=1)
    dfbonds = filter_excessive_bonds(dfbonds, dfdump, bondslimit, framelist)
    dfbonds = dfbonds.groupby(["frame", "ids"]).first().reset_index()
    dfbonds["bo"] = dfbonds["bo"].apply(lambda x: 1 if x < 1 else x)
    dfbonds[["id1", "id2", "type1", "type2"]] = dfbonds[["id1", "id2", "type1", "type2"]].astype(
        int
    )
    atoms = {
        k: v
        for k, v in zip(
            dfdump["id"][dfdump["frame"] == framelist[0]],
            dfdump["element"][dfdump["frame"] == framelist[0]],
        )
    }
    print("0: " + time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(time.time())))
    return dfbonds, framelist, atoms


def adjust_charges(mol, preserve_radicals=True):
    if any(atom.GetAtomicNum() > 83 for atom in mol.GetAtoms()):
        return
    triple_bond_nitrogens = {
        atom.GetIdx()
        for bond in mol.GetBonds()
        if bond.GetBondType() == Chem.BondType.TRIPLE
        for atom in [bond.GetBeginAtom(), bond.GetEndAtom()]
        if atom.GetAtomicNum() == 7
    }
    charge_pool = defaultdict(list)
    for atom in mol.GetAtoms():
        if (
            not preserve_radicals or atom.GetNumRadicalElectrons() == 0
        ) and atom.GetIdx() not in triple_bond_nitrogens:
            charge_pool[atom.GetAtomicNum()].append(atom)
    total_charge = sum(atom.GetFormalCharge() for atom in mol.GetAtoms())
    max_attempts = 10
    while total_charge != 0 and max_attempts > 0:
        max_attempts -= 1
        for elem in [8, 7, 16, 6]:
            if charge_pool.get(elem):
                atom = charge_pool[elem].pop()
                delta = -1 if total_charge > 0 else 1
                atom.SetFormalCharge(atom.GetFormalCharge() + delta)
                total_charge += delta
                break


def fix_valence(mol):
    if mol is None:
        return
    triple_bond_nitrogens = {
        atom.GetIdx()
        for bond in mol.GetBonds()
        if bond.GetBondType() == Chem.BondType.TRIPLE
        for atom in [bond.GetBeginAtom(), bond.GetEndAtom()]
        if atom.GetAtomicNum() == 7
    }
    for atom in mol.GetAtoms():
        atom.SetNoImplicit(True)
        bonds = atom.GetBonds()
        bond_order_sum = sum(bond.GetBondTypeAsDouble() for bond in bonds)
        if atom.GetIdx() in triple_bond_nitrogens:
            atom.SetFormalCharge(0)
            atom.SetNumRadicalElectrons(0)
            continue
        if atom.GetAtomicNum() == 7:
            if bond_order_sum == 3:
                atom.SetFormalCharge(0)
                atom.SetNumRadicalElectrons(0)
            elif bond_order_sum == 2:
                atom.SetFormalCharge(
                    1 if any(nbr.GetAtomicNum() == 6 for nbr in atom.GetNeighbors()) else -1
                )
            elif bond_order_sum == 1:
                atom.SetFormalCharge(0)
            atom.SetNumExplicitHs(0)
        elif atom.GetAtomicNum() == 6:
            if bond_order_sum in {4, 2, 1}:
                atom.SetFormalCharge(0)
            elif bond_order_sum == 3:
                atom.SetFormalCharge(1)
            if atom.GetDegree() == 1 and atom.GetFormalCharge() == 0:
                atom.SetNumExplicitHs(1)
        elif atom.GetAtomicNum() == 16:
            atom.SetFormalCharge(-1 if bond_order_sum == 1 else 0)
        if atom.GetNumRadicalElectrons() > 0:
            atom.SetNumExplicitHs(0)
    if sum(1 for atom in mol.GetAtoms() if atom.GetNumRadicalElectrons() > 0) <= 2:
        adjust_charges(mol, preserve_radicals=True)


def xyz2smi(dfatom, bonds):
    """Simplified xyz2smi - only returns SMILES based on bond information.

    No longer depends on xyz2sdf or openbabel.
    """
    try:
        atoms = {int(row["id"]): str(row["element"]).capitalize() for _, row in dfatom.iterrows()}
        id_to_idx = {aid: i for i, aid in enumerate(sorted(atoms))}
        mol = Chem.RWMol()
        for aid in sorted(atoms):
            atom = Chem.Atom(atoms[aid])
            atom.SetProp("orig_id", str(aid))
            mol.AddAtom(atom)
        processed_bonds = set()
        for a1, a2, order in bonds:
            if (a1, a2) in processed_bonds or (a2, a1) in processed_bonds:
                continue
            if a1 not in id_to_idx or a2 not in id_to_idx:
                continue
            idx1, idx2 = id_to_idx[a1], id_to_idx[a2]
            elem1, elem2 = atoms[a1], atoms[a2]
            if order >= 2.5:
                bond_type = Chem.BondType.TRIPLE
            elif order >= 1.5:
                bond_type = Chem.BondType.DOUBLE
            else:
                bond_type = Chem.BondType.SINGLE
            if elem1 == "N" and elem2 == "N" and order >= 2.3:
                bond_type = Chem.BondType.TRIPLE
            mol.AddBond(idx1, idx2, bond_type)
            processed_bonds.add((a1, a2))
        mol = mol.GetMol()
        fix_valence(mol)
        for atom in mol.GetAtoms():
            atom.SetNoImplicit(True)
        smi = Chem.MolToSmiles(mol, canonical=True)
        smi = re.sub(r"N\(\[O\]\)\[O\]|N\((O)\)O|N\(=O\)\(=O\)", "[N+](=O)[O-]", smi)
        smi = re.sub(r"O=N\(=O\)|ON\(O\)", "[O-][N+](=O)", smi)
        smidict = {
            "ONO": "N(=O)[O]",
            "[N]([O])[O]": "N(=O)[O]",
            "[O][N][O]": "N(=O)[O]",
            "[HH]": "[H]",
            "NN": "N#N",
            "N=N": "N#N",
            "OO": "[O][O]",
            "NO": "N#O",
        }
        return smidict.get(smi, smi)
    except Exception:
        return ""


def species_smiles(atoms, charges, bonds, rule):
    """Identify molecular fragments and generate molecular formulas.

    Parameters
    ----------
    atoms : dict
        Dictionary mapping atom ID to element symbol
    charges : list or dict
        Charge information for atoms
    bonds : list
        List of bonds
    rule : dict
        Dictionary with allowed elements and their order

    Returns
    -------
    tuple
        (formulalist: List of molecular formulas,
         chargelist: List of fragment charges,
         atomidlist: List of atom ID lists per fragment,
         bondidlist: List of bond ID lists per fragment)

    """
    mol = Chem.RWMol()
    atom_map = {}
    for at, ele in atoms.items():
        atom = Chem.Atom(ele)
        idx = mol.AddAtom(atom)
        atom_map[at] = idx
        mol.GetAtomWithIdx(idx).SetProp("original_id", str(at))
    for bond in bonds:
        mol.AddBond(atom_map[int(bond[0])], atom_map[int(bond[1])], order=Chem.BondType(bond[2]))
    frags_idx = Chem.GetMolFrags(mol)
    mols = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)
    chargelist, formulalist, atomidlist, bondidlist = [], [], [], []
    for n, frag_idx in enumerate(frags_idx):
        mol0 = mols[n]
        original_ids = [int(mol.GetAtomWithIdx(idx).GetProp("original_id")) for idx in frag_idx]
        if len(charges) > 0:
            charge0 = round(sum([charges[i] for i in original_ids]), 3)
            chargelist.append(charge0)
        atomidlist.append(sorted(original_ids))
        formulalist.append(smile2formula("".join([atoms[id] for id in original_ids]), rule))
        bondidlist0 = []
        for bond in mol0.GetBonds():
            aid1 = int(mol0.GetAtomWithIdx(bond.GetBeginAtomIdx()).GetProp("original_id"))
            aid2 = int(mol0.GetAtomWithIdx(bond.GetEndAtomIdx()).GetProp("original_id"))
            bondidlist0.append((aid1, aid2))
        bondidlist.append(bondidlist0)
    return formulalist, chargelist, atomidlist, bondidlist


def species_frame(args):
    """Process a single frame to identify species and generate SMILES.

    Parameters
    ----------
    args : tuple
        (frame, dfbonds, dfdump, smilimit, atoms, rule)
        frame: Current frame number
        dfbonds: Bonds DataFrame for current frame
        dfdump: Dump DataFrame for current frame
        smilimit: Maximum number of atoms for SMILES generation
        atoms: Dictionary mapping atom ID to element symbol
        rule: Dictionary with allowed elements and their order

    Returns
    -------
    dict
        Dictionary with frame, idlist, idbonds, molecule, moleculesmile, charge

    """
    frame, dfbonds, dfdump, smilimit, atoms, rule = args
    try:
        charges = {k: v for k, v in zip(dfdump["id"].tolist(), dfdump["q"].tolist())}
    except Exception:
        charges = []
    bonds = dfbonds[["id1", "id2", "bo"]].values.tolist()
    formulas, chargess, atomids, bondids = species_smiles(atoms, charges, bonds, rule)
    bondsdict = dict(
        (tuple(sorted([row.id1, row.id2])), row.bo)
        for _, row in dfbonds[dfbonds["frame"] == frame].iterrows()
    )
    smiles = []
    for idlist0, bondid0 in zip(atomids, bondids):
        if len(idlist0) <= smilimit:
            bonds2 = [[bond0[0], bond0[1], bondsdict[tuple(sorted(bond0))]] for bond0 in bondid0]
            dfatom = dfdump[dfdump["id"].isin(idlist0)][["id", "element", "x", "y", "z", "mass"]]
            smi = xyz2smi(dfatom, bonds2)
            smiles.append(smi)
        else:
            smiles.append("")
    if len(charges) > 0:
        dictspec = {
            "frame": frame,
            "idlist": atomids,
            "idbonds": bondids,
            "molecule": formulas,
            "moleculesmile": smiles,
            "charge": chargess,
        }
    else:
        dictspec = {
            "frame": frame,
            "idlist": atomids,
            "idbonds": bondids,
            "molecule": formulas,
            "moleculesmile": smiles,
        }
    return dictspec


def run_species(dfbonds, dfdump, framelist, timestep, num_processes, smilimit, atoms, rule):
    """Run species identification for all frames using multiprocessing.

    Parameters
    ----------
    dfbonds : pd.DataFrame
        Bonds DataFrame
    dfdump : pd.DataFrame
        Dump DataFrame
    framelist : list
        List of frame numbers to process
    timestep : float
        Simulation timestep in femtoseconds
    num_processes : int
        Number of parallel processes
    smilimit : int
        Maximum number of atoms for SMILES generation
    atoms : dict
        Dictionary mapping atom ID to element symbol
    rule : dict
        Dictionary with allowed elements and their order

    Returns
    -------
    pd.DataFrame
        DataFrame with species information: frame, time, idlist, idbonds, molecule,
        moleculesmile, charge, weight

    """
    with Pool(num_processes) as pool:
        results = pool.map(
            species_frame,
            [
                (
                    frame,
                    dfbonds[dfbonds["frame"] == frame],
                    dfdump[dfdump["frame"] == frame],
                    smilimit,
                    atoms,
                    rule,
                )
                for frame in framelist
            ],
        )
    dfspecies = pd.DataFrame(results).explode(
        ["idlist", "idbonds", "molecule", "moleculesmile", "charge"]
    )
    dfspecies.insert(1, "time", round(dfspecies["frame"] * timestep * 0.001, 4))
    dfspecies.insert(7, "weight", [molecular_weight(x) for x in dfspecies["molecule"]])
    print("1: " + time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(time.time())))
    return dfspecies


def group_lists(A, B):
    """Group reactants and products by shared atoms using union-find algorithm.

    Parameters
    ----------
    A : list
        List of reactant atom lists
    B : list
        List of product atom lists

    Returns
    -------
    tuple
        (newA: Grouped reactants, newB: Grouped products)

    """
    lists = A + B
    source = ["A"] * len(A) + ["B"] * len(B)
    element_to_lists = defaultdict(set)
    for i, lst in enumerate(lists):
        for item in lst:
            element_to_lists[item].add(i)
    parent = list(range(len(lists)))

    def find(x):
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(x, y):
        px, py = find(x), find(y)
        if px != py:
            parent[py] = px

    for indices in element_to_lists.values():
        if len(indices) > 1:
            first = next(iter(indices))
            for idx in indices:
                union(first, idx)
    groups = defaultdict(list)
    for i in range(len(lists)):
        root = find(i)
        groups[root].append(i)
    newA, newB = [], []
    for group_indices in groups.values():
        group_A = [lists[i] for i in group_indices if source[i] == "A"]
        group_B = [lists[i] for i in group_indices if source[i] == "B"]
        if group_A:
            filtered = [
                x for x in group_A if x is not None and not (isinstance(x, float) and pd.isna(x))
            ]
            newA.append(list(set(tuple(x) for x in filtered if isinstance(x, (list, tuple)))))
        if group_B:
            filtered = [
                x for x in group_B if x is not None and not (isinstance(x, float) and pd.isna(x))
            ]
            newB.append(list(set(tuple(x) for x in filtered if isinstance(x, (list, tuple)))))
    return newA, newB


def reactionarrange(reaction):
    """Format reaction string to show unique reactants and products.

    Parameters
    ----------
    reaction : str
        Reaction string in format "reactants -> products"

    Returns
    -------
    str
        Formatted reaction string with counts

    """
    reactants, products = map(str.strip, reaction.split("->"))
    reactant_count = Counter(reactants.split(" + "))
    product_count = Counter(products.split(" + "))
    unique_reactants = [
        f"{count if count > 1 else ''}{reactant}" for reactant, count in reactant_count.items()
    ]
    unique_products = [
        f"{count if count > 1 else ''}{product}" for product, count in product_count.items()
    ]
    return " + ".join(unique_reactants) + " -> " + " + ".join(unique_products)


def process_reactionid(args):
    """Process reaction between two consecutive frames.

    Parameters
    ----------
    args : tuple
        (idlist1, idlist2, idbonds1, idbonds2)
        idlist1: Reactant atom lists from frame t-1
        idlist2: Product atom lists from frame t
        idbonds1: Bond lists from frame t-1
        idbonds2: Bond lists from frame t

    Returns
    -------
    tuple
        (breaklist, createlist, reacts, products, reactbondid, productbondid)

    """
    idlist1, idlist2, idbonds1, idbonds2 = args
    breakbonds0, createbonds0 = list(set(idbonds1) - set(idbonds2)), list(
        set(idbonds2) - set(idbonds1)
    )
    breakbonds, createbonds = merge_list(breakbonds0, 2), merge_list(createbonds0, 2)
    if any((len(breakbonds), len(createbonds))) > 0:
        reacts0 = [
            idlist for idlist in idlist1 if bool((set(breakbonds) | set(createbonds)) & set(idlist))
        ]
        products0 = [
            idlist for idlist in idlist2 if bool((set(breakbonds) | set(createbonds)) & set(idlist))
        ]
        reacts, products = group_lists(reacts0, products0)
        merged_reacts = [merge_list(react, 2) for react in reacts]
        merged_products = [merge_list(product, 2) for product in products]
        breaklist, createlist, reactbondid, productbondid = [], [], [], []
        for react in merged_reacts:
            if (
                react is not None
                and not (isinstance(react, float) and pd.isna(react))
                and isinstance(react, (list, tuple))
            ):
                breaklist.append(
                    [
                        bond
                        for bond in breakbonds0
                        if isinstance(bond, (list, tuple)) and set(bond) <= set(react)
                    ]
                )
                reactbondid.append(
                    [
                        bond
                        for bond in idbonds1
                        if isinstance(bond, (list, tuple)) and set(bond) <= set(react)
                    ]
                )
            else:
                breaklist.append([])
                reactbondid.append([])
        for product in merged_products:
            if (
                product is not None
                and not (isinstance(product, float) and pd.isna(product))
                and isinstance(product, (list, tuple))
            ):
                createlist.append(
                    [
                        bond
                        for bond in createbonds0
                        if isinstance(bond, (list, tuple)) and set(bond) <= set(product)
                    ]
                )
                productbondid.append(
                    [
                        bond
                        for bond in idbonds2
                        if isinstance(bond, (list, tuple)) and set(bond) <= set(product)
                    ]
                )
            else:
                createlist.append([])
                productbondid.append([])
        return breaklist, createlist, reacts, products, reactbondid, productbondid
    else:
        return [], [], [], [], [], []


def run_reaction(dfspecies, framelist0, timestep, num_processes):
    """Run reaction identification for all consecutive frame pairs using multiprocessing.

    Parameters
    ----------
    dfspecies : pd.DataFrame
        Species DataFrame
    framelist0 : list
        List of frame numbers
    timestep : float
        Simulation timestep in femtoseconds
    num_processes : int
        Number of parallel processes

    Returns
    -------
    tuple
        (dfspecies: Updated species DataFrame,
         dfmol_all: Reactions DataFrame with reaction details)

    """
    dfspecies["idlist"] = dfspecies["idlist"].apply(lambda x: [x])
    dfmol_all = dfspecies[["frame", "idlist", "idbonds"]].groupby("frame").sum().reset_index()

    with Pool(num_processes) as pool:
        args_list = [
            (
                dfmol_all.iloc[i - 1]["idlist"],
                dfmol_all.iloc[i]["idlist"],
                dfmol_all.iloc[i - 1]["idbonds"],
                dfmol_all.iloc[i]["idbonds"],
            )
            for i in range(1, len(dfmol_all))
        ]
        results = pool.map(process_reactionid, args_list)

    breaklist, createlist, reacts, products, reactbondid, productbondid = zip(*results)
    dfmol_all["breakbonds"] = [[]] + list(breaklist)
    dfmol_all["createbonds"] = [[]] + list(createlist)
    dfmol_all["reactid"] = [[]] + list(reacts)
    dfmol_all["productid"] = [[]] + list(products)
    dfmol_all["reactbondid"] = [[]] + list(reactbondid)
    dfmol_all["productbondid"] = [[]] + list(productbondid)
    dfmol_all["changebonds"] = dfmol_all["breakbonds"] + dfmol_all["createbonds"]
    dfmol_all = dfmol_all[dfmol_all["changebonds"].apply(lambda x: len(x)) > 0][
        [
            "frame",
            "reactid",
            "productid",
            "reactbondid",
            "productbondid",
            "breakbonds",
            "createbonds",
        ]
    ]
    dfmol_all = dfmol_all.explode(
        ["breakbonds", "createbonds", "reactid", "productid", "reactbondid", "productbondid"]
    )
    dfmol_all.insert(1, "time", round(dfmol_all["frame"] * timestep * 0.001, 4))
    dfmol_all.insert(2, "idlist", dfmol_all["reactid"].apply(lambda x: merge_list(x, 2)))
    idmol = {str(tuple(k[0])): v for k, v in zip(dfspecies["idlist"], dfspecies["molecule"])}
    dfmol_all["reacts"] = [[idmol.get(str(i)) for i in x] for x in dfmol_all["reactid"]]
    dfmol_all["products"] = [[idmol.get(str(i)) for i in x] for x in dfmol_all["productid"]]

    # SMILES lookup - match reacspace0.py logic exactly
    # Only process frames that are in dfmol_all (frames with reactions)
    rsmilelist, psmilelist = [], []
    thermoset = framelist0[1] - framelist0[0]  # Frame step from original frame list

    dfmol_frames = dfmol_all["frame"].unique()
    for frame in dfmol_frames:
        idsmi0 = {
            str(k[0][0]): v
            for k, v in zip(
                dfspecies[dfspecies["frame"] == frame - thermoset]["idlist"],
                dfspecies[dfspecies["frame"] == frame - thermoset]["moleculesmile"],
            )
        }
        idsmi = {
            str(k[0][0]): v
            for k, v in zip(
                dfspecies[dfspecies["frame"] == frame]["idlist"],
                dfspecies[dfspecies["frame"] == frame]["moleculesmile"],
            )
        }
        rsmilelist += [
            [idsmi0.get(str(j[0])) for j in i]
            for i in dfmol_all[dfmol_all["frame"] == frame]["reactid"]
        ]
        psmilelist += [
            [idsmi.get(str(j[0])) for j in i]
            for i in dfmol_all[dfmol_all["frame"] == frame]["productid"]
        ]

    dfmol_all["reactsmile"], dfmol_all["productsmile"] = rsmilelist, psmilelist
    reaction = [
        reactionarrange(" + ".join(sorted(i)) + " -> " + " + ".join(sorted(j)))
        for i, j in zip(dfmol_all["reacts"], dfmol_all["products"])
    ]
    dfmol_all = pd.concat(
        [dfmol_all.reset_index(drop=True), pd.DataFrame({"reaction": reaction})], axis=1
    )
    dfmol_all["reactionsmile"] = [
        ".".join(sorted(i)) + ">>" + ".".join(sorted(j))
        for i, j in zip(dfmol_all["reactsmile"], dfmol_all["productsmile"])
    ]
    dfmol_all["reactiontype"] = [
        "isomer" if i == j else "normal" for i, j in zip(dfmol_all["reacts"], dfmol_all["products"])
    ]
    dfspecies["idlist"] = [idlist[0] for idlist in dfspecies["idlist"]]
    print("2: " + time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(time.time())))
    return dfspecies, dfmol_all


def start_reacspace(dfbonds, dfdump, timestep, processes, smilimit, rule, bondslimit):
    """Run the reaction space analysis workflow.

    Parameters
    ----------
    dfbonds : pd.DataFrame
        Bonds DataFrame
    dfdump : pd.DataFrame
        Dump DataFrame
    timestep : float
        Simulation timestep in femtoseconds
    processes : int
        Number of parallel processes
    smilimit : int
        Maximum number of atoms for SMILES generation
    rule : dict
        Dictionary with allowed elements and their order
    bondslimit : dict
        Dictionary mapping element to maximum bond count

    Returns
    -------
    tuple
        (dfspecies: DataFrame with species information,
         dfspace: DataFrame with reaction information)

    """
    freeze_support()
    dfbonds, framelist, atoms = readbonds(dfbonds, dfdump, bondslimit)
    dfspecies0 = run_species(dfbonds, dfdump, framelist, timestep, processes, smilimit, atoms, rule)
    dfspecies, dfspace = run_reaction(dfspecies0, framelist, timestep, processes)
    return dfspecies, dfspace


if __name__ == "__main__":
    bondspath0 = str(input("请拖入dataofbonds文件："))
    dumppath0 = str(input("请拖入dataofdump文件："))
    processes = cpu_count()
    timestep = 0.25
    smilimit = 500
    rule = {"Al": 0, "C": 1, "H": 2, "N": 3, "O": 4}
    bondslimit = {"Al": 6, "C": 4, "H": 1, "N": 3, "O": 2}
    dfbonds = pd.read_csv(bondspath0)
    dfdump = pd.read_csv(dumppath0)
    dfspecies, dfspace = start_reacspace(
        dfbonds, dfdump, timestep, processes, smilimit, rule, bondslimit
    )
