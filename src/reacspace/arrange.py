"""arrange.py: Module for generating dataofbonds and dataofdump files.

Handles splitting of large dataofdump files into 500MB or smaller chunks automatically.
"""

import glob
import os
import re
import warnings

import pandas as pd

warnings.filterwarnings("ignore")


def df_atoms(datapath, weightatoms):
    """Parse LAMMPS model/data file to extract atom types, masses, and elements.

    Args:
        datapath: Path pattern to model file (e.g., '*.data.anm')
        weightatoms: Dictionary mapping mass to element symbol

    Returns:
        DataFrame with columns: type, mass, element

    """
    datafile = glob.glob(datapath)[0]  # Fuzzy match filename
    dataf = open(datafile, encoding="utf-8")
    datalines = dataf.read().splitlines()  # Remove newline characters

    for i in range(len(datalines)):  # Generate atom type list dfatoms from data file
        if datalines[i].strip() == "Masses":
            for j in range(i, len(datalines)):
                if (datalines[j] == "") & (j > i + 1):
                    break
            dfatoms = pd.DataFrame(
                (re.split(" +|\t", k.strip())[0:2] for k in datalines[i + 2 : j]),
                columns=["type", "mass"],
            )

    dfatoms["type"] = dfatoms["type"].astype(int)  # type refers to atom type in data file
    dfatoms["mass"] = dfatoms["mass"].apply(lambda x: four_five(float(x)))  # Round to integer
    dfatoms["element"] = dfatoms["mass"].apply(
        lambda x: atom_type(x, weightatoms)
    )  # Convert to element symbol
    dfatoms = pd.concat(
        [dfatoms, pd.DataFrame({"type": [0], "mass": [0], "element": [""]})], ignore_index=True
    )  # Add empty row for non-bonded atoms
    return dfatoms[dfatoms["type"] != 0]


def atom_type(str1, weightatoms):
    """Convert atomic mass (rounded integer) to element symbol.

    Args:
        str1: Atomic mass value
        weightatoms: Dictionary mapping mass to element symbol

    Returns:
        Element symbol string

    """
    num = four_five(float(str1))

    if num in weightatoms.keys():
        return weightatoms[num]
    else:
        return "This element is not defined, please add it to weightatoms!"


def four_five(num):
    """Round half up function (rounds 0.5 and above to next integer).

    Args:
        num: Number to round

    Returns:
        Rounded integer

    """
    num1, num2 = str(num).split(".")
    if float(str(0) + "." + num2) >= 0.5:  # Round half up check
        return int(num1) + 1
    else:
        return int(num1)


def readbonds(bondspath, dfatoms, cutoff_dict):
    """Read bonds file and create DataFrame with bond information.

    Args:
        bondspath: Path to bonds file
        dfatoms: DataFrame with atom type/element mapping
        cutoff_dict: Dictionary with 'bonds' and 'bocutoff' lists

    Returns:
        DataFrame with columns: frame, id1, id2, type1, type2, bo, bonds, bocutoff

    """
    bondsf = open(bondspath, encoding="utf-8")  # Specify encoding
    bondslines = bondsf.read().splitlines()  # Remove newline '\n'

    atomall = int(bondslines[2].split(" ")[4])
    listid = []
    listtype = []
    bondslist = []

    for i in range(7, atomall + 7):  # Create atom ID and type dictionary
        match = re.findall(r"[+\-\d\.]+", bondslines[i])
        listid += [int(match[0])]
        listtype += [int(match[1])]

    dictidtype = dict(zip(listid, listtype))

    for i in range(len(bondslines)):
        if "Timestep" in bondslines[i]:  # Read trajectory frame number
            frame = int(bondslines[i].split(" ")[2])

            try:
                # Process each atom in frame
                for j in range(i + 7, i + 7 + atomall):
                    match = re.findall(r"[+\-\d\.]+", bondslines[j])

                    if int(match[2]) > 0:  # If atom has bonds
                        bondslist += [
                            [
                                frame,
                                int(match[0]),  # id1
                                int(match[3 + k]),  # id2
                                int(match[1]),  # type1
                                dictidtype[int(match[3 + k])],  # type2
                                float(match[3 + int(match[2]) + k + 1]),  # bo
                            ]
                            for k in range(0, int(match[2]))
                        ]
                    # Handle possible single atom case
                    elif int(match[2]) == 0:
                        bondslist += [[frame, int(match[0]), 0, int(match[1]), 0, 0]]
            except Exception as e:
                print(
                    f"Warning: bonds data at frame {frame} was incomplete, "
                    f"and would be ignored! Error: {str(e)}"
                )

    dfbonds = pd.DataFrame(bondslist, columns=["frame", "id1", "id2", "type1", "type2", "bo"])

    # Add element information
    dfbonds = pd.merge(
        dfbonds, dfatoms[["type", "element"]], how="left", left_on="type1", right_on="type"
    )[["frame", "id1", "id2", "type1", "type2", "bo", "element"]].rename(
        columns={"element": "element1"}
    )

    dfbonds = pd.merge(
        dfbonds, dfatoms[["type", "element"]], how="left", left_on="type2", right_on="type"
    )[["frame", "id1", "id2", "type1", "type2", "bo", "element1", "element"]].rename(
        columns={"element": "element2"}
    )

    dfbonds["bonds"] = dfbonds["element1"] + dfbonds["element2"]

    dfbonds = (
        dfbonds.groupby(["frame", "id1", "id2"]).first().reset_index(drop=False)
    )  # Remove duplicates

    # Apply cutoff values with default handling
    bonds_list = cutoff_dict.get(
        "bonds", ["CC", "CN", "CO", "CH", "NN", "NO", "NH", "OO", "OH", "HH"]
    )
    bocutoff_list = cutoff_dict.get(
        "bocutoff", [0.55, 0.30, 0.65, 0.40, 0.55, 0.40, 0.55, 0.65, 0.40, 0.55]
    )
    default_cutoff = cutoff_dict.get("default", 0.3)
    cutoff_map = dict(zip(bonds_list, bocutoff_list))
    dfbonds["bocutoff"] = dfbonds["bonds"].map(cutoff_map).fillna(default_cutoff)
    # For bonds not in cutoff dict, set default value
    dfbonds["bocutoff"] = dfbonds["bocutoff"].fillna(0.3)

    dfbonds = dfbonds[
        ["frame", "id1", "id2", "type1", "type2", "bo", "bonds", "bocutoff"]
    ]  # Remove element1 and element2 columns as requested

    return dfbonds


def read_dump(dumppath, dfatoms):
    """Read LAMMPS dump file and extract atom positions and properties.

    Args:
        dumppath: Path to dump file
        dfatoms: DataFrame with atom type/element mapping

    Returns:
        DataFrame with frame, id, type, element, mass, x, y, z, and additional dump columns

    """
    dumpf = open(dumppath, encoding="utf-8")
    dumplines = dumpf.read().splitlines()

    # Identify keyword locations
    pattern = re.compile(r"ITEM: TIMESTEP")
    framelines = [i for i, line in enumerate(dumplines) if pattern.search(line)]
    dumpcolumns = re.split(r" +", dumplines[framelines[0] + 8])[2:]

    # Loop through framelist to read data
    dfdump_list = []
    for i in framelines:
        frame0 = int(dumplines[i + 1])
        atomall = int(dumplines[i + 3])
        lines = dumplines[i + 9 : i + 9 + atomall]
        data = [re.split(r" +", j) for j in lines]

        dfdump0 = pd.DataFrame(data, columns=dumpcolumns)
        dfdump0.insert(0, "frame", frame0)
        dfdump_list.append(dfdump0)

    dfdump = pd.concat(dfdump_list, ignore_index=True)

    # Rename xu, yu, zu to x, y, z
    dfdump.rename(columns={"xu": "x", "yu": "y", "zu": "z"}, inplace=True)

    # Convert id and type to int
    dfdump[["id", "type"]] = dfdump[["id", "type"]].astype(int)
    dfdump["frame"] = dfdump["frame"].astype(int)

    # Sort by frame and id
    dfdump = dfdump.sort_values(by=["frame", "id"], ascending=True)

    # Add element information
    dfdump = pd.merge(dfdump, dfatoms[["type", "element"]], how="left", on="type")
    # Add mass column as requested
    dfdump = pd.merge(dfdump, dfatoms[["type", "mass"]], how="left", on="type", suffixes=("", "_y"))
    # Keep only original mass column
    columns_to_drop = [col for col in dfdump.columns if col == "mass_y"]
    dfdump = dfdump.drop(columns=columns_to_drop)

    return dfdump


def dump_cell(dumplines):
    """Extract simulation cell information from dump file lines.

    Args:
        dumplines: List of dump file lines

    Returns:
        DataFrame with frame, a, b, c, a0, b0, c0, xy, xz, yz, px, py, pz

    """
    framelist = []
    celllist = []

    for i in range(len(dumplines)):
        if "ITEM: TIMESTEP" in dumplines[i]:
            framelist += [int(dumplines[i + 1].strip())]
        if "ITEM: BOX BOUNDS" in dumplines[i]:
            items = dumplines[i].split("ITEM: BOX BOUNDS")[1].split()

            if len(items) == 3:
                a = float(dumplines[i + 1].split()[1]) - float(dumplines[i + 1].split()[0])
                b = float(dumplines[i + 2].split()[1]) - float(dumplines[i + 2].split()[0])
                c = float(dumplines[i + 3].split()[1]) - float(dumplines[i + 3].split()[0])
                a0, b0, c0 = (
                    float(dumplines[i + 1].split()[0]),
                    float(dumplines[i + 2].split()[0]),
                    float(dumplines[i + 3].split()[0]),
                )
                xy = xz = yz = 0
                # Periodic boundary conditions
                px, py, pz = items[0], items[1], items[2]

            elif len(items) == 6:
                xy = float(dumplines[i + 1].split()[2])
                xz = float(dumplines[i + 2].split()[2])
                yz = float(dumplines[i + 3].split()[2])
                a0 = float(dumplines[i + 1].split()[0]) - min(0.0, xy, xz, xy + xz)
                b0 = float(dumplines[i + 2].split()[0]) - min(0.0, yz)
                c0 = float(dumplines[i + 3].split()[0])
                a = (
                    float(dumplines[i + 1].split()[1])
                    - float(dumplines[i + 1].split()[0])
                    - max(0.0, xy, xz, xy + xz)
                    + min(0.0, xy, xz, xy + xz)
                )
                b = (
                    float(dumplines[i + 2].split()[1])
                    - float(dumplines[i + 2].split()[0])
                    - max(0.0, yz)
                    + min(0.0, yz)
                )
                c = float(dumplines[i + 3].split()[1]) - float(dumplines[i + 3].split()[0])
                # Periodic boundary conditions
                px, py, pz = items[3], items[4], items[5]

            celllist += [[a, b, c, a0, b0, c0, xy, xz, yz, px, py, pz]]

    dfcell = pd.DataFrame(
        celllist, columns=["a", "b", "c", "a0", "b0", "c0", "xy", "xz", "yz", "px", "py", "pz"]
    )
    dfcell.insert(0, "frame", framelist)
    return dfcell


def arrange_data(
    readpath,
    outpath,
    model_pattern,
    bonds_pattern,
    dump_pattern,
    timestep,
    cutoff_dict,
    weightatoms=None,
):
    """Arrange data files from LAMMPS trajectory.

    Args:
        readpath: Input directory path
        outpath: Output directory path
        model_pattern: Pattern for model files
        bonds_pattern: Pattern for bonds files
        dump_pattern: Pattern for dump files
        timestep: Simulation timestep in femtoseconds
        cutoff_dict: Dictionary with bond order cutoffs
        weightatoms: Dictionary mapping mass to element symbol
            (optional, defaults to standard elements)

    Returns:
        None (writes files to disk)

    """
    # Default weightatoms if not provided
    if weightatoms is None:
        weightatoms = {
            1: "H",
            12: "C",
            14: "N",
            16: "O",
            19: "F",
            27: "Al",
            28: "Si",
            32: "S",
            56: "Fe",
            64: "Cu",
        }
    # Normalize path separators to be OS-independent
    readpath = os.path.normpath(readpath)
    outpath = os.path.normpath(outpath)

    # Create output directory if it doesn't exist
    os.makedirs(outpath, exist_ok=True)

    # STEP 0: Remove existing dataofbonds, dataofdump or split files to avoid confusion
    files_to_remove = []
    for file in os.listdir(outpath):
        file_path = os.path.join(outpath, file)
        if os.path.isfile(file_path):
            if "dataofbonds" in file or "dataofdump" in file:
                files_to_remove.append(file_path)

    for file_path in files_to_remove:
        os.remove(file_path)

    # Find input files
    model_files = glob.glob(os.path.join(readpath, model_pattern))
    bonds_files = glob.glob(os.path.join(readpath, bonds_pattern))
    dump_files = glob.glob(os.path.join(readpath, dump_pattern))

    if not model_files:
        raise FileNotFoundError(f"No model file found matching pattern: {model_files}")
    if not bonds_files:
        raise FileNotFoundError(f"No bonds file found matching pattern: {bonds_files}")
    if not dump_files:
        raise FileNotFoundError(f"No dump file found matching pattern: {dump_files}")

    model_path = model_files[0]
    bonds_path = bonds_files[0]
    dump_path = dump_files[0]

    print(f"Reading model file: {model_path}")
    print(f"Reading bonds file: {bonds_path}")
    print(f"Reading dump file: {dump_path}")

    # Generate dfatoms (used internally for element mapping, not saved separately)
    dfatoms = df_atoms(model_path, weightatoms)
    dfatoms["mass"] = dfatoms["mass"].astype(int)  # Convert mass to integer

    # Generate dataofdump
    dfdump = read_dump(dump_path, dfatoms)
    dfdump["frame"] = dfdump["frame"].astype(int)
    dfdump.insert(loc=1, column="time", value=round(dfdump["frame"] * timestep * 0.001, 3))
    dfdump = dfdump.sort_values(by=["frame", "id"], ascending=True)

    # Insert time column at position 1 and add mass and element columns
    cols = dfdump.columns.tolist()
    # Reorder columns to put time at position 1, and include mass and element
    dfdump = dfdump[["frame", "time"] + [col for col in cols if col not in ["frame", "time"]]]

    # STEP 1: Generate complete dump file and check size
    dump_output_path = os.path.join(outpath, "dataofdump.csv")

    # STEP 1: Generate complete dump file and check size
    dump_output_path = os.path.join(outpath, "dataofdump.csv")
    dfdump.to_csv(dump_output_path, encoding="utf-8-sig", index=False)
    dump_file_size = os.path.getsize(dump_output_path) / (1024 * 1024)  # Size in MB

    # Generate dataofbonds
    dfbonds = readbonds(bonds_path, dfatoms, cutoff_dict)
    dfbonds["frame"] = dfbonds["frame"].astype(int)
    dfbonds.insert(loc=1, column="time", value=round(dfbonds["frame"] * timestep * 0.001, 3))
    dfbonds = dfbonds[
        ["frame", "time", "id1", "id2", "type1", "type2", "bo", "bonds", "bocutoff"]
    ]  # Reorder columns

    # STEP 1: Generate complete bonds file and check size
    bonds_output_path = os.path.join(outpath, "dataofbonds.csv")
    dfbonds.to_csv(bonds_output_path, encoding="utf-8-sig", index=False)
    bonds_file_size = os.path.getsize(bonds_output_path) / (1024 * 1024)  # Size in MB

    # STEP 2: Check if dump file is large and needs splitting based on size / 500 approach
    if dump_file_size > 500:  # If larger than 500MB

        # Calculate number of files based on dump size / 500
        num_files = int(dump_file_size / 500)
        if dump_file_size % 500 > 0:
            num_files += 1

        # Calculate frames per file based on total unique frames
        total_frames = len(dfdump["frame"].unique())
        frames_per_file = total_frames // num_files if num_files > 0 else total_frames
        if total_frames % num_files > 0:
            frames_per_file += 1

        # Split dump file by frames ensuring same frames stay together
        unique_frames = sorted(dfdump["frame"].unique())
        dump_chunks = []

        for i in range(0, len(unique_frames), frames_per_file):
            frame_subset = unique_frames[i : i + frames_per_file]
            chunk = dfdump[dfdump["frame"].isin(frame_subset)]
            dump_chunks.append(chunk)

        # Save dump chunks
        for i, chunk in enumerate(dump_chunks):
            chunk_file_name = f"dataofdump.split{i}.csv"
            chunk_output_path = os.path.join(outpath, chunk_file_name)
            chunk.to_csv(chunk_output_path, encoding="utf-8-sig", index=False)

        # STEP 3: Split bonds file according to same frame range as dump chunks
        for i, chunk in enumerate(dump_chunks):
            frames_in_chunk = chunk["frame"].unique()
            bonds_chunk = dfbonds[dfbonds["frame"].isin(frames_in_chunk)]
            chunk_file_name = f"dataofbonds.split{i}.csv"
            chunk_output_path = os.path.join(outpath, chunk_file_name)
            bonds_chunk.to_csv(chunk_output_path, encoding="utf-8-sig", index=False)

        # STEP 3 (continued): Remove original large dump and bonds files after splitting
        os.remove(dump_output_path)
        os.remove(bonds_output_path)
    elif bonds_file_size > 500:  # If only bonds file is large
        # Calculate similar split strategy for bonds
        total_frames = len(dfbonds["frame"].unique())
        num_files = int(bonds_file_size / 500)
        if bonds_file_size % 500 > 0:
            num_files += 1

        frames_per_file = total_frames // num_files if num_files > 0 else total_frames
        if total_frames % num_files > 0:
            frames_per_file += 1

        unique_frames = sorted(dfbonds["frame"].unique())
        bonds_chunks = []

        for i in range(0, len(unique_frames), frames_per_file):
            frame_subset = unique_frames[i : i + frames_per_file]
            chunk = dfbonds[dfbonds["frame"].isin(frame_subset)]
            bonds_chunks.append(chunk)

        # Save bonds chunks
        for i, chunk in enumerate(bonds_chunks):
            chunk_file_name = f"dataofbonds.split{i}.csv"
            chunk_output_path = os.path.join(outpath, chunk_file_name)
            chunk.to_csv(chunk_output_path, encoding="utf-8-sig", index=False)

        # Remove original large bonds file
        os.remove(bonds_output_path)
    else:
        pass  # No splitting needed


if __name__ == "__main__":
    print("Arrange module - generates dataofbonds and dataofdump")
