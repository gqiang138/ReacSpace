"""utils.py: Utility functions for the reacspace package.

Contains helper functions used by arrange.py, reacspace.py, and main.py modules.
"""

import ast
import glob
import os
import re
import warnings
from collections import Counter

import pandas as pd

warnings.filterwarnings("ignore")


def load_paraments(paraments_file):
    """Load parameters from config/parameters.txt file.

    Args:
        paraments_file: Path to parameter configuration file

    Returns:
        Dictionary of parsed parameters

    """
    params = {}

    with open(paraments_file, encoding="utf-8") as f:
        lines = f.read().splitlines()

    i = 0
    while i < len(lines):
        line = lines[i].strip()

        # Skip comments and empty lines
        if line.startswith("#") or line == "":
            i += 1
            continue

        # Parse assignment
        if "=" in line:
            key, value = line.split("=", 1)
            key = key.strip()
            value = value.strip()

            # Check if value starts a multi-line dictionary or list
            if value.startswith("{") or value.startswith("["):
                # Check if it's actually a complete single-line structure
                if value.count("{") == value.count("}") and value.count("[") == value.count("]"):
                    # Single-line dictionary/list
                    if value.startswith("{") and value.endswith("}"):
                        try:
                            params[key] = ast.literal_eval(value)
                        except (ValueError, SyntaxError) as e:
                            print(f"Error parsing dictionary for {key}: {value}")
                            print(f"  Details: {e}")
                            params[key] = value
                    elif value.startswith("[") and value.endswith("]"):
                        try:
                            params[key] = ast.literal_eval(value)
                        except (ValueError, SyntaxError) as e:
                            print(f"Error parsing list for {key}: {value}")
                            print(f"  Details: {e}")
                            params[key] = value
                else:
                    # Multi-line structure - collect all lines until we have balanced brackets
                    full_value = value
                    open_braces = full_value.count("{") + full_value.count("[")
                    close_braces = full_value.count("}") + full_value.count("]")

                    i += 1
                    while i < len(lines) and (open_braces != close_braces):
                        next_line = lines[i].strip()
                        if next_line.startswith("#"):
                            i += 1
                            continue
                        full_value += " " + next_line
                        open_braces += next_line.count("{") + next_line.count("[")
                        close_braces += next_line.count("}") + next_line.count("]")
                        i += 1

                    if full_value.startswith("{") and full_value.endswith("}"):
                        try:
                            params[key] = ast.literal_eval(full_value)
                        except (ValueError, SyntaxError) as e:
                            print(f"Error parsing dictionary for {key}: {full_value}")
                            print(f"  Details: {e}")
                            params[key] = full_value
                    elif full_value.startswith("[") and full_value.endswith("]"):
                        try:
                            params[key] = ast.literal_eval(full_value)
                        except (ValueError, SyntaxError) as e:
                            print(f"Error parsing list for {key}: {full_value}")
                            print(f"  Details: {e}")
                            params[key] = full_value
                    continue  # Skip incrementing i since we already moved it
            # Check if value is a numeric value
            elif value.replace(".", "").replace("-", "").isdigit():
                params[key] = float(value) if "." in value else int(value)
            # Boolean values
            elif value.lower() in ["yes", "no", "true", "false"]:
                params[key] = value.lower() in ["yes", "true"]
            # String values
            else:
                params[key] = value

        i += 1

    return params


def molecular_weight(formula, weightatoms=None):
    """Calculate molecular weight from chemical formula.

    Args:
        formula: Chemical formula string (e.g., 'H2O', 'CH4')
        weightatoms: Dictionary mapping mass to element symbol
            (optional, defaults to standard elements)

    Returns:
        Molecular weight as integer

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
    subscript_map = {
        "₀": "0",
        "₁": "1",
        "₂": "2",
        "₃": "3",
        "₄": "4",
        "₅": "5",
        "₆": "6",
        "₇": "7",
        "₈": "8",
        "₉": "9",
    }
    # Replace subscript numbers
    for sub, num in subscript_map.items():
        formula = formula.replace(sub, num)
    # Parse element names and numbers from formula
    elements = re.findall(r"([A-Z][a-z]*)(\d*)", formula)
    # Calculate total molecular weight
    total_weight = 0
    element_weights = {v: k for k, v in weightatoms.items()}  # Invert for name to mass
    for element, count in elements:
        if element in element_weights:
            weight = element_weights[element]
            if count:
                total_weight += float(count) * weight
            else:
                total_weight += weight
    return int(total_weight)


def smile2formula(smile, rule):
    """Convert SMILES string to molecular formula.

    Args:
        smile: SMILES string
        rule: Dictionary with allowed elements and their order

    Returns:
        Molecular formula string

    """
    smiles_lower = smile.lower()
    # Count occurrences of all defined elements in rule
    element_counts = Counter(
        key
        for key in rule
        for i in range(len(smiles_lower))
        if smiles_lower.startswith(key.lower(), i)
    )
    # Generate formula string, only include elements defined in rule, ignore subscript 1
    element_str = "".join(
        [
            f'{key}{"" if count == 1 else count}'
            for key, count in element_counts.items()
            if count > 0 and key in rule
        ]
    )
    return element_str


def merge_list(my_list, order):
    """Merge elements in sublists of the list.

    Args:
        my_list: List containing sublists to flatten
        order: Nesting depth (1=flat, 2=two levels, 3=three levels)

    Returns:
        Flattened list

    """
    merged_list = []
    if len(my_list) > 0:
        if order == 1:
            for item in my_list:
                merged_list.append(item)
        elif order == 2:
            for sublist in my_list:
                if len(sublist) > 0:
                    for item in sublist:
                        merged_list.append(item)
        elif order == 3:
            for sublist in my_list:
                if len(sublist) > 0:
                    for subsublist in sublist:
                        if len(subsublist) > 0:
                            for item in subsublist:
                                merged_list.append(item)
    return merged_list


def load_split_files(filepath, output_dir):
    """Load split files or regular file based on existence.

    Args:
        filepath: Path to the main file
        output_dir: Directory containing potential split files

    Returns:
        pandas DataFrame with concatenated data

    """
    # Normalize paths
    filepath = os.path.normpath(filepath)
    output_dir = os.path.normpath(output_dir)

    # Check if split files exist
    base_name = os.path.splitext(os.path.basename(filepath))[0]  # Get filename without extension
    split_pattern = os.path.join(output_dir, f"{base_name}.split*.csv")
    split_files = glob.glob(split_pattern)

    if split_files:
        # Load all split files and concatenate them
        print(f"Loading split files for {base_name}: {len(split_files)} parts")
        df_parts = []
        for split_file in sorted(split_files):
            part_df = pd.read_csv(split_file)
            df_parts.append(part_df)
        return pd.concat(df_parts, ignore_index=True)
    else:
        # Load regular file
        if os.path.exists(filepath):
            return pd.read_csv(filepath)
        else:
            raise FileNotFoundError(f"File not found: {filepath}")


if __name__ == "__main__":
    print("Utils module - contains utility functions for reacspace package")
