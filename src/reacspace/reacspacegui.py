"""reacspacegui.py: Graphical User Interface for ReacSpace Analysis Tool.

Provides a simple GUI to configure parameters and run analysis workflow.
"""

import os
import subprocess
import sys
import threading
import tkinter as tk
from tkinter import filedialog, messagebox, scrolledtext, ttk

from . import __version__


class ReacSpaceGUI:
    """Main GUI class for ReacSpace analysis tool."""

    def __init__(self, root):
        """Initialize GUI with all widgets and bindings."""
        self.root = root
        self.root.title(f"ReacSpace v{__version__}")
        self.root.geometry("620x460")

        # Store default parameters
        self.default_params = {
            "readpath": "",
            "outpath": "",
            "model": "*.data.anm",
            "bonds": "bonds.reax.bof",
            "dump": "dump.trj",
            "timestep": "0.25",
            "weightatoms": (
                "{1:'H', 12:'C', 14:'N', 16:'O', 19:'F', "
                "27:'Al', 28:'Si', 32:'S', 56:'Fe', 64:'Cu'}"
            ),
            "cutoff": {
                "bonds": [
                    "CC",
                    "CN",
                    "CO",
                    "CH",
                    "NN",
                    "NO",
                    "NH",
                    "OO",
                    "OH",
                    "HH",
                    "NC",
                    "OC",
                    "HC",
                    "ON",
                    "HN",
                    "HO",
                    "AlC",
                    "AlH",
                    "AlN",
                    "AlO",
                    "CAl",
                    "HAl",
                    "NAl",
                    "OAl",
                    "AlAl",
                    "C",
                    "N",
                    "O",
                    "H",
                    "Al",
                ],
                "bocutoff": [
                    0.55,
                    0.30,
                    0.65,
                    0.40,
                    0.55,
                    0.40,
                    0.55,
                    0.65,
                    0.40,
                    0.55,
                    0.30,
                    0.65,
                    0.40,
                    0.40,
                    0.55,
                    0.40,
                    0.30,
                    0.30,
                    0.30,
                    0.30,
                    0.30,
                    0.30,
                    0,
                    0,
                    0,
                ],
            },
            "elementorder": "{'Al':0,'C':1,'H':2,'N':3,'O':4}",
            "bondslimit": "{'Al':6,'C':4,'H':1,'N':3,'O':2}",
            "smilimit": "500",
            "rmreverse": "yes",
            "rmtimerange": "1",
            "rmtype": "reaction",
        }

        # Current cutoff settings
        self.cutoff = self.default_params["cutoff"].copy()

        self.create_widgets()

    def create_widgets(self):
        """Create all GUI widgets and layout."""
        # Main frame - use grid for better control
        main_frame = ttk.Frame(self.root)
        main_frame.pack(fill=tk.BOTH, expand=True)

        # Use grid for notebook and progress to control spacing
        notebook = ttk.Notebook(main_frame)
        notebook.grid(row=0, column=0, sticky=tk.N, padx=2, pady=2)

        # Tab 1: Parameters (frequently used)
        params_frame = ttk.Frame(notebook, padding="5")
        notebook.add(params_frame, text="Parameters")
        self.create_params_widgets(params_frame)

        # Progress area at bottom of Parameters tab
        progress_frame = ttk.LabelFrame(params_frame, text="Progress", padding="2")
        progress_frame.pack(fill=tk.X, pady=(10, 0))
        self.progress_text = scrolledtext.ScrolledText(
            progress_frame, height=8, width=80, state="disabled", font=("Consolas", 8)
        )
        self.progress_text.pack(fill=tk.BOTH, expand=True)

        # Tab 2: Settings (advanced/infrequently changed)
        settings_frame = ttk.Frame(notebook, padding="5")
        notebook.add(settings_frame, text="Settings")
        self.create_settings_widgets(settings_frame)

        # Tab 3: About
        about_frame = ttk.Frame(notebook, padding="5")
        notebook.add(about_frame, text="About")
        self.create_about_widgets(about_frame)

        # Configure grid weights
        main_frame.grid_rowconfigure(0, weight=0)  # notebook - no expand
        main_frame.grid_columnconfigure(0, weight=1)

    def create_params_widgets(self, parent):
        """Create frequently used parameter widgets."""
        # Create a container frame that packs content properly
        container = ttk.Frame(parent)
        container.pack(fill=tk.X)

        # Content frame with all widgets - don't expand, just fill
        content_frame = ttk.Frame(container)
        content_frame.pack(fill=tk.X)
        content_frame.columnconfigure(0, weight=1)

        # --- Section 1: Input Parameters (file paths, simulation settings, reverse removal) ---
        self.create_section_header(content_frame, "Input Parameters")

        # File Paths
        self.create_path_input(content_frame, "Read Path:", "readpath_entry", "readpath")
        self.create_path_input(content_frame, "Output Path:", "outpath_entry", "outpath")
        self.create_file_input(
            content_frame, "Model File Pattern:", "model_entry", self.default_params["model"]
        )
        self.create_file_input(
            content_frame, "Bonds File Pattern:", "bonds_entry", self.default_params["bonds"]
        )
        self.create_file_input(
            content_frame, "Dump File Pattern:", "dump_entry", self.default_params["dump"]
        )

        # Simulation Settings
        self.create_simple_input(
            content_frame, "Timestep/fs:", "timestep_entry", self.default_params["timestep"]
        )

        # Reverse Reaction Removal
        self.create_rm_widgets(content_frame)

        # --- Section 2: Actions ---
        self.create_section_header(content_frame, "Actions")
        self.create_button_widgets(content_frame)

    def create_settings_widgets(self, parent):
        """Create advanced/infrequently changed settings widgets."""
        # Create a container frame that packs content properly
        container = ttk.Frame(parent)
        container.pack(fill=tk.BOTH, expand=True)

        # Content frame - don't expand, just fill horizontally
        content_frame = ttk.Frame(container)
        content_frame.pack(fill=tk.X)
        content_frame.columnconfigure(0, weight=1)

        # --- Section 1: Element Mass Mapping ---
        self.create_section_header(content_frame, "Element Mass Mapping")
        ttk.Label(
            content_frame,
            text="Map atomic mass to element symbol (mass:'symbol'):",
            foreground="#666",
        ).pack(anchor=tk.W, padx=5)
        self.create_simple_input(
            content_frame, "", "weightatoms_entry", self.default_params["weightatoms"]
        )
        ttk.Label(
            content_frame,
            text="Add new elements as needed (e.g., 31:'P' for Phosphorus)",
            foreground="#888",
            font=("Helvetica", 8),
        ).pack(anchor=tk.W, padx=5, pady=(0, 5))

        # --- Section 2: Element Settings ---
        self.create_section_header(content_frame, "Element Settings")

        ttk.Label(
            content_frame, text="Element Order (for molecular formulas):", foreground="#666"
        ).pack(anchor=tk.W, padx=5)
        self.create_simple_input(
            content_frame, "  Order:", "elementorder_entry", self.default_params["elementorder"]
        )

        ttk.Label(
            content_frame, text="Bond Limit (max bonds per element):", foreground="#666"
        ).pack(anchor=tk.W, padx=5)
        self.create_simple_input(
            content_frame, "  Limits:", "bondslimit_entry", self.default_params["bondslimit"]
        )

        ttk.Label(
            content_frame, text="SMILES Limit (max atoms per species):", foreground="#666"
        ).pack(anchor=tk.W, padx=5)
        self.create_simple_input(
            content_frame, "  Limit:", "smilimit_entry", self.default_params["smilimit"]
        )

        # --- Section 3: Bond Order Cutoffs ---
        self.create_section_header(content_frame, "Bond Order Cutoffs")
        self.create_cutoff_display(content_frame)

    def create_section_header(self, parent, text):
        """Create a section header."""
        header = ttk.Label(parent, text=text, font=("Helvetica", 10, "bold"), foreground="#34495e")
        header.pack(anchor=tk.W, pady=(4, 0))

        # Add separator line
        separator = ttk.Separator(parent, orient="horizontal")
        separator.pack(fill=tk.X, pady=(0, 2))

    def create_path_input(self, parent, label, entry_name, param_key):
        """Create a path input with browse button."""
        frame = ttk.Frame(parent)
        frame.pack(fill=tk.X, pady=1, padx=3)

        # 使用 grid 布局
        ttk.Label(frame, text=label, width=16, anchor=tk.W).grid(row=0, column=0, sticky=tk.W)

        entry = ttk.Entry(frame)
        entry.grid(row=0, column=1, sticky=tk.EW, padx=3)  # sticky=tk.EW 让输入框横向拉伸
        setattr(self, entry_name, entry)

        if param_key in self.default_params:
            entry.insert(0, self.default_params[param_key])

        ttk.Button(frame, text="Browse...", command=lambda: self.browse_directory(entry_name)).grid(
            row=0, column=2, padx=2
        )

        # 关键：配置列权重，让第1列（输入框）占据所有剩余空间
        frame.columnconfigure(1, weight=1)

    def create_file_input(self, parent, label, entry_name, default_value):
        """Create a file pattern input."""
        frame = ttk.Frame(parent)
        frame.pack(fill=tk.X, pady=1, padx=3)

        # 使用 grid 布局
        ttk.Label(frame, text=label, width=26, anchor=tk.W).grid(row=0, column=0, sticky=tk.W)

        entry = ttk.Entry(frame)
        entry.grid(row=0, column=1, sticky=tk.EW, padx=3)  # sticky=tk.EW 让输入框横向拉伸
        setattr(self, entry_name, entry)
        entry.insert(0, default_value)

        # 关键：配置列权重，让第1列（输入框）占据所有剩余空间
        frame.columnconfigure(1, weight=1)

    def create_simple_input(self, parent, label, entry_name, default_value):
        """Create a simple text input."""
        frame = ttk.Frame(parent)
        frame.pack(fill=tk.X, pady=1, padx=3)

        # Label 放在第 0 列，宽度根据 label 内容决定
        ttk.Label(frame, text=label, width=10 if label else 0, anchor=tk.W).grid(
            row=0, column=0, sticky=tk.W
        )

        # Entry 放在第 1 列，sticky=tk.EW 表示横向拉伸
        # 增大所有输入框的宽度（特别是Settings中的weightatoms、elementorder等）
        entry = ttk.Entry(frame, width=60)
        entry.grid(row=0, column=2, sticky=tk.EW, padx=2)
        setattr(self, entry_name, entry)
        entry.insert(0, default_value)

        # 关键：配置第 1 列（Entry 所在列）的权重为 1
        # 这样当 frame 变宽时，Entry 会占据所有剩余空间
        frame.columnconfigure(1, weight=1)

    def create_cutoff_display(self, parent):
        """Create bond order cutoff display and edit button."""
        frame = ttk.Frame(parent)
        frame.pack(fill=tk.X, pady=2, padx=3)

        ttk.Label(frame, text=f"Configured bond pairs: {len(self.cutoff.get('bonds', []))}").pack(
            side=tk.LEFT, padx=3
        )
        ttk.Button(frame, text="Edit Cutoffs", command=self.edit_cutoffs).pack(side=tk.LEFT, padx=5)

    def create_rm_widgets(self, parent):
        """Create reverse reaction removal widgets."""
        frame = ttk.Frame(parent)
        frame.pack(fill=tk.X, pady=1, padx=3)

        # Enable/Disable
        ttk.Label(frame, text="RMReverse:", width=8, anchor=tk.W).pack(side=tk.LEFT)
        self.rmreverse_var = tk.StringVar(value=self.default_params["rmreverse"])
        ttk.Radiobutton(frame, text="Yes", variable=self.rmreverse_var, value="yes").pack(
            side=tk.LEFT, padx=3
        )
        ttk.Radiobutton(frame, text="No", variable=self.rmreverse_var, value="no").pack(
            side=tk.LEFT, padx=3
        )

        # Time Range
        ttk.Label(frame, text="     TimeRange/ps:", width=16, anchor=tk.W).pack(side=tk.LEFT)
        self.rmtimerange_entry = ttk.Entry(frame, width=12)
        self.rmtimerange_entry.pack(side=tk.LEFT, padx=3)
        self.rmtimerange_entry.insert(0, self.default_params["rmtimerange"])

        # Reaction Type
        ttk.Label(frame, text="  Type:", width=6, anchor=tk.W).pack(side=tk.LEFT)
        self.rmtype_var = tk.StringVar(value=self.default_params["rmtype"])
        ttk.Radiobutton(frame, text="reaction", variable=self.rmtype_var, value="reaction").pack(
            side=tk.LEFT, padx=2
        )
        ttk.Radiobutton(
            frame, text="reactionsmi", variable=self.rmtype_var, value="reactionsmile"
        ).pack(side=tk.LEFT, padx=2)

    def create_button_widgets(self, parent):
        """Create action buttons."""
        frame = ttk.Frame(parent)
        frame.pack(fill=tk.X, pady=2, padx=3)

        # Load/Save Buttons - Light blue (#e8f4fc)
        tk.Button(
            frame,
            text="LoadParams",
            command=self.load_parameters,
            width=10,
            bg="#d0e8f8",
            fg="#333",
            font=("Helvetica", 9, "bold"),
        ).pack(side=tk.LEFT, padx=2)
        tk.Button(
            frame,
            text="SaveParams",
            command=self.save_parameters,
            width=10,
            bg="#d0e8f8",
            fg="#333",
            font=("Helvetica", 9, "bold"),
        ).pack(side=tk.LEFT, padx=2)

        # Separator
        separator = ttk.Separator(frame, orient="vertical")
        separator.pack(side=tk.LEFT, fill=tk.Y, padx=8, pady=1)

        # Run Buttons - Cool mint green (#88d8b0)
        tk.Label(frame, text="Run:", font=("Helvetica", 9, "bold")).pack(side=tk.LEFT, padx=2)
        tk.Button(
            frame,
            text="Arrange",
            command=lambda: self.run_analysis("1"),
            width=9,
            bg="#88d8b0",
            fg="#333",
            font=("Helvetica", 9, "bold"),
        ).pack(side=tk.LEFT, padx=1)
        tk.Button(
            frame,
            text="ReacSapce",
            command=lambda: self.run_analysis("2"),
            width=9,
            bg="#88d8b0",
            fg="#333",
            font=("Helvetica", 9, "bold"),
        ).pack(side=tk.LEFT, padx=1)
        tk.Button(
            frame,
            text="RMReverse",
            command=lambda: self.run_analysis("3"),
            width=10,
            bg="#88d8b0",
            fg="#333",
            font=("Helvetica", 9, "bold"),
        ).pack(side=tk.LEFT, padx=1)
        tk.Button(
            frame,
            text="All",
            command=lambda: self.run_analysis("4"),
            width=9,
            bg="#88d8b0",
            fg="#333",
            font=("Helvetica", 9, "bold"),
        ).pack(side=tk.LEFT, padx=1)

        # Clear Button
        tk.Button(
            frame,
            text="Clear",
            command=self.clear_progress,
            width=9,
            bg="#f0f0f0",
            fg="#333",
            font=("Helvetica", 9, "bold"),
        ).pack(side=tk.RIGHT, padx=1)

    def create_about_widgets(self, parent):
        """Create about tab widgets."""
        info_frame = ttk.Frame(parent)
        info_frame.pack(fill=tk.BOTH, expand=True, padx=5, pady=5)

        title_label = ttk.Label(
            info_frame, text="ReacSpace", font=("Helvetica", 20, "bold"), foreground="#2c3e50"
        )
        title_label.pack(pady=(12, 2))

        version_label = ttk.Label(
            info_frame, text=f"Version {__version__}", font=("Helvetica", 10), foreground="#7f8c8d"
        )
        version_label.pack(pady=(0, 8))

        desc_text = """
A package for analyzing chemical reactions from molecular dynamics simulations
by LAMMPS and ReaxFF force field.
        """
        desc_label = ttk.Label(
            info_frame,
            text=desc_text.strip(),
            font=("Helvetica", 10),
            foreground="#34495e",
            justify=tk.CENTER,
            wraplength=550,
        )
        desc_label.pack(pady=(0, 8))

        features_label = ttk.Label(
            info_frame, text="Features:", font=("Helvetica", 12, "bold"), foreground="#2c3e50"
        )
        features_label.pack(pady=(6, 2))

        features_text = """
• Data Arrangement - Process LAMMPS trajectory files
• Reaction Space Analysis - Identify and characterize reactions
• Species Tracking - Track chemical species evolution
• Reverse Reaction Removal - Filter unwanted reverse reactions
• Parallel Processing - Faster analysis with multiprocessing
• SMILES Generation - Convert structures to SMILES notation
        """
        features_label2 = ttk.Label(
            info_frame,
            text=features_text.strip(),
            font=("Helvetica", 10),
            foreground="#34495e",
            justify=tk.LEFT,
            wraplength=550,
        )
        features_label2.pack(pady=(0, 6))

        author_label = ttk.Label(
            info_frame,
            text="Author: Qiang Gan\nEmail: ganqiang@bit.edu.cn",
            font=("Helvetica", 10),
            foreground="#34495e",
            justify=tk.CENTER,
        )
        author_label.pack(pady=(8, 2))

        # license_label = ttk.Label(
        #     info_frame,
        #     text="License: GNU GENERAL PUBLIC LICENSE Version 3",
        #     font=('Helvetica', 9),
        #     foreground='#7f8c8d'
        # )
        # license_label.pack(pady=(0, 0))

    def browse_directory(self, entry_name):
        """Browse for directory and update entry widget."""
        entry = getattr(self, entry_name)
        directory = filedialog.askdirectory(title="Select Directory")
        if directory:
            entry.delete(0, tk.END)
            entry.insert(0, directory)

    def edit_cutoffs(self):
        """Open cutoff editor window."""
        editor = tk.Toplevel(self.root)
        editor.title("")  # No title
        editor.geometry("600x500")
        editor.transient(self.root)
        editor.grab_set()
        editor.resizable(True, True)

        main_frame = ttk.Frame(editor, padding="10")
        main_frame.pack(fill=tk.BOTH, expand=True)

        ttk.Label(main_frame, text="Bond Order Cutoffs", font=("Helvetica", 12, "bold")).pack(
            pady=(0, 10)
        )

        # Create Treeview for bond-cutoff pairs
        columns = ("bond", "cutoff")
        tree = ttk.Treeview(main_frame, columns=columns, show="headings", height=15)
        tree.heading("bond", text="Bond Pair")
        tree.heading("cutoff", text="Cutoff Value")
        tree.column("bond", width=150, anchor="center")
        tree.column("cutoff", width=100, anchor="center")

        # Add scrollbar
        tree_scroll = ttk.Scrollbar(main_frame, orient=tk.VERTICAL, command=tree.yview)
        tree.configure(yscrollcommand=tree_scroll.set)

        # Pack tree and scrollbar
        tree.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        tree_scroll.pack(side=tk.RIGHT, fill=tk.Y)

        # Default threshold for undefined bonds
        ttk.Label(main_frame, text="Default cutoff for undefined bonds:").pack(
            anchor=tk.W, pady=(10, 2)
        )
        default_frame = ttk.Frame(main_frame)
        default_frame.pack(fill=tk.X, pady=(0, 10))
        self.default_cutoff_var = tk.StringVar(value=str(self.cutoff.get("default", 0.3)))
        default_entry = ttk.Entry(default_frame, width=10, textvariable=self.default_cutoff_var)
        default_entry.pack(side=tk.LEFT, padx=5)
        ttk.Label(default_frame, text="(typically 0.3)").pack(side=tk.LEFT)

        # Populate existing cutoffs
        bonds_list = self.cutoff.get("bonds", [])
        bocutoff_list = self.cutoff.get("bocutoff", [])
        for bond, cutoff in zip(bonds_list, bocutoff_list):
            tree.insert("", tk.END, values=(bond, cutoff))

        # Buttons
        button_frame = ttk.Frame(main_frame)
        button_frame.pack(fill=tk.X, pady=10)

        def add_row():
            tree.insert("", tk.END, values=("CC", 0.55))
            tree.selection_set(tree.last())

        def delete_rows():
            selected = tree.selection()
            for item in selected:
                tree.delete(item)

        ttk.Button(button_frame, text="Add Bond", command=add_row, width=12).pack(
            side=tk.LEFT, padx=5
        )
        ttk.Button(button_frame, text="Delete Selected", command=delete_rows, width=15).pack(
            side=tk.LEFT, padx=5
        )

        # Spacer
        ttk.Frame(button_frame).pack(side=tk.LEFT, expand=True)

        def apply():
            try:
                bonds_list = []
                bocutoff_list = []
                for item in tree.get_children():
                    values = tree.item(item)["values"]
                    if values and len(values) == 2:
                        bonds_list.append(str(values[0]))
                        bocutoff_list.append(float(values[1]))

                default_val = float(self.default_cutoff_var.get())

                if len(bonds_list) == 0:
                    messagebox.showerror("Error", "At least one bond pair is required!")
                    return

                self.cutoff = {
                    "bonds": bonds_list,
                    "bocutoff": bocutoff_list,
                    "default": default_val,
                }
                editor.destroy()
                messagebox.showinfo(
                    "Success",
                    f"Cutoff settings updated!\n{bonds_list} bonds configured\n"
                    f"Default: {default_val}",
                )
            except Exception as e:
                messagebox.showerror("Error", f"Failed to parse cutoffs: {str(e)}")

        ttk.Button(button_frame, text="Apply", command=apply, width=12).pack(side=tk.RIGHT, padx=5)
        ttk.Button(button_frame, text="Cancel", command=editor.destroy, width=12).pack(
            side=tk.RIGHT, padx=5
        )

    def load_parameters(self):
        """Load parameters from config/parameters.txt file."""
        filepath = filedialog.askopenfilename(
            title="Load Parameter File", filetypes=[("Text Files", "*.txt"), ("All Files", "*.*")]
        )

        if not filepath:
            return

        try:
            from reacspace.utils import load_paraments

            params = load_paraments(filepath)
            self.update_widgets_from_params(params)
            messagebox.showinfo("Success", "Parameters loaded successfully!")
        except Exception as e:
            messagebox.showerror("Error", f"Failed to load parameters: {str(e)}")

    def save_parameters(self):
        """Save current parameters to config/parameters.txt file."""
        try:
            with open("config/parameters.txt", "w", encoding="utf-8") as f:
                f.write("# ReacSpace Configuration File\n")
                f.write("# Generated by ReacSpace GUI v" + __version__ + "\n\n")
                self.write_params_to_file(f)
            messagebox.showinfo("Success", "Parameters saved to config/parameters.txt!")
        except Exception as e:
            messagebox.showerror("Error", f"Failed to save parameters: {str(e)}")

    def write_params_to_file(self, f):
        """Write parameters to file object."""
        f.write("# File and folder paths\n")
        f.write(f"readpath = {self.readpath_entry.get()}\n")
        f.write(f"outpath = {self.outpath_entry.get()}\n")
        f.write(f"model = {self.model_entry.get()}\n")
        f.write(f"bonds = {self.bonds_entry.get()}\n")
        f.write(f"dump = {self.dump_entry.get()}\n\n")
        f.write("# Simulation timestep in femtoseconds\n")
        f.write(f"timestep = {self.timestep_entry.get()}\n\n")
        f.write("# Element mass mapping (mass:symbol)\n")
        f.write(f"weightatoms = {self.weightatoms_entry.get()}\n\n")
        f.write("# Bond order threshold settings\n")
        f.write("cutoff={\n")
        bonds_list = self.cutoff.get("bonds", [])
        bocutoff_list = self.cutoff.get("bocutoff", [])
        bonds_str = "[" + ", ".join([repr(x) for x in bonds_list]) + "]"
        bocutoff_str = "[" + ", ".join([repr(x) for x in bocutoff_list]) + "]"
        f.write(f"    'bonds':{bonds_str},\n")
        f.write(f"    'bocutoff':{bocutoff_str},\n")
        default_cutoff = self.cutoff.get("default", 0.3)
        f.write(f"    'default':{default_cutoff}\n")
        f.write("}\n\n")
        f.write("# Element ordering for molecular formulas\n")
        f.write(f"elementorder = {self.elementorder_entry.get()}\n\n")
        f.write("# Maximum bond number allowed for each element\n")
        f.write(f"bondslimit = {self.bondslimit_entry.get()}\n\n")
        f.write("# Maximum number of atoms in a species for SMILES generation\n")
        f.write(f"smilimit = {self.smilimit_entry.get()}\n\n")
        f.write("# Reverse reaction removal settings\n")
        f.write(f"rmreverse = {self.rmreverse_var.get()}\n")
        f.write(f"rmtimerange = {self.rmtimerange_entry.get()}\n")
        f.write(f"rmtype = {self.rmtype_var.get()}\n")

    def update_widgets_from_params(self, params):
        """Update GUI widgets from loaded parameters."""
        mappings = [
            ("readpath", self.readpath_entry),
            ("outpath", self.outpath_entry),
            ("model", self.model_entry),
            ("bonds", self.bonds_entry),
            ("dump", self.dump_entry),
            ("timestep", self.timestep_entry),
            ("weightatoms", self.weightatoms_entry),
            ("elementorder", self.elementorder_entry),
            ("bondslimit", self.bondslimit_entry),
            ("smilimit", self.smilimit_entry),
            ("rmtimerange", self.rmtimerange_entry),
        ]

        for key, entry in mappings:
            if key in params:
                entry.delete(0, tk.END)
                entry.insert(0, str(params[key]))

        if "rmreverse" in params:
            self.rmreverse_var.set(params["rmreverse"])
        if "rmtype" in params:
            self.rmtype_var.set(params["rmtype"])
        if "cutoff" in params:
            self.cutoff = params["cutoff"]

    def run_analysis(self, mode):
        """Run analysis in a separate thread."""
        # Validate required fields
        if not self.readpath_entry.get():
            messagebox.showwarning("Missing Input", "Please specify Read Path!")
            return
        if not self.outpath_entry.get():
            messagebox.showwarning("Missing Output", "Please specify Output Path!")
            return

        # Write parameters to file
        try:
            with open("config/parameters.txt", "w", encoding="utf-8") as f:
                self.write_params_to_file(f)
        except Exception as e:
            messagebox.showerror("Error", f"Failed to write parameter file: {str(e)}")
            return

        # Disable buttons during execution
        self.root.config(cursor="watch")
        self.clear_progress()
        self.log_message(f"Starting Mode {mode} analysis...")
        self.log_message("Parameters saved to config/parameters.txt")

        def execute_analysis():
            try:
                # Get project root directory (repo root: src/reacspace/ -> src/ -> root)
                project_root = os.path.dirname(
                    os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
                )
                result = subprocess.run(
                    [sys.executable, "main.py", "--mode", mode, "--param", "config/parameters.txt"],
                    capture_output=True,
                    text=True,
                    cwd=project_root,
                )
                self.log_message(result.stdout)
                if result.stderr:
                    self.log_message(f"ERROR: {result.stderr}")
                else:
                    self.log_message("Analysis completed successfully!")
            except Exception as e:
                self.log_message(f"ERROR: {str(e)}")
            finally:
                self.root.config(cursor="")

        # Run in separate thread to prevent GUI freezing
        thread = threading.Thread(target=execute_analysis)
        thread.start()

    def log_message(self, message):
        """Add message to progress text area."""
        self.progress_text.config(state="normal")
        self.progress_text.insert(tk.END, message + "\n")
        self.progress_text.see(tk.END)

    def clear_progress(self):
        """Clear progress text area."""
        self.progress_text.config(state="normal")
        self.progress_text.delete(1.0, tk.END)
        self.progress_text.config(state="disabled")


def main():
    """Launch the graphical user interface."""
    root = tk.Tk()
    ReacSpaceGUI(root)
    root.mainloop()


if __name__ == "__main__":
    main()
