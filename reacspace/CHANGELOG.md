# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.0.0] - 2026-01-19

### Added
- Initial release of ReacSpace
- Data arrangement module for processing LAMMPS trajectory files
- Reaction space analysis with species tracking
- Reverse reaction removal functionality
- Graphical User Interface (GUI)
- Command-line interface support
- Multi-processing for parallel analysis
- SMILES generation for molecular structures

### Features
- Automatic file splitting for large trajectory files (500MB chunks)
- Modular execution: arrange, reacspace, rmreverse can run independently
- Support for multiple element types and custom bond order cutoffs
- GUI for easy configuration and execution

### Modules
- `arrange.py`: Data arrangement and file processing
- `reacspace.py`: Core reaction analysis functionality
- `rmreverse.py`: Reverse reaction removal algorithms
- `utils.py`: Utility functions and helpers
- `reacspacegui.py`: Graphical user interface
- `main.py`: Main entry point

### Dependencies
- pandas >= 1.3.0
- numpy >= 1.20.0
- rdkit >= 2021.09.0
- openbabel-wheel >= 1.3.0
- networkx >= 2.6.0
- scipy >= 1.7.0
- matplotlib >= 3.4.0
- seaborn >= 0.11.0

### License
- GNU General Public License v3 (GPLv3)
