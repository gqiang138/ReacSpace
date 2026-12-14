# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [1.1.0] - 2026-12-14

### Added
- Modern PEP 621 packaging via `pyproject.toml` (replaces legacy `setup.py`)
- Standard `src/reacspace/` layout for clean package discovery
- Development-mode bootstrap in root `main.py` (run from repo root without pip install)
- Paper citation section in README.md and README_CN.md (BibTeX + DOI, no PDF hosted)
- `tests/` skeleton with pytest smoke test
- Ruff and Black configuration in `pyproject.toml`
- GitHub Actions CI workflow (`.github/workflows/ci.yml`) for lint + test quality gate
- `DEPLOYMENT.md` distinguishing development vs release workflows
- Optional dependency groups (`dev`, `all`) in pyproject.toml

### Changed
- **License unified to GPL v3**: removed conflicting AGPL v3 from root LICENSE; all license statements now consistently reference GNU General Public License v3
- Version bumped from 1.0.0 → 1.1.0 across `__init__.py`, `pyproject.toml`
- Configuration file renamed: `paraments.txt` → `config/parameters.txt` (typo fixed); all references updated in main.py, reacspacegui.py, utils.py, READMEs
- Repository URL placeholder `yourusername/reacspace` → `gqiang138/ReacSpace` in README clone instructions
- Package entry point preserved: `reacspacegui = reacspace.reacspacegui:main`
- Python minimum version set to >=3.10 (dropped EOL 3.8/3.9; CI matrix covers 3.10 and 3.12)

### Removed
- Legacy `setup.py` (superseded by pyproject.toml)
- Duplicate nested `reacspace/LICENSE`, `reacspace/README*.md`, `reacspace/CHANGELOG.md` (consolidated to repo root)
- Committed `__pycache__/` directories and stale `.pyc` files (gitignored going forward)

### Fixed
- Broken clone URL in README.md (line 20)
- Hardcoded `paraments.txt` paths in reacspacegui.py save/load/subprocess calls
- Docstring references to old config filename in utils.py and reacspacegui.py
- GUI window title/version label showed stale `0.9.1`; now single-sourced from package `__version__` (1.1.0) via relative import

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