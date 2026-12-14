# Deployment Guide

This document distinguishes **development** and **release** workflows for ReacSpace.

## Development Version

### Prerequisites
- Python >= 3.10
- Git
- (Optional) Virtual environment tool (`venv`, `conda`)

### Setup
```bash
git clone https://github.com/gqiang138/ReacSpace.git
cd ReacSpace
python -m venv .venv
# Windows:
.venv\Scripts\activate
# Linux/macOS:
source .venv/bin/activate

pip install -e ".[dev]"
```

The `-e` flag installs in editable mode; changes to `src/reacspace/` take effect immediately without reinstalling.

### Running from Source (No Install Required)
For quick testing without installation, the root `main.py` bootstraps `src/` into `sys.path`:
```bash
python main.py --mode all --param config/parameters.txt
```

### Development Tools
```bash
ruff check src/ tests/          # Linting
black --check src/ tests/       # Format check
pytest tests/ -v                # Run tests
```

All tool configurations live in `pyproject.toml` under `[tool.ruff]`, `[tool.black]`, and `[tool.pytest.ini_options]`.

### Branch Strategy
- `main`: stable release branch
- Feature branches: `feat/<name>` or `fix/<name>`
- Always branch from `main`, merge via PR after CI passes

## Release Version

### Version Bump Checklist
1. Update `version` in `pyproject.toml`
2. Update `__version__` in `src/reacspace/__init__.py`
3. Add entry to `CHANGELOG.md` under new version heading
4. Commit with message `bump: vX.Y.Z`

### Build Artifacts
```bash
pip install build
python -m build
```
Outputs wheel (`.whl`) and source distribution (`.tar.gz`) to `dist/`.

### Publish to PyPI (if applicable)
```bash
twine upload dist/*
```
Requires PyPI API token configured in `~/.pypirc` or environment variables.

### GitHub Release
1. Tag the commit: `git tag vX.Y.Z && git push origin vX.Y.Z`
2. Create GitHub Release from tag
3. Attach built artifacts from `dist/`
4. Paste relevant CHANGELOG section into release notes

### CI Quality Gate
GitHub Actions (`.github/workflows/ci.yml`) runs on every push/PR to `main`:
- Lint (ruff)
- Format check (black)
- Tests (pytest)
Release tags should only be created after CI passes on the tagged commit.

## Dev vs Release Summary

| Aspect | Development | Release |
|---|---|---|
| Install | `pip install -e ".[dev]"` | `pip install reacspace==X.Y.Z` or wheel |
| Source layout | Editable, immediate feedback | Frozen snapshot |
| Version string | e.g., `1.1.0.dev0` during dev | Exact semver `1.1.0` |
| Testing | Local pytest + ruff/black | CI gate must pass before tag |
| Distribution | Not published | Wheel/sdist on PyPI + GitHub Release |
| Config file | `config/parameters.txt` (repo-relative) | Same path relative to install dir |

## Notes
- The `config/parameters.txt` path is resolved relative to CWD when running `main.py`; for installed package usage, pass absolute path via `--param`.
- GUI entry point post-install: `reacspacegui` console script (defined in `[project.scripts]`).
- Legacy `setup.py` has been removed; all packaging metadata lives in `pyproject.toml`.