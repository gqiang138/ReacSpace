"""Smoke tests for ReacSpace package integrity."""

import reacspace


def test_version():
    assert reacspace.__version__ == "1.1.0"


def test_exports():
    expected = {
        "arrange_data",
        "start_reacspace",
        "rmreverse_timerange",
        "load_paraments",
        "reacspacegui",
    }
    for name in expected:
        assert hasattr(reacspace, name), f"Missing export: {name}"


def test_modules_importable():
    import reacspace.arrange
    import reacspace.reacspace
    import reacspace.rmreverse
    import reacspace.utils
    import reacspace.reacspacegui