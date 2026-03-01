# -*- coding: utf-8 -*-
"""
reacspace - Python package for analyzing chemical reactions from LAMMPS/ReaxFF simulations.

This package processes trajectory data to identify and characterize chemical reactions
occurring in complex molecular dynamics simulations.
"""

from .arrange import arrange_data
from .reacspace import start_reacspace
from .rmreverse import rmreverse_timerange
from .utils import load_paraments

# Import GUI module for console script entry point
from . import reacspacegui

__version__ = '1.0.0'
__all__ = [
    'arrange_data',
    'start_reacspace',
    'rmreverse_timerange',
    'load_paraments',
    'reacspacegui',
]
