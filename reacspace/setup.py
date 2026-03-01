# -*- coding: utf-8 -*-
"""
Setup script for reacspace package.
Installation and configuration for ReacSpace Analysis Tool.
"""

from setuptools import setup, find_packages
import os

with open('README.md', 'r', encoding='utf-8') as f:
    long_description = f.read()

setup(
    name='reacspace',
    version='1.0.0',
    description='Python package for analyzing chemical reactions from LAMMPS/ReaxFF simulations',
    long_description=long_description,
    author='Qiang Gan',
    author_email='ganqiang@bit.edu.cn',
    url='https://github.com/yourusername/reacspace',  # TODO: Replace with your actual GitHub URL
    packages=find_packages(exclude=['tests', 'docs', 'examples']),
    python_requires='>=3.7',
    install_requires=[
        'pandas>=1.3.0',
        'numpy>=1.20.0',
        'rdkit>=2021.09.0',
        'openbabel-wheel>=1.3.0',
        'networkx>=2.6.0',
        'scipy>=1.7.0',
        'matplotlib>=3.4.0',
        'seaborn>=0.11.0',
    ],
    classifiers=[
        'Development Status :: 3 - Alpha',
        'Intended Audience :: Science/Research',
        'License :: OSI Approved :: GNU General Public License v3 (GPLv3)',
        'Programming Language :: Python :: 3',
        'Programming Language :: Python :: 3.7',
        'Topic :: Scientific/Engineering :: Chemistry',
        'Operating System :: OS Independent',
    ],
    entry_points={
        'console_scripts': [
            'reacspacegui=reacspace.reacspacegui:main',
        ],
    },
)
