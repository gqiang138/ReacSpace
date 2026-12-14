#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Main entry point for reacspace package.
This script orchestrates the workflow: arrange -> reacspace -> rmreverse.
"""

import os
import sys
import time
import glob
import argparse
import logging
from multiprocessing import cpu_count

# Dev-mode bootstrap: allow running from repo root without pip install (src layout).
_SRC_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'src')
if _SRC_DIR not in sys.path:
    sys.path.insert(0, _SRC_DIR)

import pandas as pd

from reacspace.arrange import arrange_data
from reacspace.reacspace import start_reacspace
from reacspace.rmreverse import rmreverse_timerange
from reacspace.utils import load_paraments, load_split_files

# Configure logging
logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s - %(levelname)s - %(message)s'
)
logger = logging.getLogger(__name__)


def run_arrange(params):
    """
    Run the data arrangement step.
    
    Parameters
    ----------
    params : dict
        Dictionary containing configuration parameters
        
    Returns
    -------
    None (writes files to disk)
    """
    print("Starting Arrange Step...")
    arrange_start = time.time()
    readpath = params.get('readpath', './sample/')
    outpath = params.get('outpath', './output/')
    model_pattern = params.get('model', '*.data.anm')
    bonds_pattern = params.get('bonds', 'bonds.reax.bof')
    dump_pattern = params.get('dump', 'dump.trj')
    timestep = params.get('timestep', 0.25)
    cutoff = params.get('cutoff', {})
    weightatoms = params.get('weightatoms', None)
    os.makedirs(outpath, exist_ok=True)
    print(f"Read path: {readpath}")
    print(f"Output path: {outpath}")
    print(f"Timestep: {timestep} fs")
    try:
        arrange_data(readpath, outpath, model_pattern, bonds_pattern, dump_pattern, timestep, cutoff, weightatoms)
        print(f"Arranging completed in {time.time() - arrange_start:.2f} seconds")
    except Exception as e:
        logger.error(f"Error during arranging: {str(e)}")
        import traceback
        traceback.print_exc()
        sys.exit(1)


def run_reacspace(params):
    """
    Run the reaction space analysis step.
    
    Parameters
    ----------
    params : dict
        Dictionary containing configuration parameters
        
    Returns
    -------
    None (writes CSV files to disk)
    """
    print("Starting ReacSpace Analysis...")
    reacspace_start = time.time()
    outpath = params.get('outpath', './output/')
    timestep = params.get('timestep', 0.25)
    elementorder = params.get('elementorder', {})
    bondslimit = params.get('bondslimit', {})
    smilimit = params.get('smilimit', 500)
    try:
        import pandas as pd
        print("Loading generated data files...")
        dfbonds = load_split_files(os.path.join(outpath, 'dataofbonds.csv'), outpath)
        dfdump = load_split_files(os.path.join(outpath, 'dataofdump.csv'), outpath)
        processes = max(1, cpu_count() - 2)  # Ensure at least 1 process

        dfspecies, dfspace = start_reacspace(
            dfbonds, dfdump, timestep, processes, smilimit,
            elementorder, bondslimit
        )
        dfspecies.to_csv(os.path.join(outpath, 'dataofreacspecies.csv'), encoding='utf-8-sig', index=False)
        dfspace.to_csv(os.path.join(outpath, 'dataofreacspace.csv'), encoding='utf-8-sig', index=False)
        print(f"Reaction space analysis completed in {time.time() - reacspace_start:.2f} seconds")
        print(f"Generated {len(dfspecies)} species entries and {len(dfspace)} reaction entries")
    except Exception as e:
        logger.error(f"Error during reaction space analysis: {str(e)}")
        import traceback
        traceback.print_exc()
        sys.exit(1)


def run_rmreverse(params):
    """
    Run the reverse reaction removal step.
    
    Parameters
    ----------
    params : dict
        Dictionary containing configuration parameters
        
    Returns
    -------
    None (writes CSV files to disk)
    """
    print("Starting Reverse Reaction Removal...")
    rmreverse_start = time.time()
    outpath = params.get('outpath', './output/')
    rmreverse_flag = params.get('rmreverse', False)
    rmtimerange = params.get('rmtimerange', None)
    rmtype = params.get('rmtype', 'reaction')
    if not rmreverse_flag:
        print("Warning: rmreverse is not enabled in parameters, but rmreverse step was requested.")
        print("Setting rmreverse to True for this execution.")
    try:
        import pandas as pd
        dfspace = load_split_files(os.path.join(outpath, 'dataofreacspace.csv'), outpath)
        
        timerange = None
        if rmtimerange and rmtimerange != '' and rmtimerange != 'None':
            if isinstance(rmtimerange, str) and ',' in rmtimerange:
                timerange = [float(x.strip()) for x in rmtimerange.split(',')]
            elif isinstance(rmtimerange, (int, float)):
                timerange = [0, float(rmtimerange)]
        
        dfspace_cleaned = rmreverse_timerange(dfspace, rmtype, timerange)
        
        output_suffix = f"_rmrev_{rmtype}"
        if timerange:
            output_suffix += f"_t{timerange[0]}-{timerange[1]}"
        dfspace_cleaned.to_csv(
            os.path.join(outpath, f'dataofreacspace{output_suffix}.csv'),
            encoding='utf-8-sig',
            index=False
        )
        print(f"Reverse reaction removal completed in {time.time() - rmreverse_start:.2f} seconds")
        print(f"Original reactions: {len(dfspace)}, After cleaning: {len(dfspace_cleaned)}")
    except Exception as e:
        logger.error(f"Error during reverse reaction removal: {str(e)}")
        import traceback
        traceback.print_exc()
        sys.exit(1)


def run_full_workflow(params):
    """
    Run the complete ReacSpace workflow: arrange -> reacspace -> rmreverse.
    
    Parameters
    ----------
    params : dict
        Dictionary containing configuration parameters
        
    Returns
    -------
    None (writes files to disk)
    """
    print("Starting Full ReacSpace Workflow...")
    start_time = time.time()
    run_arrange(params)
    run_reacspace(params)
    rmreverse_flag = params.get('rmreverse', False)
    if rmreverse_flag:
        run_rmreverse(params)
    total_time = time.time() - start_time
    print(f"\nFull workflow completed successfully in {total_time:.2f} seconds!")


def main():
    parser = argparse.ArgumentParser(description='ReacSpace Analysis Tool')
    parser.add_argument('--mode', type=str, default=None,
                        help='Operation mode: arrange(1), reacspace(2), rmreverse(3), or all(4)')
    parser.add_argument('--param', type=str, default='config/parameters.txt',
                        help='Parameter file path (default: config/parameters.txt)')

    args = parser.parse_args()

    if args.mode is None:
        print_usage()
        return

    print(f"Loading parameters from {args.param}...")
    params = load_paraments(args.param)

    mode = args.mode.lower()

    if mode in ['1', 'arrange']:
        run_arrange(params)
    elif mode in ['2', 'reacspace']:
        run_reacspace(params)
    elif mode in ['3', 'rmreverse']:
        run_rmreverse(params)
    elif mode in ['4', 'all']:
        run_full_workflow(params)
    else:
        print(f"Unknown mode: {mode}")
        print_usage()
        sys.exit(1)


def print_usage():
    usage_text = """
ReacSpace Analysis Tool

Usage:
  # Command line interface
  python main.py --mode MODE [--param PARAM_FILE]

Modes:
  --mode arrange    or  --mode 1    : Run only data arrangement step
  --mode reacspace  or  --mode 2    : Run only reaction space analysis (requires pre-generated files)
  --mode rmreverse  or  --mode 3    : Run only reverse reaction removal step
  --mode all        or  --mode 4    : Run complete workflow (default)

Examples:
  python main.py --mode arrange
  python main.py --mode 2
  python main.py --mode all --param my_params.txt

# GUI mode (recommended for most users)
  python -m reacspacegui
    """
    print(usage_text)


if __name__ == "__main__":
    main()
