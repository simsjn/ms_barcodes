#!/usr/bin/env python3
"""Reproduce the paper's figures without Jupyter.

Each figure script is the corresponding section of MS_barcode_data_processing.ipynb,
exported with its code unchanged. Run them all, or one at a time:

    python make_figures.py --list
    python make_figures.py                 # every figure
    python make_figures.py fig3 fig5       # just these

The data is the Zenodo deposit for this paper, DOI 10.5281/zenodo.24738976,
with its archives unpacked into one directory:

    export MS_BARCODES_DATA=/path/to/unpacked/deposit
    export MS_BARCODES_FIGURES=figures        # optional, this is the default

Each script runs in its own process, so one failure does not stop the rest and
the large tables of one figure are freed before the next starts.
"""
import argparse
import os
import subprocess
import sys
import time
from pathlib import Path

REPO = Path(__file__).resolve().parent

FIGURES = [
    ('fig1',  'fig1_6mrr',                   'Figure 1, Supplementary Figure 1'),
    ('fig2',  'fig2_beta_barrels',            'Figure 2, Supplementary Figures 2-4'),
    ('fig3',  'fig3_hallucinated_oligomers',  'Figure 3, Supplementary Figures 5-7'),
    ('fig4',  'fig4_rolls',                   'Figure 4a-c, Supplementary Figures 8-10'),
    ('fig4d', 'fig4d_cages',                  'Figure 4d, Supplementary Figure 11'),
    ('fig5',  'fig5_tetrahedra',              'Figure 5, Supplementary Figures 12-15'),
]


def check_data():
    """Report whether the deposit can be found, without importing the analysis code."""
    sys.path.insert(0, str(REPO))
    from scripts.paper import paths
    probe = paths.find('datasets/barcode_libraries/v2_barcodes.csv', required=False)
    if probe is None:
        print(f'The deposited data was not found under {paths.DATA_ROOT}.\n'
              f'Unpack the archives from Zenodo DOI {paths.DATA_DOI} into one directory '
              f'and point MS_BARCODES_DATA at it.', file=sys.stderr)
        return False
    print(f'data:    {paths.DATA_ROOT}')
    print(f'figures: {Path(os.environ.get("MS_BARCODES_FIGURES", "figures")).resolve()}\n', flush=True)
    return True


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('which', nargs='*', help='figures to make (default: all)')
    ap.add_argument('--list', action='store_true', help='list the figures and exit')
    args = ap.parse_args()

    if args.list:
        for key, mod, desc in FIGURES:
            print(f'  {key:6s} {desc:44s} scripts/paper/figures/{mod}.py')
        return 0

    chosen = FIGURES
    if args.which:
        keys = {k for k, _, _ in FIGURES}
        unknown = [w for w in args.which if w not in keys]
        if unknown:
            print(f'unknown figure(s): {", ".join(unknown)}\n'
                  f'known: {", ".join(sorted(keys))}', file=sys.stderr)
            return 2
        chosen = [f for f in FIGURES if f[0] in set(args.which)]

    if not check_data():
        return 1

    results = []
    for key, mod, desc in chosen:
        print(f'=== {key}: {desc}', flush=True)
        started = time.time()
        proc = subprocess.run([sys.executable, '-m', f'scripts.paper.figures.{mod}'],
                              cwd=REPO)
        results.append((key, proc.returncode, time.time() - started))
        print()

    print('summary')
    failed = 0
    for key, code, secs in results:
        status = 'ok' if code == 0 else f'FAILED (exit {code})'
        failed += code != 0
        print(f'  {key:6s} {status:20s} {secs:6.1f}s')
    return 1 if failed else 0


if __name__ == '__main__':
    raise SystemExit(main())
