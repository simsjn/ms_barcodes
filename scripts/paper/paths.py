"""Resolve the paper's data files against a local copy of the Zenodo deposit.

The analysis scripts were written against absolute paths on the Institute for Protein Design
cluster, which nobody outside that cluster can read. This module replaces them, so the figures
can be regenerated from the published data.

Point MS_BARCODES_DATA at the directory holding the unpacked deposit:

    export MS_BARCODES_DATA=/path/to/ms_barcodes_data

and unpack the archives from Zenodo DOI 10.5281/zenodo.24738976 inside it. Each archive unpacks
into its own folder (`ms_barcodes_core/`, `ms_barcodes_31_HE_tetrahedra/`, and so on); you can
leave them that way or merge them. `find` searches both layouts, so either works.

With MS_BARCODES_DATA unset, the default is a `data/` directory beside the repository, i.e.
<repo>/data.
"""
import os
from glob import glob
from pathlib import Path

#: Root of the unpacked deposit.
DATA_ROOT = Path(os.environ.get(
    'MS_BARCODES_DATA',
    Path(__file__).resolve().parents[2] / 'data'))

#: The deposit's DOI, quoted in error messages so the fix is obvious.
DATA_DOI = '10.5281/zenodo.24738976'

#: Root of this repository, for inputs that are version-controlled rather than deposited -
#: notably the published barcode libraries under barcode_libraries/barcoded_vectors/.
REPO_ROOT = Path(__file__).resolve().parents[2]

#: Where figures are written when a plotting function is asked to save. Relative to the working
#: directory, not the repository, so a run does not write into a clone.
FIGURE_DIR = Path(os.environ.get('MS_BARCODES_FIGURES', 'figures'))


def figure_path(relative):
    """Path to write a figure to, creating the parent directory."""
    out = FIGURE_DIR / relative
    out.parent.mkdir(parents=True, exist_ok=True)
    return out


def find(relative, required=True):
    """Return the path to `relative` within the unpacked deposit.

    `relative` is the path as it appears inside an archive, below the archive's own top-level
    folder - for example 'datasets/01_UWPR_beta_barrels/sec_consensus_metrics.csv'. It may
    contain shell globs.

    Searched in order: directly under DATA_ROOT, then one level down (the per-archive folders).
    Returns the single match, or the first of several sorted lexically. With required=False,
    returns None instead of raising when nothing matches.
    """
    patterns = [str(DATA_ROOT / relative), str(DATA_ROOT / '*' / relative)]
    for pattern in patterns:
        hits = sorted(glob(pattern))
        if hits:
            return Path(hits[0])
    if not required:
        return None
    raise FileNotFoundError(
        f'{relative} not found under {DATA_ROOT}.\n'
        f'Set MS_BARCODES_DATA to the directory holding the unpacked archives from Zenodo '
        f'DOI {DATA_DOI}.\nTried:\n  ' + '\n  '.join(patterns))


def find_all(relative, required=True):
    """Like `find`, but returns every match, sorted. Use for glob patterns over many files."""
    hits = sorted(glob(str(DATA_ROOT / relative))) \
        or sorted(glob(str(DATA_ROOT / '*' / relative)))
    if not hits and required:
        raise FileNotFoundError(
            f'nothing matched {relative} under {DATA_ROOT}.\n'
            f'Set MS_BARCODES_DATA to the unpacked archives from Zenodo DOI {DATA_DOI}.')
    return [Path(h) for h in hits]


# --------------------------------------------------------------------------------------------
# Files that are NOT in the deposit.
#
# Two inputs the original scripts read are absent from the published record, so the figure code
# that needs them cannot run from the deposit alone:
#
#   * /projects/ms/sec/standards_pdb/ - PDB models of the SEC calibration standards, used only by
#     js.plot_standards to draw the standards on the calibration curve. The calibration itself is
#     in validation/sec_standards/.
#   * /home/bwicky/af2/hallucination/production/DF_pooled_assay/selected_protparam.csv - a
#     per-design protparam table from the hallucination pipeline, read by js.py when assembling
#     the hallucinated-oligomer figure.
#
# Both are named here rather than silently left broken. Code paths depending on them raise with
# this explanation; everything else runs.
MISSING_FROM_DEPOSIT = {
    'standards_pdb': (
        'PDB models of the SEC standards are not in the Zenodo deposit; only the calibration '
        'measurements are (validation/sec_standards/). plot_standards cannot draw the standards '
        'without them.'),
    'selected_protparam': (
        'selected_protparam.csv, from the AF2 hallucination pipeline, is not in the Zenodo '
        'deposit. The hallucinated-oligomer panel that reads it cannot be regenerated from the '
        'deposit alone.'),
}


def missing(key):
    """Raise for an input that the deposit does not contain, saying which and why."""
    raise FileNotFoundError(MISSING_FROM_DEPOSIT[key])
