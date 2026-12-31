# Analysis scripts for the paper

The code that turns the processed data into the paper's figures. It was developed on a separate
branch from the pipeline in `packages/` and `pipelines/`, and is merged here so that this
repository holds both halves of the work: `pipelines/` designs the barcodes and processes the raw
instrument files, and `scripts/paper/` analyses the result.

| File | What it does |
| --- | --- |
| `paper/common.py` | Shared loading and plotting helpers; defines the dataset registry the other modules read |
| `paper/data_processing.py` | Builds the SEC elution profiles from DIA-NN output: per barcode, `Precursor.Quantity` across fractions, rescaled to [0, 1] by subtracting the minimum and dividing by the range |
| `paper/analyze_sec.py` | SEC profile metrics - peak elution volume, consensus traces, aggregate scores |
| `paper/js.py`, `paper/DF.py` | Per-author figure code |
| `paper/column_info.py` | Column-name definitions for the processed tables |
| `symmetry.py`, `pdb_tools.py`, `utils.py`, `interactive.py` | Structure handling and general helpers |
| `get_hydrodynamic_radius.py` | Predicted hydrodynamic radius, for the SEC elution-volume calibration |

## These scripts will not run unchanged

They carry **20 absolute paths into the IPD cluster filesystem**, which exist nowhere else:

| Root | Occurrences |
| --- | --- |
| `/projects/ms` | 7 |
| `/net/scratch` | 5 |
| `/home/simsjn` | 4 |
| `/net/expdata` | 2 |
| `/home/bwicky`, `/home/dfeldman` | 1 each |

They are in `paper/common.py` (6), `paper/js.py` (13) and `paper/data_processing.py` (1), and
include `sys.path.append` calls at the top of `common.py`, `data_processing.py` and `js.py` that
must point at this directory.

Repoint them at a local copy of the deposited data before running anything. The data is on Zenodo
under DOI 10.5281/zenodo.24738976, and its `README.md` carries a table mapping each path to the
file in the deposit that replaces it.

This is a snapshot of analysis code as it ran, not a portable package. It is published because
the paper's figures should be auditable, not because it runs out of the box.
