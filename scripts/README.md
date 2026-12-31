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

## Running these scripts

They no longer carry absolute paths into the Institute for Protein Design filesystem. Every input
is resolved by `paper/paths.py` against a local copy of the published data.

1. Download the archives from Zenodo DOI **10.5281/zenodo.24738976** and unpack them into one
   directory. Each archive unpacks into its own folder (`ms_barcodes_core/`,
   `ms_barcodes_31_HE_tetrahedra/`, and so on). You may leave them that way or merge them;
   `paths.find` searches both layouts.
2. Point the scripts at it:

       export MS_BARCODES_DATA=/path/to/that/directory

   Unset, it defaults to a `data/` directory beside this repository.
3. Figures are written under `figures/` in the working directory, or `MS_BARCODES_FIGURES`.

`paths.find` raises with the path it tried and the deposit's DOI when something is missing, so a
wrong `MS_BARCODES_DATA` says so immediately instead of failing deep inside a plotting call.

### Everything the figures need is in the deposit

The SEC calibration standards included: the eight PDB
models the old code read from `/projects/ms/sec/standards_pdb/` are deposited under
`validation/sec_standards/` (Thyroglobulin 7B75, Ferritin 3RGD, Aldolase 7VDC, Conalbumin 1AIV,
Ovalbumin 1UHG, Carbonic anhydrase 1KOP, RNase A 1FS3, Aprotinin 3LDJ), and `plot_standards`
reads them from there.

One file the original code read is not deposited - `selected_protparam.csv`, a per-design table
from the AF2 hallucination pipeline. Nothing needs it: its only reader was a superseded function
in `js.py` that nothing called, and it has been removed. The paper's hallucinated-oligomer panel
comes from `DF.load_bwlm_calibrated` and `DF.load_bwlm_backbone_stats`, which read
`design/radii.csv` from the deposit.

### What changed from the version that ran on the cluster

- The 20 absolute paths are resolved through `paths.find` / `paths.find_all`.
- `js.py` imported a package named `ms_barcodes`, which existed only as a directory added to
  `sys.path` on the cluster; its imports now use this repository's layout, and `scripts/` and
  `scripts/paper/` have `__init__.py` files so they import as packages.
- Figure output goes to a relative directory instead of a home directory.
- Three `sys.path.append` calls pointing into `/net/scratch` and `/home/simsjn` are gone.

The analysis itself is untouched: the same tables are read, in the same order, and no computation
was altered.
