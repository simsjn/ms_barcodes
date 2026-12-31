# Reproducing the figures without Jupyter

These scripts are `MS_barcode_data_processing.ipynb`, split by paper figure and exported so
they run as ordinary Python. The analysis code in them is the notebook's, unchanged: each
cell appears at module level, in order, marked with the cell number it came from. Only two
things were added — the calls that save each panel, and `show()` in place of the trailing
expressions Jupyter used to display on its own.

## Running them

```bash
export MS_BARCODES_DATA=/path/to/unpacked/deposit    # Zenodo DOI 10.5281/zenodo.24738976
export MS_BARCODES_FIGURES=figures                   # optional; this is the default

python make_figures.py --list
python make_figures.py                 # every figure
python make_figures.py fig3 fig5       # just these
```

Each script runs in its own process, so one failure does not stop the rest, and the large
tables of one figure are released before the next starts. Panels are written to
`$MS_BARCODES_FIGURES/<script>/<panel>.png` at 300 dpi; where one panel heading produced
several figures they are numbered `<panel>_1.png`, `<panel>_2.png`, and so on.

The deposit's archives must be unpacked into **one** directory. Either layout works — the
per-archive folders side by side, or their contents merged — because `scripts/paper/paths.py`
looks in both.

## What each script covers

| script | paper figures | notebook cells |
| --- | --- | --- |
| `fig1_6mrr.py` | Figure 1, Supplementary Figure 1 | 11-33 |
| `fig2_beta_barrels.py` | Figure 2, Supplementary Figures 2-4 | 34-73 |
| `fig3_hallucinated_oligomers.py` | Figure 3, Supplementary Figures 5-7 | 74-133 |
| `fig4_rolls.py` | Figure 4a-c, Supplementary Figures 8-10 | 134-158 |
| `fig4d_cages.py` | Figure 4d, Supplementary Figure 11 | 159-170 |
| `fig5_tetrahedra.py` | Figure 5, Supplementary Figures 12-15 | 171-205 |

`_common.py` holds the notebook's imports and its nine helper functions (cells 0-10), which
every script imports.

## A note on panel names

The notebook's `#####` subheadings kept an earlier figure numbering. The rolls section, whose
own heading reads "Figure 4", labels its panels "figure 3a" and "figure 3b"; the tetrahedra
section, headed "Figure 5", labels its panels "figure 4a" to "figure 4c". The top-level
headings match the paper, so panel files are named from those (`figure_4a`, `figure_5a`, …)
and each block keeps the notebook's original heading in a comment above it.

## Regenerating

These files are generated, not hand-written. If the notebook changes, regenerate them with
`_generate_from_notebook.py` rather than editing them, so the two cannot drift apart.
