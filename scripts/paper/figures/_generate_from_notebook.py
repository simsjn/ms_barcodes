"""Generate standalone figure scripts from the paper's notebook.

Each top-level '#' section of the notebook becomes one script whose body is the
section's code cells, verbatim and at module level, so nothing is reindented and
the exported code stays identical to what the notebook runs.
"""
import json, re, os, textwrap

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))
NB = os.path.join(REPO, 'MS_barcode_data_processing.ipynb')
OUT = os.path.join(REPO, 'scripts', 'paper', 'figures')

SECTIONS = [
    # (first cell, last cell, module, the paper figures it draws)
    (11, 33,  'fig1_6mrr',                 'Figure 1 and Supplementary Figure 1'),
    (34, 73,  'fig2_beta_barrels',         'Figure 2 and Supplementary Figures 2-4'),
    (74, 133, 'fig3_hallucinated_oligomers','Figure 3 and Supplementary Figures 5-7'),
    (134, 158,'fig4_rolls',                'Figure 4a-c and Supplementary Figures 8-10'),
    (159, 170,'fig4d_cages',               'Figure 4d and Supplementary Figure 11'),
    (171, 999,'fig5_tetrahedra',           'Figure 5 and Supplementary Figures 12-15'),
]

# The notebook's '#####' subheadings kept an earlier figure numbering: the rolls section,
# whose own heading says Figure 4, labels its panels "figure 3a/3b", and the tetrahedra
# section, headed Figure 5, labels its panels "figure 4a/4b/4c". The top-level headings are
# the current numbering, so panel files are named from this map and each block still carries
# the notebook's original heading as a comment.
PANEL_RENAME = {
    'fig4_rolls': {'figure_3a': 'figure_4a', 'figure_3b': 'figure_4b'},
    'fig5_tetrahedra': {'figure_4a': 'figure_5a', 'figure_4b': 'figure_5b',
                        'figure_4c': 'figure_5c'},
    'fig3_hallucinated_oligomers': {'sfig6': 'sfig_6', 'sfig6_functions': 'sfig_6_functions'},
    'fig5_tetrahedra_extra': {},
    'fig1_6mrr': {'comparison_of_stokes_radius_calculation_hullradv9_vs_empiric_stokes_radius':
                  'stokes_radius_hullrad_vs_empirical'},
}
PANEL_RENAME['fig5_tetrahedra']['sfig15'] = 'sfig_15'


nb = json.load(open(NB))
cells = nb['cells']

def slug(text):
    s = re.sub(r'[^a-z0-9]+', '_', text.lower().split('\u2013')[0].strip())
    return s.strip('_') or 'panel'

def heading(i):
    """The nearest preceding markdown heading, as a (level, text) pair."""
    for j in range(i, -1, -1):
        c = cells[j]
        if c['cell_type'] == 'markdown':
            for line in ''.join(c['source']).split('\n'):
                if line.strip().startswith('#'):
                    lvl = len(line) - len(line.lstrip('#'))
                    return lvl, line.lstrip('#').strip()
    return 0, ''

TRAILING_EXPR = re.compile(r'^[A-Za-z_][\w\.]*(\[[^\]]*\])?$')

def body(a, b, section_title, module):
    """The code of cells a..b, with panel boundaries marked and figures saved.

    Cells that come before the section's first '#####' subheading draw the section's
    own panel, so they are flushed under a tag named for the section rather than
    being left open and captured by the next subheading's tag.
    """
    rename = PANEL_RENAME.get(module, {})
    tag = lambda t: rename.get(t, t)
    out, current = [], slug(section_title)
    for i in range(a, min(b, len(cells) - 1) + 1):
        c = cells[i]
        if c['cell_type'] != 'code':
            continue
        text = ''.join(c['source']).rstrip()
        if not text.strip():
            continue
        lvl, head = heading(i)
        if lvl >= 4 and slug(head) != current:
            out.append(f"save_open_figures({tag(current)!r})\n")
            out.append(f'# {"-" * 86}\n# {head}\n# {"-" * 86}')
            current = slug(head)
        # a trailing bare expression auto-displays in Jupyter and is a no-op in a script
        lines = text.split('\n')
        for k in range(len(lines) - 1, -1, -1):
            s = lines[k].strip()
            if not s or s.startswith('#'):
                continue
            if TRAILING_EXPR.match(s) and s not in ('continue', 'break', 'pass'):
                lines[k] = lines[k].replace(s, f'show({s})')
            break
        out.append('\n'.join(lines) + f'\n# [notebook cell {i}]')
    out.append(f"save_open_figures({tag(current)!r})\n")
    return '\n\n'.join(out)

os.makedirs(OUT, exist_ok=True)
for a, b, mod, figs in SECTIONS:
    _, title = heading(a)
    src = f'''"""{title} - {figs}.

Exported from MS_barcode_data_processing.ipynb cells {a}-{min(b, len(cells)-1)}.
The code below is the notebook's, unchanged; only the figure-saving calls and the
cell markers were added. Run it with make_figures.py, or directly:

    MS_BARCODES_DATA=/path/to/unpacked/deposit python -m scripts.paper.figures.{mod}
"""
from scripts.paper.figures._common import *   # noqa: F401,F403

{body(a, b, title, mod)}
print_saved(__name__)
'''
    open(f'{OUT}/{mod}.py', 'w').write(src)
    n = len([i for i in range(a, min(b, len(cells)-1)+1) if cells[i]['cell_type'] == 'code'])
    print(f'  {mod+".py":36s} {n:3d} cells   {figs}')
