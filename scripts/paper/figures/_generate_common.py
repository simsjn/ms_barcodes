"""Regenerate _common.py from the paper's notebook.

The shared setup is the notebook's own imports and helper functions (cells 0-10),
copied verbatim, wrapped in the header and footer held below. Edit those templates
rather than _common.py, so the generated file and its source cannot drift apart.

    python scripts/paper/figures/_generate_common.py
"""
import json
import os

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.dirname(
    os.path.abspath(__file__)))))
NB = os.path.join(REPO, 'MS_barcode_data_processing.ipynb')

HEADER = '"""Shared setup for the figure scripts: the notebook\'s imports and helpers.\n\nEverything between the two markers below is copied from\nMS_barcode_data_processing.ipynb cells 0-10, unchanged.\n\nAdded here, for use outside Jupyter:\n  save_open_figures(tag)  write every open matplotlib figure and close it\n  show(value)             print what a notebook cell would have auto-displayed\n  print_saved(module)     report where a script\'s figures went\n\nFigures are written under the directory named by MS_BARCODES_FIGURES\n(default: ./figures), one subdirectory per script.\n"""\nimport os\nimport sys\nfrom pathlib import Path\n\nimport matplotlib\nif not os.environ.get(\'DISPLAY\') and sys.platform != \'darwin\':\n    matplotlib.use(\'Agg\')          # headless machines: render to file, not a window\n\n# ---------------------------------------------------------------------------- notebook cells 0-10\n'

FOOTER = '\n# ------------------------------------------------------------------------- end of notebook cells\n\n\nFIGURE_ROOT = Path(os.environ.get(\'MS_BARCODES_FIGURES\', \'figures\'))\n_saved = []\n\n\ndef save_open_figures(tag, module=None):\n    """Write every open figure to FIGURE_ROOT/<script>/<tag>[_n].png, then close it.\n\n    The notebook displayed figures inline and saved almost none of them, so the\n    panels are captured here instead of editing each plotting cell.\n    """\n    import matplotlib.pyplot as plt\n    name = (module or _calling_module()).split(\'.\')[-1]\n    out = FIGURE_ROOT / name\n    nums = plt.get_fignums()\n    if not nums:\n        return []\n    out.mkdir(parents=True, exist_ok=True)\n    written = []\n    for k, num in enumerate(nums):\n        fig = plt.figure(num)\n        stem = tag if len(nums) == 1 else f\'{tag}_{k + 1}\'\n        path = out / f\'{stem}.png\'\n        fig.savefig(path, dpi=300, bbox_inches=\'tight\')\n        written.append(path)\n        plt.close(fig)\n    _saved.extend(written)\n    for p in written:\n        print(f\'  saved {p}\')\n    return written\n\n\ndef _calling_module():\n    """The calling script\'s filename stem.\n\n    Taken from __file__ rather than __name__, which is \'__main__\' whenever a script\n    is run with `python -m`, as make_figures.py runs these.\n    """\n    import inspect\n    for frame in inspect.stack()[1:]:\n        g = frame.frame.f_globals\n        if g.get(\'__file__\') and g.get(\'__name__\') != __name__:\n            return Path(g[\'__file__\']).stem\n    return \'figures\'\n\n\ndef show(value):\n    """Print what Jupyter would have auto-displayed for a cell\'s trailing expression."""\n    try:\n        import pandas as pd\n        if isinstance(value, pd.DataFrame):\n            # a wide table printed in full is unreadable in a terminal; the notebook\n            # showed a scrollable widget instead\n            print(f\'DataFrame {value.shape[0]:,} x {value.shape[1]}\')\n            print(value.to_string(max_rows=10, max_cols=10))\n            return value\n        if isinstance(value, pd.Series):\n            print(value.to_string(max_rows=15))\n            return value\n    except Exception:\n        pass\n    print(value)\n    return value\n\n\ndef print_saved(module=None):\n    name = _calling_module()\n    if _saved:\n        print(f\'\\n{name}: wrote {len(_saved)} figure(s) to {FIGURE_ROOT / name}\')\n    else:\n        print(f\'\\n{name}: no figures were produced\')\n'


def main():
    cells = json.load(open(NB))['cells']
    pre = []
    for i in range(0, 11):
        c = cells[i]
        if c['cell_type'] != 'code':
            continue
        t = ''.join(c['source']).rstrip()
        if t.strip():
            pre.append(t + f'\n# [notebook cell {i}]')
    out = os.path.join(REPO, 'scripts', 'paper', 'figures', '_common.py')
    text = HEADER + '\n\n'.join(pre) + '\n' + FOOTER
    open(out, 'w').write(text)
    print(f'wrote {out} ({len(text.splitlines())} lines, '
          f'{len(pre)} notebook cells)')


if __name__ == '__main__':
    main()
