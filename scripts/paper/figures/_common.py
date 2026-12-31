"""Shared setup for the figure scripts: the notebook's imports and helpers.

Everything between the two markers below is copied from
MS_barcode_data_processing.ipynb cells 0-10, unchanged.

Added here, for use outside Jupyter:
  save_open_figures(tag)  write every open matplotlib figure and close it
  show(value)             print what a notebook cell would have auto-displayed
  print_saved(module)     report where a script's figures went

Figures are written under the directory named by MS_BARCODES_FIGURES
(default: ./figures), one subdirectory per script.
"""
import os
import sys
from pathlib import Path

import matplotlib
if not os.environ.get('DISPLAY') and sys.platform != 'darwin':
    matplotlib.use('Agg')          # headless machines: render to file, not a window

# ---------------------------------------------------------------------------- notebook cells 0-10
import os, sys
from scipy import stats as scistats
import pdbreader
from glob import glob
from tqdm import tqdm
tqdm.pandas()

sys.path.append('./scripts/')
from scripts.interactive import *
from scripts.paper.js import *
from scripts.paper import paths
from scripts.paper.DF import *
from scripts.paper.data_processing import *
# [notebook cell 0]

def translate_DNA(sequence):
    from Bio import Seq
    return str(Seq.Seq(sequence).translate())
# [notebook cell 2]

def fastq_to_df(fastq):
    df = pd.DataFrame(pd.read_csv(fastq, sep='\n+', header=None).values.reshape(-1, 4), columns=['read_id', 'seq', '+', 'qual'])
    
    return df
# [notebook cell 3]

def retention_to_radius(rnlKav, m, b):
    #y = mx +b --> x = (y-b)/m
    return (rnlKav - b)/m
# [notebook cell 4]

def get_regression(df, x_param='rad_hydro', y_param='root_neg_log_Kav_s200', CI  = 0.95, x_range = None, controls=None):
    # `controls` was a global in the notebook, defined further down than this
    # definition; it is a parameter now so the figure scripts can pass it. Note that
    # the fit uses `controls`, not `df`: `df` only supplies the default x_range, and
    # both callers pass x_range explicitly. That is the notebook's behaviour, kept.
    if controls is None:
        raise TypeError('get_regression needs the controls table; pass controls=')
    x = controls[x_param]
    y = controls[y_param]
    if x_range == None:
        x_range = [df[x_param].min(), df[x_param].max()]
    
    
    slope, intercept = np.polyfit(x, y, 1)  # linear model adjustment
    CI_val = 1-(1-CI)/2
    y_model = np.polyval([slope, intercept], x)   # modeling...
    
    x_mean = np.mean(x)
    y_mean = np.mean(y)
    n = x.size                        # number of samples
    m = 2                             # number of parameters
    dof = n - m                       # degrees of freedom
    t = scistats.t.ppf(CI_val, dof)       # Students statistic of interval confidence
    
    residual = y - y_model
    
    std_error = (np.sum(residual**2) / dof)**.5   # Standard deviation of the error
    
    # to plot the adjusted model
    x_line = np.linspace(x_range[0],x_range[1], 1000)
    y_line = np.polyval([slope, intercept], x_line)
    ci = t * std_error * (1/n + (x_line - x_mean)**2 / np.sum((x - x_mean)**2))**.5
    upper = y_line + ci
    lower = y_line - ci
    
    return x_line, y_line, upper, lower
# [notebook cell 5]

def plot_coefficient_of_variation(dataset, save_path = None, special_tags = []):
    
    # load in sec-ms data
    sec, sec_bc = get_barcode_library_stats(load_dataset(dataset), stage = 'ms', verbose = False)
    
    # Make figure
    fig, ax = plt.subplots(figsize = (3,2))
    with paper_context():
        sns.histplot(ax=ax, data=sec_bc.drop_duplicates('design_name'), x='%CV')
        ax.set(xlabel = 'Coefficient of variation (%)')
        ax.set_title('Coefficient of variation by design', fontsize=10)
    
    parse_special_tags = '_'.join(['design_coefficient_of_variation']+special_tags)
    if save_path != None:
        fig.savefig(os.path.join(save_path, f'{parse_special_tags}.svg'))
        
    return fig, ax
# [notebook cell 6]

def show_variance_secms_by_design(dataset, variance = 'high'):
    assert variance in ['high', 'low'], 'select a variance threshold you want to plot by'
    
    # load in sec-ms data
    sec, sec_bc = get_barcode_library_stats(dataset, stage='ms', verbose = False)
    
    # choose variance threshold
    # high and low variance hardcoded at coefficients of variation >20 and <5, respectively
    # plots each design's barcode sec-ms elution profiles
    if variance == 'high':
        var_df = sec_bc[sec_bc['%CV'] > 20].reset_index(drop=True)
    else:
        var_df = sec_bc[sec_bc['%CV'] < 5].reset_index(drop=True)
        
    for design in var_df.design_name.unique():
        plot_df = sec[sec['design_name']==design].reset_index(drop=True)

        fig, ax = plt.subplots(figsize = (3,2))
        with paper_context():
            sns.lineplot(ax = ax, data=plot_df, x='fraction_center', y='barcode_area_norm', hue='barcode', legend=False, linewidth = 1, alpha = 0.75)
            ax.set(title = design, xlabel = 'Elution volume (mL)' ,ylabel ='Normalized amplitude')
            plt.show()
# [notebook cell 7]

def plot_validation_sec_secms_overlay(dataset, calibration, channel = 280, normalize = False):
    
    validation_uv = dataset['validation_uv']
    

    dead_vol = calibration['dead_vol']
    col_vol = calibration['column_vol']
    sec, sec_bc = get_barcode_library_stats(dataset, stage = 'ms', verbose = False)
    validation_uv['Kav'] = (validation_uv['volume'] - dead_vol) / (col_vol - dead_vol)
    sec['Kav'] = (sec['fraction_center'] - dead_vol) / (col_vol - dead_vol)
    
    for design in validation_uv.design_name.unique():
        plot_df = sec[sec.design_name == design].reset_index(drop=True)
        uv = validation_uv[(validation_uv.design_name == design) & 
                           (validation_uv.channel.str.contains(str(channel))) & 
                           (validation_uv.volume >= plot_df.fraction_center.min()) & 
                           (validation_uv.volume <= plot_df.fraction_center.max())].reset_index(drop=True)

        
        
        uv['max_amp'] = uv.groupby(['design_name', 'channel'])['amplitude'].transform('max')
        uv['min_amp'] = uv.groupby(['design_name', 'channel'])['amplitude'].transform('min')
        uv['norm_amp'] = (uv.amplitude - uv.min_amp) / (uv.max_amp - uv.min_amp)
        
        
        if normalize == True:
            x_ms = 'Kav'
            x_val = 'Kav'
            xlabel = 'Normalized retention'
        else:
            x_ms = 'fraction_center'
            x_val = 'volume'
            xlabel = 'Elution volume (mL)'            
        
        if len(plot_df) * len(uv) > 0:
            fig, ax = plt.subplots(figsize = (3,2))
            with paper_context():
                sns.lineplot(ax = ax, data=plot_df, x=x_ms, y='barcode_area_norm', hue='barcode', legend=False, linewidth = 1, alpha = 0.75)
                sns.lineplot(ax = ax, data=uv, x=x_val, y='norm_amp', color = 'k', linestyle = '--', linewidth = 1, alpha = 0.75)        
                ax.set(title = design, xlabel = xlabel ,ylabel ='Normalized amplitude')
                plt.show()
        else:
            continue
# [notebook cell 8]

def plot_bwlm_validation_sec_secms_overlay(save_dir = None, normalize = False):
    
    sec, sec_bc = get_barcode_library_stats(load_dataset('BWLM_S75'), stage = 'ms', verbose = False)
    validation_uv = pd.read_csv(paths.find('validation/26_28_UWPR_chip176_BWLM/s75/uv_data.csv'))
    dead_vol = calibration_dict['S75']['dead_vol']
    col_vol = calibration_dict['S75']['column_vol']
    validation_uv['Kav'] = (validation_uv['volume'] - dead_vol) / (col_vol - dead_vol)
    sec['Kav'] = (sec['fraction_center'] - dead_vol) / (col_vol - dead_vol)
    

    for design in validation_uv.design_name.unique():
        plot_df = sec[sec.design_name == design].reset_index(drop=True)
        uv = validation_uv[(validation_uv.design_name == design) & 
                           (validation_uv.channel.str.contains('280')) & 
                           (validation_uv.volume >= plot_df.fraction_center.min()) & 
                           (validation_uv.volume <= plot_df.fraction_center.max())].reset_index(drop=True)
        
        uv['max_amp'] = uv.groupby(['design_name', 'channel'])['amplitude'].transform('max')
        uv['min_amp'] = uv.groupby(['design_name', 'channel'])['amplitude'].transform('min')
        uv['norm_amp'] = (uv.amplitude - uv.min_amp) / (uv.max_amp - uv.min_amp)
        
        if normalize == True:
            x_ms = 'Kav'
            x_val = 'Kav'
            xlabel = 'Normalized retention'
        else:
            x_ms = 'fraction_center'
            x_val = 'volume'
            xlabel = 'Elution volume (mL)'            
        
        if len(plot_df) * len(uv) > 0:
            fig, ax = plt.subplots(figsize = (3,2))
            with paper_context():
                sns.lineplot(ax = ax, data=plot_df, x=x_ms, y='barcode_area_norm', hue='barcode', legend=False, linewidth = 1, alpha = 0.75)
                sns.lineplot(ax = ax, data=uv, x=x_val, y='norm_amp', color = 'k', linestyle = '--', linewidth = 1, alpha = 0.75)        
                ax.set(title = design, xlabel = xlabel ,ylabel ='Normalized amplitude')
                if save_dir is not None:
                    fig.savefig(os.path.join(save_dir, f'{design}.svg'))
                #plt.legend(show=False)
                plt.show()
        else:
            continue
# [notebook cell 9]

def get_molecular_weight(sequence, monoisotopic = False):
    if ('*' not in sequence) & ('X' not in sequence):
        PA = ProteinAnalysis(sequence, monoisotopic=monoisotopic)
        return PA.molecular_weight()
    else:
        return 0
# [notebook cell 10]

# ------------------------------------------------------------------------- end of notebook cells


FIGURE_ROOT = Path(os.environ.get('MS_BARCODES_FIGURES', 'figures'))
_saved = []


def save_open_figures(tag, module=None):
    """Write every open figure to FIGURE_ROOT/<script>/<tag>[_n].png, then close it.

    The notebook displayed figures inline and saved almost none of them, so the
    panels are captured here instead of editing each plotting cell.
    """
    import matplotlib.pyplot as plt
    name = (module or _calling_module()).split('.')[-1]
    out = FIGURE_ROOT / name
    nums = plt.get_fignums()
    if not nums:
        return []
    out.mkdir(parents=True, exist_ok=True)
    written = []
    for k, num in enumerate(nums):
        fig = plt.figure(num)
        stem = tag if len(nums) == 1 else f'{tag}_{k + 1}'
        path = out / f'{stem}.png'
        fig.savefig(path, dpi=300, bbox_inches='tight')
        written.append(path)
        plt.close(fig)
    _saved.extend(written)
    for p in written:
        print(f'  saved {p}')
    return written


def _calling_module():
    """The calling script's filename stem.

    Taken from __file__ rather than __name__, which is '__main__' whenever a script
    is run with `python -m`, as make_figures.py runs these.
    """
    import inspect
    for frame in inspect.stack()[1:]:
        g = frame.frame.f_globals
        if g.get('__file__') and g.get('__name__') != __name__:
            return Path(g['__file__']).stem
    return 'figures'


def show(value):
    """Print what Jupyter would have auto-displayed for a cell's trailing expression."""
    try:
        import pandas as pd
        if isinstance(value, pd.DataFrame):
            # a wide table printed in full is unreadable in a terminal; the notebook
            # showed a scrollable widget instead
            print(f'DataFrame {value.shape[0]:,} x {value.shape[1]}')
            print(value.to_string(max_rows=10, max_cols=10))
            return value
        if isinstance(value, pd.Series):
            print(value.to_string(max_rows=15))
            return value
    except Exception:
        pass
    print(value)
    return value


def print_saved(module=None):
    name = _calling_module()
    if _saved:
        print(f'\n{name}: wrote {len(_saved)} figure(s) to {FIGURE_ROOT / name}')
    else:
        print(f'\n{name}: no figures were produced')
