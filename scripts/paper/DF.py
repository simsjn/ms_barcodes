from functools import partial

import matplotlib.lines as mlines
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec

from ..utils import dont_print, dont_warn, save_figma_svg, add_ransac
from .common import *
from . import paths  # resolves the deposited data; see scripts/paper/paths.py

fig2_xlim = [7, 20]
fig2_xlim_zoom = [12, 20]
fig2_xlim_zoom2 = [13, 18]

fig2_polyfit = [0.72962608, 5.29407709]

fig3_xlim = [6, 18]

fig4_xlim = [8, 22]
fig4_xlim_zoom = [13, 17]

barrel_fold_order =  'sm', 'tudor', 'barrel5', 'barrel6', 'OB', 'SH3'

beta_barcode_count_bin_labels = '0', '1-5', '6-10', '11-15'
beta_barcode_count_bins = {
    x: (0, 0) if x == '0' else tuple(map(int, x.split('-')))
    for x in beta_barcode_count_bin_labels
}

bwlm_s75_lim =  np.array([0.65, 1.2])
bwlm_s200_lim = np.array([0.47, 0.8])
bwlm_concordant_cutoff = 0.05


def predict_iRT_loess(df_peptides, sample=1000):
    from loess.loess_1d import loess_1d  # type: ignore
    x_var, y_var = 'RTime', 'iRT'
    x, y = df_peptides.sample(sample, random_state=0)[[x_var, y_var]].values.T
    xnew = df_peptides['RTime'].drop_duplicates().values
    xout, yout, wout = loess_1d(x, y, xnew=xnew, degree=1, frac=0.5,
                                npoints=None, rotate=False, sigy=None)
    return df_peptides['RTime'].map(dict(zip(xout, yout)))


def beta_barrel_library_SEC_trace(figsize=(140*px, 70*px)):
    """Plot library SEC UV absorbance with fractions under the curve
    """
    dataset = load_dataset('beta')
    df_samples = dataset['samples']
    uv_data = (dataset['library_uv_data'].query('channel == "UV 3_230"')
      [['volume', 'amplitude']].values)

    assert len(df_samples['fraction_width'].drop_duplicates()) == 1
    fw = df_samples['fraction_width'].iloc[0]

    fig, ax = plt.subplots(figsize=figsize)
    ax.plot(uv_data[:, 0], uv_data[:, 1], color=colors.GRAY)
    ax.set_xlabel('Elution volume (mL)')
    ax.set_ylabel('UV 230\nabsorbance')
    
    # fill in fractions under absorbance trace
    for fc in df_samples['fraction_center']:
        filt = uv_data[:, 0] < (fc + fw/2)
        filt &= (fc - fw/2) < uv_data[:, 0] 
        ax.fill_between(uv_data[filt, 0], uv_data[filt, 1], lw=0.5)
        
    
    ax.set_ylim([0, 1500])
    ax.set_yticks([0, 500, 1000, 1500])

    ax.set_xlim(fig2_xlim)
    ax.set_xticks([8, 10, 12, 14, 16, 18, 20])
    
    sns.despine(ax=ax)

    return fig


def beta_barrel_sec_examples(
        designs=('87b4f2f0', '1fca2a69', '5e3f3a67'), 
        save_path='figures/example_overlays',
        figsize=(80*px, 50*px),
        ):
    os.makedirs(save_path, exist_ok=True)
    dataset = load_dataset('beta barrels')
    
    df_sec_all = dataset['sec_barcodes']
    df_uv_all = dataset['validation_uv']
    df_consensus = dataset['sec_consensus'].set_index('design_name')
    df_consensus.columns = df_consensus.columns.astype(float)

    channel = 'UV 3_230'
    calibrate = lambda x: np.polyval(fig2_polyfit, x)

    for i, design in enumerate(designs):

        df_uv = (df_uv_all
         .query('design_name == @design & channel == @channel')
         .query('@fig2_xlim_zoom[0] <= volume <= @fig2_xlim_zoom[1]')
        )

        df_sec = (df_sec_all.query('design_name == @design')
                  .drop('design_name', axis=1).set_index('barcode').T)
        df_sec.index = df_sec.index.astype(float)

        # num_barcodes = df_sec.shape[1]
        # colors = sns.color_palette('rocket', n_colors=num_barcodes)

        fig, ax = plt.subplots(figsize=figsize)
        sns.despine(ax=ax)
        normalized = df_uv['amplitude'] / df_uv['amplitude'].max()
        ax.plot(df_uv['volume'], normalized, label='UV 230', color='dodgerblue')
        ax.set_xlim(fig2_xlim_zoom)

        # df_sec.rename(index=calibrate).plot(ax=ax, marker='.', color='red')

        consensus = df_consensus.loc[design].rename(index=calibrate)
        consensus /= consensus.max()
        consensus.plot(ax=ax, color='red', zorder=-1, ls='-', marker='.')

        ax.legend().set_visible(False)
        ax.set_yticks([0, 0.5, 1])
        ax.spines['left'].set_bounds([0, 1])
        ax.set_ylim([0, 1.1])
        ax.set_xticks([12, 14, 16, 18, 20])
        ax.set_xlabel('Elution volume (mL)')
        
        ax.yaxis.set_visible(False)
        ax.spines['left'].set_visible(False)
        
        f = f'{save_path}/{i:02d}_{design}'
        save_figma_svg(fig, f)

    return fig


def beta_barrel_validation_correlation(figsize=(140*px, 140*px)):

    dataset = load_dataset('beta barrels')
    df_val = (dataset['validation_summary']
     .query('description == "DK pool4 hits"')
    )

    x, y = df_val[['peak_center', 'individual_sec_peak']].values.T
    p = np.polyfit(x, y, 1)
    x_fit = np.polyval(p, fig2_xlim_zoom2)

    fig, ax = plt.subplots(figsize=figsize)
    ax.scatter(x, y, color='black', s=4)
    ax.plot(fig2_xlim_zoom2, x_fit, zorder=-10, color='darkgray', 
            linestyle='dashed')
    
    ax.set_xlabel('Elution peak\nSEC-MS (mL)')
    ax.set_ylabel('Elution peak\nindividual SEC (mL)')
    ax.set_xticks([12, 14, 16, 18])
    ax.set_yticks([12, 14, 16, 18])
    ax.set_xlim(fig2_xlim_zoom2)
    ax.set_ylim(fig2_xlim_zoom2)
    
    sns.despine(ax=ax)
    return fig
        

def beta_barrel_auc(figsize=(100*px, 100*px)):
    dataset = load_dataset('beta')
    individual_sec = (
        dataset['validation_summary'][['design_name', 'individual_sec_peak']])

    df_plot     = (dataset['published_data']
     .merge(dataset['sec_consensus_metrics'])
     .merge(dataset['prediction'])
     .merge(individual_sec)
     .assign(ms_hit=lambda x: x['design_name_publication'].str.contains('ms'))
     .query('~ms_hit')
     .assign(is_monomer=lambda x: x['sec_monodisperse'].str.contains('monomer').fillna(False))
     .assign(is_soluble=lambda x: x['soluble'] == 'Y')
    )

    labels = {
        'monomer': 'SEC-MS',
        'plddt': 'pLDDT',
    }
    
    fig, ax = plt.subplots(figsize=figsize)
    (df_plot
     .fillna(0)
     .rename(columns=labels)
     .pipe(plot_aucs_only, labels.values(), 'is_monomer', ax=ax, label='{ind}')
    )
    ticks = 0, 0.5, 1
    ax.set_xticks(ticks)
    ax.set_yticks(ticks)
    ax.set_xlabel('False positive rate')
    ax.set_ylabel('True positive rate')
    ax.set_xlim([-.01, 1])
    ax.set_ylim([0, 1.01])
    ax.plot([0, 1], [0, 1], color='gray')
    ax.legend(loc=(0.4, 0.07))

    return fig


def beta_fold_distribution(figsize=(130*px, 130*px)):
    dataset = load_dataset('beta')

    fig = plt.figure(figsize=figsize)
    gs = GridSpec(2, 1, figure=fig, height_ratios=[2.5, 1])
    ax0 = fig.add_subplot(gs[0])
    ax1 = fig.add_subplot(gs[1])

    folds = dataset['designs'][['design_name', 'fold']].drop_duplicates()

    df = dataset['sec_consensus_metrics'].merge(folds)
    sns.kdeplot(data=df, hue='fold', hue_order=barrel_fold_order, 
        x='peak_center', common_norm=False, ax=ax0, )

    df = (dataset['published_data']
     .assign(is_monomer=lambda x: 
             x['sec_monodisperse'].str.contains('monomer').fillna(False))
     .merge(dataset['sec_consensus_metrics'])
    )
    sns.histplot(df.query('is_monomer'), x='peak_center', ax=ax1, color='gray')
    xticks = 10, 12, 14, 16, 18
    ax0.set_xticks(xticks)
    ax0.set_xticklabels([''] * len(xticks))
    ax1.set_xticks(xticks)
    ax1.set_xlim(ax0.get_xlim())
    ax0.set_xlabel('')
    ax1.set_xlabel('Elution peak\nSEC-MS (mL)')
    ax0.set_title('All designs')
    ax1.set_title('Validated monomers')
    ax0.get_legend().remove()

    return fig


def beta_bin_barcode_count(x):
    for label, (x0, x1) in beta_barcode_count_bins.items():
        if x0 <= x <= x1:
            return label
    raise ValueError


def beta_barcodes_per_design(figsize=(110*px, 75*px)):
    dataset = load_dataset('beta')
    barcodes = dataset['sec_consensus_metrics'][['design_name', 'num_ms_barcodes']]
    designs = dataset['designs'][['design_name', 'fold']].drop_duplicates()
    df_plot = (designs
     .merge(barcodes, how='left').fillna(0)
     .merge(dataset['prediction'])
     .assign(barcode_count_bin=lambda x: 
        x['num_ms_barcodes'].apply(beta_bin_barcode_count))          
    )
    
    fig0, ax0 = plt.subplots(figsize=figsize)
    sns.histplot(df_plot, x='num_ms_barcodes')

    fig1, ax1 = plt.subplots(figsize=figsize)
    sns.boxplot(df_plot, x='barcode_count_bin', y='plddt', 
                order=beta_barcode_count_bins, 
                fliersize=2, flierprops=dict(markerfacecolor='black'))
    
    ax0.set_xlabel('Barcodes per design')
    ax0.set_ylabel('Designs')
    ax1.set_ylabel('Design pLDDT')
    ax1.set_xlabel('Barcodes per design')
    plt.xticks(rotation=30)
    ax1.set_yticks([50, 60, 70, 80, 90])

    return fig0, fig1


def beta_docx_s3():
    """Copy table from Kim et al 2023 supplement docx, then run this
    """
    df = pd.read_clipboard().iloc[1:, :-2].reset_index()
    df.columns = ('design', 'fold_group', 'length', 'expressed', 'soluble', 'sec_monodisperse', 
                  'folded_25C_CD', 'folded_95C_CD', 'folded_25C_HSQC')
    return df


def beta_docx_s4():
    return beta_docx_s3()


def beta_docx_s5():
    df = pd.read_clipboard()
    df.columns = ('design', 'fold_group', 'length', 'expressed', 'soluble', 'sec_monodisperse', 
                  'folded_25C_CD', 'folded_95C_CD')
    return df.iloc[3:]


def beta_docx_s6():
    return beta_docx_s3()


def beta_barrel_sec_example(save_path='paper/figures/beta_barrels/example_sec', 
        limit=10, figsize=(126*px, 70*px)):
    os.makedirs(save_path, exist_ok=True)
    dataset = load_dataset('beta barrels')
    df_sec_all = dataset['sec_barcodes']
    # could select two validated hits instead

    filt = df_sec_all.isnull().sum(axis=1) < 2

    df_sec = df_sec_all[filt].copy()
    df_sec.columns = [float(x) if x not in ('design_name', 'barcode') else x 
                    for x in df_sec.columns]
    df_sec['barcode_count'] = df_sec.groupby('design_name')['barcode'].transform('size')
    df_sec = df_sec.query('2 <= barcode_count')


    colors = ['limegreen', 'forestgreen', 'dodgerblue', 'royalblue']
    names = 'Design 1, BC 1', 'Design 1, BC 2', 'Design 2, BC 1', 'Design 2, BC 2'
    legend_elements = [
    Line2D([0], [0], marker='o', color=c, label=name, lw=0,
            markerfacecolor=c, markersize=6)
        for name, c in zip(names, colors)
    ]

    it = iter(df_sec.sample(frac=1, random_state=0)
     .groupby('design_name').head(2).groupby('design_name'))
    for i in range(limit):
        fig, ax = plt.subplots(figsize=figsize)
        name_0, df_0 = next(it)
        name_1, df_1 = next(it)
        prepare = lambda x: (x.drop(['design_name', 'barcode_count', 'barcode'], axis=1)
            .rename(columns=float).reset_index(drop=True).T)
        (df_0
        .pipe(prepare)
        .set_axis(['Design 1, BC 1', 'Design 2, BC 2'], axis=1)
        .plot(ax=ax, color=colors[:2], marker='.')
        )
        (df_1
        .pipe(prepare)
        .plot(ax=ax, color=colors[2:], marker='.')
        )

        ax.set_xlim(fig2_xlim)
        ax.set_ylim([0, ax.get_ylim()[1]])
        # like set_ylim, but only changes the drawn axis spine, not the plotting limits
        ax.spines['left'].set_bounds(0, 1)
        ax.get_legend().remove()
        ax.set_xticks([8, 10, 12, 14, 16, 18, 20])
        
        ax.set_ylabel('Relative\nMS1 signal')
        ax.set_xlabel('Elution volume (mL)')
        sns.despine(ax=ax)

        save_figma_svg(fig, f'{save_path}/{i}')
        if i != 3:
            plt.close(fig)


def beta_convert_old_ids():
    (pd.read_csv(paths.find('datasets/kim_et_al_2023/design_tracker_ids.csv'))
    .rename(columns={'NAME': 'pdb_file', 'ID': 'dk_index_publication', 
                    'Design Tracker plasmid id': 'design_tracker_id'})
    .assign(dk_index_pdbfile=lambda x: x['pdb_file'].str.extract('^(\d\d\d)')[0].astype(int))
    .to_csv('datasets/kim_et_al_2023/ids.csv', index=None)
    )


def beta_library_by_folds(figsize=(120*px, 70*px)):
    dataset = load_dataset('beta')
    prot_stab = dataset['protease_stability']['design_name'].pipe(list)
    df_plot = (dataset['designs']
     [['design_name', 'fold']]
     .drop_duplicates()
     .assign(prior_selection=lambda x: 
             x['design_name'].isin(prot_stab))
     .sort_values('fold')
    )
    
    fig, ax = plt.subplots(figsize=figsize)
    sns.countplot(df_plot, x='fold', hue='prior_selection',
                 order=barrel_fold_order, linewidth=0)
    ax.legend().set_visible(False)
    plt.xticks(rotation=40)
    ax.set_xlabel('Fold')
    ax.set_ylabel('Designs')
    ax.set_ylim([0, 200])
    ax.set_yticks([0, 100, 200])
    
    return fig


def beta_aggregate_sec_ms_vs_kim(figsize=(120*px, 130*px)):
    dataset = load_dataset('beta')
    labels = {'monomer': 'Monomer', 'dimer': 'Dimer', '>dimer': '>Dimer', 'N': 'Aggregate'}

    df_plot = (dataset['published_data']
     .merge(dataset['sec_consensus_metrics'])
     # remove designs found via MS screening
     .loc[lambda x: ~x['design_name_publication'].str.contains('_ms_')]
     .query('soluble == "Y"')
     .assign(kim_label=lambda x: x['sec_monodisperse'].map(labels))
    )

    fig, ax = plt.subplots(figsize=figsize)
    sns.boxplot(df_plot, x='kim_label', y='aggregate', order=labels.values())
    ax.set_xlabel('SEC oligomeric state\nKim et al, 2023')
    ax.set_ylabel('SEC-MS\naggregate score')
    plt.xticks(rotation=30)

    ax.set_ylim([ax.get_ylim()[0], 1])

    return fig


def integrate_fractions(df_traces, volume_windows, dropna=True):
    import numpy as np
    import pandas as pd
    
    results = {}
    for name, (start, end) in volume_windows.items():
        # full range of data
        df_full = df_traces.copy()

        # interpolate values at the desired endpoints
        centers = np.array(df_full.columns)
        df_full[[start, end]] = [np.interp([start, end], centers, trace)
                                   for trace in df_full.values]
        df_full = df_full.sort_index(axis=1)

        # select the relevant fractions for integration
        centers = np.array(df_full.columns)
        volume_range = (start <= centers) & (centers <= end)

        # calculate fraction of protein within volume range out of protein in full measured range
        df_window = df_full.iloc[:, volume_range]

        def integrate(df):
            # replace missing data with linear interpolation
            if dropna:
                integrated = []
                for row in df.values:
                    if np.isnan(row).all():
                        integrated += [np.nan]
                        continue
                    xs, ys = zip(*[xy for xy in zip(df.columns, row) if not np.isnan(xy[1])])
                    integrated += [np.trapz(ys, x=xs)]
            else:
                integrated = np.trapz(df.values, x=df.columns, axis=1)
            return np.array(integrated)

        # normalize by the same integration (same missing data) across the full volume range
        results[name] = integrate(df_window) / integrate(df_full)

    return pd.DataFrame(results, index=df_traces.index)


def plot_aucs_only(df, independent, dependent, ax=None, label='{ind}: {roc_auc:.2f}'):
    dep = dependent
    if ax is None:
        fig, ax = plt.subplots()
    
    arr = []
    for ind in independent:
        fpr, tpr, thresholds = roc_curve(df[dep], df[ind], drop_intermediate=False)
        roc_auc = auc(fpr, tpr)
        if roc_auc < 0.5:
            fpr, tpr, _ = roc_curve(df[dep], -df[ind], drop_intermediate=False)
            roc_auc = auc(fpr, tpr)
        ax.plot(fpr, tpr, label=label.format(**locals()))
        arr += [(fpr, thresholds)]
        
    ax.set_xlim([0, 1])
    ax.set_ylim([0, 1])

    return arr


def rolls_library_SEC_trace():
    """Plot library SEC UV absorbance with fractions under the curve
    """
    dataset = load_dataset('rolls')
    df_samples = dataset['samples'].query('stage == "SEC"')
    uv_data = (dataset['library_uv_data']
     .query('channel == "UV 3_230"')
     .loc[lambda x: fig4_xlim[0] < x['volume']]
     .loc[lambda x: x['volume'] < fig4_xlim[1]]
      [['volume', 'amplitude']].values)
    uv_data[:, 1] -= uv_data[:, 1].min()

    assert len(df_samples['fraction_width'].drop_duplicates()) == 1
    fw = df_samples['fraction_width'].iloc[0]

    fig, ax = plt.subplots(figsize=(4, 2))
    ax.plot(uv_data[:, 0], uv_data[:, 1], lw=3, color=colors.GRAY)
    ax.set_xlabel('Elution volume (mL)')
    ax.set_ylabel('UV 230\nabsorbance')
    ylim = ax.get_ylim()
    # fill under SEC absorbance trace
    for fc in df_samples['fraction_center']:
        filt = uv_data[:, 0] < (fc + fw/2)
        filt &= (fc - fw/2) < uv_data[:, 0] 
        ax.fill_between(uv_data[filt, 0], uv_data[filt, 1])
        
    ylim = [0, ylim[1]]
    ax.set_ylim(ylim)
    ax.set_xlim(fig4_xlim)
    ax.set_xticks([8, 10, 12, 14, 16, 18, 20])
    
    sns.despine(ax=ax)

    return fig


def bwlm_library_SEC_trace():
    """Plot library SEC UV absorbance with fractions under the curve
    """
    channel = '260'
    dataset = load_dataset('BWLM')
    df_samples = dataset['samples'].query('stage == "SEC"')
    uv_data = (dataset['library_uv_data']
     .query('channel.str.contains(@channel)')
     .loc[lambda x: fig4_xlim[0] < x['volume']]
     .loc[lambda x: x['volume'] < fig4_xlim[1]]
      [['volume', 'amplitude']].values)
    uv_data[:, 1] -= uv_data[:, 1].min()

    assert len(df_samples['fraction_width'].drop_duplicates()) == 1
    fw = df_samples['fraction_width'].iloc[0]

    fig, ax = plt.subplots(figsize=(4, 2))
    ax.plot(uv_data[:, 0], uv_data[:, 1], lw=3, color=colors.GRAY)
    ax.set_xlabel('Elution volume (mL)')
    ax.set_ylabel(f'UV {channel}\nabsorbance')
    ylim = ax.get_ylim()
    # fill under SEC absorbance trace
    for fc in df_samples['fraction_center']:
        filt = uv_data[:, 0] < (fc + fw/2)
        filt &= (fc - fw/2) < uv_data[:, 0] 
        ax.fill_between(uv_data[filt, 0], uv_data[filt, 1])
        
    ylim = [0, ylim[1]]
    ax.set_ylim(ylim)
    ax.set_xticks([8, 10, 12, 14, 16, 18, 20])
    ax.set_xlim(fig3_xlim)
    
    sns.despine(ax=ax)

    return fig


def rolls_validation_correlation():

    dataset = load_dataset('rolls')

    peak_centers = dataset['sec_consensus_metrics'][['design_name', 'peak_center']]

    df_plot = (dataset['validation_summary']
    .merge(peak_centers)
    .merge(dataset['published_data'])
    .drop_duplicates('design_name')
    .assign(sec_mals_agrees=lambda x: x['sec_mals_difference'] < 0.15)
    .query('expression != "low"')
    )

    fg = (df_plot
    .sort_values('symmetry')
    .pipe(sns.FacetGrid, hue='symmetry', height=3)
    .map(plt.scatter, 'peak_center', 'individual_sec_peak')
    .add_legend()
    )

    offset = -1
    fg.ax.plot(fig4_xlim_zoom, np.array(fig4_xlim_zoom) + offset, 
        color='black', zorder=-10)
    fg.ax.set_xlim(fig4_xlim_zoom)
    fg.ax.set_ylim(fig4_xlim_zoom)
    # fg.ax.set_yticks([12, 14, 16, 18])
    fg.ax.set_xlabel('Elution peak\nSEC-MS (mL)')
    fg.ax.set_ylabel('Elution peak\nindividual SEC (mL)')
    
    return fg.figure
    # sns.despine(ax=fg.ax)


def normalized_elution(elution_vol, column):
    from .js import calibration_dict
    dead_vol = calibration_dict[column]['dead_vol']
    column_vol = calibration_dict[column]['column_vol']
    Kav = (elution_vol - dead_vol) / (column_vol - dead_vol)
    if Kav < 0:
        normalized = 1.4
    else:
        normalized = np.sqrt(-np.log10(Kav))
    return normalized


def make_legend(title, labels, colors, markersize=10, marker='s',
                frameon=False, ncols=1, figsize=(150*px, 80*px)):
    
    fig, ax = plt.subplots(figsize=figsize)
    
    arr = []
    for label, color in zip(labels, colors):
        arr += [mlines.Line2D([], [], color=color, marker=marker, 
                              markersize=markersize, label=label, linestyle='None')]

    ax.legend(handles=arr, title=title,
              frameon=frameon, ncols=ncols,
              handletextpad=0.2, handlelength=1, 
              loc='upper left', )

    ax.set_axis_off()

    with dont_warn('.*tight.*'):
        fig.tight_layout()

    return fig


def make_beta_library_legend():
    labels = ['Protease stability', 'None']
    return make_legend('Prior selection', labels, [colors.BLUE, colors.GOLD], markersize=4)


def make_beta_example_legend():
    colors = ['limegreen', 'forestgreen', 'dodgerblue', 'royalblue']
    labels = 'Design 1, BC 1', 'Design 1, BC 2', 'Design 2, BC 1', 'Design 2, BC 2'

    return make_legend('', labels, colors, marker='.', 
                markersize=7, ncols=2)


def make_sec_overlay_legend():
    """A simple legend for SEC overlay in Fig 2
    """

    labels = 'SEC-MS consensus\n(calibrated)', 'Individual SEC'
    colors = ['red', 'dodgerblue']
    return make_legend('', labels, colors, marker='.', ncols=1, 
                       markersize=7)


def make_beta_fold_distribution_legend():
    """A simple legend for Fig 2
    """
    labels = barrel_fold_order
    colors = sns.color_palette()[:6]
    return make_legend('', labels, colors, marker='.', ncols=3, 
                       markersize=7)


def bwlm_summarize_library(dataset_75, figsize=(150*px, 150*px)):
    radius_info = (pd.read_csv(paths.find('design/radii.csv'))
    .rename(columns={'sequence': 'design'})
    [['design', 'rad_hydro']]
    )
    design_info = dataset_75['chip_designs'][['design_name', 'design']].drop_duplicates()
    fig, ax = plt.subplots(figsize=figsize)
    df_plot = (dataset_75['designs']
     .drop_duplicates('design_name')
     .sort_values('sym')
     .merge(design_info).merge(radius_info)
    )
    (df_plot
     .pipe(sns.boxplot, hue='sym', x='rad_hydro', y='sym', ax=ax)
    )
    ax.set_xlabel('Hydrodynamic\nradius (nm)')
    ax.set_ylabel('Symmetry')
    
    it = df_plot.drop_duplicates('design_name').groupby('sym')
    for i, (sym, df) in enumerate(it):
        Q1, Q3 = df['rad_hydro'].describe()[['25%', '75%']]
        IQR = Q3 + 1.5 * (Q3 - Q1)
        x = max(x for x in df['rad_hydro'] if x < IQR)
        ax.text(0.1 + x, i, f'{df.shape[0]} designs', va='center', fontsize=6)
    ax.invert_yaxis()

    return fig


def bwlm_s75_vs_s200(dataset_75, dataset_200, figsize=(95*px, 105*px)):
    """Scatter plots of S75 vs S200 SEC data, before and after linearizing transform.
    """
    df_data = load_bwlm_calibrated(dataset_75, dataset_200)

    options = dict(s=3, color='black', alpha=0.1, linewidth=0)
    fig1, ax1 = plt.subplots(figsize=figsize)
    df_data.plot.scatter(x='peak_center_s75', y='peak_center_s200', ax=ax1, **options)
    ax1.set_xlabel('S200 elution (mL)')
    ax1.set_ylabel('S75 elution (mL)')
    ax1.set_title(f'{df_data.shape[0]} detected\ndesigns')
    ax1.set_xticks([10, 12, 14, 16])
    ax1.set_yticks([10, 12, 14, 16, 18])

    x = 'root_neg_log_Kav_s75'
    y = 'root_neg_log_Kav_s200'
    xlim = bwlm_s75_lim
    ylim = bwlm_s200_lim
    
    fig2, ax2 = plt.subplots(figsize=figsize)
    df_data.plot.scatter(x=x, y=y, ax=ax2, **options)
    ax2.set_xlim(xlim)
    ax2.set_ylim(ylim)
    ax2.set_xlabel('S75 log|Kav|')
    ax2.set_ylabel('S200 log|Kav|')
    ax2.set_title(f'{df_data["concordant"].sum()} concordant\ndesigns')

    m, b = df_data[['root_neg_log_Kav_s200_pred_coef', 'root_neg_log_Kav_s200_pred_intercept']].iloc[0]
    cutoff = bwlm_concordant_cutoff
    ax2.plot(xlim, xlim * m + b + cutoff, lw=0.5, color='#242846')
    ax2.plot(xlim, xlim * m + b - cutoff, lw=0.5, color='#242846')

    return fig1, fig2
    

def load_bwlm_calibrated(dataset_75, dataset_200):
    """Combine S75 and S200 data with hydrodynamic radius of design models. Use 
    calibrated, linearized S75 data (root_neg_log_Kav) to predict S200 data. 
    Define inliers where the S75 and S200 data agree. Then use SEC data to predict
    hydrodynamic radius.
    """
    # load pre-computed hydrodynamic radius (based on design model)
    df_rad = pd.read_csv(paths.find('design/radii.csv'))
    design_info = (dataset_75['chip_designs']
        [['design_name', 'design']].drop_duplicates())
    
    radius_info = (df_rad
     .rename(columns={'sequence': 'design'})
     .merge(design_info)
     [['design_name', 'rad_hydro']])

    # positive controls classified in published data
    correct_secmals = (dataset_75['published_data']
     .query('correct_secmals == True')
     ['design_name'].pipe(list))
    correct_Vel = (dataset_75['published_data']
     .query('correct_Vel == True')
     ['design_name'].pipe(list))

    cols = ['design_name', 'sym', 'backbone', 'backbone_sample']
    extra_info = dataset_75['designs'][cols].drop_duplicates()

    # normalized elution volume will be calculated for each dataset
    k_75 = partial(normalized_elution, column='S75')
    k_200 = partial(normalized_elution, column='S200')

    df_sec_75 = (dataset_75['sec_consensus_metrics']
     .assign(root_neg_log_Kav_s75=lambda x: 
             x['peak_center'].apply(k_75))
     .rename(columns={'peak_center': 'peak_center_s75'})
    )

    df_sec_200 = (dataset_200['sec_consensus_metrics']
     .assign(root_neg_log_Kav_s200=lambda x: 
             x['peak_center'].apply(k_200))
     .rename(columns={'peak_center': 'peak_center_s200'})
    )

    def add_gate(df_data):
        """This defines which 
        """
        x = 'root_neg_log_Kav_s75'
        y = 'root_neg_log_Kav_s200'
        xlim = bwlm_s75_lim
        ylim = bwlm_s200_lim
        cutoff = 0.05

        in_range =  (xlim[0] < df_data[x]) & (df_data[x] < xlim[1])
        in_range &= (ylim[0] < df_data[y]) & (df_data[y] < ylim[1])
        gate = abs(df_data['root_neg_log_Kav_s200_pred'] - df_data['root_neg_log_Kav_s200']) < cutoff
        gate &= in_range
        return df_data.assign(concordant=gate, in_sizing_range=in_range)


    A = df_sec_75[['design_name', 'peak_center_s75', 'root_neg_log_Kav_s75']]
    B = df_sec_200[['design_name', 'peak_center_s200', 'root_neg_log_Kav_s200']]

    # this defines which points will be used to fit the predictor model
    # (restrict to overlap of S75 and S200 sizing range)
    ransac_gate = 'root_neg_log_Kav_s200 < 1.25 & root_neg_log_Kav_s75 < 1.25'
    return (A.merge(B).merge(radius_info)
     .assign(correct_secmals=lambda x: x['design_name'].isin(correct_secmals))
     .assign(correct_Vel=lambda x: x['design_name'].isin(correct_Vel))
     .merge(extra_info)
     .pipe(add_ransac, 'root_neg_log_Kav_s75', 'root_neg_log_Kav_s200', 
           'root_neg_log_Kav_s200_pred', query=ransac_gate, add_inlier_mask=True, add_parameters=True) 
     .pipe(add_gate)
     .pipe(add_ransac, 'root_neg_log_Kav_s75', 'rad_hydro', 'rad_hydro_pred', 
        query='concordant', add_inlier_mask=True, residual_threshold=0.5)
    .assign(radius_error=lambda x: x.eval('10*(rad_hydro - rad_hydro_pred)'))
    )


def bwlm_calibrated_scatter(dataset_75, dataset_200):
    """Not sure this is used anywhere.
    """
    df_cal = load_bwlm_calibrated(dataset_75, dataset_200)
    x, y = 'rad_hydro', 'root_neg_log_Kav_s75'
    fg = (df_cal
     .query('s200_pred_inlier')
     .sort_values('sym')
     .pipe(sns.FacetGrid, hue='sym')
     .map(plt.scatter, x, y, s=6)
     .add_legend()
    )

    control_gate = 'correct_secmals & ((s200_pred_inlier & 0.5 < root_neg_log_Kav_s200) | sym == "C1")'
    (df_cal
     .query(control_gate.replace('secmals', 'Vel'))
     .plot.scatter(x=x, y=y, ax=fg.ax, color='black', marker='x')
    )
    (df_cal
     .query(control_gate)
     .plot.scatter(x=x, y=y, ax=fg.ax, color='black', marker='o')
    )


def load_bwlm_backbone_stats(dataset_75, dataset_200, min_backbones=5):
    df_cal = load_bwlm_calibrated(dataset_75, dataset_200)
    #df_defect = pd.read_csv('figures/DF/pdb_export/debug_defect.csv')
    df_defect = pd.read_csv(paths.find(
        'validation/26_28_UWPR_chip176_BWLM/pdb_export/debug_defect.csv'))
    not_crap = df_defect.query('~crap')['design_name'].pipe(list)

    # 99% of designs are in NGS, so don't filter for simplicity
    designs_in_ngs = (dataset_75['matched_ngs']
    .query('1 < count & insert_distance < 3')
    ['design_name'].drop_duplicates().pipe(list))

    df_backbone_stats = (dataset_75['designs']
    .drop('backbone_sample', axis=1)
    .drop_duplicates('design_name')
    .assign(backbone_samples_total=lambda x: 
            x.groupby('backbone').transform('size'))
    .loc[lambda x: min_backbones <= x['backbone_samples_total']]
    .merge(df_cal[['design_name', 'rad_hydro_pred_inlier']], how='left')
    .fillna(False)
    .assign(backbone_rad_inliers=lambda x: 
            x.groupby('backbone')['rad_hydro_pred_inlier'].transform('sum'))
    # form null distribution by shuffling design success prior to calculating backbone success
    # actually this should be sampled many times and averaged
    .assign(rad_hydro_pred_inlier_shuffle=lambda x: 
            x['rad_hydro_pred_inlier'].sample(frac=1, random_state=0).values)
    .assign(backbone_rad_inliers_shuffle=lambda x: 
            x.groupby('backbone')['rad_hydro_pred_inlier_shuffle'].transform('sum'))
    .query('design_name == @not_crap')
    .filter(regex='sym|backbone')
    .drop_duplicates('backbone')
    )

    return df_backbone_stats