"""DK beta barrels – Figure 2 - Figure 2 and Supplementary Figures 2-4.

Exported from MS_barcode_data_processing.ipynb cells 34-73.
The code below is the notebook's, unchanged; only the figure-saving calls and the
cell markers were added. Run it with make_figures.py, or directly:

    MS_BARCODES_DATA=/path/to/unpacked/deposit python -m scripts.paper.figures.fig2_beta_barrels
"""
from scripts.paper.figures._common import *   # noqa: F401,F403

dataset = load_dataset('beta barrels')
list(dataset)
# [notebook cell 35]

save_open_figures('dk_beta_barrels')


# --------------------------------------------------------------------------------------
# figure 2a
# --------------------------------------------------------------------------------------

def plot_barrel_library_composition():
    
    # loading in dataset
    dataset = load_dataset('beta')
    
    # loading in protease stability data as list
    ps = dataset['protease_stability']['design_name'].pipe(list)
    
    # merging with designs dataframe and sort values by fold
    df_plot = (dataset['designs']
     [['design_name', 'fold']]
     .drop_duplicates()
     .assign(prior_selection=lambda x: 
             x['design_name'].isin(ps))
     .sort_values('fold')
    )
    
    
    # plotting barplot
    fig, ax = plt.subplots(figsize=(3, 2))
    with paper_context():
        
        sns.countplot(df_plot, x='fold', hue='prior_selection', order=barrel_fold_order)
        plt.legend(title = 'Prior selection')
        plt.xticks(rotation=40)
        ax.set_xlabel('')
        ax.set_ylabel('Designs')
        ax.set_ylim([0, 200])
        ax.set_yticks([0, 100, 200])

        return fig, ax
# [notebook cell 37]

fig, ax = plot_barrel_library_composition()
# [notebook cell 38]

def plot_barrel_protease_stability_by_fold():
    
    #loading dataset
    dataset = load_dataset('beta barrels')
    
    #loading in designs information
    # labelling pdb_file for easy merging with protease_stability dataframe
    designs = dataset['designs']
    designs['design_name_original'] = designs['pdb_file'].str[:-4]
    
    # choosing the order to represent the data
    # done to maintain consistency with top panel of figure 2a
    order_dict = {'sm':1,
              'barrel6':4,
              'barrel5':3 ,
              'SH3': 6,
              'tudor' : 2,
              'OB': 5}
    
    # mapping order onto fold family
    designs['order'] = designs['fold'].map(order_dict)

    # loading in protease stability information
    # labelling pdb_file for easy merging with designs
    ps = dataset['protease_stability']
    ps['pdb_file'] = ps['pdb_name'] + '.pdb'
    
    
    # merging the data
    df_protease = designs.merge(ps[['pdb_file', 'stabilityscore']]).drop_duplicates('design_name')
    
    
    # plotting the data
    fig, ax = plt.subplots(figsize = (3,2))
    with paper_context():
        sns.boxplot(ax=ax, data=df_protease.sort_values('order'), y='stabilityscore', x='fold', hue='fold')
        plt.xticks(rotation=30, ha='center', fontsize = 8)
        plt.yticks([1.5, 2, 2.5, 3])
        ax.set(ylabel = 'Protease stability score')
    
    return fig, ax
# [notebook cell 39]

fig, ax = plot_barrel_protease_stability_by_fold()
# [notebook cell 40]

save_open_figures('figure_2a')


# --------------------------------------------------------------------------------------
# figure 2b
# --------------------------------------------------------------------------------------

def plot_barrel_rainbow_SEC():
    
    #loading dataset
    dataset = load_dataset('beta')
    
    
    
    # loading sec data – only A230
    # note: can load A280 by not hard-coding UV 3_230
    df_samples = dataset['samples']
    uv_data = (dataset['library_uv_data'].query('channel == "UV 3_230"')
      [['volume', 'amplitude']].values)

    
    # setting fraction width to make rainbow bars below
    fw = df_samples['fraction_width'].values[0]
    
    
    
    
    # plotting figure
    fig, ax = plt.subplots(figsize=(4, 2))
    with paper_context():
        ax.plot(uv_data[:, 0], uv_data[:, 1], lw=2, color=colors.GRAY)
        ax.set_xlabel('Elution volume (mL)')
        ax.set_ylabel('UV 230\nabsorbance')
        ylim = ax.get_ylim()
        for fc in df_samples['fraction_center']:
            filt = uv_data[:, 0] < (fc + 4*fw/2)
            filt &= (fc - 4*fw/2) < uv_data[:, 0] 
            ax.fill_between(uv_data[filt, 0], uv_data[filt, 1])
    
        # fill under SEC absorbance trace
        ylim = [0, ylim[1]]
        ax.set_ylim(ylim)
        ax.set_xlim(fig2_xlim)
        ax.set_xticks([8, 10, 12, 14, 16, 18, 20])
    
        sns.despine(ax=ax)
        
    return fig, ax
# [notebook cell 42]

fig, ax = plot_barrel_rainbow_SEC()
# [notebook cell 43]

def plot_barrel_sec_ms_deconvolution():
    
    """
    shows 10 example sec-ms traces for figure 2b – bottom right panel
    """

    # loading in dataset
    dataset = load_dataset('beta barrels')
    
    # loading in sec-ms data by barcode
    # dataset is organized with columns being sec design name, barcode, and fraction volumes
    df_sec_all = dataset['sec_barcodes']
    
    
    # selecting barcodes that have signal (i.e is not null) in almost every SEC fraction (1 empty fraction permitted)
    filt = df_sec_all.isnull().sum(axis=1) < 2
    df_sec = df_sec_all[filt].copy()
    
    
    # choosing the columns that are sec fraction volumes to be the x-axis for the plot
    df_sec.columns = [float(x) if x not in ('design_name', 'barcode') else x 
                    for x in df_sec.columns]
    
    # selecting designs with 2+ barcodes
    df_sec['barcode_count'] = df_sec.groupby('design_name')['barcode'].transform('size')
    df_sec = df_sec.query('2 <= barcode_count')
    
    # setting up plot elements – color, legend titles, etc.
    colors = ['limegreen', 'forestgreen', 'dodgerblue', 'royalblue']
    names = 'Design 1, BC 1', 'Design 1, BC 2', 'Design 2, BC 1', 'Design 2, BC 2'
    legend_elements = [
    Line2D([0], [0], marker='o', color=c, label=name, lw=0,
            markerfacecolor=c, markersize=6)
        for name, c in zip(names, colors)
    ]
    it = iter(df_sec.sample(frac=1, random_state=0)
     .groupby('design_name').head(2).groupby('design_name'))
    
    # plotting 10 traces
    for i in range(10):
        fig, ax = plt.subplots(figsize=(4, 2))
        with paper_context():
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
            leg = ax.legend(handles=legend_elements, handletextpad=0, frameon=False, 
                            loc='right', bbox_to_anchor=(0, 0.13, 1.33, 1))
            ax.set_xticks([8, 10, 12, 14, 16, 18, 20])
    
            ax.set_ylabel('Relative\nMS1 signal')
            ax.set_xlabel('Elution volume (mL)')
            sns.despine(ax=ax)
            plt.show()
# [notebook cell 44]

plot_barrel_sec_ms_deconvolution()
# [notebook cell 45]

save_open_figures('figure_2b')


# --------------------------------------------------------------------------------------
# figure 2c
# --------------------------------------------------------------------------------------

n = 4
fig, ax = plot_barcode_detection_rate(load_dataset('beta barrels'), figsize = (n*110*px, n*70*px), fontsize = 4*n)
# [notebook cell 47]

def beta_barcodes_per_design_jupyter(figsize=(110*px, 75*px)):
    
    # loading in dataset
    dataset = load_dataset('beta')
    
    # laoding in barcode sec-ms summary statistics & designs datasets
    barcodes = dataset['sec_consensus_metrics'][['design_name', 'num_ms_barcodes']]
    designs = dataset['designs'][['design_name', 'fold']].drop_duplicates()
    
    # creating plotting dataframe by merging designs + summary stats datasets
    # annotating number of designs detected per barcode
    df_plot = (designs
     .merge(barcodes, how='left').fillna(0)
     .merge(dataset['prediction'])
     .assign(barcode_count_bin=lambda x: 
        x['num_ms_barcodes'].apply(beta_bin_barcode_count))          
    )
    

        
    fig, ax = plt.subplots(figsize=figsize)
    sns.boxplot(ax = ax, data=df_plot, x='barcode_count_bin', y='plddt', 
                order=beta_barcode_count_bins, 
                fliersize=2, flierprops=dict(markerfacecolor='black'), color = '#A2A2A2', linecolor='black')
    
    ax.set_ylabel('Design pLDDT', fontsize = 15*.75)
    ax.set_xlabel('Barcodes per design', fontsize = 15*.75)
    plt.xticks(rotation=30, fontsize = 8/10*15*.75)
    plt.yticks(fontsize = 8/10*15*.75)
    ax.set_yticks([50, 60, 70, 80, 90])

    return fig, ax
# [notebook cell 48]

n = 2.5 # added to increase figsize in jupyter
with paper_context():
    fig, ax = beta_barcodes_per_design_jupyter(figsize=(n*110*px, n*75*px))
# [notebook cell 49]

save_open_figures('figure_2c')


# --------------------------------------------------------------------------------------
# figure 2d
# --------------------------------------------------------------------------------------

def beta_aggregate_sec_ms_vs_kim_jupyter(figsize=(120*px, 130*px)):
    
    # loading in dataset
    dataset = load_dataset('beta')
    
    # adding in labels for oligomerization state bins
    labels = {'monomer': 'Monomer', 'dimer': 'Dimer', '>dimer': '>Dimer', 'N': 'Aggregate'}

    
    # creating plotting dataframe investigating SEC-MS elution volume to reported barrel oligomerization state
    # labels of monomer, dimer, and aggregate fetched from https://www.pnas.org/doi/abs/10.1073/pnas.2207974120
    df_plot = (dataset['published_data']
     .merge(dataset['sec_consensus_metrics'])
     # remove designs found via MS screening
     .loc[lambda x: ~x['design_name_publication'].str.contains('_ms_')]
     .query('soluble == "Y"')
     .assign(kim_label=lambda x: x['sec_monodisperse'].map(labels))
    )

    # making figure as boxplot
    fig, ax = plt.subplots(figsize=figsize)
    sns.boxplot(df_plot, x='kim_label', y='aggregate', order=labels.values(), color = '#A2A2A2', linecolor='black')
    ax.set_xlabel('SEC oligomeric state\nKim et al, 2023', fontsize = 15*0.75)
    ax.set_ylabel('SEC-MS\naggregate score', fontsize = 15*.75)
    plt.xticks(rotation=30,fontsize = 8/10*15*.75)
    plt.yticks(fontsize = 8/10*15*.75)

    ax.set_ylim([ax.get_ylim()[0], 1])

    return fig, ax
# [notebook cell 51]

n = 2 # to increase figure size in jupyter
with paper_context():
    fig, ax = beta_aggregate_sec_ms_vs_kim_jupyter(figsize=(n*120*px, n*130*px))
# [notebook cell 52]

n = 4
with paper_context():
    fig, ax = plot_barcode_detection_rate(load_dataset('beta barrels'), figsize = (n*110*px, n*70*px), fontsize = 4*n)
# [notebook cell 53]

save_open_figures('figure_2d')


# --------------------------------------------------------------------------------------
# figure 2e
# --------------------------------------------------------------------------------------

def beta_barrel_validation_correlation_jupyter(figsize=(140*px, 140*px)):
    
    # loading in dataset
    dataset = load_dataset('beta barrels')
    
    # loading in validation summary dataset, which has individual SEC and SEC-MS peak elution statistics for validated designs
    df_val = (dataset['validation_summary']
     .query('description == "DK pool4 hits"')
    )

    # fitting line of best fit through datapoints
    x, y = df_val[['peak_center', 'individual_sec_peak']].values.T
    p = np.polyfit(x, y, 1)
    x_fit = np.polyval(p, fig2_xlim_zoom2)
    
    
    # plotting scatterplot of individual SEC peak elution volume vs SEC-MS peak elution volume
    # including line of best fit as well
    fig, ax = plt.subplots(figsize=figsize)
    ax.scatter(x, y, color='black', s=8)
    ax.plot(fig2_xlim_zoom2, x_fit, zorder=-10, color='darkgray', 
            linestyle='dashed')
    
    ax.set_xlabel('Elution peak\nSEC-MS (mL)', fontsize = 15*.75)
    ax.set_ylabel('Elution peak\nindividual SEC (mL)', fontsize = 15*.75)
    ax.set_xticks([12, 14, 16, 18])
    ax.set_yticks([12, 14, 16, 18])
    ax.set_xlim(fig2_xlim_zoom2)
    ax.set_ylim(fig2_xlim_zoom2)
    plt.xticks(fontsize = 8/10*15*.75)
    plt.yticks(fontsize = 8/10*15*.75)
    
    sns.despine(ax=ax)
    return fig,ax
# [notebook cell 55]

n = 2 # to increase figure size in jupyter

fig, ax = beta_barrel_validation_correlation_jupyter(figsize=(n*140*px, n*140*px))
# [notebook cell 56]

def beta_barrel_sec_examples_jupyter(designs=('87b4f2f0', '1fca2a69', '5e3f3a67'), figsize=(80*px, 50*px)):

    # loading in dataset
    dataset = load_dataset('beta barrels')
    
    
    # loading in sec-ms information by barcode + the SEC traces of clonally expressed designs
    df_sec_all = dataset['sec_barcodes']
    df_uv_all = dataset['validation_uv']
    
    # reorganizing dataframe by setting index as design name and columns as SEC fraction volumes
    df_consensus = dataset['sec_consensus'].set_index('design_name')
    df_consensus.columns = df_consensus.columns.astype(float)

    
    # choosing the channel from the clonally expressed designs (previously used A230 above as well)
    channel = 'UV 3_230'
    
    # calibration to account for differences in elution volumes for the same type of column on different machines with different tubing lengths
    calibrate = lambda x: np.polyval(fig2_polyfit, x)

    # for each design used as input...
    for i, design in enumerate(designs):
        
        # individual sec dataset will be filtered to appropriate volume range, absorbance wavelength, etc.
        df_uv = (df_uv_all
         .query('design_name == @design & channel == @channel')
         .query('@fig2_xlim_zoom[0] <= volume <= @fig2_xlim_zoom[1]')
        )
        
        # sec-ms dataset will also be filtered to use sec-ms data from the appropriate design
        df_sec = (df_sec_all.query('design_name == @design')
                  .drop('design_name', axis=1).set_index('barcode').T)
        df_sec.index = df_sec.index.astype(float)

        
        # plotting both individual SEC with normalized y-axis blue) and sec-ms (red + marker)
        fig, ax = plt.subplots(figsize=figsize)
        sns.despine(ax=ax)
        normalized = df_uv['amplitude'] / df_uv['amplitude'].max()
        ax.plot(df_uv['volume'], normalized, label='UV 230', color='dodgerblue')
        ax.set_xlim(fig2_xlim_zoom)


        consensus = df_consensus.loc[design].rename(index=calibrate)
        consensus /= consensus.max()
        consensus.plot(ax=ax, color='red', zorder=-1, ls='-', marker='.')

        ax.legend().set_visible(False)
        ax.set_yticks([0, 0.5, 1])
        ax.spines['left'].set_bounds([0, 1])
        ax.set_ylim([0, 1.1])
        ax.set_xticks([12, 14, 16, 18, 20])
        plt.xticks(fontsize = 8/10*15*.75)
        ax.set_xlabel('Elution volume (mL)', fontsize = 15*.75)
        
        ax.yaxis.set_visible(False)
        ax.spines['left'].set_visible(False)
        

    return fig
# [notebook cell 57]

n = 2.5 # to increase figure size in jupyter
with paper_context():
    beta_barrel_sec_examples_jupyter(figsize=(n*80*px, n*50*px))
# [notebook cell 58]

save_open_figures('figure_2e')


# --------------------------------------------------------------------------------------
# figure 2f
# --------------------------------------------------------------------------------------

def beta_fold_distribution_jupyter(figsize=(130*px, 130*px)):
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
    plt.xticks(fontsize = 15*.75)
    ax1.set_xticks(xticks)
    ax1.set_xlim(ax0.get_xlim())
    ax0.set_xlabel('')
    ax1.set_xlabel('Elution peak\nSEC-MS (mL)',fontsize = 15*.75)
    ax0.set_ylabel('Density',fontsize = 15*.75)
    ax1.set_ylabel('Count',fontsize = 15*.75)
    ax0.set_title('All designs',fontsize = 18*.75)
    ax1.set_title('Validated monomers',fontsize = 18*.75)
    ax0.get_legend().remove()
    plt.xticks(fontsize = 15*.75)
    plt.yticks(fontsize = 15*.75)

    return fig, ax0, ax1
# [notebook cell 60]

n = 2.5 # to increase figure size in jupyter

with paper_context():
    fig, ax0, ax1 = beta_fold_distribution_jupyter(figsize=(n*130*px, n*130*px))
# [notebook cell 61]

save_open_figures('figure_2f')


# --------------------------------------------------------------------------------------
# sfig 2
# --------------------------------------------------------------------------------------

get_barcode_library_stats(load_dataset('beta barrels'))
# [notebook cell 63]

good_ngs = get_barcode_library_stats(load_dataset('beta barrels'), stage='ngs')
# [notebook cell 64]

sec, sec_bc = get_barcode_library_stats(load_dataset('beta barrels'), stage = 'ms')
# [notebook cell 65]

fig, ax = plot_coefficient_of_variation('beta barrels')
# [notebook cell 66]

save_open_figures('sfig_2')


# --------------------------------------------------------------------------------------
# sfig 3
# --------------------------------------------------------------------------------------

show_variance_secms_by_design(dataset, variance = 'low')
# [notebook cell 68]

show_variance_secms_by_design(dataset, variance = 'high')
# [notebook cell 69]

save_open_figures('sfig_3')


# --------------------------------------------------------------------------------------
# sfig 4
# --------------------------------------------------------------------------------------

def plot_barrel_validation_sec_secms_overlay(save_dir = None, normalize = False):
    
    dataset = load_dataset('beta')
    validation_uv = dataset['validation_uv']
    dead_vol = calibration_dict['S200']['dead_vol']
    col_vol = calibration_dict['S200']['column_vol']
    sec, sec_bc = get_barcode_library_stats(load_dataset('beta barrels'), stage = 'ms', verbose = False)
    validation_uv['Kav'] = (validation_uv['volume'] - dead_vol) / (col_vol - dead_vol)
    sec['Kav'] = (sec['fraction_center'] - dead_vol) / (col_vol - dead_vol)
    
    for design in validation_uv.design_name.unique():
        plot_df = sec[sec.design_name == design].reset_index(drop=True)
        uv = validation_uv[(validation_uv.design_name == design) & 
                           (validation_uv.channel.str.contains('230')) & 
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
# [notebook cell 71]

# without normalized retention volumes
plot_validation_sec_secms_overlay(dataset, calibration_dict['S75'], channel = 230)
# [notebook cell 72]

# with normalized retention volumes
plot_validation_sec_secms_overlay(dataset, calibration_dict['S75'], normalize = True, channel = 230)
# [notebook cell 73]

save_open_figures('sfig_4')

print_saved(__name__)
