"""BWLM hallucinated oligomers – Figure 3 - Figure 3 and Supplementary Figures 5-7.

Exported from MS_barcode_data_processing.ipynb cells 74-133.
The code below is the notebook's, unchanged; only the figure-saving calls and the
cell markers were added. Run it with make_figures.py, or directly:

    MS_BARCODES_DATA=/path/to/unpacked/deposit python -m scripts.paper.figures.fig3_hallucinated_oligomers
"""
from scripts.paper.figures._common import *   # noqa: F401,F403

dataset_75 = load_dataset('BWLM_S75')
list(dataset_75)
# [notebook cell 75]

dataset_200 = load_dataset('BWLM_S200')
list(dataset_200)
# [notebook cell 76]

save_open_figures('bwlm_hallucinated_oligomers')


# --------------------------------------------------------------------------------------
# fig 3a
# --------------------------------------------------------------------------------------

def bwlm_summarize_library_jupyter(dataset_75, figsize=(150*px, 150*px)):
    
    # loading in information that contains computed hydrodynamic radii for all designs
    radius_info = (pd.read_csv(paths.find('design/radii.csv'))
    .rename(columns={'sequence': 'design'})
    [['design', 'rad_hydro']]
    )
    
    # loading in design information
    design_info = dataset_75['chip_designs'][['design_name', 'design']].drop_duplicates()
    
    # plotting symmetry vs computed hydrodynamic radius for each designed symmetry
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
    
    # reconfiguring barplot to show whiskers as inter-quartile ranges (IQR)
    for i, (sym, df) in enumerate(it):
        Q1, Q3 = df['rad_hydro'].describe()[['25%', '75%']]
        IQR = Q3 + 1.5 * (Q3 - Q1)
        x = max(x for x in df['rad_hydro'] if x < IQR)
        ax.text(0.6 + x, i, f'{df.shape[0]} designs', va='center', fontsize=6)
    ax.invert_yaxis()

    return fig, ax
# [notebook cell 78]

n = 3 #scaling factor for jupyter
fig, ax = bwlm_summarize_library_jupyter(dataset_75, figsize=(n*150*px, n*150*px))
# [notebook cell 79]

save_open_figures('fig_3a')


# --------------------------------------------------------------------------------------
# fig 3b
# --------------------------------------------------------------------------------------

def bwlm_s75_vs_s200_jupyter(dataset_75, dataset_200, n, figsize=(95*px, 105*px)):
    """
    Scatter plots of S75 vs S200 SEC data, before and after linearizing transform.
    """
    
    # loading in calibrated dataset
    df_data = load_bwlm_calibrated(dataset_75, dataset_200)

    
    # making scatterplot of all detected designs
    # plotting overall elution volume (mL) in 
    options = dict(s=n*3, color='black', alpha=0.1, linewidth=0)
    fig1, ax1 = plt.subplots(figsize=figsize)
    df_data.plot.scatter(x='peak_center_s75', y='peak_center_s200', ax=ax1, **options)
    ax1.set_xlabel('S200 elution (mL)')
    ax1.set_ylabel('S75 elution (mL)')
    ax1.set_title(f'{df_data.shape[0]} detected\ndesigns')
    ax1.set_xticks([10, 12, 14, 16])
    ax1.set_yticks([10, 12, 14, 16, 18])

    # root_neg_log_Kav = sqrt(-log10(Kav))
    # this transformation of normalized retention (Kav) provides a linear relationship between hydrodynamic radius & retention
    x = 'root_neg_log_Kav_s75'
    y = 'root_neg_log_Kav_s200'
    xlim = bwlm_s75_lim
    ylim = bwlm_s200_lim
    
    # plotting log10|Kav| for S200 vs S75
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

    return fig1, ax1, fig2, ax2
# [notebook cell 81]

n = 3
bwlm_s75_vs_s200_jupyter(dataset_75, dataset_200, n, figsize = (n*95*px, n*105*px))
# [notebook cell 82]

save_open_figures('fig_3b')


# --------------------------------------------------------------------------------------
# figure 3c
# --------------------------------------------------------------------------------------

# loading in both datasets and calibrating based on elution volumes of known assembling controls
df = load_bwlm_calibrated(dataset_75,dataset_200)

controls = df[(df['correct_secmals'] == True) & 
              (df['correct_Vel'] == True) & 
              (df['concordant'] == True)].reset_index(drop=True)

# linear regression of √-log10(normalized retention) vs hydrodynamic radius
regression = scistats.linregress(controls['rad_hydro'], controls['root_neg_log_Kav_s200'])
show(regression)
# [notebook cell 84]

def plot_bwlm_elution_vs_symmetry(figsize = (2.5,1.5)):

    fig, ax = plt.subplots(figsize=figsize)
    with paper_context():
        
        # plotting elution vs hydrodynamic radius of concordant designs (between S75 & S200) that eluted within the resolving range of the S200
        # sqrt(-log10(Kav)) is the metric for elution on the Y-axis
        sns.scatterplot(ax = ax, data=df[(df['concordant']== True) & (df['root_neg_log_Kav_s200'] < 1)].sort_values('sym'), x='rad_hydro', y = 'root_neg_log_Kav_s200', hue='sym')
    
        slope = regression[0]
        yint = regression[1]
    
        x_vals = np.arange(df['rad_hydro'].min(), df['rad_hydro'].max(), step = 0.005)
        y_vals = np.array([slope*x+yint for x in x_vals if slope*x+yint < 1])
        x_vals = x_vals[:len(y_vals)]

        # controls (i.e. previously clonally-verified Cn oligomers) shown as 'X'
        sns.scatterplot(ax=ax, data=controls, x='rad_hydro', y='root_neg_log_Kav_s200', marker = 'X', color = 'k', s=20)
        ax.legend(title='Symmetry')
        sns.move_legend(ax, 'upper left', bbox_to_anchor=(1,1))
        ax.set(xticks = [1.5,2,2.5,3])
        ax.set_xlabel('$R_h$ (nm)', fontsize=9, labelpad = 3)
        ax.set_ylabel('S200 Elution', fontsize=9, labelpad = 3)
        
        return fig, ax
# [notebook cell 85]

n = 2
plot_bwlm_elution_vs_symmetry(figsize = (n*2.5,n*1.5))
# [notebook cell 86]

def plot_combinded_BWLM_elution(figsize = (8/2.5,4/2.5)):


    fig, ax0 = plt.subplots(figsize=figsize)
    with paper_context():
        
        # choosing the point in hydrodynamic radius to switch plot from S275 to S200
        # switch 2.3 chosen for most visually appealing plot
        # for the controls, asserting that they 1) were verified by sec-mals to have the right state & are concordant across S200 & S75
        switch = 2.3
        control_gate = 'correct_secmals & concordant'
    
        # loading in the calibrated dataset
        df_cal = DF.load_bwlm_calibrated(dataset_75, dataset_200)
    
        # creating S75 (df is named "A") and S200 (df is named "B") dataframes
        A = df_cal.query('concordant').query('rad_hydro <= @switch')
        B = df_cal.query('concordant').query('@switch < rad_hydro')
        
        # doing the same for controls
        A_control = df_cal.query(control_gate).query('rad_hydro <= @switch')
        B_control = df_cal.query(control_gate).query('@switch < rad_hydro')
        
        # creating upper and lower bounds of good designs based on bootstrapped 95% CI of the standard curve
        # standard curve created by running known sizing standards on S75 and S200 prior to library
        A_x, A_y, A_upper, A_lower = get_regression(A_control, y_param='root_neg_log_Kav_s75', CI=0.95, x_range=[A['rad_hydro'].min(), switch], controls=controls)
        B_x, B_y, B_upper, B_lower = get_regression(B_control, y_param='root_neg_log_Kav_s200', CI=0.95, x_range=[switch, B['rad_hydro'].max()], controls=controls)
    
    
        # For each designed symmetry, plotting S75 elution vs computed hydrodynamic radius
        symmetries = 'C1', 'C2', 'C3', 'C4', 'C5', 'C6', 'C7'
        ax1 = ax0.twinx()
        sns.scatterplot(ax=ax0, data=A, x='rad_hydro', y='root_neg_log_Kav_s75', hue='sym', 
                        hue_order=symmetries, legend=False)
        
        # plotting standard curve, upper 95% CI boundary, and lower 95% CI boundary for the S75 data
        sns.lineplot(ax = ax0, x=A_x, y=A_y, linestyle='--', color = 'k', linewidth=0.75)
        sns.lineplot(ax = ax0, x=A_x, y=A_upper, linestyle = '--', color = '#616161', linewidth=0.75)
        sns.lineplot(ax = ax0, x=A_x, y=A_lower, linestyle = '--', color = '#616161', linewidth=0.75)
    
    
        # For each designed symmetry, plotting S200 elution vs computed hydrodynamic radius
        sns.scatterplot(ax=ax1, data=B, x='rad_hydro', y='root_neg_log_Kav_s200', hue='sym', hue_order=symmetries)
        sns.lineplot(ax=ax1, x=B_x, y=B_y, linestyle='--', color = 'k', linewidth=0.75)
        sns.lineplot(ax=ax1, x=B_x, y=B_upper, linestyle = '--', color = '#616161', linewidth=0.75)
        sns.lineplot(ax=ax1, x=B_x, y=B_lower, linestyle = '--', color = '#616161', linewidth=0.75)
    
        # plotting standard curve, upper 95% CI boundary, and lower 95% CI boundary for the S200 data
        A_control.plot.scatter(x='rad_hydro', y='root_neg_log_Kav_s75', ax=ax0, color='black', marker='X', s=2)
        B_control.plot.scatter(x='rad_hydro', y='root_neg_log_Kav_s200', ax=ax1, color='black', marker='X', s=2)
        ax0.plot([switch, switch], ax0.get_ylim(), ls='--', color='black', linewidth=0.75)
        ax1.set(ylim = (0.2,1))
        
        # plot parameters and labels
        ax1.spines['right'].set_visible(True)
        ax0.set_xlabel('$R_h$ (nm)', labelpad=3)
        ax0.set_ylabel('S75 elution', labelpad=3)
        ax1.set_ylabel('S200 elution', labelpad=3, fontsize = 9)
        
        ax0.set_yticks([0.6, 0.8, 1.0, 1.2])
        ax0.set_yticklabels(labels = [0.6, 0.8, 1.0, 1.2], fontsize = 12 * 0.75)
        
        ax1.set_yticks([0.2, 0.4, 0.6, 0.8, 1.0])
        ax1.tick_params('y', length=4, width=1, which='major')
        ax1.set_yticklabels(labels = [0.2, 0.4, 0.6, 0.8, 1.0], fontsize = 12 * 0.75)
        ax1.legend(title = 'Symmetry')
        sns.move_legend(ax1, "upper left", bbox_to_anchor=(1.2, 1))
    
        return fig, ax0, ax1
# [notebook cell 87]

n = 2
fig, ax0, ax1 = plot_combinded_BWLM_elution(figsize = (n*8/2.5,n*4/2.5))
# [notebook cell 88]

save_open_figures('figure_3c')


# --------------------------------------------------------------------------------------
# figure 3d
# --------------------------------------------------------------------------------------

def merge_all_BWLM_data(dataset_200):
    """
    function for merging validation, controls, and published information for BWLM
    """

    
    #loading in published data
    pub = dataset_200['published_data']
    
    
    # loading in validation data and merging with published dataset
    val_chains = pd.read_csv(paths.find(
    'design/26_28_UWPR_chip176_BWLM/validation_set/hydrodynamic_radius.csv'))
    val_chains = val_chains.merge(pub[['design','design_name']].rename(columns = {'design':'sequence'}), on='sequence')
    val_chains['design_set'] = 'validation'
    
    # laoding in control information and merging with published dataset
    ctrl_chains = pd.read_csv(paths.find(
    'design/26_28_UWPR_chip176_BWLM/controls/hydrodynamic_radius.csv'))
    ctrl_chains = ctrl_chains.merge(pub[['design','design_name']].rename(columns = {'design':'sequence'}), on='sequence')
    ctrl_chains['design_set'] = 'controls'
    
    
    # loading in combined AF2 metrics and merging with hydrodynamic radius information
    bwlm_metrics = pd.read_csv(paths.find(
    'validation/26_28_UWPR_chip176_BWLM/combined_s75_s200_data.csv'))
    bwlm_metrics['backbone'] = bwlm_metrics.apply(lambda z: z['design_name_original'][:z['design_name_original'].rfind('_')], axis=1)
    test_chains = pd.read_csv(paths.find(
    'design/26_28_UWPR_chip176_BWLM/test_set_AF2_hallucinated/hydrodynamic_radius.csv'))
    bwlm_metrics = bwlm_metrics.merge(test_chains, on='backbone')
    test_chains['design_set'] = 'experimental'
    
    
    # concatenating validation, test
    # minimizing dataset to only relevant columns
    col_to_keep = ['design_name','pdb_path', 'n_chains','rad_hydro', 'rad_gyr', 'design_set']
    bwlm_metrics_mini = bwlm_metrics[['design_name','pdb_path', 'n_chains','rad_hydro', 'rad_gyr']]
    bwlm_metrics_mini = pd.concat([bwlm_metrics_mini, val_chains[col_to_keep], ctrl_chains[col_to_keep]]).reset_index(drop=True)
    
    
    return bwlm_metrics_mini
# [notebook cell 90]

def add_bwlm_design_information_to_designs(dataset_200):

    # adding expression information to the chip designs dataframe
    pdb_info = dataset_200['chip_designs']
    pdb_info['exp_aa'] = pdb_info.apply(lambda z: 'MSG' + z['assembly'] + 'SGSGHHHHHH',axis=1)
    pdb_info['proto_mw'] = pdb_info.apply(lambda z: get_molecular_weight(z['exp_aa']),axis=1)
    pdb_info['proto_mean_MW'] = pdb_info.groupby('design_name')['proto_mw'].transform('mean')
    
    return pdb_info
# [notebook cell 91]

def combine_bwlm_sec_ms_data(dataset=dataset_200, column = 'S200'):

    # loading in SEC information for S200 library
    sec, sec_bc = get_barcode_library_stats(dataset, stage = 'ms', verbose = False)
    
    # loading in pdb information
    pdb_info = add_bwlm_design_information_to_designs(dataset) #either will do
    bwlm_metrics_mini = merge_all_BWLM_data(dataset) #either will do
    
    # gating on number of barcodes detected per design
    min_barcodes_per_design = 2
    
    
    # merging sec dataset with pdb information
    df = sec_bc[sec_bc['barcodes_per_design'] >= min_barcodes_per_design].drop_duplicates('design_name').reset_index(drop=True)
    df = df.merge(bwlm_metrics_mini, on='design_name')
    df = df.merge(pdb_info[['barcode', 'exp_aa', 'proto_mw', 'proto_mean_MW']], on='barcode', how='inner').drop_duplicates('design_name')
    
    
    # calculating SEC column metrics
    df['oligo_mw'] = df['proto_mean_MW'] * df['n_chains']
    df['log10mw'] = np.log10(df['oligo_mw'])
    df = df.rename(columns = {'rad_hydro':'radius'})
    df['Kav'] = df.apply(lambda z: peak2Kav(z['median_vol_at_max'], column_dict = calibration_dict[column]), axis=1)
    df = df[df['Kav'] > 0].reset_index(drop=True)
    df['root_neg_log_Kav'] = df.apply(lambda z: np.sqrt(-np.log10(z['Kav'])),axis=1)
    
    df = df.drop_duplicates('design_name')
    return df
# [notebook cell 92]

df = combine_bwlm_sec_ms_data()
# [notebook cell 93]

# Calculating calibration curve, hiding plot
x, y, x_line, y_line, CI_upper, CI_lower, fig, ax = bootstrap_CIs(calibration_dict['S200'], cal_metric='radius', show_plot=False, CI=0.95)
plt.close()

# Plotting individual design elution peak volumes on calibration curve
js.plot_elution_ranges_by_class(df, x, y, x_line, y_line, CI_upper, CI_lower, 
                             color_by = 'n_chains', 
                             palette = 'colorblind', 
                             metric='radius', 
                             x_range=[1.2,3.5], 
                             y_range=[0,1.4], 
                             legend_title = 'Symmetry',
                             figsize = (6,3))

# adding a
#df['within_radius_CI'] = df.apply(withinCI, args=(x_line, CI_upper, CI_lower,'radius'), axis=1)
# [notebook cell 94]

# calculating predicted radius based on S200 retention

retention_line = scistats.linregress(x=x, y=y)
df['observed_radius'] = df['root_neg_log_Kav'].apply(retention_to_radius, args=(retention_line[0], retention_line[1]))
df['delta_rad'] = df['radius'] - df['observed_radius']
# [notebook cell 95]

n = 2 # scaling factor


# plotting a histogram of difference between designed hydrodynamic radius and observed hydrodynamic radius
# plot for C1-C3
fig, ax = plt.subplots(figsize = (n*2.2,n*1.1))
with paper_context():
    sns.histplot(ax=ax, data=df[df['n_chains'] < 4].sort_values('n_chains'), x='delta_rad', stat='probability', hue = 'n_chains', palette = sns.color_palette('colorblind')[:3], alpha = 0.3)
    ax.set(xlabel = f'$R_{{{"exp"}}}$ - $R_{{{"pred"}}}$ (nm)')
    ax.legend(labels = ['C1','C2','C3'], title = 'Symmetry')
    sns.move_legend(ax, 'upper left', bbox_to_anchor = (1,1))
# [notebook cell 96]

n = 2 # scaling factor


# plotting a histogram of difference between designed and observed hydrodynamic radii
# plot for C4-C6

fig, ax = plt.subplots(figsize = (n*2.2,n*1.1))
with paper_context():
    sns.histplot(ax=ax, data=df[df['n_chains'] > 4].sort_values('n_chains'), x='delta_rad', stat = 'probability', hue = 'n_chains', palette = sns.color_palette('colorblind')[3:6], alpha = 0.3)
    ax.set(xlabel = f'$R_{{{"exp"}}}$ - $R_{{{"pred"}}}$ (nm)')
    ax.legend(labels = ['C4','C5','C6'], title = 'Symmetry')
    sns.move_legend(ax, 'upper left', bbox_to_anchor = (1,1))
# [notebook cell 97]

save_open_figures('figure_3d')


# --------------------------------------------------------------------------------------
# figure 3e
# --------------------------------------------------------------------------------------

# loading in summary data to look at design success rates by backbone

designs = dataset_75['designs']
pub = dataset_75['published_data']
chip = dataset_75['chip_designs']

# loading in AF2 metrics
scores = pd.read_csv(paths.find('datasets/wicky_et_al_2022/scores_from_lukas.csv'))
stats = DF.load_bwlm_backbone_stats(dataset_75, dataset_200, 5)

# loading in backbone success statistics
stats['backbone_success_rate'] = stats['backbone_rad_inliers'] / stats['backbone_samples_total']
designs['source_file'].value_counts()


# identifying experimental designs and mering total dataframe
experimental = designs[designs['source_file']=='input/af2_hall/POOL1.fa'].reset_index(drop=True)
merged_data = experimental.merge(scores[['HAL_id', 'AF2_plddt_mean', 'AF2_pae_mean', 'AF2_ptm']], left_on = 'pdb_file', right_on = 'HAL_id')

# merging experimental data with stats & cleaning up dataframe to look at only backbones
merged_data = stats.merge(merged_data, on='backbone', suffixes = ['_stats', '_experimental'] )
merged_data = merged_data.drop_duplicates('design_name').reset_index(drop=True)


# labelling backbones as adversarial if the backbone has 0 successful sequences
merged_data['adversarial'] = merged_data['backbone_rad_inliers'] == 0
show(merged_data)
# [notebook cell 99]

def plot_BWLM_success_rate_by_backbone(stats):
    
    # plot parameters
    fig, ax = plt.subplots(2,4, sharey=False, figsize = (5,2), sharex=True)
    sym = 1
    n_bins = 20

    # for each symmetry, plot backbone success rate as a histogram
    for i in [[row, col] for row in range(0,2) for col in range(0,4)]:
        row = i[0]
        col = i[1]
        if sym <= 7:
            with paper_context():
                sns.histplot(ax = ax[row][col], 
                             data=stats[stats['sym'] == f'C{sym}'], 
                             x='backbone_success_rate', 
                             color = sns.color_palette('colorblind')[sym-1], 
                             bins = n_bins,
                             binrange = (0,1))
                             #binwidth = 0.05)
                ax[row][col].set(title = f'C{sym}', xlim=(0,1), xlabel = '', ylabel = '')
            sym += 1
        else:
            #print(row, col)
            with paper_context():
                sns.histplot(ax = ax[row][col], 
                             data=stats, 
                             x='backbone_success_rate',
                             bins = n_bins,
                             #bin_range = (0,1)
                             binrange = (0,1))
                ax[row][col].set(title = f'All backbones', xlim=(0,1), xlabel = '', ylabel = '')
    fig.text(0.5, 0, 'Backbone success rate', ha='center', va='center')#, labelpad = 3)
    fig.text(0, 0.5, 'Count', ha='center', va='center', rotation='vertical')#, labelpad = 3)
    plt.locator_params(axis='y', nbins=2)

    matplotlib.rcParams['axes.grid'] = False
    matplotlib.rcParams['savefig.transparent'] = True

    return fig, ax
# [notebook cell 100]

fig, ax = plot_BWLM_success_rate_by_backbone(stats)
# [notebook cell 101]

def plot_adversarial_violin(merged_data, metric, figsize = (1.5,1.3)):
    
    # mapping metric input to an AF2 metric. 
    # providing y-axis labels and y-tick labels as well
    metric_dict = {'pae' : ['AF2_pae_mean', 'pAE (Å)', [5, 10, 15]], #keyword  – [metric_label_in_df, y-axis label, y_ticks]
                   'ptm' : ['AF2_ptm', 'pTM', [0.5, 1]],
                   'plddt' : ['AF2_plddt_mean', 'pLDDT', [0.8, 1]]}
    
    assert metric.lower() in metric_dict.keys(), f'Choose a metric from the following: {list(metric_dict.keys())}'
    metric_in_df, ylabel, yticks = metric_dict[metric.lower()]
    
    # creating a violin plot of AF2 metrics based on whether or not a backbone is adversarial
    violin_palette = {True : sns.color_palette('colorblind')[0],
                      False : sns.color_palette('colorblind')[1]}

    fig, ax = plt.subplots(figsize = figsize)
    with paper_context():

        sns.violinplot(ax = ax, data=merged_data, 
                       x='adversarial', 
                       y=metric_in_df, 
                       hue='adversarial', 
                       palette= violin_palette,
                       linewidth = 1,
                       inner_kws={'box_width':1.5})
        ax.set(ylabel = ylabel, xlabel = 'Adversarial', yticks = yticks)
        plt.legend([],[], frameon=False)
        
    return fig, ax
# [notebook cell 102]

n = 2
fig, ax = plot_adversarial_violin(merged_data, 'plddt', figsize = (n*1.5,n*1.3))
# [notebook cell 103]

n = 2
fig, ax = plot_adversarial_violin(merged_data, 'PAE', figsize = (n*1.5,n*1.3))
# [notebook cell 104]

n = 2
fig, ax = plot_adversarial_violin(merged_data, 'pTm', figsize = (n*1.5,n*1.3))
# [notebook cell 105]

save_open_figures('figure_3e')


# --------------------------------------------------------------------------------------
# sfig 5
# --------------------------------------------------------------------------------------

get_barcode_library_stats(load_dataset('BWLM_S75'))
# [notebook cell 107]

good_ngs = get_barcode_library_stats(load_dataset('BWLM_S75'), stage='ngs')
# [notebook cell 108]

sec, sec_bc = get_barcode_library_stats(load_dataset('BWLM_S75'), stage = 'ms')
# [notebook cell 109]

sec, sec_bc = get_barcode_library_stats(load_dataset('BWLM_S200'), stage = 'ms')
# [notebook cell 110]

fig, ax = plot_coefficient_of_variation('BWLM_S75')
# [notebook cell 111]

fig, ax = plot_coefficient_of_variation('BWLM_S200')
# [notebook cell 112]

save_open_figures('sfig_5')


# --------------------------------------------------------------------------------------
# sfig6 functions
# --------------------------------------------------------------------------------------

def plot_validation_peak_scatterplot(val_df):
    regress = scistats.linregress(val_df[val_df['within_radius_CI'] == True]['mean_vol_at_max'], val_df[val_df['within_radius_CI'] == True]['individual_sec_peak'])
    #regress = stats.linregress(priors['median_vol_at_max'], priors['volume'])

    slope = regress[0]
    yint = regress[1]
    r2 = regress[2]**2

    xvals = np.arange(10,20)
    yvals1 = np.arange(10,20)*slope + yint

    fig, ax = plt.subplots(figsize = (3,2))
    with paper_context():
        sns.scatterplot(ax = ax, data=val_df.rename(columns = {'within_radius_CI':'Predicted elution'}), x= 'median_vol_at_max', 
                        y= 'individual_sec_peak', hue='Predicted elution', s=20)
        ax.set(ylabel = 'Individual SEC\n peak elution volume (mL)', xlabel = 'SEC-MS design median\n peak elution volume (mL)')
        ax.plot(xvals, yvals1, color = '#807c7c', linestyle = '--')
        sns.move_legend(ax, 'upper left', bbox_to_anchor=(1,1))
        
        return fig, ax
        #plt.tight_layout()
        #fig.savefig(paths.figure_path('supplemental/sfig_6/BWLM_S200_SEC-MS_validation.svg'))
# [notebook cell 115]

def make_stacked_barplot(df, title = 'Predicted elution', leg_title = 'Elution in 95%CI', 
                         labels = ['True', 'False'], xlabel = 'Cyclic Symmetry', ylabel = 'Proportion', 
                         group_var = 'oligomer', categorical = 'elution_expected', cat_order = [1,0], verbose = True, save_path = None):
    
    """
    Make sure you cast the categorical variable as an integer
    """
    fig, ax = plt.subplots(figsize = (3,2))
    with paper_context():
        elution_expected_barplot = df.groupby(group_var)[categorical].value_counts(normalize=True)
        pdf = elution_expected_barplot.unstack()  # sort=True is the default in every pandas version
        pdf.columns = pd.CategoricalIndex(pdf.columns.values, 
                                         ordered=True, 
                                         categories=[1,0])
        pdf = pdf.sort_index(axis=1)
        pdf.plot(ax = ax, kind='bar', stacked=True)
        leg = plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left', borderaxespad=0, title = title, labels=labels)
        leg._legend_box.align = "center"
        plt.xticks(rotation=40)
        #ax.set(xlabel = xlabel, ylabel = ylabel)
        ax.set_xlabel(xlabel = xlabel)#, fontsize = 9)
        ax.set_ylabel(ylabel = ylabel)#, fontsize = 9)
        plt.title(title, y=1.1, fontsize = 10)
        if verbose == True:
            labels = df[df[categorical]==1]['oligomer'].value_counts().sort_index()
            labels2 = df[df[categorical]==0]['oligomer'].value_counts().sort_index()
            rects = ax.patches
            for rect, label, label2 in zip(rects, labels, labels2):
                height = rect.get_height()
                barheight=1
                ax.text(
                    rect.get_x() + rect.get_width() / 2+0.04, height/2-0.01, label, ha="center", va="bottom", rotation=90
                )
                ax.text(
                    rect.get_x() + rect.get_width() / 2+0.04, height + (barheight-height)/2-0.02, label2, ha="center", va="bottom", rotation=90
                )
        #plt.tight_layout()

        
        plt.show()
# [notebook cell 116]

save_open_figures('sfig_6_functions')


# --------------------------------------------------------------------------------------
# sfig6 – S75
# --------------------------------------------------------------------------------------

df_75 = combine_bwlm_sec_ms_data(dataset_75, column = 'S75')
# [notebook cell 118]

with paper_context():
    x, y, x_line, y_line, CI_upper, CI_lower, fig, ax = bootstrap_CIs(calibration_dict['S75'], cal_metric='MW', show_plot=False, CI=0.95)
    plt.close()
    plot_elution_ranges_by_class(df_75, x, y, x_line, y_line, CI_upper, CI_lower, color_by = 'n_chains', palette = 'colorblind', metric='MW')#, x_range=[3.9,5], y_range=[0,1])
df_75['within_MW_CI'] = df_75.apply(withinCI, args=(x_line, CI_upper, CI_lower,'MW'), axis=1)
# [notebook cell 119]

with paper_context():
    x, y, x_line, y_line, CI_upper, CI_lower, fig, ax = bootstrap_CIs(calibration_dict['S75'], cal_metric='radius', show_plot=False, CI=0.95)
    plt.close()
    plot_elution_ranges_by_class(df_75, x, y, x_line, y_line, CI_upper, CI_lower, color_by = 'n_chains', palette = 'colorblind', metric='radius')#, x_range=[3.9,5], y_range=[0,1])
df_75['within_radius_CI'] = df_75.apply(withinCI, args=(x_line, CI_upper, CI_lower,'radius'), axis=1)
# [notebook cell 120]

# loading in validation data
val = dataset_75['validation_summary']

# labelling data based on whether the design is in hte validation set
df_75['is_val'] = df_75['design_name'].isin(val[val['description'].str.contains('S75')]['design_name'])

# count_df is a dataframe to measure success rates 
count_df_75 = df_75.copy()
count_df_75 = count_df_75.rename(columns = {'within_radius_CI' : 'elution_expected'})
count_df_75['oligomer'] = 'C' + count_df_75['n_chains'].astype(str)
count_df_75['elution_expected'] = count_df_75['elution_expected'].astype(int)
# [notebook cell 121]

val_df_75 = df_75.merge(val[val['description'].str.contains('S75')][['design_name', 'individual_sec_peak']])
val_df_75.head()
# [notebook cell 122]

def make_stacked_barplot(df, title = 'Predicted elution', leg_title = 'Elution in 95%CI', 
                         labels = ['True', 'False'], xlabel = 'Cyclic Symmetry', ylabel = 'Proportion', 
                         group_var = 'oligomer', categorical = 'elution_expected', cat_order = [1,0], verbose = True, save_path = None):
    
    """
    Make sure you cast the categorical variable as an integer
    """
    fig, ax = plt.subplots(figsize = (3,2))
    with paper_context():
        elution_expected_barplot = df.groupby(group_var)[categorical].value_counts(normalize=True)
        pdf = elution_expected_barplot.unstack()  # sort=True is the default in every pandas version
        pdf.columns = pd.CategoricalIndex(pdf.columns.values, 
                                         ordered=True, 
                                         categories=[1,0])
        pdf = pdf.sort_index(axis=1)
        pdf.plot(ax = ax, kind='bar', stacked=True)
        leg = plt.legend(bbox_to_anchor=(1.05, 1), loc='upper left', borderaxespad=0, title = title, labels=labels)
        leg._legend_box.align = "center"
        plt.xticks(rotation=40)
        #ax.set(xlabel = xlabel, ylabel = ylabel)
        ax.set_xlabel(xlabel = xlabel)#, fontsize = 9)
        ax.set_ylabel(ylabel = ylabel)#, fontsize = 9)
        plt.title(title, y=1.1, fontsize = 10)
        if verbose == True:
            labels = df[df[categorical]==1]['oligomer'].value_counts().sort_index()
            labels2 = df[df[categorical]==0]['oligomer'].value_counts().sort_index()
            rects = ax.patches
            for rect, label, label2 in zip(rects, labels, labels2):
                height = rect.get_height()
                barheight=1
                ax.text(
                    rect.get_x() + rect.get_width() / 2+0.04, height/2-0.01, label, ha="center", va="bottom", rotation=90
                )
                ax.text(
                    rect.get_x() + rect.get_width() / 2+0.04, height + (barheight-height)/2-0.02, label2, ha="center", va="bottom", rotation=90
                )
        #plt.tight_layout()

        
        plt.show()
# [notebook cell 123]

make_stacked_barplot(count_df_75)
# [notebook cell 124]

df_200 = combine_bwlm_sec_ms_data(dataset_200, column = 'S200')
# [notebook cell 126]

with paper_context():
    x, y, x_line, y_line, CI_upper, CI_lower, fig, ax = bootstrap_CIs(calibration_dict['S200'], cal_metric='MW', show_plot=False, CI=0.95)
    plt.close()
    plot_elution_ranges_by_class(df_200, x, y, x_line, y_line, CI_upper, CI_lower, color_by = 'n_chains', palette = 'colorblind', metric='MW', x_range=[3.9,5], y_range=[-0.2,1])
df_200['within_MW_CI'] = df_200.apply(withinCI, args=(x_line, CI_upper, CI_lower,'MW'), axis=1)
# [notebook cell 127]

with paper_context():
    x, y, x_line, y_line, CI_upper, CI_lower, fig, ax = bootstrap_CIs(calibration_dict['S200'], cal_metric='radius', show_plot=False, CI=0.95)
    plt.close()
    plot_elution_ranges_by_class(df_200, x, y, x_line, y_line, CI_upper, CI_lower, color_by = 'n_chains', palette = 'colorblind', metric='radius', x_range=[1,3.5], y_range=[0,1.5])
df_200['within_radius_CI'] = df_200.apply(withinCI, args=(x_line, CI_upper, CI_lower,'radius'), axis=1)
# [notebook cell 128]

val = dataset_200['validation_summary']

df_200['is_val'] = df_200['design_name'].isin(val[val['description'].str.contains('S75')]['design_name'])


count_df_200 = df_200.copy()
count_df_200 = count_df_200.rename(columns = {'within_radius_CI' : 'elution_expected'})
count_df_200['oligomer'] = 'C' + count_df_200['n_chains'].astype(str)
count_df_200['elution_expected'] = count_df_200['elution_expected'].astype(int)
# [notebook cell 129]

make_stacked_barplot(count_df_200)
# [notebook cell 130]

save_open_figures('sfig_6')


# --------------------------------------------------------------------------------------
# sfig 7
# --------------------------------------------------------------------------------------

# without normalized retention volumes
plot_validation_sec_secms_overlay(dataset_75, calibration_dict['S75'], channel = 280)
# [notebook cell 132]

# with normalized retention volumes
plot_validation_sec_secms_overlay(dataset_75, calibration_dict['S75'], channel = 280, normalize = True)
# [notebook cell 133]

save_open_figures('sfig_7')

print_saved(__name__)
