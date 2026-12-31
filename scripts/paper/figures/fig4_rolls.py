"""Stacey's oligomers – Figure 4 - Figure 4a-c and Supplementary Figures 8-10.

Exported from MS_barcode_data_processing.ipynb cells 134-158.
The code below is the notebook's, unchanged; only the figure-saving calls and the
cell markers were added. Run it with make_figures.py, or directly:

    MS_BARCODES_DATA=/path/to/unpacked/deposit python -m scripts.paper.figures.fig4_rolls
"""
from scripts.paper.figures._common import *   # noqa: F401,F403

dataset = load_dataset('rolls')
list(dataset)
# [notebook cell 135]

save_open_figures('stacey_s_oligomers')


# --------------------------------------------------------------------------------------
# figure 3a
# --------------------------------------------------------------------------------------

def plot_rolls_dataset_description(designs):
    
    radius_df = pd.read_csv(paths.find('design/05_UWPR_rolls/dhr_radii.csv'))
    designs = designs.merge(radius_df, on='pdb_file', how='inner')
    designs['Oligomer'] = 'C' + designs['num_chains'].astype(str)
    
    fig, ax = plt.subplots(2, sharex=True, gridspec_kw={'height_ratios': [1, 4]}, figsize = (4,6))
    with paper_context():
        sns.countplot(ax = ax[0], data=designs.sort_values('num_chains').drop_duplicates('design_name'), x='Oligomer', hue='Oligomer')
        sns.boxplot(ax = ax[1], data=designs.sort_values('num_chains').drop_duplicates('design_name'), x='Oligomer', y='radius_hydro', hue='Oligomer', legend=False, palette='colorblind')
        ax[0].set(yscale = 'log', ylabel = 'Count')
        ax[1].set(ylabel = '$R_h$ (nm)', xlabel = 'Cyclic oligomer, Cn')
        ax[0].tick_params(which="minor", left=False)
        
    return fig, ax
# [notebook cell 137]

fig, ax = plot_rolls_dataset_description(dataset['designs'])
# [notebook cell 138]

save_open_figures('figure_4a')


# --------------------------------------------------------------------------------------
# figure 3b
# --------------------------------------------------------------------------------------

# loading in SEC-MS data
designs = dataset['designs']
radius_df = pd.read_csv(paths.find('design/05_UWPR_rolls/dhr_radii.csv'))
designs = designs.merge(radius_df, on='pdb_file', how='inner')
designs['Oligomer'] = 'C' + designs['num_chains'].astype(str)
designs['oligo_MW'] = designs['num_chains'] * designs['sequence'].apply(get_molecular_weight)

sec, sec_bc =  get_barcode_library_stats(load_dataset('rolls'), stage = 'ms', verbose = False)
# [notebook cell 140]

# merging data and measuring retention
df = sec_bc.merge(designs[['barcode', 'radius_hydro', 'num_chains', 'oligo_MW']].rename(columns = {'radius_hydro':'radius'}), on='barcode')

df['Kav'] = df['median_vol_at_max'].apply(peak2Kav, column_dict = calibration_dict['S200'])
df['log10mw'] = df.apply(lambda z: np.log10(z['oligo_MW']), axis=1)
df['root_neg_log_Kav'] = df.apply(lambda z: np.sqrt(-np.log10(z['Kav'])), axis=1)
# [notebook cell 141]

show(df)
# [notebook cell 142]

calibration_metric = 'MW'

x, y, x_line, y_line, CI_upper, CI_lower, fig1, ax1 = bootstrap_CIs(calibration_dict['S200'], cal_metric=calibration_metric, show_plot=False, CI=0.95)
plt.close()
fig, ax = js.plot_elution_ranges_by_class(df, x, y, x_line, y_line, CI_upper, CI_lower, 
                                          color_by = 'num_chains', 
                                          palette = 'colorblind', 
                                          metric=calibration_metric, 
                                          x_range=[4.5,5.3], 
                                          y_range=[0,1],
                                          figsize = (6,3),
                                          legend_title = 'Symmetry')
df[f'within_{calibration_metric}_CI'] = df.apply(withinCI, args=(x_line, CI_upper, CI_lower,calibration_metric), axis=1)
# [notebook cell 143]

calibration_metric = 'radius'

x, y, x_line, y_line, CI_upper, CI_lower, fig1, ax1 = bootstrap_CIs(calibration_dict['S200'], cal_metric=calibration_metric, show_plot=False, CI=0.95)
plt.close()
fig, ax = js.plot_elution_ranges_by_class(df, x, y, x_line, y_line, CI_upper, CI_lower, 
                                          color_by = 'num_chains', 
                                          palette = 'colorblind', 
                                          metric=calibration_metric, 
                                          x_range=[2.5,5], 
                                          y_range=[0,1.2],
                                          figsize = (6,3),
                                          legend_title = 'Symmetry')
df[f'within_{calibration_metric}_CI'] = df.apply(withinCI, args=(x_line, CI_upper, CI_lower,calibration_metric), axis=1)
# [notebook cell 144]

val = dataset['validation_summary']
val_df = df.merge(val, on='design_name')
show(val_df.columns)
# [notebook cell 145]

val_df = val_df[val_df['barcodes_per_design']>=2].drop_duplicates('barcode').reset_index(drop=True)
len(val_df[val_df['individual_sec_peak'] > 0])

val_names = [str(p) for p in paths.find_all(
    'validation/05_UWPR_rolls/s200/SG_validation_chip137/normalized_*.png')]
val_ids = [i.split('_')[-1][:-4] for i in val_names]
val_ids

val_df = val_df[val_df['design_name'].isin(val_ids)].reset_index(drop=True)



val_df['diff'] = np.abs(val_df['mean_vol_at_max'] - val_df['individual_sec_peak'])
val_df['within_1mL'] = val_df['diff'] <= 1

uv = pd.read_csv(paths.find(
    'validation/05_UWPR_rolls/s200/SG_validation_chip137/uv_data.csv'))
uv = uv[(uv['volume'] > 10) & (uv['volume']<20)]
uv_max = uv.loc[uv.groupby(['Description', 'channel'])['amplitude'].transform('max') == uv['amplitude']].reset_index(drop=True)

val_df = val_df.merge(uv_max[['design_name', 'volume']])


regress = scistats.linregress(val_df['median_vol_at_max'], val_df['individual_sec_peak'])

slope = regress[0]
yint = regress[1]
r2 = regress[2]**2

xvals = np.arange(10,20)
yvals1 = np.arange(10,20)*slope + yint
#print(slope, yint, r2)


fig, ax = plt.subplots(figsize = (6,3))
with paper_context():
    sns.scatterplot(ax = ax, data=val_df.rename(columns = {'within_radius_CI':'Predicted elution'}), 
                    x= 'median_vol_at_max', y= 'individual_sec_peak', hue='Predicted elution', s=60)
    ax.set(ylabel = 'Individual SEC peak\nelution volume (mL)', xlabel = 'SEC-MS design median\n peak elution volume (mL)')
    ax.plot(xvals, yvals1, color = '#807c7c', linestyle = '--')
    sns.move_legend(ax, 'upper left', bbox_to_anchor=(1,1))
    plt.tight_layout()
# [notebook cell 146]

save_open_figures('figure_4b')


# --------------------------------------------------------------------------------------
# sfig 8
# --------------------------------------------------------------------------------------

get_barcode_library_stats(load_dataset('rolls'))
# [notebook cell 148]

good_ngs = get_barcode_library_stats(load_dataset('rolls'), stage='ngs')
# [notebook cell 149]

sec, sec_bc = get_barcode_library_stats(load_dataset('rolls'), stage = 'ms')
# [notebook cell 150]

fig, ax = plot_coefficient_of_variation('rolls')
# [notebook cell 151]

save_open_figures('sfig_8')


# --------------------------------------------------------------------------------------
# sfig 9
# --------------------------------------------------------------------------------------

# loading in SEC-MS data
designs = dataset['designs']
radius_df = pd.read_csv(paths.find('design/05_UWPR_rolls/dhr_radii.csv'))
designs = designs.merge(radius_df, on='pdb_file', how='inner')
designs['Oligomer'] = 'C' + designs['num_chains'].astype(str)
designs['oligo_MW'] = designs['num_chains'] * designs['sequence'].apply(get_molecular_weight)

sec, sec_bc =  get_barcode_library_stats(load_dataset('rolls'), stage = 'ms', verbose = False)
# [notebook cell 153]

# merging data and measuring retention
df = sec_bc.merge(designs[['barcode', 'radius_hydro', 'num_chains', 'oligo_MW']].rename(columns = {'radius_hydro':'radius'}), on='barcode')

df['Kav'] = df['median_vol_at_max'].apply(peak2Kav, column_dict = calibration_dict['S200'])
df['log10mw'] = df.apply(lambda z: np.log10(z['oligo_MW']), axis=1)
df['root_neg_log_Kav'] = df.apply(lambda z: np.sqrt(-np.log10(z['Kav'])), axis=1)
# [notebook cell 154]

calibration_metric = 'MW'

x, y, x_line, y_line, CI_upper, CI_lower, fig1, ax1 = bootstrap_CIs(calibration_dict['S200'], cal_metric=calibration_metric, show_plot=False, CI=0.95)
plt.close()
fig, ax = js.plot_elution_ranges_by_class(df, x, y, x_line, y_line, CI_upper, CI_lower, 
                                          color_by = 'num_chains', 
                                          palette = 'colorblind', 
                                          metric=calibration_metric, 
                                          x_range=[4.5,5.3], 
                                          y_range=[0,1],
                                          figsize = (6,3),
                                          legend_title = 'Symmetry')
df[f'within_{calibration_metric}_CI'] = df.apply(withinCI, args=(x_line, CI_upper, CI_lower,calibration_metric), axis=1)
# [notebook cell 155]

calibration_metric = 'radius'

x, y, x_line, y_line, CI_upper, CI_lower, fig1, ax1 = bootstrap_CIs(calibration_dict['S200'], cal_metric=calibration_metric, show_plot=False, CI=0.95)
plt.close()
fig, ax = js.plot_elution_ranges_by_class(df, x, y, x_line, y_line, CI_upper, CI_lower, 
                                          color_by = 'num_chains', 
                                          palette = 'colorblind', 
                                          metric=calibration_metric, 
                                          x_range=[2.5,5], 
                                          y_range=[0,1.2],
                                          figsize = (6,3),
                                          legend_title = 'Symmetry')
df[f'within_{calibration_metric}_CI'] = df.apply(withinCI, args=(x_line, CI_upper, CI_lower,calibration_metric), axis=1)
# [notebook cell 156]

save_open_figures('sfig_9')


# --------------------------------------------------------------------------------------
# sfig 10
# --------------------------------------------------------------------------------------

plot_validation_sec_secms_overlay(dataset, calibration_dict['S200'], channel = 280)
# [notebook cell 158]

save_open_figures('sfig_10')

print_saved(__name__)
