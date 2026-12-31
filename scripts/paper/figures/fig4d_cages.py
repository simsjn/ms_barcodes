"""Christian's Cages  – Figure 4d - Figure 4d and Supplementary Figure 11.

Exported from MS_barcode_data_processing.ipynb cells 159-170.
The code below is the notebook's, unchanged; only the figure-saving calls and the
cell markers were added. Run it with make_figures.py, or directly:

    MS_BARCODES_DATA=/path/to/unpacked/deposit python -m scripts.paper.figures.fig4d_cages
"""
from scripts.paper.figures._common import *   # noqa: F401,F403

dataset = load_dataset('cages')
list(dataset)
# [notebook cell 160]

save_open_figures('christian_s_cages')


# --------------------------------------------------------------------------------------
# sfig 11
# --------------------------------------------------------------------------------------

plot_validation_sec_secms_overlay(dataset, calibration_dict['S6'])
# [notebook cell 162]

get_barcode_library_stats(load_dataset('cages'))
# [notebook cell 163]

good_ngs = get_barcode_library_stats(load_dataset('cages'), stage='ngs')
# [notebook cell 164]

sec, sec_bc = get_barcode_library_stats(load_dataset('cages'), stage = 'ms')
# [notebook cell 165]

fig, ax = plot_coefficient_of_variation('cages')
# [notebook cell 166]

df = sec_bc.copy()
designs = dataset['designs'].copy()
designs['protomer_MW'] = designs['full_sequence'].apply(get_molecular_weight)
designs['cage_MW'] = designs['n_chains'] * designs['protomer_MW']
if 'protomer_MW' not in df.columns:
    df = df.merge(designs[['barcode', 'protomer_MW', 'cage_MW', 'rad_hydro']], on='barcode')
df['peak_center'] = df['median_vol_at_max'] + 0.25
df['log10mw'] = np.log10(df['cage_MW'])
df['Kav'] = df.apply(lambda z: peak2Kav(z['peak_center'], column_dict = calibration_dict['S75']), axis=1)
df['root_neg_log_Kav'] = df.apply(lambda z: np.sqrt(-np.log(z['Kav'])),axis=1)
if 'rad_hydro' in df.columns:
    df = df.rename(columns = {'rad_hydro':'radius'})
    
df['n_chains'] = 60
# [notebook cell 167]

show(df)
# [notebook cell 168]

calibration_metric = 'MW'

x, y, x_line, y_line, CI_upper, CI_lower, fig, ax = bootstrap_CIs(calibration_dict['S6'], show_plot=True, cal_metric=calibration_metric)
fig, ax = js.plot_elution_ranges_by_class(df, x, y, x_line, y_line, CI_upper, CI_lower, 
                                          color_by = 'n_chains', 
                                          metric=calibration_metric,
                                          figsize = (4,2.5),
                                          #x_range = (0,20),
                                          #xticks = [10,12.5,15,17.5,20], 
                                          y_range = [0,1.7])
# [notebook cell 169]

calibration_metric = 'radius'

x, y, x_line, y_line, CI_upper, CI_lower, fig, ax = bootstrap_CIs(calibration_dict['S6'], show_plot=True, cal_metric=calibration_metric)
fig, ax = js.plot_elution_ranges_by_class(df, x, y, x_line, y_line, CI_upper, CI_lower, 
                                          color_by = 'n_chains', 
                                          metric=calibration_metric,
                                          figsize = (4,2.5),
                                          #x_range = (0,20),
                                          xticks = [10,12.5,15,17.5,20], 
                                          y_range = [0,1.4])
# [notebook cell 170]

save_open_figures('sfig_11')

print_saved(__name__)
