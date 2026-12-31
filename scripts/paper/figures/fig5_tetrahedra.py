"""HE_tetrahedra  – Figure 5 - Figure 5 and Supplementary Figures 12-15.

Exported from MS_barcode_data_processing.ipynb cells 171-208.
The code below is the notebook's, unchanged; only the figure-saving calls and the
cell markers were added. Run it with make_figures.py, or directly:

    MS_BARCODES_DATA=/path/to/unpacked/deposit python -m scripts.paper.figures.fig5_tetrahedra
"""
from scripts.paper.figures._common import *   # noqa: F401,F403

dataset = load_dataset('tetrahedra')
list(dataset)
# [notebook cell 172]

designs = dataset['designs']
designs['parent'] = designs.apply(lambda z: '_'.join(z['design_name_original'].split('_')[:6]), axis=1)

radius_f = str(paths.find(
    'datasets/31_HE_Tetrahedra/0_pdbs_and_fastas/pdbs/T/hydrodynamic_radius.csv'))
radius_df = pd.read_csv(radius_f)
radius_df = radius_df.rename(columns = {'design_name_original': 'parent'})
designs = designs.merge(radius_df[['parent','radius_hydro', 'radius_gyr', 'num_chains']], on='parent', how='left')

designs['exp_aa'] = 'MSG' + designs['assembly'] + 'GSHHHHHH'
designs['promoter_MW'] = designs['exp_aa'].apply(get_molecular_weight)
designs['oligomer_MW'] = designs['promoter_MW'] * designs['num_chains']
show(designs)
# [notebook cell 173]

save_open_figures('he_tetrahedra')


# --------------------------------------------------------------------------------------
# figure 4a – MDS with TM_align of monomer
# --------------------------------------------------------------------------------------

df = pd.read_csv(paths.find('design/31_HE_Tetrahedra/tm_align.csv*'))
# [notebook cell 175]

pdbs = df.pdb1.unique()
#M = np.zeros((351, 351))
# [notebook cell 176]

M = np.zeros((len(df.pdb1.unique()), len(df.pdb1.unique())))
for i, pdb in tqdm(enumerate(pdbs), total=len(pdbs)):
        sel = df[(df['pdb1']==pdb)]['tm_score'].values
#         print(len(sel))
        M[i, -len(sel):] = sel

M = np.array(M)
# M = 1 - (M + M.T) # to symmetrise and DISSIMILARITY

M = 1 - (M + M.T)
np.fill_diagonal(M, 1)

#with paper_context():
    #fig, ax = plt.subplots(figsize=(4,4))
sns.heatmap(M, square=True)#, ax=ax)
# [notebook cell 177]

# Perform Multi-dimensional scaling.
from sklearn import manifold
mds = manifold.MDS(2, max_iter=300, n_init=10, dissimilarity='precomputed', normalized_stress='auto')#, metric=False)
transformed_data = mds.fit_transform(M)
# [notebook cell 178]

out = {'name':pdbs, 'mds_x':transformed_data[:,0], 'mds_y':transformed_data[:,1]}
out_df = pd.DataFrame.from_dict(out)
# [notebook cell 179]

hits = ['230918_T_80AA_0__36_41467_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_7__105_38001_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_9__0_45203_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_8__40_53548_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_9__69_43914_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_1__23_49641_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_9__112_44205_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_7__86_38193_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_7__104_38701_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_1__15_48236_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_2__23_52606_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_7__49_38317_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_8__11_53740_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_2__91_52483_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_6__66_50873_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_8__44_55207_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_7__88_38069_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_1__15_48254_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_4__62_42122_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_1__57_49035_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_6__3_51267_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_7__110_39996_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_3__32_47108_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_7__86_38190_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_1__52_48358_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_4__108_43701_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_2__96_52555_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_6__66_50870_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_7__64_38559_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_8__33_54124_model_4_ptm_seed_0_unrelaxed',
 '230918_T_80AA_0__82_41612_model_4_ptm_seed_0_unrelaxed']

hits = [f"{'_'.join(x.split('_')[:7])}.pdb" for x in hits]
out_df['design_name'] = out_df['name'].str.strip().str.split('/').str[-1].str.split('_model').str[0] + '.pdb'
out_df['is_hit'] = out_df['design_name'].isin(hits)
out_df['is_hit'].value_counts()
# [notebook cell 180]

# Plot.
sorted_df = out_df.copy()
with paper_context():
    fig, ax = plt.subplots(figsize=(5,5))
    plt.axis(False)
    ax.set_aspect('equal')
    sns.scatterplot(ax=ax, x='mds_x', y='mds_y', hue='is_hit', data=sorted_df, alpha=0.5, s=20)      

    plt.legend(title = 'Screened hit', bbox_to_anchor=(1,1))#, fontsize=4)
    ax.set(ylim = (-0.2,0.25))
# [notebook cell 181]

save_open_figures('figure_5a')


# --------------------------------------------------------------------------------------
# figure 4b
# --------------------------------------------------------------------------------------

sec, sec_bc = get_barcode_library_stats(load_dataset('tetrahedra'), stage='ms', verbose = False)
# [notebook cell 183]

sec_bc['elution_volume_mean'] = sec_bc.groupby('design_name')['vol_at_max'].transform('mean')
sec_bc['elution_volume_median'] = sec_bc.groupby('design_name')['vol_at_max'].transform('median')
sec_bc['elution_volume_stdev'] = sec_bc.groupby('design_name')['vol_at_max'].transform('std')
sec_bc['elution_volume_stderr'] = sec_bc.groupby('design_name')['vol_at_max'].transform('sem')
sec_bc['elution_volume_variance'] = sec_bc.groupby('design_name')['vol_at_max'].transform('var')



df = sec_bc[['design_name', 'vol_at_max',     
                 'barcodes_per_design', 'mean_vol_at_max',       
                 'median_vol_at_max', 'std_dev_vol_at_max',                     
                 '%CV', 'elution_volume_mean', 'elution_volume_median', 
                 'elution_volume_stdev',   'elution_volume_stderr', 
                 'elution_volume_variance']].drop_duplicates('design_name').reset_index(drop=True)

df = df.merge(designs[['radius_hydro', 'radius_gyr', 'num_chains',
                      'exp_aa', 'promoter_MW', 'oligomer_MW', 'design_name']].drop_duplicates('design_name'), on='design_name')
df['Kav'] = df.apply(lambda z: peak2Kav(z['elution_volume_median'], calibration_dict['S200_tetrahedra']), axis=1)
df['log10mw'] = np.log10(df['oligomer_MW'])
df['root_neg_log_Kav'] = df.apply(lambda z: np.sqrt(-np.log10(z['Kav'])),axis=1)
df = df.rename(columns = {'radius_hydro':'radius'})
df['symmetry'] = 'T'
# [notebook cell 184]

calibration_dict.keys()
# [notebook cell 185]

calibration_metric = 'MW'

x, y, x_line, y_line, CI_upper, CI_lower, fig, ax = bootstrap_CIs(calibration_dict['S200_tetrahedra'], show_plot=True, cal_metric=calibration_metric)
fig, ax = js.plot_elution_ranges_by_class(df, x, y, x_line, y_line, CI_upper, CI_lower, 
                                          color_by = 'symmetry', 
                                          metric=calibration_metric,
                                          figsize = (4,2.5),
                                          #x_range = (0,20),
                                          #xticks = [10,12.5,15,17.5,20], 
                                          y_range = [0,1])
# [notebook cell 186]

calibration_metric = 'radius'

x, y, x_line, y_line, CI_upper, CI_lower, fig, ax = bootstrap_CIs(calibration_dict['S200_tetrahedra'], show_plot=True, cal_metric=calibration_metric)
fig, ax = js.plot_elution_ranges_by_class(df, x, y, x_line, y_line, CI_upper, CI_lower, 
                                          color_by = 'symmetry', 
                                          metric=calibration_metric,
                                          figsize = (4,2.5),
                                          #x_range = (0,20),
                                          #xticks = [10,12.5,15,17.5,20], 
                                          y_range = [0,1])
# [notebook cell 187]

n = 4
fig, ax = plot_barcode_detection_rate(load_dataset('tetrahedra'), figsize = (n*110*px, n*70*px), fontsize = 4*n)
# [notebook cell 188]

fig, ax = plot_coefficient_of_variation('tetrahedra')
# [notebook cell 189]

save_open_figures('figure_5b')


# --------------------------------------------------------------------------------------
# figure 4c – DLS. See sfig 13 & 14 for SEC-MS and mass photometry, resp.
# --------------------------------------------------------------------------------------

cage_list = ['B11', 'B12', 'C3', 'C11', 'C12','D2', 'D3', 'D4', 'D7', 'D9', 'E2']
cages_dict = dict(zip([f'HE_cages_{x}' for x in range(1,12)], cage_list))

def load_dls_data(f):
    sample_id = pd.read_excel(f).columns[3].split(' ')[3][:-1]
    
    df = pd.read_excel(f, header=3)[['Hydrodynamic Diameter (nm)', 'Amplitude']]
    df = df.rename(columns = {'Hydrodynamic Diameter (nm)': 'diameter (nm)'})
    df['sample'] = sample_id
    
    df['norm_amplitude'] = (df['Amplitude'] - df['Amplitude'].min()) / (df['Amplitude'].max() - df['Amplitude'].min())
        
    return df


stats_file = paths.find(
    'validation/31_HE_Tetrahedra/dls/stats/20240429_HE_cages.uni-2024-04-29T19-03-08.xlsx')
plot_files = [str(q) for q in paths.find_all('validation/31_HE_Tetrahedra/dls/dls_data/*xlsx')]

for i in plot_files:
    if i == plot_files[0]:
        df = load_dls_data(i)
    else:
        df = pd.concat([df, load_dls_data(i)]).reset_index(drop=True)
df['design_name'] = df['sample'].map(cages_dict)
# [notebook cell 191]

stats = pd.read_excel(stats_file)
stats['design_name'] = stats['Sample'].str.split(' ').str[2].str[:-1].map(cages_dict)
# [notebook cell 192]

for i in df.sort_values('design_name')['design_name'].unique():
    diameter = stats[stats['design_name'] == i].reset_index(drop=True).loc[0,'Pk 1 Peak Dia. (nm)']
    pdi = stats[stats['design_name'] == i].reset_index(drop=True).loc[0,'Pk 1 Polydispersity (%)']
    fig, ax = plt.subplots(figsize = (3,2))
    sns.lineplot(ax = ax, data = df[df['design_name'] == i], x='diameter (nm)', y='Amplitude')
    ax.set(xscale = 'log', title = f'{i}\n Hydrodynamic diameter = {diameter} nm', xlim = (0.1, 1E4))
    plt.show()
# [notebook cell 193]

save_open_figures('figure_5c')


# --------------------------------------------------------------------------------------
# sfig 12
# --------------------------------------------------------------------------------------

get_barcode_library_stats(load_dataset('tetrahedra'))
# [notebook cell 195]

good_ngs = get_barcode_library_stats(load_dataset('tetrahedra'), stage='ngs')
# [notebook cell 196]

sec, sec_bc = get_barcode_library_stats(load_dataset('tetrahedra'), stage='ms')
# [notebook cell 197]

fig, ax = plot_coefficient_of_variation('tetrahedra')
# [notebook cell 198]

save_open_figures('sfig_12')


# --------------------------------------------------------------------------------------
# sfig 13
# --------------------------------------------------------------------------------------

plot_validation_sec_secms_overlay(dataset, calibration_dict['S200_tetrahedra'], channel = 230, normalize = False)
# [notebook cell 200]

plot_validation_sec_secms_overlay(dataset, calibration_dict['S200_tetrahedra'], channel = 230, normalize = True)
# [notebook cell 201]

save_open_figures('sfig_13')


# --------------------------------------------------------------------------------------
# sfig 14 – mass photometry data
# --------------------------------------------------------------------------------------

mp = dataset['mass_photometry']
mps = dataset['mass_photometry_summary']
fu_df = pd.read_csv(paths.find(
    'validation/31_HE_Tetrahedra/2024_01_17_HE_cages_followup.csv'))

fu_dict = dict(zip(fu_df.pdb_aa_seq, fu_df['Well Position']))


designs = dataset['designs']
designs['followup_aa'] = 'MSG' + designs.design + 'GSHHHHHH'
designs['fu_well'] = designs.design.map(fu_dict)

designs['cage_MW'] = 12*designs['followup_aa'].apply(get_molecular_weight)
# [notebook cell 203]

expected_dict = mp_summary_to_dict(mps)

for design in mp.design_name.unique():

    plot_df = mp[(mp.design_name == design) & (mp['calibrated_values'] < 500)].reset_index(drop=True)
    try:
        fig, ax = plot_mass_photometry_data(plot_df, 
                                            n_bins = 50,#len(plot_df)//50, 
                                            plot = True, 
                                            expected = np.concatenate(expected_dict[design], 
                                                                      axis=None),
                                            figsize = (3,2))
        theor_mw = round(designs[designs.fu_well == design]['cage_MW'].values[0]/1000)
        ax.set(title = f'{design}\ntheoretical mass – {theor_mw} kDa')
        plt.show()
    except:
        print(f'could not plot {design}')
# [notebook cell 204]

save_open_figures('sfig_14')


# --------------------------------------------------------------------------------------
# sfig15 – DLS
# --------------------------------------------------------------------------------------

cage_list = ['B11', 'B12', 'C3', 'C11', 'C12','D2', 'D3', 'D4', 'D7', 'D9', 'E2']
cages_dict = dict(zip([f'HE_cages_{x}' for x in range(1,12)], cage_list))

def load_dls_data(f):
    sample_id = pd.read_excel(f).columns[3].split(' ')[3][:-1]
    
    df = pd.read_excel(f, header=3)[['Hydrodynamic Diameter (nm)', 'Amplitude']]
    df = df.rename(columns = {'Hydrodynamic Diameter (nm)': 'diameter (nm)'})
    df['sample'] = sample_id
    
    df['norm_amplitude'] = (df['Amplitude'] - df['Amplitude'].min()) / (df['Amplitude'].max() - df['Amplitude'].min())
        
    return df


stats_file = paths.find(
    'validation/31_HE_Tetrahedra/dls/stats/20240429_HE_cages.uni-2024-04-29T19-03-08.xlsx')
plot_files = [str(q) for q in paths.find_all('validation/31_HE_Tetrahedra/dls/dls_data/*xlsx')]

for i in plot_files:
    if i == plot_files[0]:
        df = load_dls_data(i)
    else:
        df = pd.concat([df, load_dls_data(i)]).reset_index(drop=True)
df['design_name'] = df['sample'].map(cages_dict)
# [notebook cell 206]

stats = pd.read_excel(stats_file)
stats['design_name'] = stats['Sample'].str.split(' ').str[2].str[:-1].map(cages_dict)
# [notebook cell 207]

for i in df.sort_values('design_name')['design_name'].unique():
    diameter = stats[stats['design_name'] == i].reset_index(drop=True).loc[0,'Pk 1 Peak Dia. (nm)']
    pdi = stats[stats['design_name'] == i].reset_index(drop=True).loc[0,'Pk 1 Polydispersity (%)']
    fig, ax = plt.subplots(figsize = (3,2))
    sns.lineplot(ax = ax, data = df[df['design_name'] == i], x='diameter (nm)', y='Amplitude')
    ax.set(xscale = 'log', title = f'{i}\n Hydrodynamic diameter = {diameter} nm', xlim = (0.1, 1E4))
    plt.show()
# [notebook cell 208]

save_open_figures('sfig_15')

print_saved(__name__)
