"""6MRR – Figure 1 - Figure 1 and Supplementary Figure 1.

Exported from MS_barcode_data_processing.ipynb cells 11-33.
The code below is the notebook's, unchanged; only the figure-saving calls and the
cell markers were added. Run it with make_figures.py, or directly:

    MS_BARCODES_DATA=/path/to/unpacked/deposit python -m scripts.paper.figures.fig1_6mrr
"""
from scripts.paper.figures._common import *   # noqa: F401,F403

save_open_figures('6mrr')


# --------------------------------------------------------------------------------------
# fig 1b
# --------------------------------------------------------------------------------------

def plot_barcode_2d_space(barcode_set = 'v1'):
    assert barcode_set in ['v1', 'v2'], 'barcode set needs to be either "v1" or "v2"'
    if barcode_set == 'v1':
        barcodes = pd.read_csv(paths.find('datasets/barcode_libraries/v1_barcodes.csv'))
    else:
        barcodes = pd.read_csv(paths.find('datasets/barcode_libraries/v2_barcodes.csv'))
    g = sns.jointplot(height = 3, ratio = 5, data = barcodes.rename(columns = {'mz': 'barcode MS1 m/z', 
                                                    'iRT' : 'Integrated retention time, iRT'}), x='barcode MS1 m/z', y='Integrated retention time, iRT', alpha = 0.8, palette='colorblind', color=sns.color_palette("colorblind")[int(barcode_set[-1])-1], kind='hex')
    return g
# [notebook cell 13]

g = plot_barcode_2d_space('v1')
# [notebook cell 14]

g = plot_barcode_2d_space('v2')
# [notebook cell 15]

save_open_figures('fig_1b')


# --------------------------------------------------------------------------------------
# fig 1c
# --------------------------------------------------------------------------------------

def plot_absolute_iRT_error(file, run = 'MS_1468'):

    df = process_DIA(file)
    df = df[df['sample'] == run].reset_index(drop=True)
    df['iRT_error'] = abs(df.iRT - df.predicted_iRT)
    df = df.sort_values('iRT_error').reset_index(drop=True)
    df['proportion'] = df['iRT_error'].cumsum()/df['iRT_error'].sum()
    
    downsample_factor = 1
    grey_color = '#c7c7c7'
    
    vline = df[df['proportion']> 0.95]['iRT_error'].values[0]
    fig, ax = plt.subplots(figsize = (2.5,2))
    with paper_context():
        sns.lineplot(ax =ax, data=df[df.index % downsample_factor == 0], x='iRT_error', y='proportion')
        ax.axhline( 0.95, linestyle = '--', color = grey_color)
        ax.axvline( vline, linestyle = '--', color = grey_color)
        ax.set(xlabel = 'Absolute iRT prediction error', ylabel = 'Proportion')
    
    return fig, ax
# [notebook cell 17]

f = paths.find('datasets/30_ms_barcoding_optimization/05_new_codes_DIA/report.tsv')
fig, ax = plot_absolute_iRT_error(f, 'MS_1435')
# [notebook cell 18]

save_open_figures('fig_1c')


# --------------------------------------------------------------------------------------
# fig 1d
# --------------------------------------------------------------------------------------

fig,ax  = plot_optimization(load_dataset('opt'))
# [notebook cell 20]

save_open_figures('fig_1d')


# --------------------------------------------------------------------------------------
# fig 1e
# --------------------------------------------------------------------------------------

def get_all_purity_df(omit = []):
    dataset_names = [x for x in ['barrel', 'hall75', 'roll', 'cages', 'tetrahedra'] if x not in omit]
    
    for dataset_name in dataset_names:
        if dataset_name == dataset_names[0]:
            purity = load_dataset(dataset_name)['purity'].copy()
            purity['dataset'] = dataset_name
            if dataset_name == 'roll':
                purity['sample'] = 'pTL13.' + purity['sample'].str.split('.').str[-1]
            elif dataset_name == 'cages':
                purity['sample'] = 'CR_cages'
                
        
        else:                
            new_purity = load_dataset(dataset_name)['purity'].copy()
            new_purity['dataset'] = dataset_name
            if dataset_name == 'roll':
                new_purity['sample'] = 'pTL13.' + new_purity['sample'].str.split('.').str[-1]
            elif dataset_name == 'cages':
                new_purity['sample'] = 'CR_cages'
                
            purity = pd.concat([purity, new_purity]).reset_index(drop=True)
        print(f'loaded {dataset_name}')
    
    return purity
# [notebook cell 22]

def plot_purity(purity, log_y = True):

    
    if log_y == True:
        fig, ax = plt.subplots(nrows =2, ncols = 2, sharex=True, sharey = True, figsize = (6,3))

        plt.yscale('log')
        plt.yticks([10,100,1000, 10000])
    else:
        fig, ax = plt.subplots(nrows =2, ncols = 2, sharex=True, sharey = False, figsize = (6,3))    
    
    positions = [[0,0], [1,0], [0,1], [1,1]]
    with paper_context():
        for idx, dataset in enumerate(purity.dataset.unique()):
            plt.tick_params(which='minor', left=False)
            plot_df = purity[purity.dataset == dataset].reset_index(drop=True)
            each_ax = ax[positions[idx]]
    
            col = 0 if idx < 2 else 1
            row = 0 if idx % 2 == 0 else 1
            color = sns.color_palette('colorblind')[idx]
    
            sns.histplot(ax = ax[row, col], data=plot_df, x='purity', binwidth = 0.05, color = color)
            ax[col, row].tick_params(which='minor', left=False)
            ax[col, row].set_title(dataset, fontsize = 10)
            
            #plt.tight_layout()
    fig.text(0.5, -0.1, 'Barcode purity', ha='center', fontsize = 12)
    return fig, ax
# [notebook cell 23]

purity = get_all_purity_df()
purity['dataset'] = purity['dataset'].map({'barrel': "Beta barrels", 'roll': "Helical Oligomers", 'hall75':"Hallucinated Oligomers", 'cages':'I3 cages', 'tetrahedra' : 'Tetrahedra'})

for sample in purity['sample'].unique():
    print(sample)
    tmp = purity[purity['sample'] == sample].reset_index(drop=True)
    print(tmp.loc[0,'dataset'])
    print(len(tmp[tmp['purity'] == 1]) / len(tmp))
    print()    


keep_list = ['pTL32.1_expression', 'pTL12.37', 'pTL13.37', 'HE_Tetrahedra']#, 'CR_cages']
purity = purity[purity['sample'].isin(keep_list)].reset_index(drop=True)
# [notebook cell 24]

fig, ax = plot_purity(purity)
# [notebook cell 25]

fig, ax = plot_purity(purity, log_y=False)
# [notebook cell 26]

save_open_figures('fig_1e')


# --------------------------------------------------------------------------------------
# sfig 1
# --------------------------------------------------------------------------------------

dataset = load_dataset('opt')
# [notebook cell 28]

dataset_mapping_dict = {
    '01_muGFP_DDA' : 'v1_DDA',
 '02_muGFP_DIA' : 'v1_DIA', 
 '03_gblock_muGFP_DIA': 'v1_DIA', #replicate
 '04_gblock_muGFP_DIA_1_9micron_silica' : 'v1_DIA_1.9µm',
 '05_new_codes_DIA' : 'v2_DIA_1.9µm'
}

def plot_detection_rate_by_residue(optimization_dataset_name):
    designs, ms_data  = dataset[optimization_dataset_name]
    designs['acidic_count'] = designs['barcode'].str.count('E') + designs['barcode'].str.count('D')
    designs['detected'] = designs['barcode'].isin(ms_data['barcode'].tolist()).astype(int)
    designs['detection_rate'] = designs.groupby('acidic_count')['detected'].transform('sum') /designs.groupby('acidic_count')['detected'].transform(len)
    detection_rate = designs.drop_duplicates('acidic_count')[['acidic_count', 'detection_rate']]
    
    #with paper_context():
    fig, ax = plt.subplots(figsize = (3,2))
    with paper_context():
        sns.scatterplot(ax = ax, data=detection_rate, x='acidic_count', y='detection_rate', s=20)
        ax.set(ylabel = 'Detection rate', 
               xlabel = '# acidic residues in barcode', 
               xticks = range(0,9,2),
               ylim = (0,1), 
               title = f'{dataset_mapping_dict[optimization_dataset_name]}')
    return fig, ax



def plot_detection_rate_by_residue_dissertation(optimization_dataset_name):
    designs, ms_data  = dataset[optimization_dataset_name]
    designs['acidic_count'] = designs['barcode'].str.count('E') + designs['barcode'].str.count('D')
    designs['detected'] = designs['barcode'].isin(ms_data['barcode'].tolist()).astype(int)
    designs['detection_rate'] = designs.groupby('acidic_count')['detected'].transform('sum') /designs.groupby('acidic_count')['detected'].transform(len)
    detection_rate = designs.drop_duplicates('acidic_count')[['acidic_count', 'detection_rate']]
    
    #with paper_context():
    fig, ax = plt.subplots(figsize = (3,2))
    #with paper_context():
    sns.scatterplot(ax = ax, data=detection_rate, x='acidic_count', y='detection_rate', s=20)
    ax.set(xticks = range(0,9,2),
           ylim = (0,1), 
           title = f'{dataset_mapping_dict[optimization_dataset_name]}')
    
    
    plt.xlabel('# acidic residues in barcode', **csfont, font='Lora')
    plt.ylabel('Detection rate', **csfont, font='Lora')

    if ylim != None:
        ax.set(ylim = ylim)


    
    dissertation_white = '#efefef'
    #ax.set_xticks(min)
    ax.minorticks_off()
    
    ax.spines['bottom'].set_color(dissertation_white)
    ax.spines['left'].set_color(dissertation_white)
    ax.tick_params(axis='x', colors=dissertation_white)
    ax.tick_params(axis='y', colors=dissertation_white)
    ax.yaxis.label.set_color(dissertation_white)
    ax.xaxis.label.set_color(dissertation_white)
    ax.title.set_color(dissertation_white)
        
        
    return fig, ax
# [notebook cell 29]

for idx, data in enumerate([x for x in list(dataset) if '03_gblock_muGFP_DIA' not in x]):
    fig, ax = plot_detection_rate_by_residue(data)
    name = dataset_mapping_dict[data]
# [notebook cell 30]

save_open_figures('sfig_1')


# --------------------------------------------------------------------------------------
# comparison of stokes radius calculation (HullRadV9) vs empiric stokes radius
# --------------------------------------------------------------------------------------

def plot_validation_of_radius_calculation():
    fig, ax = plt.subplots(figsize = (3,3))
    with paper_context():
        pdb_dir = f"{paths.find('validation/sec_standards')}/"
        # Each standard is matched to its published radius by name. Sorting the two
        # lists independently, as this did before, pairs them by rank instead, which is
        # only right while the calculated radii happen to rank the eight standards the
        # same way the empirical ones do.
        pairs = []
        for i in sorted(glob.glob(f'{pdb_dir}*pdb')):
            stem = i.split('/')[-1]
            match = [k for k in SEC_STANDARD_RADII_NM if k.lower() in stem.lower()]
            if len(match) != 1:
                raise ValueError(f'cannot identify the SEC standard in {stem!r}: {match}')
            calculated = get_radius(i)[0]/10
            print(f"{stem.split('.')[0]} : {calculated}")
            pairs.append((SEC_STANDARD_RADII_NM[match[0]], calculated))
        pairs.sort()
        x_vals = [empirical for empirical, _ in pairs]
        y_vals = [calculated for _, calculated in pairs]
        regression = scistats.linregress(x_vals, y_vals)
        #with paper_context():
        x_reg = np.arange(1,9.05, 0.05)
        y_reg = x_reg*regression[0] + regression[1]
        sns.scatterplot(ax = ax, x=x_vals, y=y_vals, s=20)
        sns.lineplot(ax = ax, x=x_reg, y=y_reg, color = '#5e5e5e', linewidth = 1, linestyle = '--')
        ax.set(title = f'Calculated vs empiric hydrodynamic radius \n $r^2$ = {np.around(regression[2]**2, 2)}\n slope = {np.around(regression[0], 2)}\n intercept = {np.around(regression[1], 2)}',
               xlabel = 'Empiric stokes radius (nm)',
               ylabel = 'Calculated stokes radius (nm)')
    return fig, ax
# [notebook cell 32]

fig, ax = plot_validation_of_radius_calculation()
# [notebook cell 33]

save_open_figures('stokes_radius_hullrad_vs_empirical')

print_saved(__name__)
