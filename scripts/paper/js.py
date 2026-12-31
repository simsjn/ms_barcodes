import os, sys, glob
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from ..interactive import *
from ..get_hydrodynamic_radius import *
from scipy import stats
import pdbreader
from pylab import *
from scipy.optimize import curve_fit


sns.set_theme(context='paper',
              palette='colorblind',
              style='ticks',
              rc={'axes.spines.right':False, 'axes.spines.top':False})

from .common import *
from . import paths

def plot_barcode_2d_space(save = False):
    barcodes = pd.read_csv(paths.REPO_ROOT
                           / 'barcode_libraries/barcoded_vectors'
                           / 'C_terminal_barcode_library.csv')
    with paper_context():
        g = sns.jointplot(height = 4, ratio = 5, data = barcodes.rename(columns = {'mz': 'barcode MS1 m/z', 
                                                        'iRT' : 'Integrated retention time, iRT'}), x='barcode MS1 m/z', y='Integrated retention time, iRT', alpha = 0.8, palette='colorblind', kind='hex')
        if save == True:
            g.savefig(paths.figure_path('fig1/1b_barcode_mz_iRT_space.svg'))



calibration_dict = {
    'S75' : {
        'column_vol' : 24,
        'dead_vol' : 8.446281433105469,
        'Kav' : [0.09539479, 0.13600265, 0.24925012, 0.37546372, 0.53617663],
        'log10mw' : [4.87506126, 4.63346846, 4.462398, 4.13672057, 3.81291336], #Conalbumin, Ovalbumin, Carbonic anhydrase, Ribonuclease A, Aprotinin
        'stokes_radius' : [3.64, 2.8, 2.01, 1.75, 1.35], #https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8410290/
        'offset_slope': -0.42894168892865114,
        'offset_intercept': - 2.158986129097113,
        'plt_x_range_MW': [3.7, 5],
        'plt_x_range_radius': [1, 4]},
    
    
    'S200' : {
        'column_vol' : 24,
        'dead_vol' : 9.202339172363281,
        'Kav' : [0.029578196619690945, 0.12657503299444656, 0.2799186439877326, 0.3691346554383894, 0.4130282698508954],
        'log10mw' : [5.825426117767823, 5.643452676486188, 5.198657086954422, 4.8750612633917, 4.633468455579586], #Thyroglobulin, Ferritin, Aldolase, Conalbumin, Ovalbumin
        'stokes_radius' : [8.6, 6.1, 4.8, 3.64, 2.8], #https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8410290/
        'offset_slope': -0.3199755879087349,
        'offset_intercept': - 1.9187873556892545,
        'plt_x_range_MW': [3.5, 6.5],
        'plt_x_range_radius': [0.5, 9]},

    'S6' : {
        'column_vol' : 24,
        'dead_vol' : 9.233241840817923,
        'Kav' : [0.32462704084360744, 0.5410449927606503, 0.6082091847349049, 0.6902987527034385, 0.8208957926533781],
        'log10mw' : [5.825426117767823, 5.643452676486188, 5.198657086954422, 4.8750612633917, 4.643452676486188], # 'thyroglobulin', 'ferritin', 'aldolase', 'conalbumin', 'ovalbumin'
        'stokes_radius' : [8.5, 6.1, 4.81, 3.64, 3.05], #https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8410290/
        'offset_slope': -0.3199755879087349,
        'offset_intercept': - 1.9187873556892545,
        'plt_x_range_MW': [3.5, 6.5],
        'plt_x_range_radius': [0.5, 20]},

    'S200_tetrahedra' : {
        'column_vol' : 24,
        'dead_vol' : 10.342737933194336, #new
        'Kav' : [0.19713968198512047, 0.4824731341698593, 0.652248541982425, 0.7278605618200156],
        'log10mw' : [5.643452676486188, 4.8750612633917, 4.462398, 4.13672057], # Ferritin, Conalbumin, Carbonic anhydrase, Ribonuclease A
        'stokes_radius' : [6.1, 3.64, 1.75, 1.35], #https://www.ncbi.nlm.nih.gov/pmc/articles/PMC8410290/
        'offset_slope': -0.3199755879087349,
        'offset_intercept': - 1.9187873556892545,
        'plt_x_range_MW': [4, 6.5],
        'plt_x_range_radius': [1, 7]}
        
}
    

def peak2Kav(elution_vol, column_dict):
    return (elution_vol - column_dict['dead_vol']) / (column_dict['column_vol'] - column_dict['dead_vol'])

def Vel2MW(elution_vol, column_dict):
    return 10**((((elution_vol - column_dict['dead_vol'])/(column_dict['column_vol'] - column_dict['dead_vol'])) + column_dict['offset_intercept'])/column_dict['offset_slope'])


def bootstrap_CIs(column_calibration_dict, cal_metric = 'MW', show_plot=True, x_range=None, CI=0.95):
    assert cal_metric in ['MW', 'radius'], 'either pick MW or radius for generation of your calibration curve'

    fig, ax = plt.subplots(figsize = (3,3))

    CI_val = 1-(1-CI)/2
    # written by Basile Wicky, PhD
    # CI -- from https://newbedev.com/show-confidence-limits-and-prediction-limits-in-scatter-plot
    if cal_metric == 'MW':
        log10mw = column_calibration_dict['log10mw']
        Kav = column_calibration_dict['Kav']
        
        x = np.array(log10mw)
        y = np.array(Kav)
        
        slope, intercept = np.polyfit(x, y, 1)  # linear model adjustment
        
        y_model = np.polyval([slope, intercept], x)   # modeling...
        
        x_mean = np.mean(x)
        y_mean = np.mean(y)
        n = x.size                        # number of samples
        m = 2                             # number of parameters
        dof = n - m                       # degrees of freedom
        t = stats.t.ppf(CI_val, dof)       # Students statistic of interval confidence
        
        residual = y - y_model
        
        std_error = (np.sum(residual**2) / dof)**.5   # Standard deviation of the error
        
        # to plot the adjusted model
        if x_range == None:
            x_line = np.linspace(column_calibration_dict['plt_x_range_MW'][0],column_calibration_dict['plt_x_range_MW'][1], 1000)
        else:
            x_line = np.linspace(x_range[0],x_range[1], 1000)
        y_line = np.polyval([slope, intercept], x_line)
        
        # confidence interval
        ci = t * std_error * (1/n + (x_line - x_mean)**2 / np.sum((x - x_mean)**2))**.5
        
        if show_plot == True:
            #with paper_context():
            plt.plot(x, y, 'o', color = 'grey')
            plt.plot(x_line, y_line, color = 'grey')
            plt.fill_between(x_line, y_line + ci, y_line - ci, color = 'grey', alpha=0.2, label = '95% confidence interval')
            plt.title('Calibration curve for globular MW standards')
            plt.xlabel('$log_{10}$ (MW / Da)')
            plt.ylabel('Normalized Retention')
            plt.show()
        
        upper = y_line + ci
        lower = y_line - ci
        
        return x, y, x_line, y_line, upper, lower, fig, ax
    
    else:
        #√ (-log K av) vs Stokes radius (RSt).
        radius = column_calibration_dict['stokes_radius']
        Kav = np.array(column_calibration_dict['Kav'])
        root_neg_log_Kav = np.sqrt(-np.log10(Kav))
        
        x = np.array(radius)
        y = root_neg_log_Kav
        
        slope, intercept = np.polyfit(x, y, 1)  # linear model adjustment
        
        y_model = np.polyval([slope, intercept], x)   # modeling...
        
        x_mean = np.mean(x)
        y_mean = np.mean(y)
        n = x.size                        # number of samples
        m = 2                             # number of parameters
        dof = n - m                       # degrees of freedom
        t = stats.t.ppf(CI_val, dof)       # Students statistic of interval confidence
        
        residual = y - y_model
        
        std_error = (np.sum(residual**2) / dof)**.5   # Standard deviation of the error
        
        # to plot the adjusted model
        if x_range == None:
            x_line = np.linspace(column_calibration_dict['plt_x_range_radius'][0],column_calibration_dict['plt_x_range_radius'][1], 1000)
        else:
            x_line = np.linspace(x_range[0],x_range[1], 1000)
        y_line = np.polyval([slope, intercept], x_line)
        
        # confidence interval
        ci = t * std_error * (1/n + (x_line - x_mean)**2 / np.sum((x - x_mean)**2))**.5
        
        if show_plot == True:
            #with paper_context():
            plt.plot(x, y, 'o', color = 'grey')
            plt.plot(x_line, y_line, color = 'grey')
            plt.fill_between(x_line, y_line + ci, y_line - ci, color = 'grey', alpha=0.2, label = '95% confidence interval')
            plt.title('Calibration curve for globular standards')
            plt.xlabel('Hydrodynamic radius (nm)')
            plt.ylabel('Corrected Retention')
            plt.show()
        
        upper = y_line + ci
        lower = y_line - ci
        
        return x, y, x_line, y_line, upper, lower, fig, ax        


def withinCI(row, x_line, upper, lower, metric='MW'): 
    # to apply to rows
    # Written by Basile Wicky, PhD and modified by JNS to include radius
    assert metric in ['MW', 'radius'], 'either pick MW or radius for generation of your calibration curve'
    
    if metric == 'MW':
        size = row['log10mw']
        Kav = row['Kav']

    else:
        size = row['radius']
        Kav = row['root_neg_log_Kav']

    closest = np.argmin(np.abs(x_line - size))
    up = upper[closest]
    low = lower[closest]
    if Kav <= up and Kav >= low:
        is_within = True
    else:
        is_within = False
    return is_within



def plot_elution_ranges_by_class(df, x, y, x_line, y_line, upper, lower, color_by = 'Oligomer', palette = 'colorblind', metric='MW', x_range=None, y_range=None, save_path = None, figsize = None, legend_title = None, xticks = None):
    #written by Basile Wicky
    #with paper_context():
    if figsize == None:
        figsize = (6,3)
    fig, ax = plt.subplots(ncols=2, sharey=True, figsize=figsize, gridspec_kw={'width_ratios': [3, 1]})
    with paper_context():
        # Calibration curve and CI
        ax[0].scatter(x, y, edgecolor='grey', linewidth=1, color='None', alpha=1)
        ax[0].plot(x_line, y_line, color='grey', linewidth=1)
        ax[0].fill_between(x_line, upper, lower, color='grey', alpha=0.2, edgecolor=None)

        # Plot individual observations
        if metric == 'MW':
            sns.scatterplot(data = df, x='log10mw', y='Kav', hue=color_by,
                           zorder=10, edgecolor='k', linewidth=1, alpha=0.05, ax=ax[0], palette=palette)
            # Plot marginal distributions by symmetry
            sns.kdeplot(y=df.Kav, hue=color_by, data=df, ax=ax[1], 
                         legend=False, common_norm=False, palette=palette)
            if y_range != None:
                ax[0].set_ylim(y_range)
            else:
                ax[0].set_ylim([-0.1, 0.7])
            if x_range != None:
                ax[0].set_xlim(x_range)
            ax[0].set_xlabel('$log_{10}$ (MW / Da)')
            ax[0].set_ylabel('Normalized Retention')
            if xticks != None:
                ax[0].set_xticks(xticks)
        else:
            sns.scatterplot(data = df, x='radius', y='root_neg_log_Kav', hue=color_by,
                           zorder=10, edgecolor='k', linewidth=1, alpha=0.05, ax=ax[0], palette=palette)
            # Plot marginal distributions by symmetry
            sns.kdeplot(y=df.root_neg_log_Kav, hue=color_by, data=df, ax=ax[1], 
                         legend=False, common_norm=False, palette=palette)
            if y_range != None:
                ax[0].set_ylim(y_range)
            else:
                ax[0].set_ylim([0, 2.3])
            if x_range != None:
                ax[0].set_xlim(x_range)
            ax[0].set_xlabel('radius (nm)')
            ax[0].set_ylabel('Corrected Retention')            

        # Get the legend handles
        handles, labels, = ax[0].get_legend_handles_labels()

        # Iterate through the handles and call `set_edgecolor` on each
        for ha in handles:
            #ha.set_edgecolor("k")
            ha.set_markeredgecolor('k')
            ha.set_linewidth(1)
            ha.set_alpha(1)

        # Use `ax.legend` to set the modified handles and labels
        ax[0].get_legend().remove()
        #ax[0].legend().remove()
        if legend_title == None:
            legend_title = color_by

        ax[1].legend(
            handles, 
            labels,
            title = legend_title,
            bbox_to_anchor=(1,1)
        )

        sns.despine()
        plt.tight_layout()
        #plt.savefig('correlation_sec.png', dpi=300)
        if save_path != None:
            plt.savefig(save_path)
        plt.show()
        return fig, ax

        
def find_max_idx(array, val):
    count = 0
    while val > array[count]:
        count += 1
    return count 

def plot_elution_density(df, color_by = 'Oligomer', palette = 'colorblind', show_monomer=False, metric='MW'):
    #with paper_context():
    fig, ax = plt.subplots(figsize = (3,2))
    if metric == 'MW':
        sns.kdeplot(ax = ax, x=df.Kav, hue=color_by, data=df, #ax=ax[1], 
                     legend=True, common_norm=False, palette = palette)
        sns.move_legend(ax, "upper left", bbox_to_anchor=(1, 1))
        ax.set(xlabel = "Normalized Retention", ylim=(0,7))

        if show_monomer == True:
            min_logmw = df['log10mw'].min()
            min_kav_idx = find_max_idx(x_line, min_logmw)
            lower_limit = lower[min_kav_idx]
            lower_limit

            max_logmw = df['log10mw'].max()
            max_kav_idx = find_max_idx(x_line, max_logmw)
            upper_limit = upper[max_kav_idx]
            upper_limit

            ax.axvline(x=lower_limit, color ='grey', alpha=0.2)
            ax.axvline(x=upper_limit, color ='grey', alpha=0.2)
            ax.fill_between(np.linspace(lower_limit, upper_limit, num=1000), 8, 0, color='grey', alpha=0.2, edgecolor=None)
    else:
        sns.kdeplot(ax = ax, x=df.root_neg_log_Kav, hue=color_by, data=df, #ax=ax[1], 
                     legend=True, common_norm=False, palette = palette)
        sns.move_legend(ax, "upper left", bbox_to_anchor=(1, 1))
        ax.set(xlabel = "Normalized Retention", ylim=(0,7))

        if show_monomer == True:
            min_logmw = df['radius'].min()
            min_kav_idx = find_max_idx(x_line, min_logmw)
            lower_limit = lower[min_kav_idx]
            lower_limit

            max_logmw = df['radius'].max()
            max_kav_idx = find_max_idx(x_line, max_logmw)
            upper_limit = upper[max_kav_idx]
            upper_limit

            ax.axvline(x=lower_limit, color ='grey', alpha=0.2)
            ax.axvline(x=upper_limit, color ='grey', alpha=0.2)
            ax.fill_between(np.linspace(lower_limit, upper_limit, num=1000), 8, 0, color='grey', alpha=0.2, edgecolor=None)

    return fig, ax



#: Empirical Stokes radii of the gel-filtration standards, in nm, keyed by a distinctive piece
#: of each deposited PDB filename. Paired by identity rather than by rank: the previous version
#: sorted the computed and empirical radii independently, which silently mispairs two standards
#: whenever a computed radius puts them out of order.
SEC_STANDARD_RADII_NM = {
    'Thryoglobulin': 8.6,     # 7B75, 669 kDa
    'ferritin': 6.1,          # 3RGD, 440 kDa
    'Aldolase': 4.8,          # 7VDC, 158 kDa
    'Conalbulmin': 3.64,      # 1AIV, 75 kDa
    'Ovalbumin': 2.8,         # 1UHG, 44 kDa
    'CarbonicAnhydrase': 2.01,  # 1KOP, 29 kDa
    'RNAseA': 1.75,           # 1FS3, 13.7 kDa
    'Aprotinin': 1.35,        # 3LDJ, 6.5 kDa
}


def plot_standards(pdb_dir=None):
    if pdb_dir is None:
        # The eight SEC calibration standards, deposited as PDB models alongside the
        # calibration measurements. The trailing separator is what the glob below expects.
        pdb_dir = f"{paths.find('validation/sec_standards')}/"
    test_files = sorted(glob.glob(f'{pdb_dir}*pdb'))

    pairs = []
    for i in test_files:
        stem = i.split('/')[-1]
        matches = [k for k in SEC_STANDARD_RADII_NM if k.lower() in stem.lower()]
        if len(matches) != 1:
            raise ValueError(
                f'cannot identify the SEC standard in {stem!r}: matched {matches}. '
                f'Expected exactly one of {sorted(SEC_STANDARD_RADII_NM)}.')
        computed = get_radius(i)[0] / 10
        pairs.append((SEC_STANDARD_RADII_NM[matches[0]], computed, stem))
        print(f"{stem.split('.')[0]} : {computed}")

    missing_std = set(SEC_STANDARD_RADII_NM) - {
        k for k in SEC_STANDARD_RADII_NM
        for _, _, stem in pairs if k.lower() in stem.lower()}
    if missing_std:
        raise ValueError(
            f'no PDB model found for SEC standard(s) {sorted(missing_std)} in {pdb_dir}; '
            'the calibration needs all eight.')

    pairs.sort()
    x_vals = [empirical for empirical, _, _ in pairs]
    y_vals = [computed for _, computed, _ in pairs]

    regression = stats.linregress(x_vals, y_vals)

    with paper_context():
        fig, ax = plt.subplots(figsize = (4,4))
        sns.scatterplot(ax = ax, x=x_vals, y=y_vals)
        ax.set(title = f'Calculated hydrodynamic radius vs empiric stoke radius\n $r^2$ = {np.around(regression[2]**2, 2)}\n slope = {np.around(regression[0]**2, 2)}\n intercept = {np.around(regression[1]**2, 2)}',
               xlabel = 'Empiric stokes radius (nm)',
               ylabel = 'Calculated stokes radius (nm)')
    plt.show()

def extract_oligo(r):
    name = r['Name']
    sname = re.split('C[0-9]_', name)
    
    if len(sname) == 1:
        return 'C1'
    
    else:
        for sn in sname:
            name = name.replace(sn, '')
        return name.replace('_', '')

def aggregate_BWLM_consensus_information(dataset):
    #assert column in ['S75', 'S200'], 'column param must be either "S75" or "S200" to load data from either run'
        
    chains = pd.DataFrame(columns = ['backbone', 'pdb_path', 'n_chains', 'rad_hydro', 'rad_gyr'])
    try:
        backbones = [str(p) for p in paths.find_all(
            'design/26_28_UWPR_chip176_BWLM/test_set_AF2_hallucinated/pdbs/x*/*pdb')]
    except:
        backbones = [str(p) for p in paths.find_all(
            'design/26_28_UWPR_chip176_BWLM/test_set_AF2_hallucinated/pdbs/x*/*pdb')]
        
    for pdb_file in tqdm(backbones):
        name = pdb_file.split('/')[-1][:-4]
        num_chains = len(pdbreader.read_pdb(pdb_file)['ATOM'].chain.unique())
        rad_hydro, rad_gyr = get_radius(pdb_file)
        chains.loc[len(chains)] = [name, pdb_file, num_chains, rad_hydro/10, rad_gyr/10]               
    
    # analysis done be BWLM, DF, and later, JNS
    df1 = dataset['sec_consensus_metrics'].copy() #pd.read_csv('/projects/ms/analysis/28_UWPR_chip176_BWLM_S200/process/sec_consensus_metrics.csv')
    df2 = pd.read_csv(paths.find('datasets/26_UWPR_chip176_BWLM/designs.csv'))[['design_name', 'pdb_file']].drop_duplicates()
    df3 = pd.read_csv(paths.missing('selected_protparam'))
    df4 = pd.read_csv(paths.find(
        'validation/26_28_UWPR_chip176_BWLM/chip176_designs.csv.gz'))
    df = df1.merge(df2, left_on='design_name', right_on='design_name')
    df = df.merge(df3, left_on='pdb_file', right_on='Name')
    df4['exp_aa'] = df4.apply(lambda z: 'MSG' + z['assembly'] + 'SGSGHHHHHH',axis=1)
    df4['tag_length_nm'] = df4.apply(lambda z: 3.6/11*len(z['exp_aa'][z['exp_aa'].rfind('GSK'):]), axis=1)
    df4['oligo_mw'] = df4.apply(lambda z: get_molecular_weight(z['exp_aa']),axis=1)
    df4['design_mean_MW'] = df4.groupby('design_name')['oligo_mw'].transform('mean')
    df4['tag_mean_length'] = df4.groupby('design_name')['tag_length_nm'].transform('mean')
    df = df.merge(df4[['design_name', 'design_mean_MW', 'oligo_mw', 'tag_mean_length']]).drop_duplicates('design_name').reset_index(drop=True)
    
    # The original read this from two cluster locations, falling back from one to the other;
    # both held the published Wicky et al. 2022 metrics, which are in the deposit.
    bwlm_metrics = pd.read_csv(paths.find('datasets/wicky_et_al_2022/merged_data.csv'))
        
    bwlm_metrics['backbone'] = bwlm_metrics.apply(lambda z: z['design_name_original'][:z['design_name_original'].rfind('_')], axis=1)
    bwlm_metrics = bwlm_metrics.merge(chains, on='backbone') 
    
    df = df.merge(bwlm_metrics[['design_name','pdb_path', 'n_chains','rad_hydro', 'rad_gyr']], on='design_name', how='left')
    
    df['Oligomer'] = df.apply(extract_oligo, axis=1)
    df.sort_values('Oligomer', inplace=True)
    df['oligo_concordance'] = df['Oligomer'].apply(lambda x: int(x[1])) == df['n_chains']
    for ind, row in df.iterrows():
        if (row['oligo_concordance'] == False) & (row['n_chains']>0):
            df.loc[ind, 'Oligomer'] = f"C{int(row['n_chains'])}"
    
    df['oligo_mw'] = (df['design_mean_MW'])* df['Oligomer'].apply(lambda x: int(x[1])) # correct mass w/ tag mass
    df['log10mw'] = np.log10(df['oligo_mw'])
    df.sort_values('Oligomer', inplace=True)
    
    df['log10mw'] = np.log10(df['oligo_mw'])
    df['radius'] =  df['rad_hydro']
    
    df['Kav'] = df.apply(lambda z: peak2Kav(z['peak_center'], column_dict = calibration_dict['S75']), axis=1)
    df['root_neg_log_Kav'] = df.apply(lambda z: np.sqrt(-np.log10(z['Kav'])),axis=1)
    return df

def get_molecular_weight(sequence, monoisotopic = False):
    if ('*' not in sequence) & ('X' not in sequence):
        PA = ProteinAnalysis(sequence, monoisotopic=monoisotopic)
        return PA.molecular_weight()
    else:
        return 0


def process_DIA(results_file):
    results = pd.read_csv(results_file, sep='\t')
    results= results.rename(columns={'Protein.Group':'design_name', 
                                     'Modified.Sequence':'barcode',
                                     'Predicted.iRT': 'predicted_iRT',
                                     'RT.Start': 'start_time',
                                     'RT.Stop': 'end_time',
                                     'Run' : 'sample'})
    results['barcodes_per_design'] = results.groupby(['sample','design_name'])['barcode'].transform(len)
    results['dia_score'] = results['Ms1.Profile.Corr'] + 0.5 * results['Mass.Evidence']
    return results

def gauss2(x,mu, sigma, A):
    return A*exp(-(x-mu)**2/2/sigma**2)

def nmodal(x, *argv):
    assert len(argv) % 3 == 0, 'your argument input list must have multiples of 3 inputs'

    for arg_set in range(len(argv) // 3):
        mu,sigma,A = argv[arg_set*3:arg_set*3+3]
        if arg_set == 0:
            gaussian = gauss2(x, mu=mu, sigma=sigma, A=A)
        else:
            gaussian += gauss2(x, mu=mu, sigma=sigma, A=A)
    return gaussian

def plot_mass_photometry_data(df, n_bins = 100, plot = True, expected=0, figsize = (3,3)):
    y,x,_=hist(df['calibrated_values'],n_bins,alpha=.3,label='data')
    x=(x[1:]+x[:-1])/2
    plt.close()

    #expected=(120,20,850,250,20,125)
    params,cov=curve_fit(nmodal,x,y,expected)
    sigma=sqrt(diag(cov))
    fit_y = nmodal(x,*params)

    fig, ax = plt.subplots(figsize = figsize)
    sns.histplot(ax=ax, data=df, x='calibrated_values', bins=n_bins)
    sns.lineplot(ax=ax, x=x, y=fit_y, linestyle = '--', color = sns.color_palette()[3])
    ax.set(xlabel = 'Mass (kDa)', ylabel = 'Counts')
    ax.set(xlim = (0,500))
    return fig, ax