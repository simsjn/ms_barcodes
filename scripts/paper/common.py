"""Superseded copy of the paper's data-loading and plotting helpers.

data_processing.py is the current version of this module and the one the notebook uses:
MS_barcode_data_processing.ipynb imports it last, so its load_dataset shadows the one here.
The two differ mainly in where they look for data - the paths below still refer to the IPD
cluster's old date-stamped layout (validation/20231215/, design/chip137.csv), which the Zenodo
deposit reorganized by library (validation/05_UWPR_rolls/, design/05_UWPR_rolls/chip137.csv).
Those stale paths have been left as they were rather than remapped, because the figures in the
paper came from data_processing.py; this file is kept for provenance.

js.py and DF.py still star-import this module for its plotting helpers, which do not read files.
"""

import glob
import os, sys
import re
from contextlib import contextmanager

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
import matplotlib as mpl
from matplotlib.gridspec import GridSpec
from matplotlib.lines import Line2D
from pycorn import pc_uni6
from sklearn.metrics import auc, roc_curve
from tqdm.auto import tqdm

from ..pdb_tools import parse_pdb_sequences
from ..utils import (csv_frame, dont_print, normalize_column_names, read_fasta,
                     set_cwd, extract_matches_from_tar_gz)

from . import paths  # resolves the deposited data; see scripts/paper/paths.py

# Figma font sizes are in pixels! not points (factor of 72/96 = 0.75)

# some seaborn plots are not affected by rcparams
rc_params = {
    # figure layout
    'savefig.transparent': False,
    'figure.constrained_layout.use': True,
    'savefig.dpi': 300, # not relevant for SVG
    'svg.fonttype': 'path', # embed text not curves
    #'svg.fonttype': 'none', # embed text not curves

    # legend
    'legend.frameon': False,
    'legend.handletextpad': 0.1,
    'legend.handlelength': 1,
    'legend.columnspacing': 1,

    # font sizes (8 * 0.75 means font size 8 in Figma)
    'axes.titlesize': 9 * 0.75,
    'font.size': 10 * 0.75,
    'figure.titlesize': 10 * 0.75,
    'figure.labelsize': 8 * 0.75,
    'axes.labelsize': 8 * 0.75,
    'xtick.labelsize': 7 * 0.75,
    'ytick.labelsize': 7 * 0.75,
    'legend.title_fontsize': 8 * 0.75,
    'legend.fontsize': 7 * 0.75,
    
    # axis label spacing
    'axes.labelpad': 1, # axis label to ticks
    'xtick.major.pad': 1, # tick labels to axis
    'ytick.major.pad': 1, # tick labels to axis
    'axes.titlepad': 0,
    
    # axis line width
    'axes.linewidth': 1.2,
    'xtick.major.width': 1.2,
    'xtick.major.size': 2,
    'ytick.major.width': 1.2,
    'ytick.major.size': 2,

    # plot elements
    'boxplot.whiskerprops.linewidth': 1.2,
    'boxplot.boxprops.linewidth': 1.2,
    'boxplot.flierprops.markersize': 2,
    'boxplot.flierprops.markeredgewidth': 0,
    'patch.linewidth': 1.2,
    'lines.linewidth': 1.2,
    'lines.markersize': 3,
    #'lineplot.linewidth' : 1
}

class colors:
    GRAY = '#5e5e5e'
    BLUE = '#416B94'
    GOLD = '#B38C48'

px = 1/96 # to inches (Figma standard)




@contextmanager
def paper_context(kwargs=None):
    current_rc_params = rc_params.copy() # triggers autoreload
    if kwargs:
        current_rc_params.update(kwargs)
    with sns.plotting_context('paper'):
        # this ensures that incorrect rc names raise errors
        for k,v in current_rc_params.items():
            mpl.rcParams[k] = v
        yield


def add_chip137_bb_types(df_137_dk):
    types = 'barrel5', 'barrel6', 'tudor', 'tudor2', 'sm', 'sh3'

    pdb_files = df_137_dk['pdb_file'].drop_duplicates().sort_values()

    bb_types = {}
    for x in pdb_files:
        bb_types[x] = []
        for t in types:
            if t + '_' in x.lower():
                if t == 'tudor2':
                    t = 'tudor'
                bb_types[x] += [t]
                break
        else:
            bb_types[x] = ['other']

    bb_types = pd.Series(bb_types, name='backbone_type')
    assert (bb_types.str.len() == 1).all(), 'one type per pdb'
    bb_types = bb_types.str[0]

    return df_137_dk.join(bb_types, on='pdb_file')


def clean_uv_table(df_uv):
    return (df_uv
        .sort_values(['design_name', 'channel', 'volume'])
        .reset_index(drop=True)
    )


def load_dataset(alias):
    aliases = {
        '6MRR|5k': '00_6MRR_with_5k_barcodes',
        'beta|barrel': '01_UWPR_beta_barrels',
        'roll': '05_UWPR_rolls',
        '(hall|BWLM).*75': '26_UWPR_chip176_BWLM',
        '(hall|BWLM).*200': '28_UWPR_chip176_BWLM_S200',
        'muGFP|opt*|mugfp|gfp' : '30_ms_barcoding_optimization',
        'CR|cages' : '23_UWPR_CR_cages',
        'tetrahedra|HE_tetrahedra|Tetrahedra' : '31_HE_Tetrahedra'
    }
    for pat, dataset_name in aliases.items():
        if re.match(pat, alias, re.IGNORECASE):
            break
    else:
        raise ValueError(f'Dataset name not recognized: {alias}')
        
    if dataset_name == '00_6MRR_with_5k_barcodes':
        return load_6mrr_5k()

    tables = ('designs', 'intensities', 'samples', 'sec_barcodes', 
        'sec_consensus', 'sec_consensus_metrics')
    
    dataset = {}
    for table in tables:
        if (dataset_name != '30_ms_barcoding_optimization') & (dataset_name != '31_HE_Tetrahedra'):
            dataset[table] = pd.read_csv(f'datasets/{dataset_name}/{table}.csv')
        elif dataset_name == '31_HE_Tetrahedra':
            if table == 'designs':
                dataset[table] = pd.read_csv(f'datasets/{dataset_name}/{table}.csv')
            elif table == 'intensities':
                dataset[table] = process_DIA(f'datasets/{dataset_name}/{table}.csv')
            elif table == 'samples':
                dataset[table] = pd.read_csv(f'datasets/{dataset_name}/{table}.csv')
            else:
                continue
        else:
            optimize_dir = [str(p) for p in paths.find_all(
                'datasets/30_ms_barcoding_optimization/0*')]
            optimize_dir.sort()
            dataset = load_optimization_datasets(optimize_dir)
            return dataset

    
    # AF2 predictions
    name_info = dataset['designs'][['design_name', 'pdb_file']].drop_duplicates()
    dataset['prediction'] = (pd.read_csv('design/predict.csv')
    .drop_duplicates('sequence')
    .merge(name_info, how='inner')
    [['design_name', 'pae', 'plddt', 'rmsd']]
    )

    # NGS data
    search = f'datasets/{dataset_name}/ngs/analysis_mc0/results/*csv'
    if 'BWLM' in dataset_name:
        search = 'datasets/ngs/26_28_chip176_BWLM/results/*csv'
    elif 'roll' in dataset_name:
        search = 'datasets/ngs/05_UWPR_Rolls_Dec2023/new/just_staceys/results/pTL12.37.matched.csv'
    elif 'barrels' in dataset_name:
        search = 'datasets/ngs/01_UWPR_beta_barrels_Dec2023/results/pTL12.37.matched.csv'
    elif 'cages' in dataset_name:
        search = 'datasets/ngs/23_CR_cages/results/*csv'
    elif 'Tetrahedr' in dataset_name:
        search = str(paths.find(
            'datasets/31_HE_Tetrahedra/ngs/results/HE_Tetrahedra.matched.csv'))
    dataset['matched_ngs'] = csv_frame(search)
    dataset['purity'] = csv_frame('/'.join(search.split('/')[:-2]) + '/figures/barcode_purity.csv')

    # dataset-specific tables
    if dataset_name == '01_UWPR_beta_barrels':
        dataset['chip_designs'] = pd.read_csv('design/pool4_beta_barrels.csv')
        dataset['designs'] = pd.read_csv(paths.find(
            'datasets/01_UWPR_beta_barrels/beta_barrel_designs_w_radii.csv'))
        add_extra_beta_barrel_tables(dataset)
        
    if dataset_name == '05_UWPR_rolls':
        dataset['chip_designs'] = pd.read_csv('design/chip137.csv')
        dataset['validation_summary'] = (pd.read_csv('validation/20231215/validation_summary.csv')
         .drop('peak_center', axis=1)
        )
        dataset['validation_uv'] = (csv_frame('validation/20231215/SG*/uv_data.csv', low_memory=False)
         .pipe(clean_uv_table)
        )
        f = 'datasets/05_UWPR_rolls/sec/20210630_barcoded_rickrolls/uv_data.csv'
        dataset['library_uv_data'] = pd.read_csv(f)

        design_names = dataset['chip_designs'][['design_name', 'design']].drop_duplicates()
        dataset['published_data'] = load_rolls_si().merge(design_names, how='left')

    if 'chip176_BWLM' in dataset_name:
        dataset['chip_designs'] = pd.read_csv('design/chip176_af2_hall_0.csv')
        design_names = dataset['chip_designs'][['design', 'design_name']].drop_duplicates()
        dataset['published_data'] = (pd.read_csv('datasets/wicky_et_al_2022/HAL_exp_data.csv')
         .rename(columns={'protomer_seq': 'design'})
         .merge(design_names)
        )
        add_bwlm_symmetries(dataset)
        add_bwlm_backbone(dataset)

    if dataset_name == '26_UWPR_chip176_BWLM':
        f = 'datasets/library_sec/26_UWPR_chip176_BWLM/220317_DFpools_again/Pool1 001.zip'
        dataset['library_uv_data'] = load_unicorn_zip(f)[1]

    if dataset_name == '28_UWPR_chip176_BWLM_S200':
        f = 'datasets/library_sec/26_UWPR_chip176_BWLM/220317_DFpools_again/Pool1 001.zip'
        dataset['library_uv_data'] = load_unicorn_zip(f)[1]

    if dataset_name == '23_UWPR_CR_cages':
        dataset['designs'] = pd.read_csv('datasets/23_UWPR_CR_cages/complete_designs.csv')
    
    if dataset_name == '31_HE_Tetrahedra':
        dataset['mass_photometry'] = load_mass_photometry_data(
            [str(p) for p in paths.find_all(
                'validation/31_HE_Tetrahedra/mass_photometry/*csv')])
        dataset['mass_photometry_summary'] = process_mp_summary(mp_summary_to_df(
            str(paths.find('validation/31_HE_Tetrahedra/mass_photometry/RESULTS.txt'))))

    return dataset


def add_extra_beta_barrel_tables(dataset):
    """Kim et al uses a separate numbering system (here called `dk_index_publication`) 
    from the original pdb file numbers (`dk_index_pdbfile`). 
    """
    # TODO: add missing fold type
    # fold type
    barrel_types = 'barrel5', 'barrel6', 'tudor', 'tudor2', 'sm', 'sh3', 'OB'
    pat = f'({"|".join(barrel_types)})_'
    dataset['designs'] = (dataset['designs']
    .assign(fold=lambda x: 
        x['pdb_file'].str.extract(pat, flags=re.IGNORECASE)[0]
        .fillna('other').str.replace('tudor2', 'tudor'))
    )

    dataset['validation_summary'] = pd.read_csv('validation/20231220/validation_summary.csv')
    dataset['validation_uv'] = (pd.read_csv('validation/20220821/DK_validation_chip137/uv_data.csv')
        .pipe(clean_uv_table)
    )
    
    name_map = (dataset['designs']
    .assign(pdb_name=lambda x: x['pdb_file'].str[:-4])
    [['design_name', 'pdb_name']].drop_duplicates()
    )
    # data_archive/protease_assay/stability_scores/stability_scores.txt
    f = 'datasets/kim_et_al_2023/stability_scores.txt'
    dataset['protease_stability'] = (pd.read_csv(f, sep='\t')
    .rename(columns={'name': 'pdb_name'})
    .merge(name_map, how='left')
    )

    design_names = (dataset['chip_designs']
    .assign(design_name=lambda x: x['cds_name'].str.split('_').str[0])
    [['design_name', 'design']].drop_duplicates()
    )

    published_seqs = load_published_beta_barrel_seqs()

    supporting_info = (csv_frame('datasets/kim_et_al_2023/s[3456].csv')
    .assign(dk_index_publication=lambda x: x['design'].str.split('_').str[0].astype(int))
    .rename(columns={'design': 'design_name_publication'})
    )

    dataset['published_data'] = (published_seqs.merge(design_names)
    [['design_name', 'dk_index_publication']]
    .merge(supporting_info)
    .drop('dk_index_publication', axis=1)
    )
    
    # cols = ['dk_index_pdbfile', 'dk_index_publication', 'design_tracker_id']
    # f = 'datasets/kim_et_al_2023/ids.csv'
    # id_info = pd.read_csv(f)[cols]

    # dk_ids = design_name_info.merge(id_info).merge(df_kim_supp)
    # # import os
    # # os.wtf = locals()
    # # assert False

    # # Custom function to look for SEC traces and match them with David Kim's beta barrel control SEC data
    # search = 'datasets/kim_et_al_2023/sec_batches/batch*/*IDENTIFIERS*.txt'
    # identifiers = nglob(search)
    # dataset['published_data'] = dk_match_pdb_and_SEC_val(identifiers, dk_ids)

    f = 'datasets/01_UWPR_beta_barrels/sec/chromatograms.csv_uv_data.csv.gz'
    dataset['library_uv_data'] = pd.read_csv(f)


def process_pdb_file(f):
    from ..pdb_tools import read_pdb_sequences
    chains = read_pdb_sequences(f)
    return {
        'path': f,
        'pdb_name': os.path.basename(f), 
        'sequence': list(chains.values())[0], 
        'chains': ''.join(chains)
    }


def summarize_pdbs():
    """Write a summary table with pdb names and sequences
    """
    from glob2 import glob
    from concurrent.futures import ThreadPoolExecutor, as_completed

    # TODO: check that pdb files with the same sequence have the same
    # atomic coordinates / file hash

    pdb_files = glob('design/**/*pdb')
    remove = 'predict_pipeline', 'to_predict'
    pdb_files = [x for x in pdb_files if not any(y in x for y in remove)]
    from joblib import Parallel, delayed
    results = (Parallel(n_jobs=10)
                (delayed(process_pdb_file)(w) for w in tqdm(pdb_files)))


    df_pdbs = pd.DataFrame(results)
    f = 'design/pdbs.csv'
    df_pdbs.to_csv(f, index=None)
    n = len(set(df_pdbs['sequence']))
    print(f'Found {len(df_pdbs)} pdb files ({n} unique sequences), summarized in {f}')


def transparent_screenshot(save_as, background_only=False):
    """Make a copy of the latest screenshot saved to desktop with the 
    white pixels rendered transparent.
    
    If background_only is True, only the largest white area will be
    rendered transparent.
    """
    from imageio.v3 import imread, imwrite # type: ignore
    from scipy.stats import mode
    from natsort import natsorted
    from skimage.measure import label # type: ignore
    from glob import glob

    files = natsorted(glob(os.path.expanduser('~/Desktop/Screen*')))
    f = files[0]
    data = imread(f)
    
    f2 = f'figures/screenshots/{save_as}.png'
    
    
    if background_only:
        white_regions = label(data.sum(axis=-1) == 4 * 255)
        x = mode(white_regions[white_regions > 0]).mode
        background_mask = white_regions == x
    else:
        background_mask = data.sum(axis=-1) == 4 * 255

    data[background_mask] = [255, 255, 255, 0]

    imwrite(f2, data)
    
    print(f'Saved {f2} from {f}')
    

def load_scaffold_predictions(app):
    with set_cwd('design/predict_pipeline/'):
        db_url = app.get_db_url()
        dock_ids = app.load_ids_directly('STORE_ms_scaffolds')
    #     scaffold_ids = app.read_sql('elect ')
        q = """
        select ss.*, dh.source, s.sequence
        from structure_score ss
        join dock d on d.scaffold=ss.structure
        join dock_history dh on dh.dock=d.id
        join structure s on d.scaffold=s.id
        where d.id in :ids
        """
        df_scores = (app.read_sql(q, db_url, ids=dock_ids)
        .assign(pdb_file=lambda x: x['source'].str.split(':').str[-1].apply(os.path.basename))     
        .pivot_table(index=['pdb_file', 'sequence', 'step'], 
                     columns='name', values='value')
        .reset_index()
        )

    f = 'design/predict.csv'
    df_scores.to_csv(f, index=None)
    print(f'Wrote scores for {len(df_scores)} scaffolds to {f}')


def plot_aucs(df, independent, dependent):
    dep = dependent
    n = len(independent)
    gs = GridSpec(n + 1, 1, height_ratios=[4] + [1] * n)
    fig = plt.figure(figsize=(4, 2 + n))
    ax = fig.add_subplot(gs[0])
    arr = []
    for ind in independent:
        fpr, tpr, thresholds = roc_curve(df[dep], df[ind], drop_intermediate=False)
        roc_auc = auc(fpr, tpr)
        if roc_auc < 0.5:
            fpr, tpr, _ = roc_curve(df[dep], -df[ind], drop_intermediate=False)
            roc_auc = auc(fpr, tpr)
        ax.plot(fpr, tpr, label=f'{ind}: {roc_auc:.2f}')
        arr += [(fpr, thresholds)]
    legend = ax.legend(loc='upper right')
    colors = [x.get_c() for x in legend.get_lines()]
    it = enumerate(zip(independent, colors, arr))
    for i, (ind, color, (fpr, thresholds)) in it:
        ax_ = fig.add_subplot(gs[i + 1], sharex=ax)
        ax_.plot(fpr, thresholds, label=f'{ind}', color=color)
        ax_.legend(loc='upper right')
        if i < n - 1:
            ax_.xaxis.set_visible(False)
        ax_.set_ylim(np.percentile(thresholds[~np.isinf(thresholds)], [1, 99]))

    ax.plot([0, 1], [0, 1], color='gray')
    ax.set_xlim([0, 1])
    ax.set_ylim([0, 1])
    ax.legend(loc='lower right')
    ax.set_title(f'{dep}')
    ax_.set_xlabel('false positive rate')
    ax.set_ylabel('true positive rate')
    ax.xaxis.set_visible(False)
    fig.subplots_adjust(hspace=0.05)
    return fig


def load_unicorn_zip(f):
    """Loads dictionary with one entry per channel
    """
    with dont_print():
        data = pc_uni6(f)
        data.load()
        data.xml_parse()
        data.clean_up()
    uv_channels = [x for x in data if x.startswith('UV')]
    traces = {}
    long = []
    for c in uv_channels:
        x = np.array(data[c]['data'])
        index = pd.Index(x[:, 0], name='volume')
        traces[c] = pd.Series(x[:, 1], name='amplitude', index=index)
        for vol, amp in x:
            long += [{'channel': c, 'volume': vol, 
                      'amplitude': amp}]
    return traces, pd.DataFrame(long)


def load_rolls_si():
    n_term_linker = 'HHHHHHGSENLYFQGSG'
    f = 'datasets/gerben_et_al_2023/from_si.fasta'
    df_seqs = (read_fasta(f, as_df=True)
     .assign(sg_index=lambda x: x['name'].str.extract('sg(\d+)_')[0].astype(int))
     .assign(design=lambda x: x['seq'].str.replace(n_term_linker, ''))
    )

    f = 'datasets/gerben_et_al_2023/bi2c00497_si_002.xlsx'
    A = (pd.read_excel(f, sheet_name='Surface re-design')
     .pipe(normalize_column_names)
     .iloc[:105, 1:]
     .assign(sg_index=lambda x: x['name'].str.extract('sg(\d+)_')[0].astype(int))
     .assign(symmetry=lambda x: x['name'].str.extract('(C\d)')[0])
     .drop('name', axis=1)
     .assign(supp_group='Surface re-design')
    )
    B = (pd.read_excel(f, sheet_name='MS barcode screened')
     .pipe(normalize_column_names)
     [:28]
     .rename(columns={'sg': 'sg_index', 'expressed': 'expression'})
     .assign(symmetry=lambda x: x['description'].str.extract('(c\d)_')[0].str.upper())
     .assign(supp_group='MS barcode screened')
    )

    C = (pd.read_excel(f, sheet_name='Interface design only')
     .pipe(normalize_column_names)
     .rename(columns={'sg': 'sg_index', 'expressed': 'expression'})
     .assign(symmetry=lambda x: x['description'].str.extract('(c\d)_')[0].str.upper())
     .assign(supp_group='Interface design only')
    )

    cols = ['sg_index', 'supp_group', 'symmetry', 'expression', 
        'monomer_mass', 'oligomer_mass', 'sec_mals_mass', 
        'sec_mals_difference', 'saxs_vr', 'alphafold_multimer_rmsd']

    truncated_on_chip = 115, 118, 120, 122, 125, 126, 127, 133, 134, 138

    return (pd.concat([A, B, C], ignore_index=True)[cols]
     .merge(df_seqs[['sg_index', 'seq', 'design']])
     .rename(columns={'seq': 'design_SI_with_linker'})
     .sort_values('sg_index').assign(truncated_on_chip=lambda x: x['sg_index'].isin(truncated_on_chip))
    )


def dk_match_pdb_and_SEC_val(identifiers, dk):
    dk['design_tracker_id'] = dk['design_tracker_id'].apply(str).str.split('.').str[0]
    dk['design_tracker_id'] = dk['design_tracker_id'].apply(str)
    
    dk['pub_index'] = dk['dk_index_publication'].str.rjust(3, '0')

    id_df = csv_frame(identifiers)    
    
    id_df['design_tracker_id'] = id_df['design_tracker_id'].apply(str).str.split('.').str[0]
    id_df['orig_id'] = id_df['orig_id'].apply(str).str.split('.').str[0]
    id_df['id'] = id_df['id'].apply(str).str.split('.').str[0]
    id_df['ChromatogramID'] = id_df['ChromatogramID'].apply(str).str.split('.').str[0]
    id_df  = id_df.rename(columns = {'identifier': 'SEC_ID', 'orig_id': 'pdb_index'})
    
    dtrack = dk.merge(id_df.drop(columns = 'pdb_index'), on='design_tracker_id', how='inner')
    dtrack = dtrack[dtrack['design_tracker_id'] != dtrack.loc[len(dtrack)-1, 'design_tracker_id']] 
    
    dk['pdb_index'] = dk['pdb_file'].str.split('_').str[0]
    
    pdb_track = dk.merge(id_df.drop(columns = 'design_tracker_id'), on='pdb_index', how='inner')
    pdb_track = pdb_track[pdb_track['design_tracker_id'] == pdb_track.loc[len(pdb_track)-1, 'design_tracker_id']]
    
    dk = pd.concat([dtrack, pdb_track]).reset_index(drop=True)
    
    return dk


def load_published_beta_barrel_seqs():
    f = 'datasets/kim_et_al_2023/dataset_S1.tar.gz'
    d = extract_matches_from_tar_gz(f, 'designs.*pdb')
    d = {k.split('/')[-1][:-4]: parse_pdb_sequences(v.decode())['A'] for k,v in d.items()}
    df = (pd.Series(d).reset_index()
     .rename(columns={'index': 'design_name_publication', 0: 'design'})
     .assign(dk_index_publication=lambda x: 
        x['design_name_publication'].str.extract('(\d\d\d)')[0].astype(int))
    )
    return df


def plot_barcode_detection_rate(dataset, plot_type=None, figsize=(110*px, 70*px), fontsize = 12):
    
   
    #processing data (without stats & graphs)
    get_barcode_library_stats(dataset, stage='order', verbose = False)
    good_ngs = get_barcode_library_stats(dataset, stage='ngs', verbose = False)
    #ms = ms[ms['barcode'].isin(good_ngs['insert_barcode'])].reset_index(drop=True)
    sec, sec_bc = get_barcode_library_stats(dataset, stage='ms', verbose = False)
    
    #adding in comparison statistics across designs, ms, ngs
    designs = dataset['designs']
    designs['in_ngs'] = designs['barcode'].isin(good_ngs['insert_barcode']).astype(int)
    designs['in_ms'] = designs['barcode'].isin(sec_bc['barcode']).astype(int)
    
    designs['ngs_barcodes_per_design'] = designs.groupby('design_name')['in_ngs'].transform('sum')
    designs['ms_barcodes_per_design'] = designs.groupby('design_name')['in_ms'].transform('sum')

    designs['fraction_ngs'] = designs['ngs_barcodes_per_design'] / designs['barcodes_per_design']
    designs['fraction_ms'] = designs['ms_barcodes_per_design'] / designs['barcodes_per_design']
    
    plot_df = designs.drop_duplicates('design_name').melt(id_vars = ['barcode'], value_vars = ['fraction_ngs', 'fraction_ms'])
        
    # plotting barcode detection rate
    fig, ax = plt.subplots(figsize=figsize)
    if plot_type == 'box':
        sns.boxplot(ax = ax, data=plot_df, x='variable', y='value', hue='variable')
        ax.set_yticks([0,0.5,1])
        ax.set(xlabel = 'Detection stage', xticklabels = ['NGS', 'SEC-MS'], ylabel = 'Fraction')
    else:
        sns.histplot(ax = ax, data=plot_df, x='value', hue='variable', bins=10,alpha=0.8, multiple='dodge')
        legend = plt.legend(title = 'Detection stage', labels = ['SEC-MS', 'NGS'], loc=(0.12, 0.45), frameon=False, fontsize=fontsize)
        plt.setp(legend.get_title(),fontsize=fontsize)
        ax.set_xlabel('Fraction of barcodes\ndetected per design', fontsize = fontsize)
        ax.set_ylabel('Designs', fontsize = fontsize)
        ax.set_xlim([0, 1])
        ax.set_xticks([0, 0.5, 1])
        ax.set_xticklabels([0, 0.5, 1], fontsize=fontsize)

        ax.set_yticks([0, 500, 1000])
        ax.set_yticklabels([0, 500, 1000], fontsize=fontsize)
    return fig, ax


def get_optimization_dataset(data_dir):
    if 'DIA' in data_dir:
        dataset = os.path.join(data_dir, 'report.tsv')
        df = process_DIA(dataset)
        return df
    else:
        dataset = os.path.join(data_dir, 'intensities.csv')
        df = pd.read_csv(dataset)
        return df


def load_optimization_datasets(optimization_dir):
    opt_dict = {}
    for data_dir in optimization_dir:
        name = data_dir.split('/')[-1]
        designs = pd.read_csv(os.path.join(data_dir, 'designs.csv'))
        df = get_optimization_dataset(data_dir)
        
        opt_dict[name] = [designs, df]
    
    return opt_dict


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


def plot_optimization(dataset):
    df = pd.DataFrame(columns = ['set', 'fraction', 'barcode_gen'])
    for name, df_list in dataset.items():
        designs = df_list[0]
        ms = df_list[1]
        frac = len(ms.drop_duplicates('barcode'))/len(designs)
        if 'new' not in name:
            barcode_set = 'v1'
        else:
            barcode_set = 'v2'

        df.loc[len(df)] = [name, frac, barcode_set]
    
    #with paper_context():
    fig, ax = plt.subplots(figsize = (3,2))
    with paper_context():
        sns.barplot(ax = ax, data = df[df.index.isin([0,2,3,4])], x = 'set', y = 'fraction', hue = 'barcode_gen')
        ax.set(ylabel = 'Fraction of\nbarcodes detected', 
               xticklabels = ['v1_DDA', 'v1_DIA', 'v1_DIA_1.9µm', 'v2_DIA_1.9µm'],
               xlabel = 'Barcode MS conditions')
        plt.legend(title = 'Barcode gen.')
        sns.move_legend(ax, 'upper left', bbox_to_anchor=(1,1))
        plt.xticks(rotation=45)
        ax.tick_params(axis='both', which='major')#, labelsize=5)
    return fig, ax

"""
def get_barcode_library_stats(df, designs = [], stage = 'order', verbose = True):
    # insert triple quotes here
    calculates library statistics for input dataframes for the: 
    designs dataframe (stage == 'order'), 
    ngs dataframe (stage == 'ngs'),
    or the mass spec dataframe (stage == 'ms'). 
    
    If "verbose == True", then it will print out stats.
    
    Returns:
    if stage == 'order', there is no return
    if stage == 'ngs', then the processed ngs dataframe containing the corretly matched, in-frame barcodes will be returned
    if stage == 'ms', then the overall sec dataframe will be returned (with stats in columns), and the pivoted SEC-barcode dataframe will be returned for easy plotting
    # insert triple quotes here

    assert stage in ['order', 'ngs', 'ms'], "stages must be either 'order', 'ngs', or 'ms' to print stats from this function"
    
    if stage == 'order':
        if 'barcodes_per_design' not in df.columns:
            df['barcodes_per_design'] = df.groupby('design_name')['barcode'].transform(len)
        
        if verbose == True:
            print('\nDesign stats:')
            print(f'# designs: {len(df.drop_duplicates("design_name"))}')

            print('\n\n\nBarcode stats:')
            print(f'total # barcodes: {len(df.drop_duplicates("barcode"))}')
            print(f'mean # of barcodes ordered per design: {df.drop_duplicates("design_name")["barcodes_per_design"].mean()}')
            print(f'median # of barcodes ordered per design: {df.drop_duplicates("design_name")["barcodes_per_design"].median()}')
            print(f'range ([min, max]) of # barcodes ordered per design: {[df.drop_duplicates("design_name")["barcodes_per_design"].min(), df.drop_duplicates("design_name")["barcodes_per_design"].max()]}')
            print('\n\n\n')   

            with paper_context():
                fig, ax = plt.subplots(figsize = (2,1.7))
                sns.histplot(ax = ax, data=df, x='barcodes_per_design', discrete=True)
                ax.set(yscale = 'log', xlabel = '# barcodes \nper design')
                plt.show()
    
    elif stage == 'ngs':
        assert len(designs) > 0, 'You also have to supply a designs dataframe for matching of ngs data to what was ordered'
    
        #Filtering for only sequences that have been detected at least twice
        df = df[df['count'] >= 2].reset_index(drop=True)

        #Consolidating dataframe by dropping duplicate entries at the insert level
        df = df.drop_duplicates(subset=['insert_barcode', 'insert_from_barcode','mismapped_barcode']).reset_index(drop=True)
        df = df[df['insert_barcode'].isin(designs.barcode)].drop_duplicates('insert_barcode').reset_index(drop=True)

        #printing statistics
        if verbose == True:
            print('\nNGS mapping statistics:\n')
            print(f'number of correctly matched barcodes {len(df[df["mismapped_barcode"] == False])}')
            print(f'number of mismatched barcodes {len(df[df["mismapped_barcode"] == True])}')
            print(f'fraction of correctly matched barcodes {len(df[df["mismapped_barcode"] == False])/len(df)}')
            print('\n\n\n')
        
        
        
        
        
        #reducing dataframe to only correctly mapped barcodes 
        df = df[df['mismapped_barcode'] == False].drop_duplicates('insert_barcode').reset_index(drop=True)
        
        #Assigning # barcodes per design
        df['barcodes_per_design'] = df.groupby('design_name')['insert_barcode'].transform(len)
        good_ngs = df[df['insert_barcode'].isin(designs.barcode)].drop_duplicates('insert_barcode').reset_index(drop=True)
        
        # Grabbing median, mean, and range statistics
        median_ngs_codes = df.drop_duplicates('design_name')['barcodes_per_design'].median()
        mean_ngs_codes = df.drop_duplicates('design_name')['barcodes_per_design'].mean()
        range_ngs_codes = [df.drop_duplicates('design_name')['barcodes_per_design'].min(), df['barcodes_per_design'].max()]
        
        #printing statistics of filtered barcode set
        if verbose == True:
            print('\nBarcode NGS stats:\n')
            print(f'median barcodes per design (ordered): {median_ngs_codes}')
            print(f'mean barcodes per design (ordered): {median_ngs_codes}')
            print(f'range [min, max] of barcodes per design (ordered): {range_ngs_codes}')
            print(f'number of designs detected in NGS: {len(df.drop_duplicates("design_name"))}')
            print(f'number of barcodes detected in NGS: {len(df.drop_duplicates("insert_barcode"))}')
            print(f'fraction of correctly matched barcodes in designs {len(good_ngs)/len(df)}')
            print(f'percent of ordered barcodes that show up: {100 * len(df.drop_duplicates("insert_barcode"))/len(designs.drop_duplicates("barcode"))}')
            print(f'percent of ordered designs that show up: {100 * len(df.drop_duplicates("design_name"))/len(designs.drop_duplicates("design_name"))}')
            print('\n\n\n')
        
            with paper_context():
                fig, ax = plt.subplots(figsize=(2,1.7))
                sns.histplot(ax = ax, data=df.drop_duplicates('design_name'), x='barcodes_per_design', discrete=True)
                ax.set(title = '#barcodes per design on NGS', xlabel = '# barcodes per design')
                plt.show()
            
        return good_ngs
    
    
    else:
        
        #filtering  intensities.csv to return SEC data
        if 'stage' in df.columns.tolist():
            sec = df[df['stage'] == 'SEC'].reset_index(drop=True)
        else:
            samples = dataset['samples']
            sample_to_stage_dict = dict(zip(samples['sample'].tolist(), samples['stage'].tolist()))
            df['stage'] = df['sample'].map(sample_to_stage_dict)
        
        
        # Adding in # sec fractions a barcode appeared in 
        #also filtering based on # sec appearances
        
        sec['sec_appearances'] = sec.groupby('barcode')['sample'].transform(len)
        good_sec = sec[sec['sec_appearances'] >= 5].reset_index(drop=True)
        bulk_sec = sec.drop_duplicates('barcode').reset_index(drop=True)
        bulk_sec['barcodes_per_design'] = bulk_sec.groupby('design_name')['barcode'].transform(len)
        
        #printing out statistics for detection amongst SEC fractions
        if verbose == True:
            print('\nMS detection statistics: ')
            print(f'number of barcodes that were detected on MS: {len(sec.drop_duplicates("barcode"))}')
            print(f'number of designs that were detected on MS: {len(sec.drop_duplicates("design_name"))}')
            print(f'median number of barcodes per design: {bulk_sec.drop_duplicates("design_name")["barcodes_per_design"].median()}')
            print(f'mean number of barcodes per design: {bulk_sec.drop_duplicates("design_name")["barcodes_per_design"].mean()}')
            print(f'range ([min, max]) of number of barcodes per design: {[bulk_sec.drop_duplicates("design_name")["barcodes_per_design"].min(), bulk_sec.drop_duplicates("design_name")["barcodes_per_design"].max()]}')
            print('\n\n')
            
            print('SEC-MS detection statistics')
            print(f'number of barcodes that were detected in ≥5 SEC fractions: {len(good_sec.drop_duplicates("barcode"))}')
            print(f'number of designs that were detected in ≥5 SEC fractions: {len(good_sec.drop_duplicates("design_name"))}')
            
            print('\n\n\n')
            
            with paper_context():
                fig, ax = plt.subplots(figsize = (2,1.7))
                sns.histplot(ax = ax, data=sec.drop_duplicates('barcode'), x='sec_appearances', discrete=True)
                ax.set(title = '# sec fractions containing barcode',
                       xlabel  = '# sec fractions containing barcode')
                plt.show()

                fig, ax = plt.subplots(figsize = (2,1.7))
                sns.histplot(ax = ax, data=bulk_sec.drop_duplicates("design_name"), x='barcodes_per_design', discrete=True)
                ax.set(title = '#barcodes detected per design (SEC-MS)')
                plt.show()

        
        
        # Getting stats for which designs appear overall & the barcdoes associated with them:
        df_uniq_designs = bulk_sec.sort_values('barcodes_per_design', ascending=False).drop_duplicates('design_name', keep='first').reset_index(drop=True)
        df_uniq_designs['barcode_cum_sum'] = df_uniq_designs['barcodes_per_design'].cumsum()
        num_designs_50percent_codes = len(df_uniq_designs[df_uniq_designs['barcode_cum_sum'] <= df_uniq_designs['barcode_cum_sum'].max()//2])
        
        
        num_uniq_barcodes = len(bulk_sec)
        
        if verbose == True:
            print(f'total number of unique barcodes detected: {num_uniq_barcodes}')
            print(f'total number of  designs detected: {len(df_uniq_designs)}')
            
            print(f'# designs accounting for 50% of all barcodes: {num_designs_50percent_codes}')
            print(f'% designs accounting for 50% of all barcodes: {100 * num_designs_50percent_codes/len(df_uniq_designs)}')
            
            #showing plot of skew of barcode distribution
            with paper_context():
                fig, ax = plt.subplots(figsize = (2,1.7))
                sns.lineplot(ax = ax, x=df_uniq_designs.index, y=df_uniq_designs.barcode_cum_sum)
                ax.axhline(y=num_uniq_barcodes//2, linestyle = '--', color ='r', label="50% of all barcodes detected")
                ax.set(xlabel = 'design number', 
                       ylabel = 'cumulative # barcodes',
                       title = 'Skew of the distribution \nof barcodes/design')
                ax.legend()
                sns.move_legend(ax, 'upper left', bbox_to_anchor=(1,1))
                plt.show()
        
        # Making a dataframe of rows consisting of barcodes and columns of the normalized+baselincorrected intensity of
        # the barcode in each analyzed sec fraction. 
        sec_bc = sec[['design_name', 
                     'barcode', 
                     'fraction_center', 
                     'barcode_area_norm']].pivot(index = 'barcode', 
                                                 columns = 'fraction_center', 
                                                 values = 'barcode_area_norm')
        sec_bc = sec_bc.reset_index().merge(sec[['design_name', 'barcode']], on='barcode').drop_duplicates().reset_index(drop=True)
        sec_bc['vol_at_max'] = sec_bc[[i for i in sec_bc.columns if i not in ['barcode', 'design_name']]].idxmax(axis=1)
        sec_bc['vol_at_max'] = pd.to_numeric(sec_bc['vol_at_max'])
        sec_bc['barcodes_per_design'] = sec_bc.groupby('design_name')['barcode'].transform(len)
        
        sec_bc['mean_vol_at_max'] = sec_bc.groupby('design_name')['vol_at_max'].transform('mean')
        sec_bc['median_vol_at_max'] = sec_bc.groupby('design_name')['vol_at_max'].transform('median')
        sec_bc['std_dev_vol_at_max'] = sec_bc.groupby('design_name')['vol_at_max'].transform('std')
        sec_bc['%CV'] = 100* sec_bc['std_dev_vol_at_max'] /sec_bc['mean_vol_at_max']
        sec_bc['elution_volume_stderr'] = sec_bc.groupby('design_name')['vol_at_max'].transform('sem')
        sec_bc['elution_volume_variance'] = sec_bc.groupby('design_name')['vol_at_max'].transform('var')

        #printing out stats
        designs_sec_bc = sec_bc.drop_duplicates('design_name').reset_index(drop=True)
        
        if verbose == True:
            print(f'number of designs with CV < 10%: {len(designs_sec_bc[designs_sec_bc["%CV"] < 10])}')
            print(f'% of designs with CV < 10%: {100*len(designs_sec_bc[designs_sec_bc["%CV"] < 10]) / len(designs_sec_bc)} ')

        return sec, sec_bc
"""

def load_6mrr_5k():
    dataset = {}
    with set_cwd('datasets/00_6MRR_with_5k_barcodes'):
        dataset['sample_info'] = pd.read_csv('sample_info.csv')
        dataset['MS2_ions'] = csv_frame('process/Loo_2020_0824_RJ_{sample}.matched_ions.csv')
    return dataset


def add_bwlm_symmetries(dataset):
    df = dataset['designs']
    chain_strings = df['pdb_file'].str.extract('_(A+)\+')[0]
    assert not chain_strings.isnull().any()
    df['sym'] = 'C' + chain_strings.str.len().astype(str)


def add_bwlm_backbone(dataset):
    """Designs from POOL1.fa are labeled by backbone sample (final underscore-
    delimited number). For control designs, set the backbone sample to 0.
    """
    source_info = (dataset['chip_designs'][['design_name', 'source_file']]
        .drop_duplicates())
    
    df = dataset['designs'].drop('source_file', axis=1, errors='ignore').merge(source_info, how='left')
    valid = df['source_file'].str.endswith('POOL1.fa')
    df['backbone_sample'] = df['pdb_file'].str.split('_').str[-1]
    df['backbone'] = df['pdb_file'].str.extract('(.*)_\d+$')[0]
    df.loc[~valid, 'backbone'] = df.loc[~valid, 'pdb_file']
    df.loc[~valid, 'backbone_sample'] = 0
    df['backbone_sample'] = df['backbone_sample'].astype(int)
    dataset['designs'] = df

def load_mass_photometry_data(file_list, exclude_negatives = True):
    for idx, file in enumerate(file_list):
    
        if idx == 0:
            df = pd.read_csv(file)
            df['design_name'] = file.split('/')[-1].split('.')[0]    
    
        else:
            tmp = pd.read_csv(file)
            tmp['design_name'] = file.split('/')[-1].split('.')[0]
            df = pd.concat([df, tmp])

    return df[df['calibrated_values']>= 0 ].reset_index(drop=True)

def process_mp_summary(results):
    return results[results['mass_kDa'] > 0].reset_index(drop=True)

def mp_summary_to_dict(results):
    expected_dict = {}
    
    for i in results.design_name.unique():
        l = []
        process = results[results.design_name == i].reset_index(drop=True)
        for idx, row in process.iterrows():
            l.append(row[['mass_kDa', 'stdev', 'counts']].tolist())
        expected_dict[i] = l

    return expected_dict

def mp_summary_to_df(results_f):
    results = pd.DataFrame(columns = ['design_name', 'mass_kDa', 'stdev', 'counts', 'skewness'])

    with open (results_f, 'r') as f:
        lines = f.readlines()
        for line in lines:
            if line[0] == '>':
                name = line.strip()[1:]
            else:
                values = parse_mp_result_line(line) # mass, std dev, counts, idk?
                if len(values) == 4:
                    results.loc[len(results)] = [name] + [float(x) for x in values]
        
    return results

def parse_mp_result_line(init_line):
    line = init_line.strip().split('\t')
    return [x.split(' ')[0] for x in line]


def plot_elution_ranges_by_class(df, x, y, x_line, y_line, upper, lower, color_by = 'Oligomer', palette = 'colorblind', metric='MW', x_range=None, y_range=None, save_path = None, figsize = None):
    #written by Basile Wicky
    #with paper_context():
    if figsize == None:
        figsize = (6,3)
    fig, ax = plt.subplots(ncols=2, sharey=True, figsize=figsize, gridspec_kw={'width_ratios': [3, 1]})
    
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
    ax[1].legend(
        handles, 
        labels,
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


def get_barcode_library_stats(dataset, stage = 'order', verbose = True, save_path = None):
    """
    calculates library statistics for input dataframes for the: 
    designs dataframe (stage == 'order'), 
    ngs dataframe (stage == 'ngs'),
    or the mass spec dataframe (stage == 'ms'). 
    
    If "verbose == True", then it will print out stats.
    
    
    
    Returns:
    if stage == 'order', there is no return
    if stage == 'ngs', then the processed ngs dataframe containing the corretly matched, in-frame barcodes will be returned
    if stage == 'ms', then the overall sec dataframe will be returned (with stats in columns), and the pivoted SEC-barcode dataframe will be returned for easy plotting
    
    """
    
    
    
    
    assert stage in ['order', 'ngs', 'ms'], "stages must be either 'order', 'ngs', or 'ms' to print stats from this function"
    
    df = dataset['designs']

    if stage == 'order':
        if 'barcodes_per_design' not in df.columns:
            df['barcodes_per_design'] = df.groupby('design_name')['barcode'].transform(len)
        
        if verbose == True:
            print('\nDesign stats:')
            print(f'# designs: {len(df.drop_duplicates("design_name"))}')

            print('\n\n\nBarcode stats:')
            print(f'total # barcodes: {len(df.drop_duplicates("barcode"))}')
            print(f'mean # of barcodes ordered per design: {df.drop_duplicates("design_name")["barcodes_per_design"].mean()}')
            print(f'median # of barcodes ordered per design: {df.drop_duplicates("design_name")["barcodes_per_design"].median()}')
            print(f'range ([min, max]) of # barcodes ordered per design: {[df.drop_duplicates("design_name")["barcodes_per_design"].min(), df.drop_duplicates("design_name")["barcodes_per_design"].max()]}')
            print('\n\n\n')   

       #with paper_context():
        fig, ax = plt.subplots(figsize = (2.7,2))
        with paper_context():
            sns.histplot(ax = ax, data=df, x='barcodes_per_design', discrete=True)
            ax.set(xlabel = '# barcodes per design', yscale = 'log')
            ax.tick_params(which='minor', left=False)
            if save_path != None:
                plt.savefig(os.path.join(save_path,'designs_input.svg'))
            plt.show()
    
    elif stage == 'ngs':
        designs = dataset['designs']
        df = dataset['matched_ngs']
        assert len(designs) > 0, 'You also have to supply a designs dataframe for matching of ngs data to what was ordered'
    
        #Filtering for only sequences that have been detected at least twice
        df = df[df['count'] >= 2].reset_index(drop=True)

        #Consolidating dataframe by dropping duplicate entries at the insert level
        df = df.drop_duplicates(subset=['insert_barcode', 'insert_from_barcode','mismapped_barcode']).reset_index(drop=True)
        df = df[df['insert_barcode'].isin(designs.barcode)].drop_duplicates('insert_barcode').reset_index(drop=True)

        #printing statistics
        if verbose == True:
            print('\nNGS mapping statistics:\n')
            print(f'number of correctly matched barcodes {len(df[df["mismapped_barcode"] == False])}')
            print(f'number of mismatched barcodes {len(df[df["mismapped_barcode"] == True])}')
            print(f'fraction of correctly matched barcodes {len(df[df["mismapped_barcode"] == False])/len(df)}')
            print('\n\n\n')
        
        
        
        
        
        #reducing dataframe to only correctly mapped barcodes 
        df = df[df['mismapped_barcode'] == False].drop_duplicates('insert_barcode').reset_index(drop=True)
        
        #Assigning # barcodes per design
        df['barcodes_per_design'] = df.groupby('design_name')['insert_barcode'].transform(len)
        good_ngs = df[(df['insert_barcode'].isin(designs.barcode)) & (df['insert_distance'] <= 5)].drop_duplicates('insert_barcode').reset_index(drop=True)
        

        # Grabbing median, mean, and range statistics
        median_ngs_codes = good_ngs.drop_duplicates('design_name')['barcodes_per_design'].median()
        mean_ngs_codes = good_ngs.drop_duplicates('design_name')['barcodes_per_design'].mean()
        range_ngs_codes = [good_ngs.drop_duplicates('design_name')['barcodes_per_design'].min(), good_ngs['barcodes_per_design'].max()]
        
        #printing statistics of filtered barcode set
        if verbose == True:
            print('\nBarcode NGS stats:\n')
            print(f'median barcodes per design (ordered): {median_ngs_codes}')
            print(f'mean barcodes per design (ordered): {median_ngs_codes}')
            print(f'range [min, max] of barcodes per design (ordered): {range_ngs_codes}')
            print(f'number of designs detected in NGS: {len(good_ngs.drop_duplicates("design_name"))}')
            print(f'number of barcodes detected in NGS: {len(good_ngs.drop_duplicates("insert_barcode"))}')
            print(f'fraction of correctly matched barcodes in designs {len(good_ngs)/len(df)}')
            print(f'percent of ordered barcodes that show up: {100 * len(good_ngs.drop_duplicates("insert_barcode"))/len(designs.drop_duplicates("barcode"))}')
            print(f'percent of ordered designs that show up: {100 * len(good_ngs.drop_duplicates("design_name"))/len(designs.drop_duplicates("design_name"))}')
            print('\n\n\n')
        
            #with paper_context():
            fig, ax = plt.subplots(figsize=(2.7,2))
            with paper_context():
                sns.histplot(ax = ax, data=good_ngs.drop_duplicates('design_name'), x='barcodes_per_design', discrete=True)
                ax.set_title('#barcodes per design on NGS', fontsize = 10)
                ax.set(xlabel = '# barcodes per design')
                if save_path != None:
                    plt.savefig(os.path.join(save_path,'ngs_barcodes_per_designs.svg'))
                plt.show()
            
        return good_ngs
    
    
    else:
        designs = dataset['designs']
        df = dataset['intensities']       
        #filtering  intensities.csv to return SEC data
        samples = dataset['samples']

        if 'stage' not in df.columns.tolist():
            sample_to_stage_dict = dict(zip(samples['sample'].tolist(), samples['stage'].tolist()))
            df['stage'] = df['sample'].map(sample_to_stage_dict)

        
        sample_to_fraction_center_dict = dict(zip(samples['sample'].tolist(), samples['fraction_center'].tolist()))
        df['fraction_center'] = df['sample'].map(sample_to_fraction_center_dict)
        sec = df[df['stage'] == 'SEC'].reset_index(drop=True)

        
        
        
        # Adding in # sec fractions a barcode appeared in 
        #also filtering based on # sec appearances
        
        sec['sec_appearances'] = sec.groupby('barcode')['sample'].transform(len)
        good_sec = sec[sec['sec_appearances'] >= 5].reset_index(drop=True)
        bulk_sec = sec.drop_duplicates('barcode').reset_index(drop=True)
        bulk_sec['barcodes_per_design'] = bulk_sec.groupby('design_name')['barcode'].transform(len)
        
        #printing out statistics for detection amongst SEC fractions
        if verbose == True:
            print('\nMS detection statistics: ')
            print(f'number of barcodes that were detected on MS: {len(sec.drop_duplicates("barcode"))}')
            print(f'number of designs that were detected on MS: {len(sec.drop_duplicates("design_name"))}')
            print(f'median number of barcodes per design: {bulk_sec.drop_duplicates("design_name")["barcodes_per_design"].median()}')
            print(f'mean number of barcodes per design: {bulk_sec.drop_duplicates("design_name")["barcodes_per_design"].mean()}')
            print(f'range ([min, max]) of number of barcodes per design: {[bulk_sec.drop_duplicates("design_name")["barcodes_per_design"].min(), bulk_sec.drop_duplicates("design_name")["barcodes_per_design"].max()]}')
            print('\n\n')
            
            print('SEC-MS detection statistics')
            print(f'number of barcodes that were detected in ≥5 SEC fractions: {len(good_sec.drop_duplicates("barcode"))}')
            print(f'number of designs that were detected in ≥5 SEC fractions: {len(good_sec.drop_duplicates("design_name"))}')
            
            print('\n\n\n')
            fig, ax = plt.subplots(figsize = (2,1.7))
            with paper_context():
                sns.histplot(ax = ax, data=sec.drop_duplicates('barcode'), x='sec_appearances', discrete=True)
                ax.set(title = '# sec fractions containing barcode',
                       xlabel  = '# sec fractions containing barcode')
                plt.show()

            fig, ax = plt.subplots(figsize = (2,1.7))
            with paper_context():
                sns.histplot(ax = ax, data=bulk_sec.drop_duplicates("design_name"), x='barcodes_per_design', discrete=True)
                ax.set(title = '#barcodes detected per design (SEC-MS)')
                plt.show()

        
        
        # Getting stats for which designs appear overall & the barcdoes associated with them:
        df_uniq_designs = bulk_sec.sort_values('barcodes_per_design', ascending=False).drop_duplicates('design_name', keep='first').reset_index(drop=True)
        df_uniq_designs['barcode_cum_sum'] = df_uniq_designs['barcodes_per_design'].cumsum()
        num_designs_50percent_codes = len(df_uniq_designs[df_uniq_designs['barcode_cum_sum'] <= df_uniq_designs['barcode_cum_sum'].max()//2])
        
        
        num_uniq_barcodes = len(bulk_sec)
        
        if verbose == True:
            print(f'total number of unique barcodes detected: {num_uniq_barcodes}')
            print(f'total number of  designs detected: {len(df_uniq_designs)}')
            
            print(f'# designs accounting for 50% of all barcodes: {num_designs_50percent_codes}')
            print(f'% designs accounting for 50% of all barcodes: {100 * num_designs_50percent_codes/len(df_uniq_designs)}')
            
            #showing plot of skew of barcode distribution
            fig, ax = plt.subplots(figsize = (2,1.7))
            with paper_context():
                sns.lineplot(ax = ax, x=df_uniq_designs.index, y=df_uniq_designs.barcode_cum_sum)
                ax.axhline(y=num_uniq_barcodes//2, linestyle = '--', color ='r', label="50% of all barcodes detected")
                ax.set(xlabel = 'design number', 
                       ylabel = 'cumulative # barcodes',
                       title = 'Skew of the distribution \nof barcodes/design')
                ax.legend()
                sns.move_legend(ax, 'upper left', bbox_to_anchor=(1,1))
                plt.show()
        
        # Making a dataframe of rows consisting of barcodes and columns of the normalized+baselincorrected intensity of
        # the barcode in each analyzed sec fraction. 

        if 'barcode_area_norm' not in sec.columns.tolist():
            sec['barcode_area_max'] = sec.groupby('barcode')['Precursor.Quantity'].transform('max')
            sec['barcode_area_min'] = sec.groupby('barcode')['Precursor.Quantity'].transform('min')
            sec['barcode_area_norm'] = (sec['Precursor.Quantity'] - sec['barcode_area_min'])  / (sec['barcode_area_max'] - sec['barcode_area_min'])

        sec_bc = sec[['design_name', 
                     'barcode', 
                     'fraction_center', 
                     'barcode_area_norm']].pivot(index = 'barcode', 
                                                 columns = 'fraction_center', 
                                                 values = 'barcode_area_norm')
        sec_bc = sec_bc.reset_index().merge(sec[['design_name', 'barcode']], on='barcode').drop_duplicates().reset_index(drop=True)
        sec_bc['vol_at_max'] = sec_bc[[i for i in sec_bc.columns if i not in ['barcode', 'design_name']]].idxmax(axis=1)
        sec_bc['vol_at_max'] = pd.to_numeric(sec_bc['vol_at_max'])
        sec_bc['barcodes_per_design'] = sec_bc.groupby('design_name')['barcode'].transform(len)
        
        sec_bc['mean_vol_at_max'] = sec_bc.groupby('design_name')['vol_at_max'].transform('mean')
        sec_bc['median_vol_at_max'] = sec_bc.groupby('design_name')['vol_at_max'].transform('median')
        sec_bc['std_dev_vol_at_max'] = sec_bc.groupby('design_name')['vol_at_max'].transform('std')
        sec_bc['%CV'] = 100* sec_bc['std_dev_vol_at_max'] /sec_bc['mean_vol_at_max']
        sec_bc['elution_volume_stderr'] = sec_bc.groupby('design_name')['vol_at_max'].transform('sem')
        sec_bc['elution_volume_variance'] = sec_bc.groupby('design_name')['vol_at_max'].transform('var')

        #printing out stats
        designs_sec_bc = sec_bc.drop_duplicates('design_name').reset_index(drop=True)
        
        if verbose == True:
            print(f'number of designs with CV < 10%: {len(designs_sec_bc[designs_sec_bc["%CV"] < 10])}')
            print(f'% of designs with CV < 10%: {100*len(designs_sec_bc[designs_sec_bc["%CV"] < 10]) / len(designs_sec_bc)} ')

        return sec, sec_bc