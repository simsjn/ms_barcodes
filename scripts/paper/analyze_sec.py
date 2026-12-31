import numpy as np
import pandas as pd
from itertools import groupby
import warnings


def get_trace_metrics(df_traces, crap_threshold=0.4, consensus_gate='Y_count < 4'):

    def longest_true_run(xs):
        """From SO 16733236
        """
        return max(sum(i for i in g if i) for k,g in groupby(xs))

    crap = (df_traces
     .interpolate(axis=1, limit_direction='both')
     .pipe(find_crap, threshold=crap_threshold)
    )
    return (df_traces[[]]
     .reset_index()
     .assign(num_missing=lambda x: df_traces.isnull().sum(axis=1).values)
     .assign(max_consecutive_missing=lambda x: 
        df_traces.isnull().apply(longest_true_run, axis=1).values)
     .assign(Y_count=lambda x: x['barcode'].str.count('Y'))
     .assign(crap=crap)
     .assign(consensus_gate=lambda x: x.eval(consensus_gate))
     .assign(num_ms_barcodes=lambda x: 
        x.groupby('design_name')['barcode'].transform('size'))
     .assign(num_consensus_barcodes=lambda x: 
        x.groupby('design_name')['consensus_gate'].transform('sum'))
     .assign(peak_center=find_smoothed_peaks(df_traces))
     )


def get_consensus(df_traces, method='median'):
    # consensus traces: normalize sum to 1, median, normalize sum
    # to 1 again
    if method == 'median':
        with warnings.catch_warnings():
            warnings.simplefilter('ignore', category=RuntimeWarning)
            return (df_traces
             .pipe(lambda x: x.div(x.sum(axis=1), axis=0))
             .groupby('design_name')
             .apply(lambda x: x.median())
             .dropna(how='all')
             .pipe(lambda x: x.div(x.sum(axis=1), axis=0))
            )
    else:
        raise NotImplementedError(method)


def get_consensus_metrics(df_consensus, df_traces, deviation_threshold=0.02):
    import pandas as pd

    l2 = ((df_consensus**2).sum(axis=1)**0.5).rename('l2_norm')

    # calculate earthmover distance with missing data...
    wass_distance = classify_sec.calculate_wasserstein_distance(df_consensus, df_traces)
    mean_wass_distance = wass_distance.groupby('design_name').mean().rename('mean_wass_distance')

    df_traces_l1 = df_traces.div(df_traces.sum(axis=1), axis=0)
    abs_distance = (df_consensus - df_traces_l1).abs().sum(axis=1).rename('abs_distance')
    mean_abs_distance = abs_distance.groupby('design_name').mean().rename('mean_abs_distance')

    # barcode elution peak distribution stats
    gb = (df_traces
    .assign(peak_center=classify_sec.find_smoothed_peaks)
    .groupby('design_name')['peak_center']
    )
    barcode_stats = [
        gb.mean().rename('barcode_peak_mean'), 
        gb.median().rename('barcode_peak_median'),
        gb.std().rename('barcode_peak_std'), 
        gb.sem().rename('barcode_peak_sem'),
    ]
    
    # how many fractions deviate from consensus by more than a threshold?
    deviation_count = (df_traces_l1
    .pipe(lambda x: (x - df_consensus).abs() > deviation_threshold)
    .sum(axis=1).rename('deviation_count')
    )
    mean_deviation_count = (deviation_count.reset_index()
     .groupby('design_name')['deviation_count'].mean()
     .rename('mean_deviation_count'))

    df_consensus_metrics = (pd.concat([
        l2, mean_wass_distance, mean_abs_distance, mean_deviation_count, 
        integrate_fractions(df_consensus),
        ] + barcode_stats, axis=1)
     .assign(peak_center=classify_sec.find_smoothed_peaks(df_consensus))
     .reset_index()
    )
    cols = ['design_name'] + [x for x in df_consensus_metrics if x != 'design_name']
    return df_consensus_metrics[cols]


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



def find_smoothed_peaks(df_traces, width=1, num_pts=1000):
    """Finds peaks of smoothed linear interpolation of traces (missing values dropped before 
    interpolation).
    """
    arr = []
    for _, row in df_traces.iterrows():
        row = row.dropna()
        xs = row.index.astype(float)
        ys = row.values

        # if there's just one valid data point, call it the center
        if xs.max() == xs.min():
            arr += [xs.max()]
            continue

        xs_resamp = np.linspace(xs.min(), xs.max(), num_pts)
        ys_resamp = np.interp(xs_resamp, xs, ys)
        window = int(num_pts * (width / (xs.max() - xs.min())))
        ys_resamp_smooth = np.convolve(ys_resamp, np.ones(window) / window, mode='same')
        center = xs_resamp[np.argmax(ys_resamp_smooth)]
        arr += [center]
    return arr


def calculate_wasserstein_distance(df_consensus, df_traces):
    from scipy.stats import wasserstein_distance
    import numpy as np
    import pandas as pd

    arr = []
    # broadcast consensus to match individual traces
    it = zip((df_consensus - 0*df_traces).values, df_traces.values)
    for u_weights, v_weights in it:
        # completely missing
        if np.isnan(u_weights).all() or np.isnan(v_weights).all():
            arr += [np.nan]
            continue
        # get rid of missing values
        centers = df_consensus.columns
        # earthmover units are prob. density x bin spacing, so set the support to 0-1
        # (roughly square)
        centers = (centers - centers.min()) / (centers.max() - centers.min())
        u, u_weights = zip(*[xy for xy in zip(centers, u_weights) if not np.isnan(xy[1])])
        v, v_weights = zip(*[xy for xy in zip(centers, v_weights) if not np.isnan(xy[1])])
        arr += [wasserstein_distance(u, v, u_weights, v_weights)]
    return pd.Series(arr, index=df_traces.index, name='wass_distance')

def find_crap(df_traces, threshold=0.65):
    from scipy.ndimage import minimum_filter
    from scipy.signal import convolve
    deltas = np.diff(df_traces, axis=1)
    deltas_local_min = minimum_filter(np.abs(deltas), size=(1, 2)).max(axis=1)
    deltas_opposites = convolve(deltas, [[1, -1]]).max(axis=1)
    crap = deltas_local_min > threshold
    return crap


def find_peaks(df_traces, smooth=2):
    from scipy.ndimage import convolve
    weights = np.ones((1, 3)) / 3
    X = df_traces.values
    for _ in range(smooth):
        X = convolve(X, weights, mode='nearest')
    X = (X.T / X.max(axis=1)).T
    # df_traces_smooth = pd.DataFrame(X, index=df_traces.index, columns=df_traces.columns)
    peaks = pd.Series(df_traces.columns.values[np.argmax(X, axis=1)], index=df_traces.index)
    return peaks