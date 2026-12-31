import numpy as np
from tqdm.auto import tqdm

from .pdb_tools import (concatenate_chains, read_pdb,
                        renumber_residues_atomframe, write_multimodel_pdb,
                        write_pdb)


def find_rigid_transform(A, B):
    assert A.shape == B.shape, "Point sets do not have the same shape"

    # 1. Find the centroids of both sets A and B
    centroid_A = np.mean(A, axis=0)
    centroid_B = np.mean(B, axis=0)

    # 2. Translate points to their centroids
    A_centered = A - centroid_A
    B_centered = B - centroid_B

    # 3. Compute the covariance matrix
    H = A_centered.T @ B_centered

    # 4. Use SVD to find the rotation matrix
    U, _, Vt = np.linalg.svd(H)
    R = Vt.T @ U.T

    # Ensure a right-handed coordinate system
    if np.linalg.det(R) < 0:
        Vt[-1, :] *= -1
        R = Vt.T @ U.T

    # 5. Calculate the translation vector
    t = centroid_B - R @ centroid_A

    return R, t


def add_symmetry_scores(df, pdb_col, progress=tqdm):
    defect = []
    head_to_tail = []
    for f in progress(df[pdb_col]):
        result = calculate_symmetry_defect(f)
        if result is None:
            defect += [None]
            head_to_tail += [None]
        else:
            defect += [result[0]]
            head_to_tail += [result[1]]
    return df.assign(defect=defect, head_to_tail=head_to_tail)


def calculate_symmetry_defect(pdb_filename):
    df_pdb = read_pdb(pdb_filename).query('atom_name == "CA"')
    chains = [x for _, x in df_pdb.groupby('chain')]
    if len(chains) == 1:
        return None
    xyz = lambda x: x[['x', 'y', 'z']].values
    # c, R, t = umeyama(xyz(chains[0]), xyz(chains[1]))
    # # apply the chain A->B transformation to all coordinates
    # all_xyz = xyz(df_pdb)
    # rotated_xyz = all_xyz@R + t
    # # compare original coords to rotated coords
    # atom_distances = all_xyz - np.roll(rotated_xyz, -len(chains[0]), 0)
    # defect = ((atom_distances**2).sum(axis=1)**0.5).mean()

    M = np.array([xyz(x) for x in chains]).mean(axis=0)

    # Center the data by subtracting the mean
    M_centered = M - np.mean(M, axis=0)
    # Perform SVD
    U, S, Vt = np.linalg.svd(M_centered)
    defect = (S[1] + S[2]) / S[0]
    centrality = np.linalg.norm(M_centered, axis=1).mean()

    return defect, centrality


def debug_defect_calculation(pdb_filename, pdb_output):
    af = read_pdb(pdb_filename).query('atom_name == "CA"')
    chains = [x for _, x in af.groupby('chain')]
    if len(chains) == 1:
        return 0
    xyz = lambda x: x[['x', 'y', 'z']].values
    c, R, t = umeyama(xyz(chains[0]), xyz(chains[1]))
    # apply the chain A->B transformation to all coordinates
    all_xyz = xyz(af)
    rotated_xyz = all_xyz@R + t
    
    af_rotate = af.copy()
    af_rotate[['x', 'y', 'z']] = np.roll(rotated_xyz, -len(chains[0]), 0)
    
    write_multimodel_pdb(pdb_output, af, af_rotate, reassign_chains=False)
    

def superimpose(xyz_target, xyz_mobile):
    """Superimpose the mobile coordinates onto the target.
    """
    import pyRMSD.RMSDCalculator
    coord_set = np.array([xyz_target, xyz_mobile])
    calc = pyRMSD.RMSDCalculator.RMSDCalculator('QCP_SERIAL_CALCULATOR', coord_set)
    rmsds, xformed = calc.oneVsTheOthers(0, get_superposed_coordinates=True)
    return rmsds[0], xformed[1]


def umeyama(P, Q):
    """https://gist.github.com/nh2/bc4e2981b0e213fefd4aaa33edfb3893
    """
    assert P.shape == Q.shape
    n, dim = P.shape

    centeredP = P - P.mean(axis=0)
    centeredQ = Q - Q.mean(axis=0)

    C = np.dot(np.transpose(centeredP), centeredQ) / n

    V, S, W = np.linalg.svd(C)
    d = (np.linalg.det(V) * np.linalg.det(W)) < 0.0

    if d:
        S[-1] = -S[-1]
        V[:, -1] = -V[:, -1]

    R = np.dot(V, W)

    varP = np.var(P, axis=0).sum()
    c = 1/varP * np.sum(S) # scale factor

    t = Q.mean(axis=0) - P.mean(axis=0).dot(c*R)

    return c, R, t
