"""Shared test data for the pilotpy tests.

The tests use a small synthetic single-cell data set with a known answer, so
they are fast (no download) and can check that PILOT finds the right result:

- 24 samples on a hidden time t from 0 to 1, status 'control' -> 'mild' -> 'severe';
- 4 cell types; along t the T cells go down and the monocytes go up,
  the B cells and fibroblasts stay the same;
- sample variables: 'age' grows with t, 'sex' and 'batch' are random;
- a 10-dimensional embedding (adata.obsm['X_pca']) and small counts (adata.X).

PILOT writes a 'Results_PILOT' folder in the working directory, so every test
runs in its own temporary folder.
"""
import matplotlib
matplotlib.use('Agg')

from collections import deque

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import pytest

import pilotpy as pl

CELL_TYPES = ['T', 'B', 'Mono', 'Fib']
N_SAMPLES = 24
CELLS_PER_SAMPLE = 80
N_GENES = 40


def make_adata(n_samples=N_SAMPLES, cells_per_sample=CELLS_PER_SAMPLE, seed=0):
    """Synthetic data with a known trajectory (see the module docstring)."""
    rng = np.random.default_rng(seed)
    centers = rng.normal(0, 3, size=(len(CELL_TYPES), 10))
    # every cell type has its own 10 marker genes
    gene_rates = np.full((len(CELL_TYPES), N_GENES), 0.5)
    for k in range(len(CELL_TYPES)):
        gene_rates[k, 10 * k:10 * (k + 1)] = 8.0

    obs, emb, counts = [], [], []
    for i in range(n_samples):
        t = i / (n_samples - 1)
        status = 'control' if t < 1 / 3 else ('mild' if t < 2 / 3 else 'severe')
        weights = np.array([3 - 2 * t, 1.0, 1 + 2 * t, 1.0])
        types = rng.choice(len(CELL_TYPES), size=cells_per_sample, p=weights / weights.sum())
        sample = f'S{i:02d}'
        age = 40 + 30 * t + rng.normal(0, 2)
        sex = rng.choice(['female', 'male'])
        batch = rng.choice(['b1', 'b2'])
        for k in types:
            obs.append({'cell_type': CELL_TYPES[k], 'sampleID': sample, 'status': status,
                        'age': age, 'sex': sex, 'batch': batch, 'time': t})
            emb.append(centers[k] + rng.normal(0, 0.5, size=10))
            counts.append(rng.poisson(gene_rates[k]))

    obs = pd.DataFrame(obs)
    obs.index = [f'cell{j}' for j in range(len(obs))]
    for col in ['cell_type', 'sampleID', 'status', 'sex', 'batch']:
        obs[col] = obs[col].astype('category')
    adata = ad.AnnData(X=np.asarray(counts, dtype=np.float32), obs=obs)
    adata.var_names = [f'gene{g}' for g in range(N_GENES)]
    adata.obsm['X_pca'] = np.asarray(emb)
    return adata


def run_distances(adata, **kwargs):
    params = dict(emb_matrix='X_pca', clusters_col='cell_type', sample_col='sampleID',
                  status='status')
    params.update(kwargs)
    pl.tl.wasserstein_distance(adata, **params)
    return adata


def run_trajectory(adata):
    """Distances, trajectory, principal graph and pseudotime (root: control)."""
    run_distances(adata)
    pl.pl.trajectory(adata, show=False)
    pl.pl.fit_principal_graph(adata, source_node='auto', root_status='control', show=False)
    return adata


def sample_time(adata):
    """The hidden time t of every sample, in the order of adata.uns['EMD']."""
    order = list(adata.uns['proportions'].keys())
    t = adata.obs.groupby('sampleID', observed=True)['time'].first()
    return t.loc[order].values


def path_from_root(adata):
    """Nodes of the principal graph on the path from the root to the node of the last sample."""
    graph = adata.uns['principal_graph']
    neighbours = {}
    for a, b in np.asarray(graph['Edges']):
        neighbours.setdefault(int(a), []).append(int(b))
        neighbours.setdefault(int(b), []).append(int(a))
    root = int(adata.uns['root_node'])
    nodes = pl.tl.sample_nodes(adata)
    end = int(nodes.sort_values('pseudotime')['node'].iloc[-1])
    previous, queue = {root: None}, deque([root])
    while queue:
        node = queue.popleft()
        for nxt in neighbours.get(node, []):
            if nxt not in previous:
                previous[nxt] = node
                queue.append(nxt)
    path, node = [], end
    while node is not None:
        path.append(node)
        node = previous[node]
    return path[::-1]


@pytest.fixture(autouse=True)
def _in_tmp_folder(tmp_path, monkeypatch):
    """Run every test in its own empty folder, and close its figures."""
    monkeypatch.chdir(tmp_path)
    yield
    plt.close('all')


@pytest.fixture
def adata():
    return make_adata()


@pytest.fixture(scope='session')
def _trajectory_done(tmp_path_factory):
    import os
    old = os.getcwd()
    os.chdir(tmp_path_factory.mktemp('trajectory'))
    try:
        result = run_trajectory(make_adata())
    finally:
        os.chdir(old)
    return result


@pytest.fixture
def adata_traj(_trajectory_done):
    """Data after the distances, trajectory, principal graph and pseudotime
    (computed once, every test gets its own copy)."""
    return _trajectory_done.copy()
