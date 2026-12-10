"""Wasserstein distances between samples (pl.tl.wasserstein_distance)."""
import itertools
import re
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy.stats import spearmanr

import pilotpy as pl
from conftest import N_SAMPLES, make_adata, run_distances, sample_time


def test_version_is_the_same_everywhere():
    """The version in the package, the docs and CITATION.cff must be the same."""
    root = Path(__file__).resolve().parents[1]
    files = {'docs/source/conf.py': r"release = '([^']+)'",
             'CITATION.cff': r"(?m)^version: (\S+)"}
    if not (root / 'CITATION.cff').exists():
        pytest.skip('repository files not found (tests run outside the repository)')
    for name, pattern in files.items():
        version = re.search(pattern, (root / name).read_text(encoding='utf-8')).group(1)
        assert pl.__version__ == version, name


def test_distance_matrix_is_a_distance(adata):
    run_distances(adata)
    emd = np.asarray(adata.uns['EMD'])
    assert emd.shape == (N_SAMPLES, N_SAMPLES)
    assert np.isfinite(emd).all()
    assert np.allclose(emd, emd.T)
    assert np.allclose(np.diag(emd), 0)
    assert (emd >= -1e-12).all()
    # exact optimal transport is a metric: triangle inequality
    for i, j, k in itertools.combinations(range(N_SAMPLES), 3):
        assert emd[i, k] <= emd[i, j] + emd[j, k] + 1e-9


def test_results_stored(adata):
    run_distances(adata)
    for key in ['EMD', 'EMD_df', 'cost', 'proportions', 'annot', 'data', 'real_labels',
                'sample_metadata', 'wasserstein_params']:
        assert key in adata.uns, key
    proportions = adata.uns['proportions']
    assert len(proportions) == N_SAMPLES
    for p in proportions.values():
        assert np.isclose(np.sum(p), 1) and (np.asarray(p) > 0).all()
    assert list(adata.uns['EMD_df'].index) == list(proportions.keys())
    assert len(adata.uns['real_labels']) == N_SAMPLES
    cost = np.asarray(adata.uns['cost'], dtype=float)
    assert cost.shape == (4, 4) and np.allclose(np.diag(cost), 0)
    meta = adata.uns['sample_metadata']
    assert {'age', 'sex', 'batch'} <= set(meta.columns)
    assert adata.uns['wasserstein_params']['cost_method'] == 'centroid'


def test_distances_follow_the_hidden_time(adata):
    """Samples close in time have close cell type proportions, so small distances."""
    run_distances(adata)
    t = sample_time(adata)
    emd = np.asarray(adata.uns['EMD'])
    iu = np.triu_indices(N_SAMPLES, 1)
    rho = spearmanr(emd[iu], np.abs(t[:, None] - t[None, :])[iu]).correlation
    assert rho > 0.5


def test_same_proportions_give_distance_zero():
    a = make_adata(n_samples=4)
    # sample S01 becomes an exact copy of the cells of sample S00
    s0 = a[a.obs['sampleID'] == 'S00'].copy()
    s0.obs_names = [n + '_copy' for n in s0.obs_names]
    s0.obs['sampleID'] = 'S01'
    rest = a[a.obs['sampleID'] != 'S01']
    b = ad.concat([rest, s0])
    b.obs['sampleID'] = b.obs['sampleID'].astype('category')
    run_distances(b)
    emd = b.uns['EMD_df']
    assert np.isclose(emd.loc['S00', 'S01'], 0, atol=1e-9)
    assert emd.loc['S00', 'S02'] > 0


def test_numpy_and_dataframe_embedding_give_same_distances(adata):
    """Regression: a numpy embedding failed with "'numpy.ndarray' object has no attribute 'columns'"."""
    run_distances(adata)
    emd_numpy = np.asarray(adata.uns['EMD']).copy()
    adata.obsm['X_pca'] = pd.DataFrame(adata.obsm['X_pca'], index=adata.obs_names,
                                       columns=[f'PC{i}' for i in range(10)])
    run_distances(adata)
    assert np.allclose(adata.uns['EMD'], emd_numpy)


def test_deterministic(adata):
    run_distances(adata)
    first = np.asarray(adata.uns['EMD']).copy()
    run_distances(adata)
    assert np.array_equal(first, adata.uns['EMD'])


@pytest.mark.parametrize('regularized', ['unreg', 'sinkhorn', 'sinkhorn_divergence', 'unbalanced'])
def test_transport_methods(adata, regularized):
    run_distances(adata, regularized=regularized)
    emd = np.asarray(adata.uns['EMD'])
    assert emd.shape == (N_SAMPLES, N_SAMPLES)
    # the regularized methods are approximate, so symmetric up to ~1e-6
    assert np.isfinite(emd).all() and np.allclose(emd, emd.T, atol=1e-4)
    # the samples furthest apart in time are further apart than neighbours
    assert emd[0, -1] > emd[0, 1]


@pytest.mark.parametrize('cost_method, extra', [
    ('centroid', {'centroid': 'mean'}),
    ('centroid', {'centroid': 'sum'}),
    ('centroid', {'metric': 'euclidean', 'n_pcs': 5}),
    ('distribution', {'max_cells': 100}),
    ('graph', {'n_neighbors_cost': 10}),
    ('expression', {'n_genes': 40}),
    ('jaccard', {'n_markers': 10}),
])
def test_cost_methods(adata, cost_method, extra):
    run_distances(adata, cost_method=cost_method, **extra)
    cost = np.asarray(adata.uns['cost'], dtype=float)
    assert cost.shape == (4, 4)
    assert np.isfinite(cost).all() and np.allclose(cost, cost.T, atol=1e-8)
    assert np.allclose(np.diag(cost), 0, atol=1e-8)
    emd = np.asarray(adata.uns['EMD'])
    assert emd[0, -1] > emd[0, 1]


def test_precomputed_cost(adata):
    cells = sorted(adata.obs['cell_type'].unique())
    values = np.ones((len(cells), len(cells)))
    np.fill_diagonal(values, 0)
    cost = pd.DataFrame(values, index=cells, columns=cells)
    run_distances(adata, cost_method='precomputed', cost=cost)
    stored = adata.uns['cost'].loc[cells, cells]
    assert np.allclose(stored.values, cost.values)


def test_rerun_removes_old_trajectory(adata_traj):
    assert 'pseudotime' in adata_traj.uns
    run_distances(adata_traj, metric='euclidean')
    for key in ['embedding', 'principal_graph', 'pseudotime', 'root_node']:
        assert key not in adata_traj.uns


@pytest.mark.parametrize('kwargs, message', [
    ({'clusters_col': 'missing'}, 'not a column'),
    ({'emb_matrix': 'X_missing'}, 'not in adata.obsm'),
    ({'metric': 'not_a_metric'}, 'Unknown metric'),
    ({'cost_method': 'not_a_method'}, 'Unknown cost_method'),
    ({'n_pcs': 50}, 'n_pcs'),
])
def test_clear_errors(adata, kwargs, message):
    with pytest.raises(ValueError, match=message):
        run_distances(adata, **kwargs)
