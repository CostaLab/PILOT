"""Trajectory, principal graph, pseudotime, branches and cell type importance."""
import glob
from collections import deque

import numpy as np
import pandas as pd
import pytest
from scipy.stats import spearmanr

import pilotpy as pl
from conftest import N_SAMPLES, path_from_root, sample_time


def _pseudotime(adata):
    return np.asarray(adata.uns['pseudotime'], dtype=float)


def test_trajectory_and_pseudotime_follow_the_hidden_time(adata_traj):
    emb = np.asarray(adata_traj.uns['embedding'])
    assert emb.shape[0] == N_SAMPLES and np.isfinite(emb).all()
    pt = _pseudotime(adata_traj)
    assert pt.shape == (N_SAMPLES,) and np.isfinite(pt).all() and pt.min() >= 0
    rho = spearmanr(pt, sample_time(adata_traj)).correlation
    assert rho > 0.8, rho


def test_root_is_at_the_controls(adata_traj):
    pt = _pseudotime(adata_traj)
    status = np.asarray(adata_traj.uns['real_labels'])
    assert pt[status == 'control'].mean() < pt[status == 'mild'].mean() < pt[status == 'severe'].mean()
    assert 'root_node' in adata_traj.uns


def test_trajectory_is_reproducible(adata_traj):
    emb = np.asarray(adata_traj.uns['embedding']).copy()
    pl.tl.trajectory_calculation(adata_traj, recompute=True)
    assert np.allclose(emb, adata_traj.uns['embedding'])


def test_sample_nodes(adata_traj):
    nodes = pl.tl.sample_nodes(adata_traj)
    assert len(nodes) == N_SAMPLES
    assert {'sampleID', 'node', 'status', 'pseudotime'} <= set(nodes.columns)
    assert set(nodes['sampleID']) == set(adata_traj.obs['sampleID'].astype(str))
    n_nodes = np.asarray(adata_traj.uns['principal_graph']['NodePositions']).shape[0]
    assert nodes['node'].between(0, n_nodes - 1).all()


def test_select_branch(adata_traj):
    path = path_from_root(adata_traj)
    first_half = path[:max(2, len(path) // 2)]
    samples = pl.tl.select_branch(adata_traj, nodes=first_half, name='early', min_samples=3,
                                  verbose=False)
    nodes = pl.tl.sample_nodes(adata_traj)
    expected = set(nodes.loc[nodes['node'].isin(first_half), 'sampleID'].astype(str))
    assert set(samples) == expected
    assert adata_traj.uns['branch']['name'] == 'early'
    # only the samples of the branch are used, in the order of the pseudotime
    pl.tl.cell_importance_calculation(adata_traj)
    orders = adata_traj.uns['orders']
    assert set(orders['sampleID'].astype(str)) == expected
    # nodes=None uses all samples again
    pl.tl.select_branch(adata_traj, nodes=None, verbose=False)
    assert 'branch' not in adata_traj.uns
    pl.tl.cell_importance_calculation(adata_traj)
    assert len(adata_traj.uns['orders']) == N_SAMPLES


def test_select_branch_errors(adata_traj):
    with pytest.raises(ValueError, match='do not exist'):
        pl.tl.select_branch(adata_traj, nodes=[999], verbose=False)


def test_cell_importance_finds_the_changing_cell_types(adata_traj):
    pl.tl.cell_importance_calculation(adata_traj)
    result = adata_traj.uns['cell_importance']
    assert set(adata_traj.uns['cellnames']) <= {'T', 'B', 'Mono', 'Fib'}
    target = pd.DataFrame(result['target'])
    x = np.asarray(result['x'], dtype=float)
    # T cells go down and monocytes go up along the trajectory
    assert spearmanr(x, target.loc['T'].astype(float)).correlation < -0.6
    assert spearmanr(x, target.loc['Mono'].astype(float)).correlation > 0.6
    # the saved report: T cells and monocytes are the most significant
    reports = glob.glob('Results_PILOT/**/Cell_type_Report/Cells_Importance_Report.csv',
                        recursive=True)
    assert len(reports) == 1
    table = pd.read_csv(reports[0])
    top = table.sort_values('adjusted P-value')['Cell name'].head(2)
    assert set(top) == {'T', 'Mono'}


def test_plots_run(adata_traj):
    """The main plots work on the result (no picture is checked)."""
    pl.tl.cell_importance_calculation(adata_traj)
    pl.pl.trajectory(adata_traj, show=False)
    pl.pl.principal_graph(adata_traj, show=False)
    pl.pl.trajectory_variable(adata_traj, 'age', show=False)
    pl.pl.trajectory_variable(adata_traj, 'sex', show=False)
    pl.pl.cell_importance_grid(adata_traj, show=False)
    pl.pl.heatmap_proportions(adata_traj, show=False)
    pl.tl.umap_calculation(adata_traj)
    assert np.asarray(adata_traj.uns['umap_samples']).shape == (N_SAMPLES, 2)


def test_fit_principal_graph_name():
    """The correct name works, the old misspelled name still works, and the
    plot function does not hide pl.tl.fit_principal_graph."""
    assert pl.pl.fit_principal_graph is pl.pl.fit_pricipla_graph
    assert pl.tl.fit_principal_graph is not pl.pl.fit_principal_graph
    assert pl.tl.fit_principal_graph.__module__.endswith('Trajectory')
