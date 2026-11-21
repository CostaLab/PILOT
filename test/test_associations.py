"""Clinical variables along the trajectory (pl.tl.correlation_with_trajectory)."""
import numpy as np
import pytest

import pilotpy as pl
from conftest import path_from_root

COLUMNS = ['Feature', 'Type', 'Level', 'Test', 'Statistic', 'P_value', 'Adjusted_P_value',
           'N_samples', 'N_groups', 'Note']


@pytest.fixture
def result(adata_traj):
    pl.tl.cell_importance_calculation(adata_traj)
    return pl.tl.correlation_with_trajectory(adata_traj, show_skipped=False)


def test_table_format(result):
    assert set(COLUMNS) <= set(result.columns)
    assert result['P_value'].between(0, 1).all()
    assert (result['Adjusted_P_value'] >= result['P_value'] - 1e-12).all()
    assert result['P_value'].is_monotonic_increasing or \
        result['Adjusted_P_value'].is_monotonic_increasing


def test_types_and_skipped_columns(result):
    types = dict(zip(result['Feature'], result['Type']))
    assert types['age'] == 'numeric'
    assert types['sex'] == 'categorical'
    assert types['status'] == 'categorical'
    # the sample ID and the cell type are not sample variables
    assert 'sampleID' not in types and 'cell_type' not in types


def test_finds_the_true_variables(result):
    p = dict(zip(result['Feature'], result['Adjusted_P_value']))
    assert p['age'] < 0.01
    assert p['status'] < 0.01
    # random variables are not significant
    assert p['sex'] > 0.05 and p['batch'] > 0.05


def test_numeric_matches_old_function(adata_traj, result):
    old = pl.tl.correlation_numeric_with_trajectory(adata_traj, sample_col='sampleID',
                                                    features=['age'])
    new = result.set_index('Feature').loc['age', 'P_value']
    assert np.isclose(new, float(old.set_index('Feature').loc['age', 'Spearman_PValue']))


def test_features_list(adata_traj):
    pl.tl.cell_importance_calculation(adata_traj)
    res = pl.tl.correlation_with_trajectory(adata_traj, features=['age', 'sex'],
                                            show_skipped=False)
    assert set(res['Feature']) == {'age', 'sex'}


def test_branch_uses_only_its_samples(adata_traj):
    path = path_from_root(adata_traj)
    samples = pl.tl.select_branch(adata_traj, nodes=path[:max(2, len(path) // 2)],
                                  min_samples=3, verbose=False)
    pl.tl.cell_importance_calculation(adata_traj)
    res = pl.tl.correlation_with_trajectory(adata_traj, features=['age'], show_skipped=False)
    assert int(res['N_samples'].iloc[0]) == len(samples)


def test_associations_plot(adata_traj):
    pl.tl.cell_importance_calculation(adata_traj)
    pl.tl.correlation_with_trajectory(adata_traj, show_skipped=False)
    pl.pl.trajectory_associations(adata_traj, top=3, show=False)
