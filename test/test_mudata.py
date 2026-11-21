"""MuData export and import (pl.tl.to_mudata, pl.tl.from_mudata)."""
import numpy as np
import pytest

import pilotpy as pl
from conftest import make_adata, run_distances

md = pytest.importorskip('mudata')


def test_round_trip_keeps_the_results(adata_traj):
    pl.tl.to_mudata(adata_traj, path='pilot.h5mu')
    back = pl.tl.from_mudata('pilot.h5mu')
    for key in ['EMD', 'embedding', 'pseudotime']:
        assert np.allclose(np.asarray(back.uns[key], dtype=float),
                           np.asarray(adata_traj.uns[key], dtype=float)), key
    assert back.n_obs == adata_traj.n_obs
    # the analysis continues without computing the distances again
    emb = np.asarray(back.uns['embedding']).copy()
    pl.pl.trajectory(back, show=False)
    assert np.array_equal(emb, back.uns['embedding'])
    pl.tl.cell_importance_calculation(back)


def test_samples_only(adata_traj):
    mdata = pl.tl.to_mudata(adata_traj, include_cells=False)
    assert 'samples' in mdata.mod and 'cells' not in mdata.mod
    assert mdata['samples'].n_obs == len(adata_traj.uns['proportions'])


def test_mudata_input_gives_same_distances():
    adata = make_adata()
    run_distances(adata)
    rna = make_adata()
    status = rna.obs['status'].copy()
    rna.obs = rna.obs.drop(columns=['status'])
    mdata = md.MuData({'rna': rna})
    mdata.obs['status'] = status.reindex(mdata.obs_names).values
    pl.tl.wasserstein_distance(mdata, emb_matrix='X_pca', clusters_col='cell_type',
                               sample_col='sampleID', status='status', modality='rna')
    assert np.allclose(mdata['rna'].uns['EMD'], adata.uns['EMD'])
