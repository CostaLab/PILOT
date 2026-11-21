"""PILOT on real data: the IgAN kidney pathomics data in Tutorial/Datasets
(tubuli and glomeruli, small files in the repository)."""
from pathlib import Path

import numpy as np
import pytest
import scanpy as sc

import pilotpy as pl

DATA = Path(__file__).resolve().parents[1] / 'Tutorial' / 'Datasets'
pytestmark = pytest.mark.skipif(not (DATA / 'Kidney_IgAN_T.h5ad').exists(),
                                reason='IgAN data not found (tests run outside the repository)')


def _distances(name):
    adata = sc.read_h5ad(DATA / name)
    pl.tl.wasserstein_distance(adata, clusters_col='Cell_type', sample_col='sampleID',
                               status='status', data_type='Pathomics')
    return adata


def test_pathomics_pipeline():
    adata_T = _distances('Kidney_IgAN_T.h5ad')
    adata_G = _distances('Kidney_IgAN_G.h5ad')
    n = adata_T.uns['EMD'].shape[0]
    for adata in [adata_T, adata_G]:
        emd = np.asarray(adata.uns['EMD'])
        assert emd.shape == (n, n)
        assert np.isfinite(emd).all() and np.allclose(emd, emd.T) and np.allclose(np.diag(emd), 0)
        assert len(adata.uns['real_labels']) == n
    assert list(adata_T.uns['EMD_df'].index) == list(adata_G.uns['EMD_df'].index)

    # combine tubuli and glomeruli (tutorial "Combination of the two")
    adata = adata_G
    adata.uns['EMD'] = adata_G.uns['EMD'] + adata_T.uns['EMD']
    pl.pl.trajectory(adata, colors=['red', 'blue', 'orange'], show=False)
    pl.pl.fit_pricipla_graph(adata, source_node=2, show=False)
    pt = np.asarray(adata.uns['pseudotime'], dtype=float)
    assert pt.shape == (n,) and np.isfinite(pt).all()

    pl.tl.cell_importance(adata, xlim=125)
    assert len(adata.uns['orders']) == n

    pl.tl.extract_cells_from_pathomics(adata)
    data = pl.tl.norm_morphological_features(
        column_names=['glom_sizes', 'glom_distance_to_closest_glom', 'glom_diameters',
                      'glom_tuft_sizes', 'glom_bowman_sizes'],
        name_cell='All')
    assert len(data) > 0
    pl.tl.morphological_features_importance(data, height=10, x_lim=160, width=20)
