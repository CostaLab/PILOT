"""Tutorial data download (pl.datasets), without using the network."""
import pytest

import pilotpy as pl
from conftest import make_adata


def test_existing_file_is_only_read(tmp_path, monkeypatch):
    make_adata(n_samples=4).write_h5ad(tmp_path / 'myocardial_infarction.h5ad')

    def no_network(url):
        raise AssertionError('the file exists, nothing should be downloaded')
    monkeypatch.setattr(pl.datasets, '_open', no_network)
    adata = pl.datasets.myocardial_infarction(path=str(tmp_path))
    assert adata.n_obs > 0


def test_unknown_name():
    with pytest.raises(ValueError, match='Unknown data set'):
        pl.datasets.download('missing.h5ad')


def test_incomplete_download_is_removed(tmp_path, monkeypatch):
    import io
    monkeypatch.setattr(pl.datasets, '_open', lambda url: io.BytesIO(b'too short'))
    with pytest.raises(IOError, match='incomplete'):
        pl.datasets.download('PDAC.h5ad', path=str(tmp_path))
    assert list(tmp_path.iterdir()) == []
