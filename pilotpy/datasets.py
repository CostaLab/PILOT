"""
Download the data sets of the PILOT tutorials.

Each function downloads its file once into ``path`` (default ``'Datasets/'``,
the folder used by the tutorials) and returns it as an AnnData. When the file
is already there, it is only read.

>>> import pilotpy as pl
>>> adata = pl.datasets.myocardial_infarction()
"""
import os
import shutil
import ssl
import urllib.error
import urllib.request

__all__ = ['myocardial_infarction', 'kidney', 'pdac', 'kidney_igan_glomeruli',
           'kidney_igan_tubuli', 'download']

_COSTALAB = 'costalab.ukaachen.de/open_data/PILOT/'
_GITHUB = 'https://raw.githubusercontent.com/CostaLab/PILOT/main/Tutorial/Datasets/'

#: file name -> (address, size in bytes; None if not known)
DATASETS = {
    'myocardial_infarction.h5ad': ('https://' + _COSTALAB + 'myocardial_infarction.h5ad', 5003721415),
    'Kidney_filtered.h5ad': ('https://' + _COSTALAB + 'Kidney_filtered.h5ad', 3199760641),
    'PDAC.h5ad': ('https://' + _COSTALAB + 'PDAC.h5ad', 2139474858),
    'Kidney_IgAN_G.h5ad': (_GITHUB + 'Kidney_IgAN_G.h5ad', None),
    'Kidney_IgAN_T.h5ad': (_GITHUB + 'Kidney_IgAN_T.h5ad', None),
}


def _open(url):
    try:
        return urllib.request.urlopen(url, timeout=60)
    except urllib.error.URLError as err:
        # The costalab server does not send its full certificate chain, which
        # some Python installations cannot check. The file size is checked
        # after the download instead.
        if isinstance(getattr(err, 'reason', None), ssl.SSLError) and url.startswith('https://' + _COSTALAB):
            return urllib.request.urlopen('http://' + url[len('https://'):], timeout=60)
        raise


def download(name, path='Datasets/', force=False):
    """
    Download one tutorial data file (if it is not there yet).

    Parameters
    ----------
    name : str
        File name, one of ``pl.datasets.DATASETS``.
    path : str, optional
        Folder for the file, by default 'Datasets/' (created if needed).
    force : bool, optional
        Download again even if the file exists, by default False.

    Returns
    -------
    str
        Path of the file.
    """
    if name not in DATASETS:
        raise ValueError(f"Unknown data set {name!r}. Available: {list(DATASETS)}")
    url, size = DATASETS[name]
    os.makedirs(path, exist_ok=True)
    target = os.path.join(path, name)
    if os.path.exists(target) and not force:
        return target
    part = target + '.part'
    print(f"Downloading {name}" + (f" ({size / 1e9:.1f} GB)" if size else '') + f" to {path} ...", flush=True)
    with _open(url) as response, open(part, 'wb') as out:
        shutil.copyfileobj(response, out, length=16 * 1024 * 1024)
    if size is not None and os.path.getsize(part) != size:
        got = os.path.getsize(part)
        os.remove(part)
        raise IOError(f"Download of {name} is incomplete ({got} of {size} bytes). Please try again.")
    os.replace(part, target)
    return target


def _read(name, path, force):
    import scanpy as sc
    return sc.read_h5ad(download(name, path=path, force=force))


def myocardial_infarction(path='Datasets/', force=False):
    """Myocardial infarction scRNA-seq data (Kuppe et al. 2022), 5.0 GB.

    Used in the Myocardial infarction, Trajectory and MuData tutorials.
    See ``pl.datasets.download`` for the parameters. Returns an AnnData."""
    return _read('myocardial_infarction.h5ad', path, force)


def kidney(path='Datasets/', force=False):
    """Kidney scRNA-seq data (biopsies from the kidney, filtered), 3.2 GB.

    Used in the batch effect tutorials (Kidney trajectory and sub-groups).
    See ``pl.datasets.download`` for the parameters. Returns an AnnData."""
    return _read('Kidney_filtered.h5ad', path, force)


def pdac(path='Datasets/', force=False):
    """Pancreatic ductal adenocarcinoma (PDAC) scRNA-seq data, 2.1 GB.

    Used in the patient sub-groups tutorial.
    See ``pl.datasets.download`` for the parameters. Returns an AnnData."""
    return _read('PDAC.h5ad', path, force)


def kidney_igan_glomeruli(path='Datasets/', force=False):
    """Pathomics features of glomeruli from IgA nephropathy biopsies (small).

    Used in the Kidney IgAN (pathomics) tutorial.
    See ``pl.datasets.download`` for the parameters. Returns an AnnData."""
    return _read('Kidney_IgAN_G.h5ad', path, force)


def kidney_igan_tubuli(path='Datasets/', force=False):
    """Pathomics features of tubuli from IgA nephropathy biopsies (small).

    Used in the Kidney IgAN (pathomics) tutorial.
    See ``pl.datasets.download`` for the parameters. Returns an AnnData."""
    return _read('Kidney_IgAN_T.h5ad', path, force)
