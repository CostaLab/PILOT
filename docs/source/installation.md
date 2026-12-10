# Installation

## Install PILOT

PILOT needs Python 3.10 or newer. We recommend a new conda environment:

```bash
conda create -n pilot python=3.11
conda activate pilot
pip install pilotpy
```

Check the installation:

```python
import pilotpy as pl
print(pl.__version__)
```

## Optional packages

Some functions and tutorials need extra packages:

- MuData export and import (`pl.tl.to_mudata`, `pl.tl.from_mudata`): `pip install mudata` (or `pip install "pilotpy[mudata]"`).
- Batch correction in the [COVID-19 tutorial](COVID_from_scratch.md): `pip install harmonypy`.

## Get the tutorials

The tutorials are Jupyter notebooks in the `Tutorial` folder of the GitHub repository. Run them from that folder, because PILOT writes its results there (in `Results_PILOT`):

```bash
git clone https://github.com/CostaLab/PILOT.git
cd PILOT/Tutorial
```

## Data

Each tutorial says which data it uses and where to download it. Place the files in the `Tutorial/Datasets` folder, or let PILOT download them (once) into `Datasets/`:

```python
adata = pl.datasets.myocardial_infarction()   # also: kidney(), pdac(), kidney_igan_glomeruli(), kidney_igan_tubuli()
```

All data sets used in the PILOT paper are on Zenodo: [Part 1](https://zenodo.org/records/8370081) and [Part 2](https://zenodo.org/records/7957118).

## Import

```python
import pilotpy as pl
```

- `pl.tl`: tools (calculations), e.g. `pl.tl.wasserstein_distance`.
- `pl.pl`: plots, e.g. `pl.pl.trajectory`.
- `pl.datasets`: the data of the tutorials, e.g. `pl.datasets.myocardial_infarction()`.
