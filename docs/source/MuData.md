### Export and import the PILOT results with MuData

<div class="alert alert-block alert-info">
<b>MuData</b>

[MuData](https://mudata.readthedocs.io) keeps several AnnData objects ("modalities") in one object and one file (`.h5mu`). PILOT can

- **export** its results as a MuData with two modalities: `cells` (your single-cell data) and `samples` (one row per patient with the PILOT results), with `pl.tl.to_mudata`;
- **import** such a file again and continue the analysis without computing the distances again, with `pl.tl.from_mudata`;
- **use a MuData as input**, e.g. a multi-modal object with an `rna` modality, in `pl.tl.wasserstein_distance`;
- **plot** the PILOT results with scanpy and muon, e.g. the cells colored by the pseudotime of their patient (`pl.tl.sample_values_to_cells`);

The `samples` modality is a normal AnnData at the patient level, so it can be used directly by other tools (scanpy, scikit-learn, ...).

Here we use the Myocardial Infarction data of the [Myocardial Infarction tutorial](https://pilot.readthedocs.io/en/latest/Myocardial_infarction.html) as an example; the same code works for any data. MuData is an optional package: `pip install mudata`.
</div>

```python
import pilotpy as pl
import scanpy as sc
import mudata as md
```

##### PILOT analysis (as in the Myocardial Infarction tutorial)

```python
adata = sc.read_h5ad('Datasets/myocardial_infarction.h5ad')
pl.tl.wasserstein_distance(
    adata,
    emb_matrix = 'PCA',
    clusters_col = 'cell_subtype',
    sample_col = 'sampleID',
    status = 'Status',
    )
pl.pl.trajectory(adata)
```

![png](MuData_files/cell04_1.png)

```python
pl.pl.fit_principal_graph(adata, source_node = 'auto', root_status = 'control')
```

```
Root of the trajectory: node 6 (end node where the control samples come first).
```

![png](MuData_files/cell05_1.png)

```python
pl.tl.cell_importance_calculation(adata)
```

##### Export:
<div class="alert alert-block alert-info">
`pl.tl.to_mudata` puts the results in a MuData object and, with `path`, also writes it to a `.h5mu` file. The `samples` modality has one row per sample:

- `X`: the cell type proportions (samples x cell types);
- `obs`: the status and the clinical variables, the pseudotime, the position on the trajectory and the principal graph node (and the clusters, if computed);
- `obsm`: the trajectory (`X_trajectory`) and the sample UMAP (`X_umap`, if computed);
- `obsp['wasserstein']`: the Wasserstein distances between the samples;
- `varp['cost']`: the cost matrix between the cell types;
- `uns['pilot']`: the settings and the principal graph.
</div>

```python
mdata = pl.tl.to_mudata(adata, path = 'Results_PILOT/MI_PILOT.h5mu')
mdata
```

```
MuData object with n_obs × n_vars = 115537 × 28441
  uns:	'pilot_modalities'
  2 modalities
    cells:	115517 × 28408
      obs:	'orig_ident', 'nCount_RNA', 'nFeature_RNA', 'percent_mt', 'doublet_score', 'doublet', 'dissociation_s1', 'opt_clust', 'patient', 'batch', 'opt_clust_integrated', 'cell_type', 'ident', 'n_genes', 'cell_subtype', 'cell_subtype_available', 'cell_subtype2', 'sampleID', 'patient_group', 'Status'
      obsm:	'HARMONY', 'PCA', 'UMAP_HARMONY'
      layers:	'logcounts'
    samples:	20 × 33
      obs:	'status', 'doublet', 'patient', 'batch', 'cell_subtype_available', 'patient_group', 'Status', 'pseudotime', 'graph_node', 'trajectory_order'
      uns:	'pilot'
      obsm:	'X_trajectory'
      obsp:	'wasserstein'
      varp:	'cost'
```

```python
mdata['samples'].obs.head()
```

<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>status</th>
      <th>doublet</th>
      <th>patient</th>
      <th>batch</th>
      <th>cell_subtype_available</th>
      <th>patient_group</th>
      <th>Status</th>
      <th>pseudotime</th>
      <th>graph_node</th>
      <th>trajectory_order</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>control_P1</th>
      <td>control</td>
      <td>singlet</td>
      <td>P1</td>
      <td>A</td>
      <td>yes</td>
      <td>myogenic</td>
      <td>control</td>
      <td>0.823557</td>
      <td>13</td>
      <td>12</td>
    </tr>
    <tr>
      <th>RZ_FZ_P5</th>
      <td>control</td>
      <td>singlet</td>
      <td>P5</td>
      <td>A</td>
      <td>yes</td>
      <td>myogenic</td>
      <td>control</td>
      <td>0.810914</td>
      <td>13</td>
      <td>11</td>
    </tr>
    <tr>
      <th>RZ_BZ_P3</th>
      <td>control</td>
      <td>singlet</td>
      <td>P3</td>
      <td>A</td>
      <td>yes</td>
      <td>myogenic</td>
      <td>control</td>
      <td>0.567274</td>
      <td>15</td>
      <td>6</td>
    </tr>
    <tr>
      <th>RZ_BZ_P2</th>
      <td>control</td>
      <td>singlet</td>
      <td>P2</td>
      <td>A</td>
      <td>yes</td>
      <td>myogenic</td>
      <td>control</td>
      <td>0.584191</td>
      <td>15</td>
      <td>7</td>
    </tr>
    <tr>
      <th>RZ_P3</th>
      <td>control</td>
      <td>singlet</td>
      <td>P3</td>
      <td>A</td>
      <td>yes</td>
      <td>myogenic</td>
      <td>control</td>
      <td>0.988766</td>
      <td>14</td>
      <td>14</td>
    </tr>
  </tbody>
</table>

```python
mdata['samples'].obsp['wasserstein'].shape
```

```
(20, 20)
```

##### Only the patient level:
<div class="alert alert-block alert-info">
With `include_cells = False` only the `samples` modality is kept. The file is then very small and can be shared easily (no single-cell data in it). You can also get the patient-level AnnData directly with `pl.tl.sample_adata(adata)`.
</div>

```python
samples_only = pl.tl.to_mudata(adata, include_cells = False, path = 'Results_PILOT/MI_PILOT_samples.h5mu')
samples_only
```

```
MuData object with n_obs × n_vars = 20 × 33
  uns:	'pilot_modalities'
  1 modality
    samples:	20 × 33
      obs:	'status', 'doublet', 'patient', 'batch', 'cell_subtype_available', 'patient_group', 'Status', 'pseudotime', 'graph_node', 'trajectory_order'
      uns:	'pilot'
      obsm:	'X_trajectory'
      obsp:	'wasserstein'
      varp:	'cost'
```

##### Import:
<div class="alert alert-block alert-info">
`pl.tl.from_mudata` reads the file and returns the cells with the PILOT results restored (Wasserstein distances, trajectory, principal graph, pseudotime). The next steps work directly; for example the trajectory is not computed again.
</div>

```python
adata_loaded = pl.tl.from_mudata('Results_PILOT/MI_PILOT.h5mu')
pl.pl.trajectory(adata_loaded)
```

![png](MuData_files/cell14_1.png)

```python
pl.pl.principal_graph(adata_loaded)
```

![png](MuData_files/cell15_1.png)

##### Plots like in muon and scanpy:
<div class="alert alert-block alert-info">
Tools for multi-modal data such as [muon](https://muon.scverse.org) color the cells by a value of each cell, e.g. `mu.pl.umap(mdata, color=['rna:mod_weight', 'prot:mod_weight'], cmap='RdBu')` in the [muon CITE-seq tutorial](https://muon.scverse.org/stable/tutorials/cite-seq/2-CITE-seq-PBMC-5k-Weighted-Neighbours.html). The PILOT results are values of the patients, not of the cells. `pl.tl.sample_values_to_cells` copies them to the cells of each patient (new columns `pilot_...` in `adata.obs`), so the usual cell plots of scanpy and muon can show them.
</div>

```python
pl.tl.sample_values_to_cells(adata, keys = ['pseudotime', 'graph_node'])
adata.obs[['sampleID', 'Status', 'pilot_pseudotime', 'pilot_graph_node']].drop_duplicates().sort_values('pilot_pseudotime').head(10)
```

<table border="1" class="dataframe">
  <thead>
    <tr style="text-align: right;">
      <th></th>
      <th>sampleID</th>
      <th>Status</th>
      <th>pilot_pseudotime</th>
      <th>pilot_graph_node</th>
    </tr>
  </thead>
  <tbody>
    <tr>
      <th>AAACCCACACCAAAGG-1_2_1_1_1_1_1_1_1_1_1</th>
      <td>control_P7</td>
      <td>control</td>
      <td>0.000000</td>
      <td>6</td>
    </tr>
    <tr>
      <th>AAACCCACACTTACAG-1_1_1_1_1_1_1_1_1</th>
      <td>RZ_P9</td>
      <td>control</td>
      <td>0.141689</td>
      <td>0</td>
    </tr>
    <tr>
      <th>AAACCCAAGGCTGTAG-1_1_1_1_1_1_1_1</th>
      <td>RZ_P11</td>
      <td>control</td>
      <td>0.410314</td>
      <td>8</td>
    </tr>
    <tr>
      <th>AAACCCAAGACCATAA-1_1</th>
      <td>control_P17</td>
      <td>control</td>
      <td>0.445190</td>
      <td>8</td>
    </tr>
    <tr>
      <th>AAACCCACAGCGACCT-1_2_1_1_1_1_1_1_1_1</th>
      <td>RZ_GT_P2</td>
      <td>control</td>
      <td>0.506840</td>
      <td>16</td>
    </tr>
    <tr>
      <th>AAACCCAAGGAACGAA-1_1_1_1_1_1_1_1_1_1_1_1_1_1</th>
      <td>RZ_BZ_P3</td>
      <td>control</td>
      <td>0.567274</td>
      <td>15</td>
    </tr>
    <tr>
      <th>AAACCCAAGACCTTTG-1_2_1_1_1_1_1_1_1_1_1_1_1</th>
      <td>RZ_BZ_P2</td>
      <td>control</td>
      <td>0.584191</td>
      <td>15</td>
    </tr>
    <tr>
      <th>AAACCCAGTAGAGATT-1_1_1_1_1_1_1_1_1_1_1</th>
      <td>RZ_P6</td>
      <td>control</td>
      <td>0.672575</td>
      <td>5</td>
    </tr>
    <tr>
      <th>AAACCCAAGCTCTTCC-1_1_1_1_1_1_1_1_1_1</th>
      <td>control_P8</td>
      <td>control</td>
      <td>0.757091</td>
      <td>1</td>
    </tr>
    <tr>
      <th>AAACCCAAGCTACGTT-1_1_1_1_1_1_1</th>
      <td>RZ_BZ_P12</td>
      <td>control</td>
      <td>0.773730</td>
      <td>1</td>
    </tr>
  </tbody>
</table>

<div class="alert alert-block alert-info">
<b>Cells colored by the pseudotime of their patient.</b> This is the PILOT version of the muon plot above. Each dot is a cell on the cell UMAP of the data (`UMAP_HARMONY`); its color is the pseudotime of the patient it comes from: blue = early (control), red = late in the disease trajectory. Cell types that are blue come mostly from control patients, red ones mostly from late patients.
</div>

```python
sc.pl.embedding(adata, basis = 'UMAP_HARMONY', color = ['Status', 'pilot_pseudotime'], cmap = 'RdBu_r', frameon = False, wspace = 0.3)
```

![png](MuData_files/cell19_1.png)

<div class="alert alert-block alert-info">
<b>Pseudotime per cell type (violin plot).</b> Like `sc.pl.violin(mdata, groupby='leiden_wnn', keys='prot:mod_weight')` in muon: one violin per cell type, showing the pseudotime of the patients of its cells. Cell types with high values are found mostly in patients late in the trajectory (here e.g. `SPP1_Macrophages`, `CCL18_Macrophages` and proliferating cells `prolif`), cell types with low values mostly in early patients.
</div>

```python
sc.pl.violin(adata, keys = 'pilot_pseudotime', groupby = 'cell_subtype', rotation = 90, stripplot = False)
```

![png](MuData_files/cell21_1.png)

<div class="alert alert-block alert-info">
<b>Two embeddings of the patients side by side.</b> Like comparing two embeddings in muon (MOFA and WNN), here at the patient level: the PILOT trajectory (diffusion map, left) and the UMAP of the patients (right), both computed from the Wasserstein distances. Each dot is a patient, colored by its pseudotime. The `samples` modality is a normal AnnData, so `sc.pl.embedding` works directly.
</div>

```python
import matplotlib.pyplot as plt

pl.tl.umap_calculation(adata)          # UMAP of the patients from the Wasserstein distances
samples = pl.tl.sample_adata(adata)    # = mdata['samples'], now with obsm['X_umap']

fig, axes = plt.subplots(1, 2, figsize = (11, 4.5))
sc.pl.embedding(samples, basis = 'X_trajectory', color = 'pseudotime', cmap = 'RdBu_r', size = 300,
                title = 'PILOT trajectory', ax = axes[0], show = False)
sc.pl.embedding(samples, basis = 'X_umap', color = 'pseudotime', cmap = 'RdBu_r', size = 300,
                title = 'UMAP of the patients', ax = axes[1], show = False)
plt.show()
```

![png](MuData_files/cell23_1.png)

<div class="alert alert-block alert-info">
<b>The same with muon.</b> With muon installed (`pip install muon`), its plot functions work directly on the MuData of PILOT. `samples:` chooses the modality, as `rna:` and `prot:` in the muon tutorial.
</div>

```python
import muon as mu

mdata = pl.tl.to_mudata(adata)
mu.pl.embedding(mdata, basis = 'samples:X_umap', color = ['samples:Status', 'samples:pseudotime'], size = 300, cmap = 'RdBu_r')
```

![png](MuData_files/cell25_1.png)

##### A MuData as input:
<div class="alert alert-block alert-info">
If your data is already a MuData (e.g. RNA and protein of CITE-seq, or RNA and ATAC), give it to `pl.tl.wasserstein_distance` and choose the modality with the cells with `modality`. Clinical variables in the global `mdata.obs` are copied to the modality. The results are stored in that modality, so continue with `mdata['rna']`.
</div>

```python
rna = sc.read_h5ad('Datasets/myocardial_infarction.h5ad')
mdata_input = md.MuData({'rna': rna})

pl.tl.wasserstein_distance(
    mdata_input,
    modality = 'rna',
    emb_matrix = 'PCA',
    clusters_col = 'cell_subtype',
    sample_col = 'sampleID',
    status = 'Status',
    )
adata_rna = mdata_input['rna']
pl.pl.trajectory(adata_rna)
```

![png](MuData_files/cell27_1.png)

