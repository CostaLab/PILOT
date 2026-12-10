### Basic tutorial: Myocardial Infarction with ready-to-use data

<div class="alert alert-block alert-info">
<b>PILOT</b>

Welcome to the PILOT Package Tutorial for scRNA Data!

Here we show the whole process for applying PILOT to scRNA data using Myocardial Infarction scRNA Data, you can download the Anndata (h5ad) file from [here](https://costalab.ukaachen.de/open_data/PILOT/myocardial_infarction.h5ad), and place it in the _Datasets_ folder. Or download it with `adata = pl.datasets.myocardial_infarction()`.

The data are already processed: quality control, normalization, the cell embedding (PCA) and the cell types are done, so we can start PILOT directly. To start from raw counts, see the [advanced COVID-19 tutorial](https://pilot.readthedocs.io/en/latest/COVID_from_scratch.html).

</div>

```python
import pilotpy as pl
import scanpy as sc
```

##### Reading Anndata

```python
adata = sc.read_h5ad('Datasets/myocardial_infarction.h5ad')
```

###### Loading the required information and computing the Wasserstein distance:
<div class="alert alert-block alert-info"> In order to work with PILOT, ensure that your Anndata object is loaded and contains the required information.
    
Use the following parameters to configure PILOT for your analysis (Setting Parameters):
    
- adata: Pass your loaded Anndata object to PILOT.
    
- emb_matrix: Provide the name of the cell embedding in `adata.obsm`. It can be a PCA (e.g. `'X_pca'`, here `'PCA'`) or any other embedding of the cells, e.g. a batch-corrected one such as scVI (`'X_scVI'`) or Harmony (`'X_pca_harmony'`).
    
- clusters_col: Specify the name of the column in the observation level of your Anndata that corresponds to cell types or clusters.
    
- sample_col: Indicate the column name in the observation level of your Anndata that contains information about samples or patients.
    
- status: Provide the column name that represents the status or disease (e.g., "control" or "case").

Optional settings of the distance (the defaults are the settings of the PILOT paper):

- `cost_method`: how the cost between two cell types is computed: `'centroid'` (default, distance between the centers of the cell types), `'distribution'` (all cells of the cell types), `'graph'` (neighbor graph of the cells), `'expression'` (average gene expression), `'jaccard'` (shared marker genes) or `'precomputed'` (your own matrix in `cost`).
- `metric`: distance between two cell types: `'cosine'` (default), `'correlation'`, `'euclidean'`, `'sqeuclidean'`, `'cityblock'`, `'chebyshev'`, `'minkowski'`, `'canberra'`, `'braycurtis'`, `'seuclidean'`, `'mahalanobis'` or `'jensenshannon'` (only for non-negative values).
- `n_pcs`: number of components of `emb_matrix` that are used (default: all); `centroid`: `'median'` (default) or `'mean'`.
- `regularized`: transport method: `'unreg'` (default, exact), `'sinkhorn'`, `'sinkhorn_divergence'` or `'unbalanced'`.

The [Distance settings](https://pilot.readthedocs.io/en/latest/Distance_settings.html) tutorial shows all of them and their effect.
</div>

```python
pl.tl.wasserstein_distance(
    adata,
    emb_matrix = 'PCA',
    clusters_col = 'cell_subtype',
    sample_col = 'sampleID',
    status = 'Status',
    )
```

##### Cost matrix:
<div class="alert alert-block alert-info">
The cost matrix shows how different the cell types are from each other (the distance between the cell types). PILOT uses it as the cost of moving cells from one cell type to another when it compares two samples. Dark blue means similar cell types.

At this point, you should have a 'Results_PILOT' folder inside the folder where you are running your analysis, which includes all the plots created by PILOT.
</div>

```python
pl.pl.heatmap_cost(adata)
```

![png](Myocardial_infarction_files/v2_0_20_cell08_1.png)

##### Wasserstein distance:
<div class="alert alert-block alert-info">
The Wasserstein distance shows how different the samples (patients) are. It compares the cell type proportions of two samples, using the cost matrix above. Dark blue means similar samples. The rows and columns are clustered, so similar samples are placed next to each other.
</div>

```python
pl.pl.heatmap_wasserstein(adata)
```

![png](Myocardial_infarction_files/v2_0_20_cell10_1.png)

##### Trajectory:
<div class="alert alert-block alert-info">
Here we show the diffusion map of the Wasserstein distances (the trajectory). In the upcoming trajectory analysis, the label "IZ" stands for the ischaemic zone tissue.

Each point is a sample, colored by its status. The parameters that change the trajectory are:

- `epsilon` (default 1): width of the kernel. Small values link each sample only to its most similar samples; large values give a smoother trajectory. `epsilon = 'bgh'` chooses it automatically.
- `alpha` (default 0.5, between 0 and 1): with 1, groups with many samples do not dominate the trajectory.
- `n_neighbors` (default 64): number of neighbor samples used for each sample. It only has an effect when it is smaller than the number of samples.
- `n_evecs` (default 2): number of diffusion components.

The other parameters only change the look of the plot (colors, legend, point size, ...). Run `pl.pl.trajectory?` or press Shift+Tab in Jupyter to see all parameters.
</div>

```python
pl.pl.trajectory(adata)
```

![png](Myocardial_infarction_files/v2_0_20_cell12_1.png)

##### UMAP of the samples:
<div class="alert alert-block alert-info">
PILOT can also show the samples in a UMAP computed from the Wasserstein distances. Important parameters:

- `n_neighbors` (default 15, or fewer for small cohorts): small values keep the local structure, large values the global structure.
- `min_dist` (default 0.5): how close the points can be to each other.
</div>

```python
pl.pl.umap_samples(adata)
```

![png](Myocardial_infarction_files/v2_0_20_cell14_1.png)

#####  Fit a principal graph:
<div class="alert alert-block alert-info">
The diffusion map creates an embedding that potentially reveals a trajectory in the data. Next, PILOT uses ElPiGraph to fit a principal graph (a tree) through the samples and orders the samples along it, starting from the root. This order is the disease progression score (pseudotime). Important parameters:

- `source_node`: the start (root) of the trajectory. With `'auto'`, PILOT chooses the end node of the graph where the samples of `root_status` come first. You can also give a node number (the numbers are shown in the plot).
- `root_status`: the group where the trajectory starts, here `'control'`.
- `NumNodes` (default 20): number of nodes of the graph. More nodes give a more detailed curve.
</div>

```python
pl.pl.fit_principal_graph(adata, source_node = 'auto', root_status = 'control')
```

![png](Myocardial_infarction_files/v2_0_20_cell16_1.png)

##### Clinical and technical variables on the trajectory:
<div class="alert alert-block alert-info">
The trajectory and the principal graph are computed from the status. To see how other information about the samples relates to the disease progression, PILOT can color the samples by any column of `adata.obs`, e.g. the batch (technical) or the percentage of mitochondrial reads. The trajectory and the principal graph (grey, with the root as a red star) stay the same.

- Categorical variables (e.g. sex, batch) get one color per group.
- Numeric variables (e.g. age, or a technical value such as the percentage of mitochondrial reads) get a color scale. Values that are given per cell are averaged per sample (`agg = 'mean'`).
- `variable = 'pseudotime'` and `variable = 'n_cells'` (number of cells of each sample) can also be used.
</div>

```python
pl.pl.trajectory_variable(adata, variable = 'batch')
```

![png](Myocardial_infarction_files/v2_0_20_cell18_1.png)

```python
pl.pl.trajectory_variable(adata, variable = 'percent_mt')
```

![png](Myocardial_infarction_files/v2_0_20_cell19_1.png)

The same variables can be shown on the UMAP of the samples:

```python
pl.pl.umap_variable(adata, variable = 'batch')
```

![png](Myocardial_infarction_files/v2_0_20_cell21_1.png)

```python
pl.pl.umap_variable(adata, variable = 'percent_mt')
```

![png](Myocardial_infarction_files/v2_0_20_cell22_1.png)

#####  Cell-type importance:
<div class="alert alert-block alert-info">
Next, we use a regression model to find cell types whose proportions change linearly or non-linearly with disease progression. As indicated in the paper, major hallmarks of MI progression are detected, i.e., a decrease of cardiomyocyte cells (CM) and an increase of fibroblasts and myeloid cells.

`pl.tl.cell_importance_calculation` orders the samples along the trajectory and, for each cell type, fits a linear, a quadratic and a linear + quadratic model of its proportion, and keeps the best one. Important parameters:

- `p_val` (default 1): keep only the cell types with an adjusted p-value below this value; 1 keeps all of them.
- `x_axis`: `'order'` (default) places the samples at their position along the trajectory (1, 2, 3, ...); `'pseudotime'` uses the pseudotime values, so the distances between the samples are kept.

The results are saved in 'Results_PILOT/Cell_type_Report' and the cell types in `adata.uns['cellnames']`.
</div>

```python
pl.tl.cell_importance_calculation(adata)
```

The heatmap shows the cell type proportions (columns) of each sample (rows). The samples are ordered along the trajectory, from the start (top) to the end (bottom). Each cell type is scaled between 0 and 1, so its changes are easy to see.

```python
pl.pl.heatmap_proportions(adata)
```

![png](Myocardial_infarction_files/v2_0_20_cell26_1.png)

Each panel shows one cell type: its proportion in each sample (points) along the trajectory and the fitted curve. The panels are sorted by p-value; cell types with an adjusted p-value below 0.05 have a bold title. `pl.pl.cell_importance_plot(adata)` saves the same plots as one file per cell type (in 'Results_PILOT/Cell_types_importance'), and `pl.tl.cell_importance(adata)` runs these three steps in one call.

```python
pl.pl.cell_importance_grid(adata)
```

![png](Myocardial_infarction_files/v2_0_20_cell28_1.png)

##### Applying PILOT for finding Markers

##### Gene selection:
<div class="alert alert-block alert-info"> 
Given that we found interesting cell types, we would like to investigate genes associated with these trajectories, i.e. genes, whose expression changes linearly or quadratically with the disease progression. 

After running the command, you can find a folder named ‘Markers’ inside the 'Results_PILOT' folder. There, we will have a folder for each cell type. The file ‘Whole_expressions.csv’ contains all statistics associated with genes for that cell type. 
 
- Here, we run the genes_importance function for all cell types.
    
- You need to set names of columns that show cell_types/clusters and Samples/Patients in your object.

- Note that if you are running this step on a personal computer, this step might take time.

- The expression of each cell type is saved once in 'Results_PILOT/cells' (small sparse '.h5ad' files since version 2.1.2; '.csv' files of older versions are still read) and reused by the next functions, so they do not need to extract it again.
</div>


```python
for cell in adata.uns['cellnames']:
    pl.tl.genes_importance(adata,
    name_cell = cell,
    sample_col = 'sampleID',
    col_cell = 'cell_subtype',
    plot_genes = False)
```


##### Group genes by pattern:

<div class="alert alert-block alert-info"> 
Here, we cluster genes based on the pattern found for each and plot their heatmap. Below the heatmap, we depict the pattern of each group's 
genes and top 10 genes having significant changes through disease progression.

You can find curves activities' statistical scores that show the fold changes of the genes through disease progression in the ‘Markers‘ folder for each cell type separately.

The method used to compute curves activities had been inspired by [Dictys](https://www.nature.com/articles/s41592-023-01971-3) project with Wang, L., et al. 2023 paper.

- Note that you can control the number of clusters using the' scaler_value' parameter if you need a wider or more specific one. The default value is 0.4.

</div>

```python
pl.pl.genes_selection_heatmap(adata, 'healthy_CM', scaler_value = 0.6)
```

![png](Myocardial_infarction_files/healthy_CM_heatmap.png)

Here, we utilize the [Enrichr](https://maayanlab.cloud/Enrichr/) tools to get the hallmarks of the clustered genes. The default dataset is MSigDB_Hallmark_2020, which you can change using the `gene_set_library` parameter.

```python
pl.pl.plot_hallmark_genes_clusters(adata, 'healthy_CM', 'MSigDB_Hallmark_2020')
```

![png](Myocardial_infarction_files/healthy_CM_hallmark.png)


<style>
body {font-family: Arial;}

/* Style the tab */
.tab {
  overflow: hidden;
  border: 1px solid #ccc;
  background-color: #f1f1f1;
}

/* Style the buttons inside the tab */
.tab button {
  background-color: inherit;
  float: left;
  border: none;
  outline: none;
  cursor: pointer;
  padding: 14px 16px;
  transition: 0.3s;
  font-size: 17px;
}

/* Change background color of buttons on hover */
.tab button:hover {
  background-color: #ddd;
}

/* Create an active/current tablink class */
.tab button.active {
  background-color: #ccc;
}

/* Style the tab content */
.tabcontent {
  display: none;
  padding: 6px 12px;
  border: 1px solid #ccc;
  border-top: none;
}
.tabcontent.active {
    display: block;
}
</style>

```python
pl.pl.genes_selection_analysis(adata, cell_type = 'healthy_CM', scaler_value = 0.6)
```
In each tab below, you can check the information for each cluster.

<div class="tab button.active">
    <button class="tablinks active" onclick="openCity(event, 'cluster11')">Cluster 1</button>
    <button class="tablinks" onclick="openCity(event, 'cluster12')">Cluster 2</button>
    <button class="tablinks" onclick="openCity(event, 'cluster13')">Cluster 3</button>
    <button class="tablinks" onclick="openCity(event, 'cluster14')">Cluster 4</button>
    <button class="tablinks" onclick="openCity(event, 'cluster15')">Cluster 5</button>
    <button class="tablinks" onclick="openCity(event, 'cluster16')">Cluster 6</button>
</div>

<div id="cluster11" class="tabcontent active">
    <img src="https://costalab.ukaachen.de/open_data/PILOT/images/healthy_CM_cluster11.png" >
    <img src="https://costalab.ukaachen.de/open_data/PILOT/images/healthy_CM_cluster12.png" >
</div>

<div id="cluster12" class="tabcontent">
    <img src="https://costalab.ukaachen.de/open_data/PILOT/images/healthy_CM_cluster21.png" >
    <img src="https://costalab.ukaachen.de/open_data/PILOT/images/healthy_CM_cluster22.png" >
</div>

<div id="cluster13" class="tabcontent">
    <img src="https://costalab.ukaachen.de/open_data/PILOT/images/healthy_CM_cluster31.png" >
    <img src="https://costalab.ukaachen.de/open_data/PILOT/images/healthy_CM_cluster32.png" >
</div>

<div id="cluster14" class="tabcontent">
    <img src="https://costalab.ukaachen.de/open_data/PILOT/images/healthy_CM_cluster41.png" >
    <img src="https://costalab.ukaachen.de/open_data/PILOT/images/healthy_CM_cluster42.png" >
</div>

<div id="cluster15" class="tabcontent">
    <img src="https://costalab.ukaachen.de/open_data/PILOT/images/healthy_CM_cluster51.png" >
    <img src="https://costalab.ukaachen.de/open_data/PILOT/images/healthy_CM_cluster52.png" >
</div>

<div id="cluster16" class="tabcontent">
    <img src="https://costalab.ukaachen.de/open_data/PILOT/images/healthy_CM_cluster61.png" >
    <img src="https://costalab.ukaachen.de/open_data/PILOT/images/healthy_CM_cluster62.png" >
</div>


<script>
function openCity(evt, cityName) {
  var i, tabcontent, tablinks;
  tabcontent = document.getElementsByClassName("tabcontent");
  for (i = 0; i < tabcontent.length; i++) {
    tabcontent[i].style.display = "none";
  }
  tablinks = document.getElementsByClassName("tablinks");
  for (i = 0; i < tablinks.length; i++) {
    tablinks[i].className = tablinks[i].className.replace(" active", "");
  }
  document.getElementById(cityName).style.display = "block";
  evt.currentTarget.className += " active";
}
</script>
</br>

In the table, you can check the curves activities of some genes of the healthy_CM:
| Gene ID  | Expression pattern         | adjusted P-value | R-squared | mod_rsquared_adj | Terminal_logFC | Transient_logFC | Switching_time | area  | cluster |
|----------|----------------------------|------------------|-----------|------------------|----------------|-----------------|----------------|-------|---------|
| GRXCR2   | linear down quadratic up   | 0.00             | 0.29      | 0.65             | -0.02          | -1.8            | 0.03           | 59.63 | 4       |
| SEMA5A   | linear down quadratic up   | 0.00             | 0.25      | 0.63             | -0.12          | -0.82           | 0.1            | 48.83 | 2       |
| PRKG1    | linear down quadratic down | 0.00             | 0.19      | 0.61             | -0.19          | -0.01           | 0.62           | 10.97 | 1       |
| FHOD3    | linear down quadratic up   | 0.00             | 0.19      | 0.61             | 0.01           | -2.06           | 0.97           | 64.71 | 4       |
| L3MBTL4  | linear down quadratic up   | 0.00             | 0.19      | 0.6              | -0.05          | -1.51           | 0.04           | 56.02 | 4       |
| ...      | ...                        | ...              | ...       | ...              | ...            | ...             | ...            |       |         |
| SNHG25   | linear down                | 0.00             | -0.29     | 0.36             | -0.2           | 0               | 0.51           | 0.71  | 2       |
| BAG3     | linear down                | 0.00             | -0.3      | 0.35             | -0.21          | 0               | 0.5            | 0.27  | 2       |
| ATP6V1C1 | linear down                | 0.02             | -0.3      | 0.35             | -0.2           | 0               | 0.5            | 0.31  | 2       |
| SDC4     | quadratic up               | 0.00             | -0.31     | 0.35             | 0.2            | 0               | 0.64           | 13.74 | 5       |
| ZNF490   | linear down                | 0.00             | -0.31     | 0.35             | -0.2           | 0               | 0.49           | 0.65  | 2       |

The complete table can be found here: [healthy_CM_curves_activities.csv](https://costalab.ukaachen.de/open_data/PILOT/healthy_CM_curves_activities.csv)

##### Cluster Specific Marker Changes:
<div class="alert alert-block alert-info"> 
The previous test only finds genes with significant changes over time for a given cell type. However, it does not consider if a similar pattern and expression values are found in other clusters. To further select genes, we use a Wald test that compares the fit of the gene in the cluster vs. the fit of the gene in other clusters.
In the code below, we consider top genes (regarding the regression fit) for two interesting cell types discussed in the manuscript (‘healthy CM’ and ‘Myofib’).
</div>


```python
pl.tl.gene_cluster_differentiation(adata,cellnames = ['healthy_CM','Myofib'], number_genes = 70)
```

    



<div class="alert alert-block alert-info"> 
Test results are saved in ‘gene_clusters_stats_extend.csv’. To find a final list of genes, we only consider genes with a fold change higher than 0.5, i.e. genes which expression is increased in the cluster at hand; and we sort the genes based on the Wald test p-value. These can be seen bellow.
</div>


```python
df = pl.tl.results_gene_cluster_differentiation(cluster_name = 'healthy_CM',).head(50)
df.head(15)
```
| gene     | cluster   | waldStat         | pvalue        | FC               | Expression pattern       | fit-pvalue      | fit-mod-rsquared |
|----------|-----------|------------------|---------------|------------------|--------------------------|-----------------|------------------|
| SORBS1   | healthy_CM| 1574.665604      | 0.000000e+00  | 1.296470         | linear down quadratic up | 8.946560e-05    | 0.522953         |
| DLG2     | healthy_CM| 1055.313030      | 1.801893e-228 | 1.155496         | linear down quadratic up | 1.323610e-256   | 0.556306         |
| MYOM1    | healthy_CM| 236.482875       | 5.483541e-51  | 1.637375         | linear down              | 1.381677e-268   | 0.548281         |
| FHOD3    | healthy_CM| 343.341326       | 4.125161e-74  | 1.731741         | linear down quadratic up | 0.000000e+00    | 0.612758         |
| MYBPC3   | healthy_CM| 296.157297       | 6.751814e-64  | 0.686940         | linear up quadratic down | 0.000000e+00    | 0.557570         |
| ...      | ...       | ...              | ...           | ...              | ...                      | ...             | ...              |


<div class="alert alert-block alert-info"> 
Here is the GO enrichment for  the 50 first top genes of healthy_CM (FC >= 0.5 and p-value < 0.01). Plot is saved at Go folder.
</div>


```python
pl.pl.go_enrichment(df, cell_type = 'healthy_CM')
```
![png](Myocardial_infarction_files/Myocardial_infarction_29_0.png)
    


<div class="alert alert-block alert-info"> 
We can visualize specific genes, for example the ones discussed in PILOT manuscript (MYBPC3,MYOM1, and FHOD3). In the plot, the orange line indicates the fit in the target cell type (shown as orange lines) compared to other cell types (represented by grey lines). Plots of genes are saved at 'plot_genes_for_healthy_CM' folder.
</div>


```python
pl.pl.exploring_specific_genes(cluster_name = 'healthy_CM', gene_list = ['MYBPC3','MYOM1','FHOD3'])
```    
![png](Myocardial_infarction_files/Myocardial_infarction_31_1.png)


###### Plot specific genes:
<div class="alert alert-block alert-info"> 
Here, you can check the expression pattern of interested genes
</div>

```python
pl.pl.plot_gene_list_pattern(['DYNC2H1', 'NEGR1', 'COL3A1'], 'Myofib')
```

![png](Myocardial_infarction_files/gene_list_pattern.png)
