import pandas as pd
import numpy as np
import scanpy as sc
import os
import seaborn as sns
import scipy
import matplotlib.pyplot as plt
import pydiffmap
from sklearn import metrics
from pydiffmap import diffusion_map
from sklearn.neighbors import NearestCentroid
from sklearn.metrics import adjusted_rand_score,rand_score
from scipy.spatial import distance
from sknetwork.clustering import Louvain
from sklearn.preprocessing import label_binarize
import time
import sys 
from genericpath import isfile
from ..plot.ploting import *
from ..plot.ploting import _fit_principal_graph, _compute_pseudotime, _compute_umap
from ..plot.ploting import (_sample_nodes, _sample_order, _sample_table, _branch,
                            _branch_folder, _drop_keys)
from .distances import (COST_METHODS, OT_METHODS, compute_cost, transport_distances,
                        cost_centroid, cost_distribution, cost_graph, cost_expression,
                        cost_jaccard, cost_precomputed)
from .Cell_gene_selection import *
from .Gene_cluster_specific import *
from .Gene_cluster_specific_functions import *
import warnings
import ot
from logging import info, warn
from cycler import cycler
from matplotlib.image import imread
from scipy.stats import mannwhitneyu, f_oneway, kruskal,spearmanr,kendalltau, chi2_contingency
import anndata
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.patches import Patch
warnings.filterwarnings('ignore')



#: Metrics that can be used for the cost matrix (distances between the
#: centroids of the cell types). They are the metrics of
#: ``scipy.spatial.distance.pdist``.
COST_METRICS = ('cosine', 'euclidean', 'sqeuclidean', 'cityblock', 'correlation',
                'chebyshev', 'canberra', 'braycurtis', 'minkowski', 'seuclidean',
                'mahalanobis', 'jensenshannon')


def _sample_metadata(adata, sample_col, samples, columns='auto'):
    """
    Collect the sample-level metadata from ``adata.obs``.

    With ``columns='auto'`` all columns of ``adata.obs`` that have one value
    per sample are kept. With a list, these columns are kept (if a column has
    more than one value in a sample, the most frequent value is used).
    """
    obs = adata.obs
    if columns is None:
        return None
    if isinstance(columns, str) and columns == 'auto':
        candidates = [c for c in obs.columns if c != sample_col]
        auto = True
    else:
        candidates = [columns] if isinstance(columns, str) else list(columns)
        missing = [c for c in candidates if c not in obs.columns]
        if missing:
            raise ValueError(f"These columns are not in adata.obs: {missing}")
        auto = False
    groups = obs.groupby(sample_col, observed=True)
    keep = {}
    for col in candidates:
        try:
            n_unique = groups[col].nunique(dropna=False)
        except TypeError:
            continue
        if (n_unique <= 1).all():
            keep[col] = groups[col].first()
        elif not auto:
            warnings.warn(f"'{col}' has more than one value in some samples; "
                          "the most frequent value is used.")
            keep[col] = groups[col].agg(lambda s: s.value_counts().index[0]
                                        if s.notna().any() else np.nan)
    if not keep:
        return pd.DataFrame(index=pd.Index(samples, name='sampleID'))
    meta = pd.DataFrame(keep)
    meta.index = meta.index.astype(object)
    meta = meta.reindex(samples)
    meta.index.name = 'sampleID'
    for col in meta.columns:
        if isinstance(meta[col].dtype, pd.CategoricalDtype):
            meta[col] = meta[col].astype(object)
    return meta


def wasserstein_distance(adata,
                         emb_matrix='X_PCA',
                         clusters_col='cell_types',
                         sample_col='sampleID',
                         status='status',
                         metric='cosine',
                         regulizer=0.2,
                         normalization=True,
                         regularized='unreg',
                         reg=0.1,
                         res=0.01,
                         steper=0.01,
                         data_type='scRNA',
                         return_sil_ari=False,
                         use_centroids=True,
                         sample_metadata='auto',
                         cost_method='centroid',
                         n_pcs=None,
                         centroid='median',
                         cost=None,
                         layer=None,
                         n_genes=2000,
                         n_markers=100,
                         n_neighbors_cost=15,
                         max_cells=500,
                         reg_m=1.0,
                         random_state=0,
                         modality=None):
    """
    Calculate the Wasserstein (W) distance among samples.

    Each sample is described by its cell type proportions. The distance
    between two samples is the optimal transport (Wasserstein) distance
    between their proportions: the cheapest way to turn the proportions of
    one sample into those of the other, where moving cells from one cell type
    to another costs the distance between the two cell types (the cost
    matrix).

    The defaults are the original PILOT settings. Two things can be changed:

    1. How the cost between cell types is computed (``cost_method``,
       ``metric``, ``n_pcs``, ``centroid``, ...).
    2. How the transport between samples is computed (``regularized``).

    The results are stored in ``adata.uns`` and reused by the next steps
    (trajectory, UMAP, heatmaps). If this function is run again with other
    parameters, the old trajectory and pseudotime are removed, so they are
    recomputed with the new distances.

    Parameters
    ----------
    adata : AnnData
        AnnData object with one row per cell.
    emb_matrix : str
        Key in ``adata.obsm`` with the cell embedding, e.g. 'X_pca' or 'PCA'
        (numpy array or DataFrame). A batch-corrected embedding (e.g.
        'X_harmony', 'X_scVI') can also be used. Only used for scRNA data.
    clusters_col : str
        Column of ``adata.obs`` with the cell types or clusters.
    sample_col : str
        Column of ``adata.obs`` with the sample (patient) IDs.
    status : str
        Column of ``adata.obs`` with the status of each sample, e.g.
        control/disease.
    metric : str, optional
        Distance used inside the cost method, by default 'cosine'. Any metric
        of ``scipy.spatial.distance.pdist``:

        - 'cosine' (default): angle between the profiles, ignores their size.
        - 'correlation': 1 - Pearson correlation (cosine after centering).
        - 'euclidean': straight-line distance; also compares the size.
        - 'sqeuclidean': squared euclidean; far cell types cost much more.
        - 'cityblock' (Manhattan): sum of the absolute differences.
        - 'chebyshev': largest difference in one dimension.
        - 'minkowski': generalisation of euclidean and cityblock (p=2).
        - 'canberra': sum of relative differences; sensitive to small values.
        - 'braycurtis': relative sum of differences; for non-negative values.
        - 'seuclidean': euclidean with every dimension scaled by its variance.
        - 'mahalanobis': euclidean that takes correlated dimensions into account.
        - 'jensenshannon': for non-negative values that are like proportions
          (pathomics features, ``centroid='sum'``, ``cost_method='expression'``);
          not for PCA.

        Used by the 'centroid', 'distribution', 'graph' (neighbor search) and
        'expression' cost methods. The same metric is used for the
        Silhouette and ARI scores if ``return_sil_ari=True``.
    regulizer : float, optional
        Weight of the prior added to the proportions, so that cell types that
        are missing in a sample do not get a proportion of zero, by default 0.2.
    normalization : bool, optional
        Whether to normalize the proportions, by default True.
    regularized : str, optional
        Optimal transport method between two samples:

        - 'unreg' (default): exact optimal transport (earth mover's distance).
        - 'sinkhorn' (or 'reg'): entropic (Sinkhorn) optimal transport with
          strength ``reg``; faster for many cell types and smoother.
        - 'sinkhorn_divergence': Sinkhorn, corrected so that the distance of a
          sample to itself is 0.
        - 'unbalanced': the proportions do not have to be matched exactly;
          mass that is not moved is penalised with strength ``reg_m``. Less
          sensitive to rare cell types and outliers.
    reg : float, optional
        Strength of the entropic regularization for 'sinkhorn' and
        'sinkhorn_divergence', by default 0.1. Larger is smoother.
    res : float, optional
        Initial Leiden resolution, only used if ``return_sil_ari=True``,
        by default 0.01.
    steper : float, optional
        Step of the Leiden resolution search, only used if
        ``return_sil_ari=True``, by default 0.01.
    data_type : str, optional
        'scRNA' (default) or 'pathomics'. For pathomics data the features in
        ``adata.X`` are used instead of ``emb_matrix``.
    return_sil_ari : bool, optional
        Whether to compute the ARI and Silhouette scores of the status labels,
        by default False.
    use_centroids : bool, optional
        Old option: False is the same as ``centroid='sum'``. By default True.
    sample_metadata : 'auto', list or None, optional
        Sample-level information to keep from ``adata.obs``, so it can be used
        in the plots (e.g. ``pl.pl.trajectory_variable(adata, 'sex')``).
        'auto' (default) keeps every column that has one value per sample, a
        list keeps the given columns, None keeps nothing. Stored in
        ``adata.uns['sample_metadata']``.
    cost_method : str, optional
        How the cost between two cell types is computed:

        - 'centroid' (default): distance between the centers of the cell
          types in the embedding (see ``centroid``, ``metric``, ``n_pcs``).
        - 'distribution': compares all cells of the two cell types (energy
          distance), so the spread and sub-groups of a cell type count too.
          Uses at most ``max_cells`` cells per cell type.
        - 'graph': two cell types are close when many of their cells are
          neighbors in the k-nearest-neighbor graph of the cells (like PAGA),
          also through intermediate cell types. ``n_neighbors_cost`` sets k.
        - 'expression': distance between the average gene expression
          (pseudobulk, log CPM) of the cell types on the ``n_genes`` most
          variable genes. Needs counts in ``adata.X`` or ``layer``.
        - 'jaccard': Jaccard distance between the top ``n_markers`` marker
          genes of the cell types (1 - shared markers / all markers). Needs
          counts in ``adata.X`` or ``layer``.
        - 'precomputed': your own cost matrix, given in ``cost``.
    n_pcs : int, optional
        Use only the first ``n_pcs`` dimensions of the embedding. If None
        (default), all are used.
    centroid : {'median', 'mean', 'sum'}, optional
        Center of a cell type for ``cost_method='centroid'``: the median
        (default, robust to outlier cells), the mean, or the normalized sum.
    cost : DataFrame, optional
        Cost matrix for ``cost_method='precomputed'``, with the cell types as
        index and columns (symmetric, 0 on the diagonal).
    layer : str, optional
        Layer of ``adata`` with the counts for 'expression' and 'jaccard'. If
        None (default), ``adata.X``.
    n_genes : int, optional
        Number of most variable genes for 'expression', by default 2000.
    n_markers : int, optional
        Number of marker genes per cell type for 'jaccard', by default 100.
    n_neighbors_cost : int, optional
        Number of neighbors of every cell for 'graph', by default 15.
    max_cells : int, optional
        Maximum number of random cells per cell type for 'distribution',
        by default 500.
    reg_m : float, optional
        For ``regularized='unbalanced'``: how strongly the proportions must
        be matched, by default 1.0. Larger values are closer to 'unreg'.
    random_state : int, optional
        Random seed for 'distribution', by default 0.
    modality : str, optional
        Only if ``adata`` is a MuData object: the modality with the cells
        (e.g. 'rna'). If None, chosen automatically. The results are stored
        in that modality; continue with ``adata = mdata['rna']`` (or
        ``pl.tl.from_mudata``).

    Returns
    -------
    None
        Stores in ``adata.uns``: 'EMD' (distance matrix), 'EMD_df' (the same
        as a DataFrame), 'cost' (cost matrix), 'proportions', 'annot',
        'data', 'real_labels', 'sample_metadata' and 'wasserstein_params'
        (all settings and the run time in seconds).
    """
    if hasattr(adata, 'mod'):
        # MuData input: work on the modality with the cells.
        from .mudata_io import get_modality
        adata = get_modality(adata, modality)
    if not callable(metric) and metric not in COST_METRICS:
        raise ValueError(f"Unknown metric '{metric}'. Use one of {list(COST_METRICS)}.")
    if cost_method not in COST_METHODS:
        raise ValueError(f"Unknown cost_method '{cost_method}'. Use one of {list(COST_METHODS)}.")
    if regularized == 'reg':
        regularized = 'sinkhorn'
    if regularized not in OT_METHODS:
        # Earlier versions used Sinkhorn for every value other than 'unreg'.
        warnings.warn(f"Unknown regularized='{regularized}', Sinkhorn is used. "
                      f"Use one of {list(OT_METHODS)}.")
        regularized = 'sinkhorn'
    if not use_centroids:
        centroid = 'sum'
    if cost_method in ('expression', 'jaccard') and data_type != 'scRNA':
        raise ValueError(f"cost_method='{cost_method}' needs gene expression (scRNA data).")
    for col in [clusters_col, sample_col, status]:
        if col not in adata.obs.columns:
            raise ValueError(f"'{col}' is not a column of adata.obs.")
    if data_type == 'scRNA':
        if emb_matrix not in adata.obsm:
            raise ValueError(f"'{emb_matrix}' is not in adata.obsm. "
                             f"Available keys: {list(adata.obsm.keys())}")
        data, annot = extract_data_anno_scRNA_from_h5ad(adata, emb_matrix=emb_matrix,
                                                         clusters_col=clusters_col,
                                                         sample_col=sample_col, status=status)
    else:
        data, annot = extract_data_anno_pathomics_from_h5ad(adata, var_names=list(adata.var_names),
                                                             clusters_col=clusters_col,
                                                             sample_col=sample_col, status=status)
    if n_pcs is not None:
        if not 1 <= int(n_pcs) <= data.shape[1]:
            raise ValueError(f"n_pcs must be between 1 and {data.shape[1]} (the size of the embedding).")
        data = data.iloc[:, :int(n_pcs)]

    adata.uns['data'] = data
    adata.uns['annot'] = annot
    proportions = Cluster_Representations(annot, regulizer=regulizer,
                                          normalization=normalization)
    adata.uns['proportions'] = proportions

    start = time.perf_counter()
    if cost_method == 'centroid' and centroid in ('median', 'sum'):
        # The original PILOT cost matrix.
        cost_values, cost_df = cost_matrix(annot, data, metric=metric,
                                           use_centroids=(centroid == 'median'))
    else:
        cost_values, cost_df = compute_cost(cost_method, annot, data, adata=adata, metric=metric,
                                            centroid=centroid, cost=cost, layer=layer,
                                            n_genes=n_genes, n_markers=n_markers,
                                            n_neighbors_cost=n_neighbors_cost,
                                            max_cells=max_cells, random_state=random_state)
    cost_values = np.asarray(cost_values, dtype=float)
    if not np.isfinite(cost_values).all():
        raise ValueError("The cost matrix contains NaN or infinite values. Try another metric "
                         "or cost_method.")
    if cost_values.max() <= 0:
        raise ValueError("All costs are 0: the cell types cannot be told apart with these settings.")
    adata.uns['cost'] = cost_df
    seconds_cost = time.perf_counter() - start

    start = time.perf_counter()
    if regularized in ('unreg', 'sinkhorn'):
        EMD, emd_df = wasserstein_d(proportions, cost_values / cost_values.max(),
                                    regularized='unreg' if regularized == 'unreg' else 'reg',
                                    reg=reg)
    else:
        EMD, emd_df = transport_distances(proportions, cost_values / cost_values.max(),
                                          method=regularized, reg=reg, reg_m=reg_m)
    seconds_ot = time.perf_counter() - start

    adata.uns['EMD_df'] = emd_df
    adata.uns['EMD'] = EMD
    if return_sil_ari:
        predicted_labels, ARI, real_labels = Clustering(EMD / EMD.max(), annot, metric=metric,
                                                        res=res, steper=steper)
        adata.uns['real_labels'] = real_labels
        Silhouette = Sil_computing(EMD / EMD.max(), real_labels, metric=metric)
        adata.uns['Sil'] = Silhouette
        adata.uns['ARI'] = ARI
    else:
        adata.uns['real_labels'] = return_real_labels(annot)

    adata.uns['sample_metadata'] = _sample_metadata(adata, sample_col, list(proportions.keys()),
                                                    sample_metadata)
    adata.uns['wasserstein_params'] = {
        'emb_matrix': str(emb_matrix), 'clusters_col': str(clusters_col),
        'sample_col': str(sample_col), 'status': str(status), 'metric': str(metric),
        'regulizer': float(regulizer), 'normalization': bool(normalization),
        'regularized': str(regularized), 'reg': float(reg), 'reg_m': float(reg_m),
        'cost_method': str(cost_method), 'n_pcs': 'all' if n_pcs is None else int(n_pcs),
        'centroid': str(centroid), 'data_type': str(data_type),
        'seconds_cost': float(seconds_cost), 'seconds_transport': float(seconds_ot)}

    # Results computed from older distances are no longer valid.
    for key in ['embedding', 'trajectory_params', 'umap_samples', 'umap_samples_params',
                'principal_graph', 'principal_graph_params', 'pseudotime', 'root_node',
                'cell_importance', 'branch']:
        if key in adata.uns:
            del adata.uns[key]


def load_h5ad(path):
    """
    Load h5ad data from the specified path.

    Parameters
    ----------
    path : str
        Path to the h5ad data file.

    Returns
    -------
    AnnData
        Loaded AnnData object containing the data from the specified path.
    """
    if isfile(path):
        adata=sc.read_h5ad(path)
        return adata
    else:
        print('There is no such data, check the path or name')
    
    
    



def set_path_for_results():
    """
    Create a folder named 'Results_PILOT' to save the generated results by PILOT.

    Parameters
    ----------
    dataset : str
        Name of your data.

    Returns
    -------
    Created path.
    """
    if not os.path.exists('Results_PILOT/plots'):
        os.makedirs('Results_PILOT/plots')
        return 'Results_PILOT/plots'
    else:
        
        return 'Results_PILOT/plots'

 




def extract_annot_expression(adata,columns=['cell_type_original','patient_region','region','X_pca'],reclustering=False,reduction=False,resu=0.1,max_value=10,target_sum=1e4): 
    """
    Extract annotations and expression data from a scRNA dataset.

    Parameters
    ----------
    adata : AnnData
        Annotated data matrix.
    columns : list, optional
        List of column names to extract from observation annotations, by default ['cell_type_original', 'patient_region', 'region', 'X_pca'].
    reclustering : bool, optional
        Whether to perform reclustering based on annotations, by default False.
    reduction : bool, optional
        Whether to apply dimensionality reduction, by default False.
    resu : float, optional
        Resolution for Leiden clustering during reclustering, by default 0.1.
    max_value : int, optional
        Maximum value to clip expression data, by default 10.
    target_sum : float, optional
        Target sum for normalization, by default 1e4.

    Returns
    -------
    AnnData
        Annotated data matrix with extracted annotations and processed expression data.

    """
    
    if reduction:
                sc.pp.normalize_total(adata, target_sum=target_sum)
                sc.pp.log1p(adata)
                sc.pp.scale(adata, max_value=max_value)
                sc.tl.pca(adata, svd_solver='arpack')
                data=adata.obsm['X_pca']  
                cols=[]
                for i in range(1,data.shape[1]+1):
                        cols.append('PCA_'+str(i))
                data=pd.DataFrame(data,columns=cols)
    if not reduction:
                data=adata.obsm[columns[3]]

                cols=[]
                for i in range(1,data.shape[1]+1):
                        cols.append('PCA_'+str(i))
                data=pd.DataFrame(data,columns=cols)

    if reclustering:
                sc.pp.neighbors(adata)
                louvain = Louvain(resolution = resu)
                labels = louvain.fit_transform(adata.obsp['distances'])
                annot = pd.DataFrame()
                annot['cell_types']=labels 
                annot['sampleID']=list(adata.obs[columns[1]])
                annot['status']=list(adata.obs[columns[2]])
    if not reclustering:
                annot=adata.obs[columns[0:3]]
                annot.columns=['cell_types','sampleID','status']                          
    return data,annot    

def extract_data_anno_scRNA_from_h5ad(adata, emb_matrix='PCA', clusters_col='cell_type', sample_col='sampleID', status='status'):
    """
    This function extracts the needed inputs for PILOT(pathomics)
    Parameters
    ----------
    adata : AnnData
        Loaded AnnData object containing the data.
    emb_matrix : str
        Key in adata.obsm that holds the embedding (e.g. PCA). The stored
        embedding can be a numpy.ndarray or a pandas.DataFrame.
    clusters_col : str
        Column name in the observation level of 'adata' that represents cell types or clustering.
    sample_col : str
        Column name in the observation level of 'adata' that represents samples or patients.
    status : str
        Column name in the observation level of 'adata' that represents status or disease, e.g., control/case.
    Returns
    -------
    data : pandas.DataFrame
        Embedding with one row per cell and one column per component.
    annot : pandas.DataFrame
        Annotation with columns 'cell_type', 'sampleID' and 'status'.
    """
    global path_to_results

    data = adata.obsm[emb_matrix]

    if isinstance(data, pd.DataFrame):
        # pandas: keep the existing column names
        col_add = list(data.columns)
    else:
        # numpy array: create the column names ourselves
        col_add = ['PCA_' + str(i + 1) for i in range(data.shape[1])]

    data = pd.DataFrame(data, columns=col_add)
    data = data.reset_index(drop=True)

    annot = adata.obs[[clusters_col, sample_col, status]]
    annot.columns = ['cell_type', 'sampleID', 'status']
    annot = annot.reset_index(drop=True)

    path_to_results = set_path_for_results()

    return data, annot


def extract_data_anno_pathomics_from_h5ad(adata,var_names=[],clusters_col='Cell_type',sample_col='sampleID',status='status'):
    """
    This function extracts the needed inputs for PILOT (scRNA)
    Parameters
    ----------
    adata : AnnData
        Loaded AnnData object containing the data.
    emb_matrix : numpy.ndarray
        PCA representation of data (variable).
    clusters_col : str
        Column name in the observation level of 'adata' that represents cell types or clustering.
    sample_col : str
        Column name in the observation level of 'adata' that represents samples or patients.
    status : str
        Column name in the observation level of 'adata' that represents status or disease, e.g., control/case.
    Returns
    -------
    AnnData
        Annotated data matrix with extracted annotations and processed expression data.
    """
    global path_to_results
    data=adata[:,var_names].X
    data=pd.DataFrame(data,columns=var_names)
    data = data.reset_index(drop=True)
    annot=adata.obs[[clusters_col,sample_col,status]]
    annot.columns=['cell_type','sampleID','status']
    annot = annot.reset_index(drop=True) 
    path_to_results=set_path_for_results()
    
    return data,annot

              

       
    
def load_annot(path,name):
    
    """
    Load the annotation matrix from a specified path.

    Parameters
    ----------
    path : str
    Path to the annotation matrix file.
    name : str
    Name of the annotation dataset.

    Returns
    -------
    AnnotationMatrix
    Loaded annotation matrix from the specified path.
    """
    
   
    for format in [".csv"]:
        p = os.path.join(path,name + format)
        if isfile(p):
            info("loading " + p)
            try: 
                if format == ".csv":
                    annot = pd.read_csv(p)
                annot = annot.loc[:, ~annot.columns.str.contains('^Unnamed')]  
                return annot
            except (Exception):
                warn("loading " + name + "failed, check the path/name of this data")
                
                

                     
def load_expression(path,name):
    """
    Load the gene expression matrix from a specified path.

    Parameters
    ----------
    path : str
        Path to the gene expression matrix file.
    name : str
        Name of the expression dataset.

    Returns
    -------
    ExpressionMatrix
        Loaded gene expression matrix from the specified path.
    """

    
    for format in [".csv"]:
                  
        p = os.path.join(path, name + format)
        if isfile(p):
            info("loading " + p)
            try: 
                if format == ".csv":
                    exper = pd.read_csv(p)
                
                exper = exper.loc[:, ~exper.columns.str.contains('^Unnamed')]
                return exper
            except (Exception):
                warn("loading " + name + " failed, check the path/name of this data")
        
   


              
    

def Cluster_Representations(df, cell_col = 0, sample_col = 1,regulizer=0.2,normalization=True): 
    """
    Calculate proportions of clusters per sample.

    Parameters
    ----------
    df : DataFrame
        Annotation data containing sample, cell/cluster, and status information.
    cell_col : int or str, optional
        Cell-type/cluster column index or name in the annotation data, by default 0 (the 0th column).
    sample_col : str, optional
        Sample column name in the annotation data, by default 1.
    regulizer : float, optional
        Regularizer for smoothing proportions, by default 0.2.
    normalization : bool, optional
        Whether to normalize the proportions, by default True.

    Returns
    -------
    Dictionary
        Cluster proportions per sample.
    """

    dict ={}

    cells = df[df.columns[cell_col]].unique()  #An array of cell_types
    cell_col = df.columns[cell_col]
    sample_col = df.columns[sample_col]
    prior=np.ones(len(df['cell_type'].unique()))
    for cell in cells:
        prior[cells ==cell] =len(df[df['cell_type']==cell])/(len(df)-1)

    prior=prior*(regulizer)  # prior= Nk/N*c
    
    ## Dictionary of Samples: Each sample stores the normalized counts of CellTypes.
    for sample in df[sample_col].unique():
        
        aux = df[df[sample_col]==sample]
        dict[sample] = aux[cell_col].value_counts()
        
    ## Vector: Stores the distribution over the whole cell-space --> makes zeros for non-appering CellTypes in a sample.
    for x in df[sample_col].unique():
        vector = np.zeros(len(df[cell_col].unique()))
        z = dict[x].keys()  #z includes cell_types
        for i in z:  
            vector[cells == i] = dict[x][i] #dict[x][i] number of counts
            
        
        dict[x] = vector  #set proportions for each sample
        
    
    if normalization == True:
        for x in df['sampleID'].unique():
            dict[x] = (dict[x]+prior)/(sum(dict[x])+sum(prior))
          
            
            
            
    
    return dict




def cost_matrix(annot,data,metric='cosine',use_centroids=True):
    """
    Compute the cost matrix to find distances between clusters/cell-types.

    First, it calculates the median of each cluster, and then the dissimilarity between clusters is computed.

    Parameters
    ----------
    annot : DataFrame
        Annotation data containing cluster/cell-type information.
    data : numpy.ndarray
        PCA representations.
    path : str
        Path for saving the cost matrix.

    use_centroids: str, optional
        Use centriod in Cost function.

    metric : str
        Metric for calculating the distances between centroids.
    

    Returns
    -------
    matrix of distances and dataframe    
    """
    cells = annot[annot.columns[0]].unique() # gets cells 
    centroids = []

    if use_centroids:
        for i in cells:
            centroids.append(list(data[annot[annot.columns[0]] == i].median(axis=0))) 
    else:
        for i in cells:
            centroids.append(list(data[annot[annot.columns[0]] == i].sum(axis=0)/(data[annot[annot.columns[0]] == i].sum(axis=0).sum())))

    dis_t = scipy.spatial.distance.pdist(centroids, metric = metric) 
    dis = scipy.spatial.distance.squareform(dis_t, force ='no', checks = True)
    cost = pd.DataFrame.from_dict(dis).T
    cost.columns=annot.cell_type.unique()
    cost['cell_types']=annot.cell_type.unique()
    cost=cost.set_index('cell_types')
         
    return dis,cost



def wasserstein_d(Clu_rep, cost,regularized = "unreg", reg = 0.1):
    """
    Compute Wasserstein distances among samples.

    By default, the method is classical OT (unregularized). You can change the method to regularized OT.

    Parameters
    ----------
    Clu_rep : dict
        Dictionary containing proportions matrix for each sample.
    cost : numpy.ndarray
        Cost matrix.
    regularized : str, optional
        Type of OT method, by default "unreg" (classical OT without regularization). Use "reg" for regularized OT.
    reg : float, optional
        Regularization parameter for Sinkhorn regularization, by default 0.1.

    Returns
    -------
    numpy.ndarray, DataFrame
        Array of Wasserstein distances and a DataFrame of distances indexed by sample IDs.
    """
    
   
    samples_id = list(Clu_rep.keys())
    n_samples = len(samples_id)
    EMD = np.zeros((n_samples,n_samples))
    
    if regularized == "unreg":
        for i in range(n_samples):
            for j in range(n_samples):
              
                EMD[i,j] = ot.emd2(Clu_rep[samples_id[i]],Clu_rep[samples_id[j]], cost)
    else:
        for i in range(n_samples):
            for j in range(n_samples):
                EMD[i,j] = ot.sinkhorn2(Clu_rep[samples_id[i]],Clu_rep[samples_id[j]], cost, reg, method = "sinkhorn_stabilized")
                
   
    emd = pd.DataFrame.from_dict(EMD).T
    emd.columns=samples_id 
    emd['sampleID']=samples_id 
    emd=emd.set_index('sampleID')
    
    return EMD,emd



def Clustering(EMD, df, category = 'status', sample_col=1,res = 0.01,metric ='cosine',steper=0.01):
    """
    Perform clustering based on Wasserstein distances.

    Parameters
    ----------
    EMD : numpy.ndarray
        Wasserstein distances matrix.
    df : DataFrame
        Annotation data.
    category : str, optional
        Name of the column representing disease/status in annotation data, by default 'status'.
    sample_col : int, optional
        Index of the column representing sample IDs in annotation data, by default 1.
    res : float, optional
        Initial resolution for Leiden clustering, by default 0.01.
    metric : str, optional
        Metric for neighborhood graph construction in knn space, by default 'cosine'.
    steper : float, optional
        Stepper value for adjusting resolution to match the number of true labels, by default 0.01.

    Returns
    -------
    numpy.ndarray, float, list
        Cluster labels, Adjusted Rand Index (ARI), and true labels.
    """

    samples = df[df.columns[sample_col]].unique()
    condition = df[category]
    n_clust = len(df[category].unique())
    
    flag = True
    n_nb = min(15, EMD.shape[0] - 1) 
    inc = steper
    while flag == True:
        adata = sc.AnnData(EMD)
        sc.pp.neighbors(adata,n_neighbors=n_nb, use_rep='X', metric=metric)
        sc.tl.leiden(adata, resolution = res)
        labels = np.array(adata.obs.leiden)
        if len(df.status.unique()) > len(np.unique(labels)):

            res = res + inc

        elif len(df.status.unique()) < len(np.unique(labels)):

            flag = True
            res = res - 0.001

        else: 
            flag = False
            labels = labels.astype(int)

    true_labels = []
    for i in range(len(samples)):
        a = condition[df[df.columns[sample_col]] == samples[i]].unique()
        true_labels.append(a[0])
    
    ari = adjusted_rand_score(true_labels, labels)
    return labels, ari, true_labels;



def Sil_computing(EMD, real_labels, metric='cosine'):
    """
    Compute the Silhouette score based on Wasserstein distances.

    Parameters
    ----------
    EMD : numpy.ndarray
        Wasserstein distances matrix.
    real_labels : list or numpy.ndarray
        True labels or ground truth.
    metric : str, optional
        Metric for calculating pairwise distances, by default 'cosine'.

    Returns
    -------
    float
        Silhouette score indicating cluster quality.
    """
    Silhouette = metrics.silhouette_score(EMD, real_labels, metric =metric)
    #print("Silhouette score: ", Silhouette) 
    return Silhouette


      
        
def return_real_labels(df, category = 'status', sample_col=1):
    """
    Load Annotaion of the data.

    Parameters
    ----------
    df : dataframe
        the annotaion (samples/cells/status).

    Returns
    -------
    Real lables of samples

    """  

    samples = df[df.columns[sample_col]].unique()
    condition = df[category]
    n_clust = len(df[category].unique())

    true_labels = []
    for i in range(len(samples)):
        a = condition[df[df.columns[sample_col]] == samples[i]].unique()
        true_labels.append(a[0])
    
    
    return true_labels;
        


def fit_principal_graph(adata, NumNodes=20, random_state=0, recompute=False):
    """
    Fit an elastic principal graph (tree) to the trajectory.

    The graph is fitted with a fixed random seed, so the node numbers stay the
    same when the function is run again. Plot it with
    ``pl.pl.principal_graph`` and compute the pseudotime with
    ``pl.tl.compute_pseudotime``.

    Note: elpigraph can still give a slightly different graph in a new Python
    session (small numerical differences), so node numbers can change between
    sessions. ``pl.tl.compute_pseudotime(adata, source_node='auto')`` does not
    depend on the node numbers. Always check the plot.

    Parameters
    ----------
    adata : AnnData
        AnnData object after ``pl.pl.trajectory`` (or
        ``pl.tl.trajectory_calculation``).
    NumNodes : int, optional
        Number of nodes of the graph, by default 20.
    random_state : int or None, optional
        Random seed, by default 0. None gives a different graph each time.
    recompute : bool, optional
        Force a new fit, by default False.

    Returns
    -------
    None
        The graph is stored in ``adata.uns['principal_graph']``.
    """
    _fit_principal_graph(adata, NumNodes=NumNodes, random_state=random_state,
                         recompute=recompute)


def compute_pseudotime(adata, source_node='auto', root_status=None):
    """
    Compute the pseudotime of each sample along the principal graph.

    Parameters
    ----------
    adata : AnnData
        AnnData object after ``pl.tl.fit_principal_graph``.
    source_node : int or 'auto', optional
        Root node of the trajectory (the node numbers are shown by
        ``pl.pl.principal_graph``). With 'auto' (default), every end node of
        the graph is tried, and the one from which the control samples come
        first along the trajectory is used.
    root_status : str, optional
        The control group used with ``source_node='auto'``, e.g. 'control' or
        'normal'. If None, a status called 'control', 'normal', 'healthy' or
        'ctrl' is used.

    Returns
    -------
    None
        The pseudotime is stored in ``adata.uns['pseudotime']`` and the root
        in ``adata.uns['root_node']``.
    """
    _compute_pseudotime(adata, source_node=source_node, root_status=root_status)


def sample_nodes(adata):
    """
    Show the nearest principal graph node of every sample.

    Use it together with ``pl.pl.principal_graph`` (which shows the node
    numbers) to choose the nodes of a branch for ``pl.tl.select_branch``.

    Parameters
    ----------
    adata : AnnData
        AnnData object after ``pl.tl.fit_principal_graph``.

    Returns
    -------
    pandas.DataFrame
        One row per sample with the columns 'sampleID', 'node', 'status' and,
        if computed, 'pseudotime', sorted by node and pseudotime.
    """
    df = _sample_table(adata)[['sampleID', 'status']].copy()
    df.insert(1, 'node', _sample_nodes(adata))
    sort_by = ['node']
    if 'pseudotime' in adata.uns:
        df['pseudotime'] = np.asarray(adata.uns['pseudotime'], dtype=float)
        sort_by.append('pseudotime')
    return df.sort_values(sort_by, kind='stable').reset_index(drop=True)


def select_branch(adata, nodes=None, name=None, min_samples=8, verbose=True):
    """
    Use only the samples of some nodes of the principal graph (one branch).

    Each sample belongs to its nearest node of the principal graph. After this
    function, the next steps only use the samples of the chosen nodes:
    ``pl.tl.cell_importance_calculation``, ``pl.pl.heatmap_proportions``,
    ``pl.pl.cell_importance_grid``, ``pl.pl.cell_importance_plot`` and
    ``pl.tl.cell_importance``. The samples keep their pseudotime from the
    root, so they are ordered along the branch. ``pl.pl.principal_graph``
    highlights the branch. The Wasserstein distances, the trajectory and the
    graph are not changed. Call it again with other nodes to analyse another
    branch, or with ``nodes=None`` to use all samples again.

    The node numbers are shown by ``pl.pl.principal_graph``. They can change
    when the graph is fitted again, so always check the plot.

    Parameters
    ----------
    adata : AnnData
        AnnData object after ``pl.tl.fit_principal_graph`` and
        ``pl.tl.compute_pseudotime``.
    nodes : list of int or None
        Node numbers of the branch, e.g. [7, 8, 9, 15, 0, 1]. None removes the
        selection, so all samples are used again.
    name : str, optional
        Name of the branch, used in the plot titles and in the names of the
        result folders. If None, made from the node numbers.
    min_samples : int, optional
        A warning is given when the branch has fewer samples, by default 8.
        At least 3 samples are needed.
    verbose : bool, optional
        Whether to print the number of samples of the branch, by default True.

    Returns
    -------
    list or None
        The sample IDs of the branch. They are also stored in
        ``adata.uns['branch']`` (with the name and the nodes).
    """
    if nodes is None:
        _drop_keys(adata, ['branch', 'cell_importance', 'cellnames', 'orders'])
        if verbose:
            print("No branch selected: all samples are used.")
        return None
    if 'principal_graph' not in adata.uns:
        raise ValueError("No principal graph found. Run pl.tl.fit_principal_graph(adata) first.")
    if 'pseudotime' not in adata.uns:
        raise ValueError("No pseudotime found. Run pl.tl.compute_pseudotime(adata) first.")
    graph = adata.uns['principal_graph']
    n_nodes = np.asarray(graph['NodePositions']).shape[0]
    nodes = list(dict.fromkeys(int(n) for n in np.atleast_1d(nodes)))
    wrong = [n for n in nodes if not 0 <= n < n_nodes]
    if wrong:
        raise ValueError(f"Nodes {wrong} do not exist. The graph has the nodes 0 to {n_nodes - 1} "
                         "(see pl.pl.principal_graph).")

    # Warn when the nodes are not connected along the graph.
    edges = np.asarray(graph['Edges'])
    chosen = set(nodes)
    neighbours = {n: set() for n in nodes}
    for a, b in edges:
        if int(a) in chosen and int(b) in chosen:
            neighbours[int(a)].add(int(b))
            neighbours[int(b)].add(int(a))
    seen, stack = {nodes[0]}, [nodes[0]]
    while stack:
        for nxt in neighbours[stack.pop()] - seen:
            seen.add(nxt)
            stack.append(nxt)
    if seen != chosen:
        warnings.warn(f"The nodes {sorted(chosen - seen)} are not connected to node {nodes[0]} "
                      "along the principal graph, so the branch has gaps. Check the nodes with "
                      "pl.pl.principal_graph(adata).")

    order = _sample_order(adata)
    assigned = _sample_nodes(adata)
    mask = np.isin(assigned, nodes)
    samples = [str(s) for s, keep in zip(order, mask) if keep]
    if len(samples) < 3:
        counts = pd.Series(assigned).value_counts().sort_index()
        raise ValueError(f"Only {len(samples)} samples belong to the nodes {nodes}; at least 3 "
                         f"are needed. Samples per node: {counts.to_dict()}")
    if len(samples) < min_samples:
        warnings.warn(f"The branch has only {len(samples)} samples, so the cell type importance "
                      "is not reliable.")
    if name is None:
        name = 'nodes_' + '_'.join(str(n) for n in nodes)
    _drop_keys(adata, ['cell_importance', 'cellnames', 'orders'])
    adata.uns['branch'] = {'name': str(name), 'nodes': nodes, 'samples': samples}
    if verbose:
        status = _sample_table(adata)['status'].values[mask]
        counts = ', '.join(f"{k}: {v}" for k, v in pd.Series(status).value_counts().items())
        print(f"Branch '{name}': {len(samples)} of {len(order)} samples ({counts}).")
    return samples


def umap_calculation(adata, n_neighbors=None, min_dist=0.5, random_state=0, recompute=True):
    """
    Compute a UMAP of the samples from the Wasserstein distances.

    Plot it with ``pl.pl.umap_samples``.

    Parameters
    ----------
    adata : AnnData
        AnnData object after ``pl.tl.wasserstein_distance``.
    n_neighbors : int, optional
        Number of neighbors. If None, ``min(15, n_samples - 1)``.
    min_dist : float, optional
        Minimum distance between points, by default 0.5.
    random_state : int, optional
        Random seed, by default 0.
    recompute : bool, optional
        If False, an existing UMAP with the same parameters is reused,
        by default True.

    Returns
    -------
    None
        The coordinates are stored in ``adata.uns['umap_samples']``.
    """
    _compute_umap(adata, n_neighbors=n_neighbors, min_dist=min_dist,
                  random_state=random_state, recompute=recompute)


def cell_importance_calculation(adata, p_val=1, x_axis='order', save_report=True):
    """
    Find the cell types whose proportions change along the trajectory.

    For each cell type, a linear, quadratic or linear + quadratic model of its
    proportion along the trajectory is fitted, and the best model is kept.
    Nothing is plotted; use ``pl.pl.cell_importance_grid``,
    ``pl.pl.cell_importance_plot`` and ``pl.pl.heatmap_proportions``.

    If a branch was selected with ``pl.tl.select_branch``, only the samples of
    that branch are used, and the report is saved in a sub-folder named after
    the branch.

    Parameters
    ----------
    adata : AnnData
        AnnData object after ``pl.pl.fit_principal_graph``.
    p_val : float, optional
        Keep only the cell types whose model has an adjusted p-value below
        this value, by default 1 (keep all).
    x_axis : {'order', 'pseudotime'}, optional
        Position of the samples along the trajectory. 'order' (default) uses
        the rank of the samples (1, 2, 3, ...), as in earlier versions;
        'pseudotime' uses the pseudotime values, so the distances between
        samples are kept.
    save_report : bool, optional
        Whether to save the table 'Cell_type_Report/Cells_Importance' in the
        results folder, by default True.

    Returns
    -------
    None
        Stores in ``adata.uns``: 'cell_importance' (all results),
        'cellnames' (the selected cell types) and 'orders' (samples and their
        position along the trajectory).
    """
    if x_axis not in ('order', 'pseudotime'):
        raise ValueError("x_axis must be 'order' or 'pseudotime'.")
    if 'pseudotime' not in adata.uns:
        raise ValueError("No pseudotime found. Run pl.pl.fit_principal_graph(adata) first.")
    path = path_to_results
    annot = adata.uns['annot']
    bins = adata.uns['proportions']
    samples = list(bins.keys())
    cell_types = annot['cell_type'].unique()
    pseudotime = np.asarray(adata.uns['pseudotime'], dtype=float)
    if len(pseudotime) != len(samples):
        raise ValueError(f"{len(pseudotime)} pseudotime values vs {len(samples)} samples. "
                         "Run pl.pl.trajectory and pl.pl.fit_principal_graph again.")

    props = pd.DataFrame.from_dict(bins).T
    props.columns = cell_types
    props.index.name = 'sampleID'
    props['Time_score'] = pseudotime
    branch = _branch(adata)
    if branch is not None:
        keep = set(str(s) for s in branch['samples'])
        props = props[[str(s) in keep for s in props.index]]
        if len(props) < 3:
            raise ValueError("The selected branch has fewer than 3 samples. Choose other nodes "
                             "with pl.tl.select_branch(adata, nodes=[...]).")
    props = props.sort_values('Time_score', ascending=True, kind='stable')
    if x_axis == 'order':
        props['Time_score'] = np.arange(1, len(props) + 1)
    props = props.reset_index()

    RNA_data = pd.DataFrame({'label': props['Time_score'].values})
    RNA_target = np.transpose(props[list(cell_types)])
    sorted_best = fit_best_model(RNA_target, RNA_data, model_type='LinearRegression',
                                 max_iter_huber=1, epsilon_huber=1, pval_thr=p_val,
                                 modify_r2=False)
    folder = _branch_folder(adata)
    if save_report:
        report_dir = path + '/Cell_type_Report' + (f'/{folder}' if folder else '')
        if not os.path.exists(report_dir):
            os.makedirs(report_dir)
        save_data(sorted_best,
                  ['Cell name', 'Expression pattern', 'Slope', 'Fitted function',
                   'Intercept', 'Treat', 'Treat2', 'adjusted P-value', 'R-squared',
                   'mod_rsquared_adj'], report_dir + '/', 'Cells_Importance',
                  p_val=p_val, pro=None)

    adata.uns['cell_importance'] = {'sorted_best': sorted_best, 'target': RNA_target,
                                    'x': props['Time_score'].values.astype(float),
                                    'x_axis': x_axis, 'proportions_sorted': props,
                                    'results_path': path,
                                    'branch': None if branch is None else branch['name'],
                                    'branch_folder': folder}
    adata.uns['cellnames'] = list(sorted_best.keys())
    adata.uns['orders'] = props[['sampleID', 'Time_score']]


def cell_importance(adata,
                    width=None,
                    height=None,
                    xlim=None,
                    p_val=1,
                    plot_cell=True,
                    point_size=60,
                    color_back='white',
                    fontsize=None,
                    alpha=1,
                    cmap_proportions='viridis',
                    cmap_heatmap='Blues',
                    save_as_pdf=True,
                    figsize=None,
                    col_cluster=True,
                    row_cluster=False,
                    x_axis='order',
                    plot_heatmap=True,
                    ncols=4,
                    xlabel=None,
                    ylabel='Cell proportion',
                    title_fontsize=None,
                    label_fontsize=None,
                    tick_fontsize=None,
                    show=True):
    """
    Find the cell types that change along the trajectory and plot them.

    This runs three steps, which can also be run one by one:
    ``pl.tl.cell_importance_calculation`` (fit the models),
    ``pl.pl.heatmap_proportions`` (heatmap of the samples vs. the cell type
    proportions) and ``pl.pl.cell_importance_grid`` (one panel per cell type).

    Parameters
    ----------
    adata : AnnData
        AnnData object after ``pl.pl.fit_principal_graph``.
    width, height : float, optional
        Size in inches of the cell type figure. If None (default), it follows
        the number of cell types, so the panels are not squeezed.
    xlim : float, optional
        Step between the x-axis ticks. If None, chosen automatically.
    p_val : float, optional
        Keep only the cell types with an adjusted p-value below this value,
        by default 1 (keep all).
    plot_cell : bool, optional
        Whether to plot the cell types, by default True.
    point_size : float, optional
        Size of the points, by default 60.
    color_back : str, optional
        Background color of the panels, by default 'white'.
    fontsize : int, optional
        Font size of the panel titles. If None, 13.
    alpha : float, optional
        Opacity of the points, by default 1.
    cmap_proportions : str, optional
        Colormap of the points, by default 'viridis'.
    cmap_heatmap : str, optional
        Colormap of the heatmap, by default 'Blues'.
    save_as_pdf : bool, optional
        Save the cell type figure as PDF (default) or PNG.
    figsize : tuple, optional
        Size of the heatmap in inches. If None, it follows the data.
    col_cluster : bool, optional
        Whether to cluster the cell types in the heatmap, by default True.
    row_cluster : bool, optional
        Whether to cluster the samples in the heatmap, by default False.
    x_axis : {'order', 'pseudotime'}, optional
        Position of the samples on the x-axis: their rank 1, 2, 3, ...
        ('order', default) or their pseudotime ('pseudotime').
    plot_heatmap : bool, optional
        Whether to plot the heatmap, by default True.
    ncols : int, optional
        Number of panels per row, by default 4.
    xlabel : str, optional
        Label of the x-axis. If None, 'Sample order' or 'Pseudotime'.
    ylabel : str, optional
        Label of the y-axis, by default 'Cell proportion'.
    title_fontsize, label_fontsize, tick_fontsize : int, optional
        Font sizes of the panel titles, axis labels and tick labels.
    show : bool, optional
        Whether to show the plots, by default True.

    Returns
    -------
    None
        Stores the results in ``adata.uns`` (see
        ``cell_importance_calculation``) and saves the plots in the results
        folder.
    """
    cell_importance_calculation(adata, p_val=p_val, x_axis=x_axis)
    if plot_heatmap:
        heatmap_proportions(adata, figsize=figsize, col_cluster=col_cluster,
                            row_cluster=row_cluster, cmap=cmap_heatmap, show=show)
    if plot_cell:
        folder = _branch_folder(adata)
        suffix = 'Cell_types_importance' + (f'_{folder}' if folder else '') + \
            ('.pdf' if save_as_pdf else '.png')
        cell_importance_grid(adata, ncols=ncols, width=width, height=height, xlim=xlim,
                             point_size=point_size, color_back=color_back,
                             fontsize=fontsize, title_fontsize=title_fontsize,
                             label_fontsize=label_fontsize, tick_fontsize=tick_fontsize,
                             xlabel=xlabel, ylabel=ylabel, alpha=alpha,
                             cmap_proportions=cmap_proportions,
                             save_path=os.path.join(path_to_results, suffix), show=show)


def extract_cells_from_gene_expression(adata, sample_col, col_cell, cell_list=[], normalize=True,
                                       cells_format='h5ad', path_to_results='Results_PILOT'):
    """
    Extract the gene expression of the cells of some cell types, with the
    pseudotime of their sample.

    For each cell type a table (cells x genes, plus 'sampleID' and
    'Time_score') is saved in '<path_to_results>/cells'. Since version 2.1.2
    it is saved as a sparse '.h5ad' file, which is much faster and smaller
    than the CSV file of older versions. All PILOT functions read both
    formats, so old results keep working.

    Parameters
    ----------
    adata : AnnData
        Annotated data matrix after ``pl.tl.cell_importance``.
    sample_col : str
        Column of ``adata.obs`` with the sample IDs.
    col_cell : str
        Column of ``adata.obs`` with the cell types.
    cell_list : list, optional
        Cell types to extract. Empty (default): all cell types of
        ``adata.uns['cellnames']``.
    normalize : bool, optional
        Normalize (total counts 1e4) and log-transform the expression, by
        default True.
    cells_format : {'h5ad', 'csv'}, optional
        File format: 'h5ad' (default, sparse) or 'csv' (as in PILOT <= 2.1.1).
    path_to_results : str, optional
        Results folder, by default 'Results_PILOT'.

    Returns
    -------
    DataFrame or dict
        The table (columns 'sampleID', 'Time_score' and the genes) of the
        cell type if one cell type is extracted, otherwise a dict
        {cell type: table}.
    """
    from .._cells_io import save_cell_table, cells_path
    import scipy.sparse as sp
    orders = adata.uns['orders']
    cell_types = adata.uns['cellnames'] if len(cell_list) == 0 else cell_list
    times = pd.Series(orders['Time_score'].values, index=orders['sampleID'].astype(str).values)
    sample_rank = pd.Series(np.arange(len(orders)), index=orders['sampleID'].astype(str).values)
    out_dir = cells_path(path_to_results)
    tables = {}
    for cell in cell_types:
        adata_new = adata[adata.obs[col_cell].isin([cell]), :].copy()
        if normalize:
            sc.pp.normalize_total(adata_new, target_sum=1e4)
            sc.pp.log1p(adata_new)
        samples = adata_new.obs[sample_col].astype(str).values
        # Same rows and row order as before: the cells of the samples in
        # 'orders', grouped in the order of 'orders'.
        keep = np.flatnonzero(pd.Series(samples).isin(sample_rank.index).values)
        rank = sample_rank.reindex(samples[keep]).values
        keep = keep[np.argsort(rank, kind='stable')]
        X = adata_new.X[keep]
        X = X.tocsr() if sp.issparse(X) else np.asarray(X)
        save_cell_table(out_dir, cell, X, adata_new.var_names, samples[keep],
                        times.reindex(samples[keep]).values, cells_format=cells_format)
        dense = X.toarray() if sp.issparse(X) else X
        joint = pd.DataFrame(np.asarray(dense, dtype=float), columns=list(adata_new.var_names))
        joint.insert(0, 'Time_score', times.reindex(samples[keep]).values)
        joint.insert(0, 'sampleID', orders['sampleID'].values[np.sort(rank)] if len(keep) else [])
        tables[cell] = joint
    if len(tables) == 1:
        return next(iter(tables.values()))
    return tables


            
def genes_importance(adata,name_cell,col='Time_score',genes_index=[],p_value=0.05,max_iter_huber=100,epsilon_huber=1.35,x_lim=4,width=20,height=30,store_data=True,genes_interesting=[],modify_r2 = False,model_type = 'HuberRegressor',fontsize=8,alpha=0.5,cmap='viridis',color_back=None,save_as_pdf=False,plot_genes=True,colnames=[],sample_col='sampleID',col_cell='cell_types',normalize=True,cells_format='h5ad'):
    
    """
    Order genes based on estimated time and visualize gene importance.

    Parameters
    ----------
    adata : AnnData
        Annotated data matrix containing gene expression data.
    name_cell : str
        Name of the cell type for which to analyze gene importance.
    col : str, optional
        Name of the time column, by default 'Time_score'.
    genes_index : list, optional
        Indices of genes in the data file, by default an empty list (use all genes).
    p_value : float, optional
        P-value for filtering the fitting models, by default 0.05.
    max_iter_huber : int, optional
        Number of iterations for Huber model, by default 100.
    epsilon_huber : float, optional
        Epsilon parameter for Huber model, by default 1.35.
    x_lim : int, optional
        Limit for x-axis in the plot, by default 4.
    width : int, optional
        Width of the plot, by default 20.
    height : int, optional
        Height of the plot, by default 30.
    store_data : bool, optional
        Whether to save the data, by default True.
    genes_interesting : list, optional
        List of interesting gene names, by default an empty list.
    modify_r2 : bool, optional
        Use modified R squared, by default False.
    model_type : str, optional
        Model type ('HuberRegressor' or 'LinearRegression'), by default 'HuberRegressor'.
    fontsize : int, optional
        Font size for labels and annotations, by default 8.
    alpha : float, optional
        Transparency level for plotting, by default 0.5.
    cmap : str, optional
        Colormap for plotting, by default 'viridis'.
    color_back : str, optional
        Background color of the plot, by default None.
    save_as_pdf : bool, optional
        Whether to save the plot as PDF, by default False.
    plot_genes : bool, optional
        Whether to plot the gene importance, by default True.
    colnames : list, optional
        List of column names (for pathmics data), by default an empty list.
    sample_col : str, optional
        Name of the sample ID column, by default 'sampleID'.
    col_cell : str, optional
        Name of the cell type column, by default 'cell_types'.
    normalize: bool, optional
        Whether to normalize gene exp, by default True.
    cells_format : {'h5ad', 'csv'}, optional
        Format of the expression table of the cell type, saved once in
        'Results_PILOT/cells' and reused by the next calls and functions:
        'h5ad' (default, sparse, fast) or 'csv' (as in PILOT <= 2.1.1). An
        existing table of either format is reused, so results of older
        versions do not need to be computed again.

    Returns
    -------
    None
        Visualizes and saves gene importance plots.
    """

    
    from .._cells_io import load_cell_table, cells_path
    path='Results_PILOT'
    # The table of the cell type is made once and then read from
    # 'Results_PILOT/cells' (sparse .h5ad, or .csv made by PILOT <= 2.1.1).
    data = load_cell_table(cells_path(path), name_cell)
    if data is None:
        data=extract_cells_from_gene_expression(adata,sample_col=sample_col,col_cell=col_cell,cell_list=[name_cell],normalize=normalize,cells_format=cells_format)
        
        
    if len(colnames)!=0:  #for pathmics data
        for col in colnames:
            data[col]=np.log(data[col]+1)
        pro=cal_proportions(data)
    else:
        pro=cal_proportions(data)  #Calculate the proportion of Zero for genes
        fiternames_pro=list(pro[pro['proportion']> 0.95]['Gene ID']) #Filter genes with high probability zero fraction
        data=data[data.columns[~data.columns.isin(fiternames_pro)]]
    
    if len(genes_index)==0:
        genes_index=list(range(2, data.shape[1]))
        
    RNA_data = pd.DataFrame()
    RNA_data['label'] = data[col]
    print(f"Name of Cell type : \033[1m{name_cell}\033[0m")

    RNA_target = np.transpose(data.iloc[:,genes_index])
    print("sparsity:" + str(calculate_sparsity(RNA_target)))
    #%%%
    min_target=min(RNA_data['label'])
    max_target=max(RNA_data['label'])
    #%%% fit best models for RNA data

    sorted_best =fit_best_model(RNA_target, RNA_data, model_type,max_iter_huber,epsilon_huber,p_value,modify_r2)
    
 
        
    
    
    #%%% plot RNA data
    if not os.path.exists(path+'/Markers'):
        os.makedirs(path+'/Markers')
    if not os.path.exists(path+'/Markers/'+name_cell):
            os.makedirs(path+'/Markers/'+name_cell)
    
    if save_as_pdf:
        suffix='.pdf'
    else:
        suffix='.png'
    

    if store_data:
    
        
        save_data(sorted_best, 
                   ['Gene ID', 'Expression pattern', 'Slope', 'Fitted function', 'Intercept', 'Treat', 'Treat2', 'adjusted P-value', 'R-squared','mod_rsquared_adj'],
                       path+'/Markers/',name_cell,p_val=p_value,pro=pro)
        
        
        
    if plot_genes:
        with plt.rc_context():
            plot_best_matches(RNA_target, RNA_data,data, sorted_best, "Gene expression",plot_color='tab:orange',num=len(sorted_best.keys()),x_lim=x_lim,width=width,height=height,fontsize=fontsize,alpha=alpha,cmap=cmap,color_back=color_back)
            plt.savefig(path+'/Markers/'+name_cell+'/'+'genes_ranking for cell type '+name_cell+suffix)


        if len(genes_interesting):
            print(" Plots for interesting genes: ")
            filtered_dict = {k:v for (k,v) in sorted_best.items() if k in genes_interesting}
            with plt.rc_context():


                plot_best_matches(RNA_target, RNA_data,data, filtered_dict, "Gene expression",             plot_color='tab:orange',num=len(filtered_dict.keys()),width=width,height=height,x_lim=x_lim,fontsize=fontsize,alpha=alpha,cmap=cmap,color_back=color_back)
                plt.savefig(path+'/Markers/'+name_cell+'/'+'Interesting genes_ranking for cell type '+name_cell+'.png')



    
def reclustering_data(adata,resu=0.01,normalization=False,target_sum=1e6,n_neighbor=15,method_='umap', metric_t = 'cosine',mode='distances',origine_scr_rna=False,dimension_rect=False,n_component=25):
    """
    Recluster data using Louvain clustering algorithm.

    Parameters
    ----------
    adata : AnnData or ndarray
        Annotated data matrix or ndarray containing gene expression data.
    resu : float, optional
        Resolution parameter for Louvain clustering, by default 0.01.
    normalization : bool, optional
        Whether to perform data normalization, by default False.
    target_sum : float, optional
        Target sum for data normalization, by default 1e6.
    n_neighbor : int, optional
        Number of neighbors for neighborhood graph construction, by default 15.
    method_ : str, optional
        Method for constructing the neighborhood graph ('umap' or other), by default 'umap'.
    metric_t : str, optional
        Metric for calculating distances between cells, by default 'cosine'.
    mode : str, optional
        Mode for clustering ('distances' or 'connectivities'), by default 'distances'.
    origine_scr_rna : bool, optional
        Whether the data comes from original single-cell RNA-seq data, by default False.
    dimension_rect : bool, optional
        Whether to use dimensionality reduction (PCA), by default False.
    n_component : int, optional
        Number of components for PCA if dimension_rect is True, by default 25.

    Returns
    -------
    labels : ndarray
        Cluster labels assigned by Louvain clustering algorithm.
    """
    
    if origine_scr_rna:
        #Normalization
        if normalization:
            sc.pp.normalize_total(adata,target_sum)
            sc.pp.log1p(adata)
            adata.raw = adata
            sc.pp.scale(adata, max_value=10) 
        #Use dimention reduction (PCA)
        if  dimension_rect:
            sc.tl.pca(adata)
            sc.pp.neighbors(adata,metric=metric_t,n_neighbors=n_neighbor,method=method_,n_pcs=n_component)
        else:
            sc.pp.neighbors(adata,metric=metric_t,n_neighbors=n_neighbor,method=method_)

        #Using Louvain clustering 
        louvain = Louvain(resolution = resu)
    else:
        adata = sc.AnnData(adata)
        sc.pp.neighbors(adata)
        louvain = Louvain(resolution = resu)
        
        
    if mode=='distances':
        labels = louvain.fit_transform(adata.obsp['distances'])
    else:
        labels = louvain.fit_transform(adata.obsp['connectivities'])

    return labels


            


def cal_proportions(data):
    """
    Compute the proportion of sparsity for genes in the given data.

    Parameters
    ----------
    data : DataFrame
        DataFrame containing gene expression data.

    Returns
    -------
    pro : DataFrame
        DataFrame with columns 'Gene ID', 'proportion', and 'mean'.
        'Gene ID': Gene IDs from the data.
        'proportion': Proportion of sparsity (genes with value 0) for each gene.
        'mean': Mean expression value for each gene.
    """
    pro=pd.DataFrame()
    pro['Gene ID']=list(data.columns)
    pro['proportion']=0.0
    pro['mean']=0.0
    for name_genes in list(data.columns):
        if name_genes not in ['sampleID','Time_score']:
            means=data[name_genes].mean()
            count = (data[name_genes] == 0).sum()
            pro.loc[pro['Gene ID'] == name_genes, 'proportion'] = count/len(data)
            pro.loc[pro['Gene ID'] == name_genes, 'mean'] = means
    return pro            
            


def extract_cells_from_pathomics(adata,path=None):
    """
    Extract clusters along with their features and pseudotime.

    Parameters
    ----------
    adata : AnnData
        Annotated data matrix containing features and pseudotime information.
    path : str, optional
        Path to the directory where the extracted data will be saved, by default 'Results_PILOT/'.

    Returns
    -------
    None.
    Saves the extracted data, including features and pseudotime, to the specified path.
    """
    
    if path==None:
        path='Results_PILOT/'
    annot=adata.uns['annot']
    data=adata.uns['data']
    orders=adata.uns['orders']
    data['sampleID']=list(annot['sampleID'])
    joint=pd.merge(data,orders,on='sampleID')
    if not os.path.exists(path+'/cells/'):  
                    os.makedirs(path+'/cells/')
    joint.to_csv(path+'/cells/'+'All.csv')
 


def gene_cluster_differentiation(adata,cellnames=[],sort=['Expression pattern', 'adjusted P-value', 'R-squared'],number_genes=10,cluster_names=[],font_size=14,gene_list=[]):
    
    """
    Perform gene cluster differentiation analysis.

    Parameters
    ----------
    cellnames : list, optional
        List of cell names for which you want to perform gene cluster differentiation analysis, by default [].
    sort : list, optional
        List of criteria for sorting gene expressions, by default ['Expression pattern', 'adjusted P-value', 'R-squared'].
    number_genes : int, optional
        Number of top genes to consider for each expression pattern, by default 10.
    cluster_names : list, optional
        List of cluster names to consider for gene cluster differentiation, by default [].
    font_size : int, optional
        Font size for plots, by default 12.
        gene_list=list, optional
        Your interested genes. If you have any intereted genes!

    Returns
    -------
    None.
    Performs gene cluster differentiation analysis based on specified parameters and saves the results.
    """
    path='Results_PILOT/'
    start=min(adata.uns['orders']['Time_score'])
    end=max(adata.uns['orders']['Time_score'])
    if len(gene_list)==0:
        gene_list=[]
        for cell in cellnames: #Your interested cell, this gets the genes of these cells and compares with others
            data = pd.read_csv(path + '/Markers/' + cell + '/Whole_expressions.csv', index_col = 0)
            specific_data = data.sort_values(sort,
                       ascending=[True, True, False]).groupby('Expression pattern').head(number_genes)
            gene_list.extend(specific_data['Gene ID'].tolist())
        
        gene_list = np.unique(gene_list)
        infer_gene_cluster_differentiation(gene_list,path_to_results = path,font_size=font_size,start=start,
                                       end=end)
    else:
        gene_list = np.unique(gene_list)
        infer_gene_cluster_differentiation(gene_list,path_to_results = path,font_size=font_size,start=start,
                                       end=end)


def morphological_features_importance(data,name_cell='All',col='Time_score',genes_index=[],p_value=0.05,max_iter_huber=100,epsilon_huber=1.35,x_lim=135,width=20,height=8,store_data=True,genes_interesting=[],modify_r2 = False,model_type = 
'HuberRegressor',fontsize=10,alpha=0.5,cmap='viridis',color_back=None,save_as_pdf=False,plot_genes=True,path=None):
    
    
    """
    Perform importance analysis for morphological features.
    
    Parameters
    ----------
    data : pandas DataFrame
        Data containing morphological features and time information.
    name_cell : str, optional
        Name of the cell or cluster for which to perform the analysis, by default 'All'.
    col : str, optional
        Name of the column representing time information, by default 'Time_score'.
    genes_index : list, optional
        List of indices of features to include in the analysis, by default [].
    p_value : float, optional
        P-value threshold for significance, by default 0.05.
    max_iter_huber : int, optional
        Maximum number of iterations for the HuberRegressor model, by default 100.
    epsilon_huber : float, optional
        Epsilon parameter for the HuberRegressor model, by default 1.35.
    x_lim : int, optional
        Limit for the x-axis in the plots, by default 135.
    width : int, optional
        Width of the plots, by default 20.
    height : int, optional
        Height of the plots, by default 8.
    store_data : bool, optional
        Whether to store the analysis results, by default True.
    genes_interesting : list, optional
        List of interesting genes to include in the plots, by default [].
    modify_r2 : bool, optional
        Whether to use modified R squared, by default False.
    model_type : str, optional
        Type of regression model, by default 'HuberRegressor'.
    fontsize : int, optional
        Font size for the plots, by default 10.
    alpha : float, optional
        Transparency for the plots, by default 0.5.
    cmap : str, optional
        Color map for the plots, by default 'viridis'.
    color_back : str, optional
        Background color for the plots, by default None.
    save_as_pdf : bool, optional
        Whether to save the plots in PDF format, by default False.
    plot_genes : bool, optional
        Whether to plot the gene importance analysis, by default True.
    path : str, optional
        Path to store the analysis results and plots, by default None.
    
    Returns
    -------
    None.
    Performs gene importance analysis for morphological features based on specified parameters and saves the results.
    """
    
    if path==None:
        path='Results_PILOT/'
        
    RNA_data = pd.DataFrame()
    RNA_data['label'] = data[col]
    print(f"Name of Cluster : \033[1m{name_cell}\033[0m")
   
    if len(genes_index)!=0:
         RNA_target = np.transpose(data.iloc[:,genes_index])
    else:
        RNA_target = np.transpose(data.iloc[:,0:data.shape[1]-2])
   
    print("Sparsity:" + str(calculate_sparsity(RNA_target)))
    #%%%
    min_target=min(RNA_data['label'])
    max_target=max(RNA_data['label'])
    #%%% fit best models for RNA data

    sorted_best =fit_best_model(RNA_target, RNA_data, model_type,max_iter_huber,epsilon_huber,p_value,modify_r2)


    #%%% plot RNA data
    if not os.path.exists(path+'/Markers'):
        os.makedirs(path+'/Markers')
    
    if not os.path.exists(path+'/Markers/'+name_cell):
            os.makedirs(path+'/Markers/'+name_cell)
    
    if save_as_pdf:
        suffix='.pdf'
    else:
        suffix='.png'
    
    pro=cal_proportions(data) #calculate sparsity  
    if store_data:
        save_data(sorted_best, 
                   ['Gene ID', 'Expression pattern', 'Slope', 'Fitted function', 'Intercept', 'Treat', 'Treat2', 'adjusted P-value', 'R-squared','mod_rsquared_adj'],
                       path+'/Markers/',name_cell,p_val=p_value,pro=pro)
    
    if plot_genes:
        with plt.rc_context():
            plot_best_matches(RNA_target, RNA_data,data, sorted_best, "Gene expression",plot_color='tab:orange',num=len(sorted_best.keys()),x_lim=x_lim,width=width,height=height,fontsize=fontsize,alpha=alpha,cmap=cmap,color_back=color_back)
            plt.savefig(path+'/Markers/'+name_cell+'/'+'Morphological_ranking for cell type '+name_cell+suffix)
        
        if len(genes_interesting):
            print(" Plots for interesting Morphological features: ")
            filtered_dict = {k:v for (k,v) in sorted_best.items() if k in genes_interesting}
            with plt.rc_context():
                plot_best_matches(RNA_target, RNA_data,data, filtered_dict, "Gene expression",             plot_color='tab:orange',num=len(filtered_dict.keys()),width=width,height=height,x_lim=x_lim,fontsize=fontsize,alpha=alpha,cmap=cmap,color_back=color_back)
                plt.savefig(path+'/Markers/'+name_cell+'/'+'Interesting Morphological_features_ranking for cell type '+name_cell+'.png')


def norm_morphological_features(path=None,column_names=[],name_cell=None):
    """
    Normalize morphological features.
    
    Parameters
    ----------
    path : str, optional
        Path to the directory containing the cell data, by default None.
    column_names : list, optional
        List of column names representing morphological features, by default [].
    name_cell : str, optional
        Name of the cell or cluster for which to normalize features, by default None.
    
    Returns
    -------
    data : pandas DataFrame
        Data with normalized morphological features.
    """
    if path==None:
        path='Results_PILOT/'
    data =loadTarget(path+'/cells/', name_cell)
    for col in column_names:
            data[col]=np.log(data[col]+1)
            
    return data


def results_gene_cluster_differentiation(cluster_name=None,sort_columns=['pvalue'],ascending=[True],threshold=0.5,p_value=0.01):
    """
    Retrieve and sort gene cluster statistics based on specified criteria.
    
    Parameters:
        cluster_name : str, optional
            The name of the gene cluster to retrieve statistics for. Default is None.
        sort_columns : list of str, optional
            List of column names to sort the data by. Default is ['pvalue'].
        ascending : list of bool, optional
            List indicating sorting order for each corresponding column. Default is [True].
        threshold: float, optional
             Select genes with fold changes higher than the defined threshold. Default is 0.5.
        p_value: float, optional
               Select genes with the Wald test p-value less than the defined one. Default is 0.01.
    
    Returns:
        pandas.DataFrame
            A sorted dataframe containing gene cluster statistics based on the specified criteria.
    """
    path='Results_PILOT/'
    statistics=pd.read_csv(path+'/gene_clusters_stats_extend.csv')
    df=statistics[statistics['cluster']==cluster_name]
    df['FC']=df['FC'].astype(float)
    df=df[df['FC'] > threshold]
    df['pvalue']=df['pvalue'].astype(float)
    df=df[df['pvalue'] < p_value]
    df_sorted = df.sort_values(by=sort_columns, ascending=ascending)
    
    return df_sorted[['gene','cluster','waldStat','pvalue','FC','Expression pattern','fit-pvalue','fit-mod-rsquared']]  


def detect_numeric_values(series):
    """
    This function is used to detect numerical values.
    These values are then removed for association and correlation purposes,
    if we call it in the categorical functions. The actual removal is done
    by the calling function.
    """
    numeric_values = []
    for value in series:
        if pd.isna(value):
            continue
        
        if isinstance(value, (bool, np.bool_)):
            continue
        
        try:
            float(value)
        except (TypeError, ValueError):
            continue
        
        numeric_values.append(value)
    
    return numeric_values


def correlation_categorical_with_trajectory(
    adata, 
    sample_col="sampleID", 
    features=[],
    sort_column="ANOVA_PValue"):
    """
    Calculate the correlation of categorical variables with trajectory information.
    
    Parameters:
    adata (AnnData): Input AnnData object containing trajectory and clinical data.
    sample_col (str): Name of the column in the AnnData object that contains sample IDs. Default is 'sampleID'.
    features (list): List of categorical variables to be correlated with trajectory data.
    sort_column (str): Column by which the results DataFrame should be sorted. Default is 'ANOVA_PValue'.
    
    Returns:
    df_results_sorted (DataFrame): Sorted DataFrame containing correlation results with trajectory data.
    
    Output:
    - Results DataFrame: Contains the feature, ANOVA F-statistic, and ANOVA p-value for each specified categorical variable.
    - The DataFrame is sorted by the specified 'sort_column'.
    
    Example:
    correlation_results = correlation_categorical_with_trajectory(adata, sample_col='sampleID', features=['Gender', 'Treatment'], sort_column='ANOVA_PValue')
    """
    results_list = []
    orders=adata.uns["orders"]
    for feature in features:
        clinical_data = adata.obs[[sample_col, feature]].rename(columns={sample_col: "sampleID"})
        merged_data = orders.merge(clinical_data, on="sampleID", how="left")
        unique_merged_data = merged_data.drop_duplicates(subset="sampleID")
        
        # Detect and remove non-numeric values
        numeric_values = detect_numeric_values(unique_merged_data[feature])
        unique_merged_data = unique_merged_data[~unique_merged_data[feature].isin(numeric_values)]
        unique_merged_data = unique_merged_data.dropna(subset=["Time_score", feature])
        
        # Perform ANOVA
        anova_stat, anova_p_value = f_oneway(*[group["Time_score"] for name, group in unique_merged_data.groupby(feature)])
        
        # Perform Kruskal-Wallis H-test
        # kruskal_stat, kruskal_p_value = kruskal(*[group["Time_score"] for name, group in unique_merged_data.groupby(feature)])
        
        results_list.append({
            "Feature": feature,
            "ANOVA_FStatistic": anova_stat,
            "ANOVA_PValue": float(anova_p_value),
           # 'KruskalWallisH_Statistic': kruskal_stat,
           # 'KruskalWallisH_PValue': kruskal_p_value
        })
    
    df_results = pd.DataFrame(results_list)
    # df_results = df_results[df_results["ANOVA_PValue"].astype(float)< 0.05]
    df_results_sorted = df_results.sort_values(by=sort_column)
    return df_results_sorted



def detect_values_to_remove(series):
    """
    This function is used to detect non-numerical values.
    These values are then removed for association and correlation purposes,
    if we call it in the numerical functions. The actual removal is done
    by the calling function.
    """
    values_to_remove = []
    for value in series:
        if pd.isna(value):
            continue
        
        try:
            float(value)
        except (TypeError, ValueError):
            # If conversion fails, add the value to the list.
            values_to_remove.append(value)
    
    return values_to_remove


def correlation_numeric_with_trajectory(
    adata,
    sample_col="sampleID",
    features=[],
    sort_column="Spearman_PValue"):
    """
    Calculate the correlation of numeric variables with trajectory information.
    
    Parameters:
    -- adata (AnnData): Input AnnData object containing trajectory and clinical data.
    -- sample_col (str): Name of the column in adata.obs that contains sample IDs.
    -- features (list): List of numeric variables to be correlated with the trajectory.
    -- sort_column (str): Column to sort by. Has to be either: Feature,
       Spearman_Correlation, Spearman_PValue,
       Number_Samples.
    
    Returns:
    -- df_results_sorted (DataFrame): Sorted results. Features that could not be
       tested are returned with NaN statistics rather than being dropped.
    """
    allowed_sorter_columns = {"Feature", "Spearman_Correlation", "Spearman_PValue", "Number_Samples"}
    if sort_column not in allowed_sorter_columns:
        raise KeyError("Your sort_column is not in the allowed list of values.")
    
    # Did we supply a feature or forgot it?
    if len(features) == 0:
        raise KeyError("Your feature set has length 0. Did you forget to set it?")
    
    if isinstance(features, str):
        features = [features]
    
    features = list(features)
    required_features = {sample_col, *features}
    missing = required_features - set(adata.obs.columns)
    if missing:
        raise KeyError(f"adata.obs is missing required columns: {missing}")
    
    orders = adata.uns["orders"]
    if "Time_score" not in orders.columns:
        raise KeyError("adata.uns['orders'] is missing the Time_score column.")
    
    results_list = []
    for feature in features:
        clinical_data = adata.obs[[sample_col, feature]].rename(columns={sample_col: "sampleID"})
        # Casting out of Categorical, otherwise pd.to_numeric below fails.
        clinical_data[feature] = clinical_data[feature].astype(object)
        
        merged_data = orders.merge(clinical_data, on="sampleID", how="left")
        
        # Detect and remove non-numeric values.
        values_to_remove = detect_values_to_remove(merged_data[feature])
        merged_data = merged_data[~merged_data[feature].isin(set(values_to_remove))].copy()
        
        # Ensuring that the feature is actually numeric.
        merged_data[feature] = pd.to_numeric(merged_data[feature], errors="coerce")
        
        # Dropping missing values before de-duplicating, so a sample is not lost
        # just because its first cell happened to carry the NaN.
        merged_data = merged_data.dropna(subset=["Time_score", feature])
        unique_merged_data = merged_data.drop_duplicates(subset="sampleID")
        
        time_score = unique_merged_data["Time_score"].to_numpy(dtype=float)
        test_feature = unique_merged_data[feature].to_numpy(dtype=float)
        number_samples = len(unique_merged_data)
        
        spearman_corr = spearman_p_value = np.nan
        # kendall_corr = kendall_p_value = np.nan
        
        # A rank correlation needs at least 3 samples and variation in both groups.
        enough_samples = number_samples >= 3
        has_variation = np.ptp(time_score) > 0 and np.ptp(test_feature) > 0
        
        if enough_samples and has_variation:
            spearman_corr, spearman_p_value = spearmanr(time_score, test_feature)
            # kendall_corr, kendall_p_value = kendalltau(time_score, test_feature)
        
        results_list.append({
            "Feature": feature,
            "Spearman_Correlation": spearman_corr,
            "Spearman_PValue": float(spearman_p_value),
            # "Kendall_Correlation": kendall_corr,
            # "Kendall_PValue": float(kendall_p_value),
            "Number_Samples": number_samples,
        })
    
    df_results = pd.DataFrame(results_list)
    # df_results = df_results[df_results["Spearman_PValue"].astype(float) < 0.05]
    df_results_sorted = df_results.sort_values(by=sort_column, na_position="last")
    return df_results_sorted


def correlation_categorical_with_clustering(
    adata,
    proportion_df,
    sample_col="sampleID",
    features=[],
    sort_column="ChiSquared_P_Value"):
    """
    Calculate the correlation of categorical variables with clustering results.
    
    Parameters:
    adata (AnnData): Input AnnData object containing clinical data and clustering results.
    proportion_df (DataFrame): DataFrame containing predicted cluster labels.
                               This DataFrame must contain 'sampleID' and 'Predicted_Labels'.
    sample_col (str): Name of the column in the AnnData object that contains sample IDs. Default is 'sampleID'.
    features (list): List of categorical variables to be correlated with clustering results.
    sort_column (str): Column by which the results DataFrame should be sorted. Default is 'ChiSquared_P_Value'.
                       Has to be either: Feature, ChiSquared_Statistic, ChiSquared_P_Value, Number_Groups, Number_Levels
    
    Returns:
    df_results_sorted (DataFrame): Sorted DataFrame containing correlation results with clustering data.
    
    Output:
    - Results DataFrame: Contains the feature, Chi-squared statistic, and Chi-squared p-value for each specified categorical variable.
    - The DataFrame is sorted by the specified 'sort_column'.
    
    Example:
    correlation_results = correlation_categorical_with_clustering(adata, proportion_df, sample_col='sampleID', 
                                                                 features=['Gender', 'Treatment'], sort_column='ChiSquared_P_Value')
    """
    allowed_sorter_columns = {"Feature", "ChiSquared_Statistic", "ChiSquared_P_Value", "Number_Samples", "Number_Groups", "Number_Levels", }
    if sort_column not in allowed_sorter_columns:
        raise KeyError("Your sort_column is not in the allowed list of values.")
    
    # Did we supply a feature or forgot it?
    if len(features) == 0:
        raise KeyError("Your feature set has length 0. Did you forget to set it?")
    
    # We check if the required columns are present. If not, we fail.
    required = {"sampleID", "Predicted_Labels"}
    missing = required - set(proportion_df.columns)
    if missing:
        raise KeyError(f"proportion_df is missing required columns: {missing}")
    
    # Checking if the features are present in adata.
    if isinstance(features, str):
        features = [features]
    
    features = list(features)
    required_features = {sample_col, *features}
    missing = required_features - set(adata.obs.columns)
    if missing:
        raise KeyError(f"adata.obs is missing required columns: {missing}")
    
    results_list = []
    proportion_df = proportion_df[["sampleID", "Predicted_Labels"]]
    for feature in features:
        clinical_data = adata.obs[[sample_col, feature]].rename(columns={sample_col: "sampleID"})
        merged_data = proportion_df.merge(clinical_data, on="sampleID", how="left")
        unique_merged_data = merged_data.dropna()
        unique_merged_data = unique_merged_data.drop_duplicates(subset="sampleID")
        
        # Detect and remove non-numeric values
        numeric_values = detect_numeric_values(unique_merged_data[feature])
        unique_merged_data = unique_merged_data[~unique_merged_data[feature].isin(numeric_values)].copy()
        
        # Convert 'Leiden' column to string
        unique_merged_data["Predicted_Labels"] = unique_merged_data["Predicted_Labels"].astype(str)
        
        # Drop unused categories.
        if isinstance(unique_merged_data[feature].dtype, pd.CategoricalDtype):
            unique_merged_data[feature] = unique_merged_data[feature].cat.remove_unused_categories()
        
        # Create a contingency table.
        contingency_table = pd.crosstab(unique_merged_data["Predicted_Labels"], unique_merged_data[feature])
        # We remove rows/columns that are always 0. 
        contingency_table = contingency_table.loc[contingency_table.sum(axis=1) > 0, contingency_table.sum(axis=0) > 0]
        
        # We get how many groups we have left. Since we need at least a 2x2 matrix.
        number_groups0 = contingency_table.shape[0]
        number_groups1 = contingency_table.shape[1]
        
        # A chi-squared test needs at least two clusters and two feature levels.
        if number_groups0 < 2 or number_groups1 < 2:
            results_list.append({
                "Feature": feature,
                "ChiSquared_Statistic": np.nan,
                "ChiSquared_P_Value": np.nan,
                "Number_Samples": unique_merged_data.shape[0],
                "Number_Groups": number_groups0,
                "Number_Levels": number_groups1,
            })
        else:
            chi2_stat, chi2_p_value, _, _ = chi2_contingency(contingency_table)
            results_list.append({
                "Feature": feature,
                "ChiSquared_Statistic": chi2_stat,
                "ChiSquared_P_Value": float(chi2_p_value),
                "Number_Samples": unique_merged_data.shape[0],
                "Number_Groups": number_groups0,
                "Number_Levels": number_groups1,
            })
    
    df_results = pd.DataFrame(results_list)
    # df_results = df_results[df_results["ChiSquared_P_Value"].astype(float) < 0.05]
    df_results_sorted = df_results.sort_values(by=sort_column)
    return df_results_sorted


def correlation_numeric_with_clustering(
    adata,
    proportion_df,
    sample_col="sampleID",
    features=[],
    sort_column="ANOVA_P_Value"):
    """
    Calculate the correlation of numeric variables with clustering results.
    
    Parameters:
    -- adata (AnnData): Input AnnData object containing clinical data and clustering results.
    -- proportion_df (DataFrame): DataFrame containing predicted cluster labels.
                                  This DataFrame must contain 'sampleID' and 'Predicted_Labels'.
    -- sample_col (str): Name of the column in the AnnData object that contains sample IDs. Default is 'sampleID'.
    -- features (list): List of numeric variables to be correlated with clustering results.
    -- sort_column (str): Column by which the results DataFrame should be sorted. Default is 'ANOVA_P_Value'.
                          Has to be either: Feature, ANOVA_F_Statistic, ANOVA_P_Value, Number_Samples, Number_Groups, Number_Sufficient_Groups
    
    Returns:
    -- df_results_sorted (DataFrame): Sorted DataFrame containing correlation results with clustering data.
    
    Output:
    - Results DataFrame: Contains the feature, ANOVA F-statistic, and ANOVA p-value for each specified numeric variable.
    - The DataFrame is sorted by the specified 'sort_column'.
    
    Example:
    correlation_results = correlation_numeric_with_clustering(adata, proportion_df, sample_col='sampleID',
                                                             features=['Age', 'BMI'], sort_column='ANOVA_P_Value')
    """
    allowed_sorter_columns = {"Feature", "ANOVA_F_Statistic", "ANOVA_P_Value", "Number_Samples", "Number_Groups", "Number_Sufficient_Groups"}
    if sort_column not in allowed_sorter_columns:
        raise KeyError("Your sort_column is not in the allowed list of values.")
    
    # Did we supply a feature or forgot it?
    if len(features) == 0:
        raise KeyError("Your feature set has length 0. Did you forget to set it?")
    
    # We check if the required columns are present. If not, we fail.
    required = {"sampleID", "Predicted_Labels"}
    missing = required - set(proportion_df.columns)
    if missing:
        raise KeyError(f"proportion_df is missing required columns: {missing}")
    
    # Checking if the features are present in adata.
    if isinstance(features, str):
        features = [features]
    
    features = list(features)
    required_features = {sample_col, *features}
    missing = required_features - set(adata.obs.columns)
    if missing:
        raise KeyError(f"adata.obs is missing required columns: {missing}")
    
    results_list = []
    proportion_df = proportion_df[["sampleID", "Predicted_Labels"]]
    for feature in features:
        clinical_data = adata.obs[[sample_col, feature]].rename(columns={sample_col: "sampleID"})
        
        merged_data = proportion_df.merge(clinical_data, on="sampleID", how="left")
        unique_merged_data = merged_data.dropna()
        unique_merged_data = unique_merged_data.drop_duplicates(subset="sampleID")
        
        # Detect and remove non-numeric values
        values_to_remove = detect_values_to_remove(unique_merged_data[feature])
        unique_merged_data = unique_merged_data[~unique_merged_data[feature].isin(set(values_to_remove))].copy()
        
        # Convert 'Leiden' column to string
        unique_merged_data["Predicted_Labels"] = unique_merged_data["Predicted_Labels"].astype(str)
        
        # Ensuring that the feature is actually numeric.
        unique_merged_data[feature] = pd.to_numeric(unique_merged_data[feature])
        # In case to_numeric has produced NAs, we remove them here too.
        unique_merged_data = unique_merged_data.dropna(subset=[feature])
        
        # Separate data into groups based on clusters
        groups = [unique_merged_data[unique_merged_data["Predicted_Labels"] == group][feature].values for group in unique_merged_data["Predicted_Labels"].unique()]
        
        # Checking if the number of samples is large enough for a test.
        sample_size_check = [observation for observation in groups if len(observation) >= 2]
        # If we have only 1 group, we cannot make a comparison.
        # If only have groups with 1 observation, we can also make now comparison.
        if len(groups) < 2 or len(sample_size_check) < 2:
            results_list.append({
                "Feature": feature,
                "ANOVA_F_Statistic": np.nan,
                "ANOVA_P_Value": np.nan,
                # "Kruskal_Wallis_H_Statistic": np.nan,
                # "Kruskal_Wallis_P_Value": np.nan,
                "Number_Samples": unique_merged_data.shape[0],
                "Number_Groups": len(groups),
                "Number_Sufficient_Groups": len(sample_size_check),
            })
        else:
            # ANOVA test
            anova_result = f_oneway(*groups)
            
            # Kruskal-Wallis H-test
            # kruskal_result = kruskal(*groups)
            
            results_list.append({
                "Feature": feature,
                "ANOVA_F_Statistic": anova_result.statistic,
                "ANOVA_P_Value": float(anova_result.pvalue),
                # "Kruskal_Wallis_H_Statistic": kruskal_result.statistic,
                # "Kruskal_Wallis_P_Value": kruskal_result.pvalue,
                "Number_Samples": unique_merged_data.shape[0],
                "Number_Groups": len(groups),
                "Number_Sufficient_Groups": len(sample_size_check),
            })
    
    df_results = pd.DataFrame(results_list)
    # df_results = df_results[df_results["ANOVA_P_Value"].astype(float) < 0.05]
    # df_results = df_results[df_results["Kruskal_Wallis_P_Value"].astype(float) < 0.05]
    df_results_sorted = df_results.sort_values(by=sort_column)
    return df_results_sorted



def clinical_variables_corr_sub_clusters(
    adata,
    sorter_order=None,
    size_fig=(12,12),
    col_cluster=False,
    row_cluster=False,
    cmap="Blues_r",
    yticklabels=False,
    xticklabels=False,
    sample_col="donor_id",
    feature="sex",
    figsize_legend=(2, 2),
    legend_font_size=8,
    proportion_df=None,
    save_figures=False,
    path_to_results="Results_PILOT/plots"):
    
    """
    Visualize and analyze the correlation between clinical variables and sub-clusters within an AnnData object.
    
    Parameters:
    adata (AnnData): Input AnnData object containing expression data and clinical information.
    sorter_order (list or None): Order in which sub-cluster groups should be displayed. If not provided, the default order is used.
    size_fig (tuple): Size of the clustermap figure. Default is (12, 12).
    col_cluster (bool): Whether to cluster columns (features). Default is False.
    row_cluster (bool): Whether to cluster rows (sub-cluster groups). Default is False.
    cmap (str): Colormap for the clustermap. Default is "Blues_r".
    yticklabels (bool): Whether to display y-axis tick labels. Default is False.
    xticklabels (bool): Whether to display x-axis tick labels. Default is False.
    sample_col (str): Name of the column in the AnnData object that contains sample IDs.
    feature (str): Name of the column in the AnnData object that contains the clinical variable of interest.
    figsize_legend (tuple): Size of the legend figure. Default is (2, 2).
    legend_font_size (int): Font size for the legend. Default is 8.
    proportion_df (DataFrame or None): DataFrame containing predicted labels for sub-cluster groups. If provided, it will be used to create the 'Leiden' column in the output clustermap.
    save_figures (bool): Whether to save clustermap and legend as PDF files. Default is False.
    
    Returns:
    None
    """
    EMD_df = pd.DataFrame(adata.uns["EMD"], columns=adata.uns["proportions"].keys())
    EMD_df["sampleID"] = adata.uns["proportions"].keys()
    # Convert the 'obs' slot into a DataFrame
    obs_df = pd.DataFrame(adata.obs)
    # Use drop_duplicates to get unique samples and their 'Sex' data
    obs_df = pd.DataFrame(adata.obs)
    unique_features = list(obs_df[[sample_col, feature]].drop_duplicates(subset=sample_col)[feature])
    EMD_df["group"] = unique_features
    EMD_df["Leiden"] = list(proportion_df["Predicted_Labels"])
    sorter=sorter_order
    EMD_df["Leiden"] = EMD_df.Leiden.astype("category")
    EMD_df["Leiden"] = EMD_df["Leiden"].cat.set_categories(sorter)
    EMD_df=EMD_df.sort_values(["Leiden"])
    obs = pd.DataFrame()
    obs["sampleID"] = EMD_df.sampleID.astype(str)
    obs["Lables"] = EMD_df.group.astype(str)
    obs["Leiden"] = EMD_df.Leiden.astype(str)
    df_genes = pd.DataFrame(index = EMD_df.columns[0:EMD_df.shape[0]])
    adata_clustering = anndata.AnnData(X = EMD_df[ EMD_df.columns[0:EMD_df.shape[0]]].values, var=df_genes, obs=obs)
    color_palette = sns.color_palette("husl", len(EMD_df["group"].unique()))
    # Create a dictionary to map unique values to colors
    lut = {value: color for value, color in zip(EMD_df["group"].unique(), color_palette)}
    # Map colors to the 'group' column
    row_colors = EMD_df["group"].map(lut)
    
    handles = [Patch(facecolor=lut[name]) for name in lut]
    
    legend_fig = plt.figure(figsize=figsize_legend)  # Adjust the figure size as needed
    legend_font_size = legend_font_size  # Adjust the font size as needed
    
    # Adjust the font size for the legend
    plt.legend(handles, lut, title="Groups", loc="best", fontsize=legend_font_size)  # Adjust the fontsize here
    
    # Remove unnecessary axes
    plt.axis("off")
    plt.gca().xaxis.set_major_locator(plt.NullLocator())
    plt.gca().yaxis.set_major_locator(plt.NullLocator())
    # Save the legend as a separate PDF
    if save_figures:
        os.makedirs(path_to_results, exist_ok=True)
        with PdfPages(f"{path_to_results}/legend_{feature}.pdf") as pdf:
            pdf.savefig(legend_fig)
    
    clustermap=sns.clustermap(EMD_df[adata_clustering.obs.sampleID],figsize=size_fig,col_cluster=col_cluster, row_cluster=row_cluster,cmap=cmap, yticklabels=yticklabels, xticklabels=xticklabels,tree_kws=dict(linewidths=2),row_colors=row_colors)
    if save_figures:
        clustermap.savefig(f"{path_to_results}/heatmap_{feature}.pdf")


def Precomputed_distance(adata,distances,cost_df,features_matrix,emb_matrix='X_PCA',
clusters_col='cell_types',sample_col='sampleID',status='status'):
    """
    Store the Precomputed distance among samples in the object.

    Parameters
    ----------
    adata : AnnData
        Loaded AnnData object containing the data.
    distances : numpy.ndarray 
            Precomputed_distances between samples. Please make sure your distances order of samples is match with the order of your samples in the Adata.
    cost_df  : Dataframe
            Cost matrix for your OT.  
    proportions: numpy.ndarray 
            Proportion matrix.        
    emb_matrix : numpy.ndarray
        PCA representation of data (variable).
    clusters_col : str
        Column name in the observation level of 'adata' that represents cell types or clustering.
    sample_col : str
        Column name in the observation level of 'adata' that represents samples or patients.
    status : str
        Column name in the observation level of 'adata' that represents status or disease, e.g., control/case.
    Returns
    -------
    None
      stores the distance among samples in the adata object.
    """

    if data_type=='scRNA':
        data,annot=extract_data_anno_scRNA_from_h5ad(adata,emb_matrix=emb_matrix,
clusters_col=clusters_col,sample_col=sample_col,status=status)
    else:
         data,annot=extract_data_anno_pathomics_from_h5ad(adata,var_names=list(adata.var_names),clusters_col=clusters_col,sample_col=sample_col,status=status)
           
    adata.uns['data'] =data
    adata.uns['annot'] =annot
    adata.uns['proportions'] = features_matrix
    adata.uns['cost'] = cost_df
    adata.uns['EMD'] =distances
    adata.uns['real_labels']=return_real_labels(annot)
      




def feature_importance(adata,
                    feature_matrix,
                    feature_names,
                    width = 20,
                    height = 35,
                    xlim = 5,
                    p_val = 1,
                    plot_cell = True,
                    point_size = 100,
                    color_back = 'white',
                    fontsize = 20,
                    alpha = 1,
                    cmap_proportions = 'viridis',
                    cmap_heatmap = 'Blues',
                    save_as_pdf = True,
                    figsize = (12, 12),
                    col_cluster = True,
                    row_cluster = False, path='Results_PILOT/plots/'):
    """
    Order cells based on estimated time and visualize feature importance.

    Parameters
    ----------
    adata : AnnData
        Annotated data matrix containing necessary data.
    feature_matrix : str
        name of the pd.DataFrame in the anndata uns slot containing the features to be analysed. Should be a dataframe of features x samples
    feature_names : str
        name of the list in the anndata uns slot containing the names of the features to be analysed (should correspond to feature_matrix)
    width : int, optional
        Width of the plot, by default 40.
    height : int, optional
        Height of the plot, by default 35.
    xlim : int, optional
        Limit for x-axis in the plot, by default 5.
    p_val : float, optional
        P-value for filtering the fitting models, by default 0.05.
    plot_cell : bool, optional
        Whether to plot the cell type importance, by default True.
    point_size : int, optional
        Size of points in the plot, by default 100.
    color_back : str, optional
        Background color of the plot, by default 'white'.
    fontsize : int, optional
        Font size for labels and annotations, by default 20.
    alpha : float, optional
        Transparency level for plotting, by default 1.
    cmap_proportions : str, optional
        Colormap for plotting proportions over time, by default 'viridis'.
    cmap_heatmap : str, optional
        Colormap for plotting heatmap, by default 'Blues_r'.
    save_as_pdf : bool, optional
        Whether to save the plot as PDF, by default False.
    figsize : tuple, optional
        Figure size of the heatmap (width, height) in inches, by default (12, 12).
    col_cluster : bool, optional
        Whether to cluster columns in the heatmap, by default True.
    row_cluster : bool, optional
        Whether to cluster rows in the heatmap, by default False.

    path : str, optional
        The path to save the results and plots.

    Returns
    -------
    None
        Visualizes and saves the cell type importance plot.
     """

   
    if not os.path.exists(path):
        os.makedirs(path)
    real_labels = adata.uns['real_labels']
    pseudotime = adata.uns['pseudotime']
    annot = adata.uns['annot']
    bins = adata.uns[feature_matrix]
    embedding_diff = adata.uns['embedding']
    cell_types_propo = bins
    patients_id = bins.keys()
    cell_types =adata.uns[feature_names]
    emd = embedding_diff
    labels = real_labels
    emd_dataframe = pd.DataFrame({'sampleID': list(patients_id),
                                  'pseudotime': pseudotime,
                                  'lables': list(labels)}, dtype = object)
    emd_dataframe_sort = emd_dataframe.sort_values('pseudotime', ascending = True) 
    emd_dataframe_sort['pseudotime'] = np.arange(1, len(emd_dataframe) + 1, 1).tolist()
    pathies_cell_proportions = pd.DataFrame.from_dict(bins).T
    pathies_cell_proportions.columns = cell_types
    
    
    pathies_cell_proportions.index.name = 'sampleID'

    ### got error slice(None, None, None)
    # df_join = pd.merge(emd_dataframe_sort['sampleID'], pathies_cell_proportions,
    #                    how='inner', on = 'sampleID')
    df_join = pathies_cell_proportions.loc[emd_dataframe_sort['sampleID']] ## same fix as before
    #df_join = df_join.set_index('sampleID')
    # Normalizing the proportions for heat map
    normalized_df = (df_join - df_join.min()) / (df_join.max() - df_join.min())
 
    #Saving Heat map based on sorte pseuduscores of the Trajectory 
    
    #heatmaps_df(normalized_df[cell_types], row_cluster=row_cluster,
     #           col_cluster = col_cluster, cmap = cmap_heatmap, figsize = figsize) 
    #Building a model based on Regression and pseuduscores 
    pathies_cell_proportions['Time_score'] = list(emd_dataframe['pseudotime'])
    pathies_cell_proportions = pathies_cell_proportions.sort_values('Time_score', ascending = True)
    pathies_cell_proportions['Time_score'] = np.arange(1, len(emd_dataframe) + 1, 1).tolist()
    pathies_cell_proportions = pathies_cell_proportions.reset_index()
    RNA_data = pd.DataFrame()
    RNA_data['label'] = pathies_cell_proportions['Time_score']
    RNA_target = np.transpose(pathies_cell_proportions.iloc[:, 1:len(adata.uns['coloc_names']) + 1])
    min_target = min(RNA_data['label'])
    max_target = max(RNA_data['label'])
    #sorted_best = fit_best_model_cell_types(RNA_target, RNA_data,min_target=min_target, max_target=max_target)
    
    
    sorted_best = fit_best_model(RNA_target, RNA_data, model_type = 'LinearRegression',
                                 max_iter_huber = 1, epsilon_huber = 1,
                                 pval_thr = p_val, modify_r2 = False)
    
    if save_as_pdf:
        suffix = 'Features_Report.pdf'
    else:
        suffix = 'Features_Report.png'
    
    if plot_cell:
    
        with plt.rc_context():
                plot_best_matches_cell_types(RNA_target, RNA_data,pathies_cell_proportions,
                                             sorted_best, "Cell Proportion", 
                                             min_target = min_target,
                                             max_target = max_target,
                                             num = len(sorted_best.keys()),
                                             width = width,
                                             height = height,
                                             xlim = xlim,
                                             point_size = point_size,
                                             color_back = color_back,
                                             fontsize = fontsize,
                                             alpha = alpha,
                                             cmap = cmap_proportions)
                plt.savefig(path + "/" + suffix)
    
    
    cellnames = list(sorted_best.keys())
    #return orders of samples based on the trejctory and selected cell-types
    
    
    if not os.path.exists(path + '/Features_Report'):
        os.makedirs(path + '/Features_Report')
  
    
    save_data(sorted_best, 
              ['Cell name', 'Expression pattern', 'Slope', 'Fitted function',
               'Intercept', 'Treat', 'Treat2', 'adjusted P-value', 'R-squared',
               'mod_rsquared_adj'], path + '/Cell_type_Report/', 'Cells_Importance',
              p_val = p_val, pro = None)
    
    
    
    adata.uns[feature_matrix+'_names'] = cellnames
    adata.uns[feature_matrix+'_orders'] = pathies_cell_proportions[['sampleID', 'Time_score']]


