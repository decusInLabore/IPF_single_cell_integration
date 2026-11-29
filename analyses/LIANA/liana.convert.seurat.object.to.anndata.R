## Run reference dataset
adata = li.testing.datasets.kang_2018()

sample_key = 'sample'
condition_key = 'condition'
groupby = 'cell_abbr'

sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)
# log1p normalize the data
sc.pp.normalize_total(adata)
sc.pp.log1p(adata)

li.mt.rank_aggregate.by_sample(
  adata,
  groupby=groupby,
  sample_key=sample_key, # sample key by which we which to loop
  expr_prop = 0.1,
  use_raw=False,
  n_perms=100, # reduce permutations for speed
  return_all_lrs=False, # we don't return all LR values to utilize MOFA's flexible views
  verbose=True, # use 'full' to show all information
)

adata.uns["liana_res"].sort_values("magnitude_rank").head()

adata.obs["condition"].cat.categories

mdata = li.multi.lrs_to_views(adata,
                              score_key='magnitude_rank',
                              obs_keys=['condition', 'patient'], # add those to mdata.obs
                              lr_prop = 0.3, # minimum required proportion of samples to keep an LR
                              lrs_per_sample = 20, # minimum number of interactions to keep a sample in a specific view
                              lrs_per_view = 20, # minimum number of interactions to keep a view
                              samples_per_view = 10, # minimum number of samples to keep a view
                              min_variance = 0, # minimum variance to keep an interaction
                              lr_fill = 0, # fill missing LR values across samples with this
                              verbose=True
)



mdata = li.multi.lrs_to_views(adata,
                              score_key='magnitude_rank',
                              obs_keys=['patient', 'condition'], # add those to mdata.obs
                              lr_prop = 0.3, # minimum required proportion of samples to keep an LR
                              lrs_per_sample = 20, # minimum number of interactions to keep a sample in a specific view
                              lrs_per_view = 20, # minimum number of interactions to keep a view
                              samples_per_view = 10, # minimum number of samples to keep a view
                              min_variance = 0, # minimum variance to keep an interaction
                              lr_fill = 0, # fill missing LR values across samples with this
                              verbose=True
)

########################
## Start workflow
# module purge
# ml Singularity/3.11.3
# singularity shell --bind  /nemo:/nemo,/camp:/camp /nemo/stp/babs/working/boeings/singularity_images/r431.ubuntu.22.04.sif;

## Switch to LIANA folder and start R
# R

## Convert SeuratV5 object to anndata
if (!file.exists("renv.lock")){
  renv::init(
  bare = TRUE,
  bioconductor = TRUE,
  prompt = FALSE
  )
} else {
  renv::restore(prompt = FALSE)
}

library(Seurat)

FN <- "../../../../workdir/temp/temp.workspace.RData"
if (file.exists(FN)){
load(FN)
} else {
 pos <- grep("biologic.Robj", list.files("../../../../data/biologic_active_object/"))
if (length(pos) ==1){
   source("load.biologic.robj.R")
}
}

SeuratFN <- paste0(Obio@parameterList$localWorkDir, list.files(Obio@parameterList$localWorkDir)[grep(".Seurat.Robj", list.files(Obio@parameterList$localWorkDir))])
 if (file.exists(SeuratFN)){
   load(SeuratFN)
 }



Seurat::DefaultAssay(OsC) <- "RNA"

#Necessary to remove dim redicutions
#OsCsub <- Seurat::DietSeurat(OsC)

OsCsub <- DietSeurat(
  OsC,
  counts = TRUE, # so, raw counts save to adata.layers['counts']
  data = TRUE, # so, log1p counts save to adata.X when scale.data = False, else adata.layers['data']
  scale.data = FALSE, # if only scaled highly variable gene, the export to h5ad would fail. set to false
  features = rownames(OsC), # export all genes, not just top highly variable genes
  assays = "RNA",
  dimreducs = c("pca","umap"),
  graphs = c("RNA_nn", "RNA_snn"), # to RNA_nn -> distances, RNA_snn -> connectivities
  misc = TRUE
)

sce <- Seurat::as.SingleCellExperiment(OsCsub, assay = "RNA")

#unlink("../../../../data/MYC.h5ad")

# Option A
outfile <- paste0("../../../../data/",Obio@parameterList$project_id,".h5ad")
sceasy::convertFormat(
  sce, 
  from = "sce",
  to = "anndata",
  outFile = outfile
)

# Option B - takes longer but might be more accurate
# zellkonverter::writeH5AD(sce, "../../../../data/MYC.h5ad", X_name = 'counts')


## On in python
python3

import scanpy as sc
import plotnine as p9

import liana as li
import cell2cell as c2c
import decoupler as dc # needed for pathway analysis

import warnings

from collections import defaultdict

import anndata as an


## test data
adata = li.testing.datasets.kang_2018()

adata

adata.obs.head()

adata.obs["cell_type"].cat.categories

sample_key = 'sample'
condition_key = 'condition'
groupby = 'clusterName'

sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)
# log1p normalize the data
sc.pp.normalize_total(adata)
sc.pp.log1p(adata)

## end test data

## begin custom data


## Seurat to scanpy conversion
#https://www.biostars.org/p/9563166/


OsC =  sc.read_h5ad("../../../../data/il33myc.h5ad")

OsC.obs.head()

OsC.obs["clusterName"].cat.categories

## List columns
OsC.obs.columns.tolist()


sample_key = 'sampleName'
condition_key = 'meta_Treatment'
groupby = 'clusterName'

sc.pp.filter_cells(OsC, min_genes=200)
sc.pp.filter_genes(OsC, min_cells=3)
#log1p normalize the data
sc.pp.normalize_total(OsC)
sc.pp.log1p(OsC)


## List Liana methods
li.mt.show_methods()

## Show Liana resources
li.resource.show_resources()

# By default, liana uses the consensus resource, which is composed by multiple expert-curated ligand-receptor resources, including CellPhoneDB, CellChat, ICELLNET, connectomeDB2020, and CellTalkDB.

li.mt.rank_aggregate.by_sample(
  OsC,
  groupby=groupby,
  resource_name = "mouseconsensus",
  #resource_name = "consensus", # for human
  sample_key="sampleName", # sample key by which we which to loop
  #expr_prop = 0.1,
  use_raw=False,
  verbose=True, # use 'full' to show all verbose information
  n_perms=1000, # reduce permutations for speed
  return_all_lrs=False, # return all LR values
)


OsC.uns["liana_res"].sort_values("magnitude_rank").head()
## Show all columns
OsC.uns["liana_res"].columns.tolist()

tensor = li.multi.to_tensor_c2c(OsC,
                                sample_key=sample_key,
                                score_key='magnitude_rank', # can be any score from liana
                                how='outer_cells' # how to join the samples
)


tensor.tensor.shape


context_dict = OsC.obs[[sample_key, condition_key]].drop_duplicates()
context_dict = dict(zip(context_dict[sample_key], context_dict[condition_key]))
context_dict = defaultdict(lambda: 'Unknown', context_dict)

tensor_meta = c2c.tensor.generate_tensor_metadata(interaction_tensor=tensor,
                                                  metadata_dicts=[context_dict, None, None, None],
                                                  fill_with_order_elements=True
)

tensor = c2c.analysis.run_tensor_cell2cell_pipeline(tensor,
                                                    tensor_meta,
                                                    copy_tensor=True, # Whether to output a new tensor or modifying the original
                                                    #rank=6 , # Number of factors to perform the factorization. If None, it is automatically determined by an elbow analysis. Here, it was precomuputed.
                                                    #rank=8, # Determined in elbow run for Myc experiment
                                                    tf_optimization='regular', # To define how robust we want the analysis to be.
                                                    random_state=0, # Random seed for reproducibility
                                                    device='cpu', # Device to use. If using GPU and PyTorch, use 'cuda'. For CPU use 'cpu'
                                                    elbow_metric='error', # Metric to use in the elbow analysis.
                                                    smooth_elbow=False, # Whether smoothing the metric of the elbow analysis.
                                                    upper_rank=20, # Max number of factors to try in the elbow analysis
                                                    tf_init='random', # Initialization method of the tensor factorization
                                                    tf_svd='numpy_svd', # Type of SVD to use if the initialization is 'svd'
                                                    cmaps=None, # Color palettes to use in color each of the dimensions. Must be a list of palettes.
                                                    sample_col='Element', # Columns containing the elements in the tensor metadata
                                                    group_col='Category', # Columns containing the major groups in the tensor metadata
                                                    output_folder = "../../../../html_local/report_figures",
                                                    output_fig=True, # Whether to output the figures. If False, figures won't be saved a files if a folder was passed in output_folder.
)

factors = tensor.factors

factors_plot, axes = c2c.plotting.tensor_factors_plot(interaction_tensor=tensor,
                                                 metadata = tensor_meta, # This is the metadata for each dimension
                                                 sample_col='Element',
                                                 group_col='Category',
                                                 meta_cmaps = ['viridis', 'Dark2_r', 'tab20', 'tab20'],
                                                 fontsize=10, # Font size of the figures generated
)
factors_plot.savefig("../../../../html_local/report_figures/factors.plot.pdf")



# Get context 
factors = tensor.factors
factors['Contexts']

## Get top interactions
lr_loadings = factors['Ligand-Receptor Pairs']
lr_loadings.sort_values("Factor 2", ascending=False).head(10)

## Aditional
#dict_keys(['Contexts', 'Ligand-Receptor Pairs', 'Sender Cells', 'Receiver Cells'])
lr_loadings = factors['Sender Cells']
lr_loadings.sort_values("Factor 2", ascending=False).head(10)
lr_loadings = factors['Receiver Cells']
lr_loadings.sort_values("Factor 2", ascending=False).head(10)

net = dc.get_progeny(organism='mus_musculus', top=5000)
lr_pairs = li.resource.select_resource('mouseconsensus')

lr_progeny = li.rs.generate_lr_geneset(lr_pairs, net, lr_sep="^")
lr_progeny.head()

estimate, pvals = dc.run_mlm(lr_loadings.transpose(), lr_progeny, source="source", target="interaction", use_raw=False)
estimate.head()

#For this toy data, we need to set min_n to 0 (otherwise it is better to keep at 5):
acts, norm_acts, pvals = dc.run_gsea(lr_loadings.transpose(), lr_progeny,  source = "source", target="interaction",  min_n=0, times=100)
acts.head()

import decoupler as dc


#
# sc.pl.matrixplot(acts, var_names=acts.var_names, groupby='louvain', dendrogram=True, standard_scale='var',
#                  colorbar_title='Z-scaled scores', cmap='RdBu_r')
# 
# # Only needed for visualization:
# import matplotlib.pyplot as plt
# import seaborn as sns
# 
# fig, axes = plt.subplots(1,3, figsize=(9,3), tight_layout=True, sharey=True)
# 
# axes[0].set_title('acts')
# sns.heatmap(acts, cmap='coolwarm', vmin=-1, vmax=1, ax=axes[0])
# axes[1].set_title('norm_acts')
# sns.heatmap(norm_acts, cmap='coolwarm', vmin=-1, vmax=1, ax=axes[1])
# axes[2].set_title('pvals')
# sns.heatmap(pvals, cmap='viridis_r', ax=axes[2], vmax=1)
# 
# plt.show()


dc.plot_barplot(estimate, 'Factor 1', vertical=True, cmap='coolwarm', vmin=-7, vmax=7, save = "../../../../html_local/report_figures/Factor1.pdf")
dc.plot_barplot(estimate, 'Factor 2', vertical=True, cmap='coolwarm', vmin=-7, vmax=7, save = "../../../../html_local/report_figures/Factor2.pdf")
dc.plot_barplot(estimate, 'Factor 3', vertical=True, cmap='coolwarm', vmin=-7, vmax=7, save = "../../../../html_local/report_figures/Factor3.pdf")
dc.plot_barplot(estimate, 'Factor 4', vertical=True, cmap='coolwarm', vmin=-7, vmax=7, save = "../../../../html_local/report_figures/Factor4.pdf")
dc.plot_barplot(estimate, 'Factor 5', vertical=True, cmap='coolwarm', vmin=-7, vmax=7, save = "../../../../html_local/report_figures/Factor5.pdf")
dc.plot_barplot(estimate, 'Factor 6', vertical=True, cmap='coolwarm', vmin=-7, vmax=7, save = "../../../../html_local/report_figures/Factor6.pdf")
dc.plot_barplot(estimate, 'Factor 7', vertical=True, cmap='coolwarm', vmin=-7, vmax=7, save = "../../../../html_local/report_figures/Factor7.pdf")
dc.plot_barplot(estimate, 'Factor 8', vertical=True, cmap='coolwarm', vmin=-7, vmax=7, save = "../../../../html_local/report_figures/Factor8.pdf")




li.pl.dotplot(adata = adata,
              colour='lr_means',
              size='cellphone_pvals',
              inverse_size=True, # we inverse sign since we want small p-values to have large sizes
              source_labels=['CD34+', 'CD56+ NK', 'CD14+ Monocyte'],
              target_labels=['CD34+', 'CD56+ NK'],
              figure_size=(8, 7),
              # finally, since cpdbv2 suggests using a filter to FPs
              # we filter the pvals column to <= 0.05
              filter_fun=lambda x: x['cellphone_pvals'] <= 0.05,
              uns_key='cpdb_res' # uns_key to use, default is 'liana_res'
)

## See all column names
print(OsC.uns["liana_res"].columns.tolist())
OsC.uns["liana_res"]['source'].unique()
OsC.uns["liana_res"].shape

## Remove nas from lr_logfc





OsC.uns["liana_res"].sort_values("magnitude_rank").to_csv("../../../../workdir/liana.res.csv", index = False)


OsC_sample_store = OsC

'AT1', 'AT2Club', 'AdT', 'AlvCapEndo', 'AlvMacro', 'B', 'BasMast',
'CycMacsG2M', 'CycMacsS', 'CyclingCells', 'Endo', 'Ery', 'Fibro',
'FibroSubset', 'InnLymph', 'LIEGEndo', 'LymCapActVendo', 'Lymph',
'Mega', 'Mono', 'MuCillEpi', 'Neutro', 'Nklike', 'Peri', 'SMF',
'SubEpi', 'TRM', 'cDC1cDC2', 'cDC3', 'dAT1'



fig = li.pl.dotplot_by_sample(OsC, sample_key=sample_key,
                        colour="magnitude_rank", size="specificity_rank",
                        source_labels=['Mono', 'BasMast', 'Nklike'],
                        target_labels=['AlvCapEndo', 'Endo', 'LymCapActVendo'],
                        ligand_complex=['Tgfb1'],
                        inverse_colour=True,
                        inverse_size=True,
                        receptor_complex=['Acvrl1', 'Cav1', 'Eng', 'Cxcr4', 'Itgb1'],
                        figure_size=(12, 8),
                        size_range=(0.5, 5),
) + p9.theme(strip_text=p9.element_text(size=10, colour="black", angle=90))

fig.save("../../../../html_local/report_figures/dotplot.by.sample.pdf", dpi=300)



#OsC.uns['sample'] = OsC.uns['sampleName']
#OsC.obs['patient'] = OsC.obs['sampleName']
#OsC.obs['condition'] = OsC.obs['meta_Timepoint']

OsC.uns["liana_res"].shape

##  Try to fix run error
OsC.uns["liana_res"] = OsC.uns["liana_res"][OsC.uns["liana_res"]['specificity_rank'].notna()]
OsC.uns["liana_res"] = OsC.uns["liana_res"][OsC.uns["liana_res"]['magnitude_rank'].notna()]

## Filter on magnitude rank
#OsC.uns["liana_res"] = OsC.uns["liana_res"][OsC.uns["liana_res"]['magnitude_rank'] < 0.05]
#OsC.uns["liana_res"] = OsC.uns["liana_res"][OsC.uns["liana_res"]['specificity_rank'] < 0.05]
#OsC.uns["liana_res"].shape

liana_res = OsC.uns["liana_res"]

mdata = li.multi.lrs_to_views(OsC,
                              score_key='specificity_rank',
                              obs_keys=['sampleName'], # add those to mdata.obs
                              lr_prop = 0.3, # minimum required proportion of samples to keep an LR
                              lrs_per_sample = 20, # minimum number of interactions to keep a sample in a specific view
                              lrs_per_view = 20, # minimum number of interactions to keep a view
                              samples_per_view = 10, # minimum number of samples to keep a view
                              min_variance = 0, # minimum variance to keep an interaction
                              lr_fill = 0, # fill missing LR values across samples with this
                              verbose=True
)




reticulate::virtualenv_install(envname = "./venv", "scanpy")

ad <- import("anndata", convert = FALSE)

renv::install("cellgeni/sceasy")
library(sceasy)
library(reticulate)
#use_condaenv('EnvironmentName')
loompy <- reticulate::import('loompy')




reticulate::virtualenv_install("./venv", "matplotlib")


reticulate::virtualenv_install("./venv", "decoupler")

pip install "decoupler>=0.1.4"
pip install mofax
pip install muon
pip install omnipath


renv::install("mojaveazure/seurat-disk")
library(SeuratDisk)


SeuratDisk::SaveH5Seurat(OsC, filename = "../../../../data/PBMCstim.h5Seurat")
SeuratDisk::Convert(from = OsC, filename = "../../../../data/PBMCstim.h5ad", to = "anndata")
SeuratDisk::Convert("../../../../data/PBMCstim.h5Seurat", dest = "h5ad")

## convert seurat to sce h.sce <- Seurat::as.SingleCellExperiment(OsC)
renv::install("theislab/zellkonverter")
h.sce <- Seurat::as.SingleCellExperiment(OsC)

reticulate::virtualenv_install("./venv", "anndata")

renv::install("bioc::basilisk")

if (requireNamespace("scRNAseq", quietly = TRUE)) {
  library(basilisk)
  library(scRNAseq)
  seger <- SegerstolpePancreasData()
  
  source .venv/bin/activate
  ./venv/bin/python
  
  # These functions are designed to be run inside
  # a specified Python environment
  roundtrip <- basiliskRun(fun = function(sce) {
    # Convert SCE to AnnData:
    adata <- zellkonverter::SCE2AnnData(sce)
    
    # Maybe do some work in Python on 'adata':
    # BLAH BLAH BLAH
    
    # Convert back to an SCE:
    zellkonverter::AnnData2SCE(adata)
  }, env = zellkonverterAnnDataEnv, sce = h.sce)
}

library(basilisk)
library(zellkonverter)
basiliskStart(zellkonverterEnv) # give it a nice name.

ad <- SCE2AnnData(sce)

adata <- zellkonverter::SCE2AnnData(h.sce)

"cellgeni/sceasy"

sceasy::convertFormat(OsC, from="seurat", to="anndata",
                      outFile='../../../../data/PBMCstim.h5a')
