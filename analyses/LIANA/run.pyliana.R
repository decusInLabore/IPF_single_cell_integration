####################################################################################
## Start workflow
# module purge
# ml Singularity/3.11.3
# singularity shell --bind  /nemo:/nemo,/camp:/camp /nemo/stp/babs/working/boeings/singularity_images/r431.ubuntu.22.04.sif;
# The container recipe can be found here: https://github.com/decusInLabore/singularityInstance/blob/main/definition_files/r431.ubuntu.22.04.def

####################################################################################
## Optional step 1: Transform Seurat object into anndata, if required
## Switch to LIANA folder and start R (here version 4.3.1)
# R


####################################################################################
## This block is optional and specific to Stefan's setup. If you want to load your
## Seurat object in an alternative way, just continue below
## If available, restore renv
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

##
####################################################

## At this stage you should have a Seurat object with the name OsC loaded.
## If your Seurat object has a different name, just rename it.

#Necessary to remove dim redicutions
#OsCsub <- Seurat::DietSeurat(OsC)

## This is necessary to make the Seurat > anndata conversion work
OsCsub <- DietSeurat(
  OsC,
  counts = TRUE, # so, raw counts save to adata.layers['counts']
  data = TRUE, # so, log1p counts save to adata.X when scale.data = False, else adata.layers['data']
  scale.data = FALSE, # if only scaled highly variable gene, the export to h5ad would fail. set to false
  features = rownames(OsC), # export all genes, not just top highly variable genes
  assays = "RNA",
  dimreducs = c("pca","umap"),  ## Select dimensionality redicutions - you might have to adjust this to your dim reduction names
  graphs = c("RNA_nn", "RNA_snn"), # to RNA_nn -> distances, RNA_snn -> connectivities
  misc = TRUE
)

## Create a single cell object as intermediate (necessary for the conversion to work seamlessly)
sce <- Seurat::as.SingleCellExperiment(OsCsub, assay = "RNA")

##
# Option A (works better) for anndata object creation
outfile <- paste0("../../../../data/",Obio@parameterList$project_id,".h5ad")
sceasy::convertFormat(
  sce, 
  from = "sce",
  to = "anndata",
  outFile = outfile
)

# Option B - takes longer but might be more accurate - Theis lab
# zellkonverter::writeH5AD(sce, "../../../../data/MYC.h5ad", X_name = 'counts')

## Done creating h5ad file
########################################################

#########################################################
## Optional create anndata object from genesxcells

## Done
##################################################


########################################################
## Part 2: Run tensor decomposition
## run in python
# python3

import scanpy as sc
import plotnine as p9

import liana as li
import cell2cell as c2c
import decoupler as dc # needed for pathway analysis

import warnings

from collections import defaultdict

import anndata as an

## This file can be found on zenodo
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
# Resource_name = mouseconsensus needed to be added
OsC.obs['sampleName'].unique()
OsC.obs['meta_Treatment'].unique()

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

tensor = li.multi.to_tensor_c2c(
  OsC,
  sample_key=sample_key,
  score_key='magnitude_rank', # can be any score from liana
  how='outer_cells' # how to join the samples
)


tensor.tensor.shape


context_dict = OsC.obs[[sample_key, condition_key]].drop_duplicates()
context_dict = dict(zip(context_dict[sample_key], context_dict[condition_key]))
context_dict = defaultdict(lambda: 'Unknown', context_dict)

import cell2cell as c2c
tensor_meta = c2c.tensor.generate_tensor_metadata(interaction_tensor=tensor,
                                                  metadata_dicts=[context_dict, None, None, None],
                                                  fill_with_order_elements=True
)

tensor = c2c.analysis.run_tensor_cell2cell_pipeline(
  tensor,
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


## Done with Tensor decomposition
###################################################

###################################################
## Run MOFA

# module purge
# ml Singularity/3.11.3
# singularity shell --bind  /nemo:/nemo,/camp:/camp /nemo/stp/babs/working/boeings/singularity_images/r431.ubuntu.22.04.sif;

## Switch to LIANA folder and start R
# R

#pip install decoupler
#pip install mofax
#pip install muon
#pip install omnipath

import os
import numpy as np
import pandas as pd

import scanpy as sc

import plotnine as p9

import liana as li

# load muon and mofax
import muon as mu
import mofax as mofa

import decoupler as dc

from matplotlib import pyplot as plt

sample_key = 'sampleName'
condition_key = 'meta_Treatment'
groupby = 'clusterName'

OsC =  sc.read_h5ad("../../../../data/il33myc.h5ad")

adata = OsC
sample_key = 'sampleName'
condition_key = 'meta_Treatment'
groupby = 'clusterName'

# filter cells and genes
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)

# Store the counts to use them later
adata.layers["counts"] = adata.X.copy()

# Normalize and find marker genes per cell type
# We will use those to remove potential noise from the data
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
sc.tl.rank_genes_groups(adata, groupby=groupby)

# Show pre-computed UMAP
sc.pl.umap(
  adata,
  color=[condition_key, sample_key, 'clusterName', groupby],
  frameon=False,
  ncols=2,
  show=False
 )


fn = "../../../../html_local/report_figures/mofa.test.1.umap.pdf"
plt.savefig(fn, bbox_inches="tight")


## Needed to add mouseconsensus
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

## Save adata object
# adata.write('../../../../data/temp.liana.adata.h5ad')
## Load temp adata object
# adata =  sc.read_h5ad("../../../../data/temp.liana.adata.h5ad")

adata.uns["liana_res"].sort_values("magnitude_rank").head()

adata.uns["liana_res"]['source'].unique()

(li.pl.dotplot_by_sample(adata, sample_key=sample_key,
colour="magnitude_rank", size="specificity_rank",
source_labels=[ 'AlvCapEndoI', 'Nklike', 'Mega'],
target_labels=[ 'LymCapEndo', 'DendrI', 'BasMast'],
ligand_complex=["S100a9"],
inverse_colour=True,
inverse_size=True,
receptor_complex=["Cd36"],
figure_size=(12, 8),
size_range=(0.5, 5)
) +
# rotate facet labels
p9.theme(
  strip_text=p9.element_text(
    size=10,
    colour="black",
    angle=90
))
)



## Dissect into views
mdata = li.multi.lrs_to_views(
  adata,
  score_key='magnitude_rank',
  sample_key=sample_key,
  obs_keys=[condition_key],
  # add those to mdata.obs
  lr_prop = 0.3,
  # minimum required proportion of samples to keep an LR
  lrs_per_sample = 20,
  # minimum number of interactions to keep a sample in a specific view
  lrs_per_view = 20,
  # minimum number of interactions to keep a view
  samples_per_view = 3,
  # minimum number of samples to keep a view
  min_variance = 0,
  # minimum variance to keep an interaction
  lr_fill = 0,
  # fill missing LR values across samples with this
  verbose=True
)

# Why n_factors = 4? Perhaps an elbow plot tool would be helpful here
mu.tl.mofa(mdata,
use_obs='union',
convergence_mode='medium',
outfile='../../../../data/models/mofatalk.h5ad',
n_factors=8
)

# obtain factor scores
factor_scores = li.ut.get_factor_scores(
  mdata, obsm_key='X_mofa', obs_keys=[condition_key]
)

factor_scores.head()

# we use a paired t-test as the samples are paired
from scipy.stats import ttest_rel

group1 = factor_scores[factor_scores[condition_key]=='Ctrl']
group2 = factor_scores[factor_scores[condition_key]=='Il33']

# get all columns that contain factor & loop
factors = [col for col in factor_scores.columns if 'Factor' in col]
for factor in factors:
  print(ttest_rel(group1[factor], group2[factor]))

## Better result evaluation needed here

# scatterplot
(p9.ggplot(factor_scores) +
p9.aes(x=condition_key, colour=condition_key, y='Factor1') +
p9.geom_violin() +
p9.geom_jitter(size=4, width=0.2) +
p9.theme_bw(base_size=16) +
p9.theme(figure_size=(5, 4)) +
p9.scale_colour_manual(values=['#1f77b4', '#c20019']) +
p9.labs(x=condition_key, y='Factor 1')
)

variable_loadings =  li.ut.get_variable_loadings(mdata,
varm_key='LFs',
view_sep=':',
pair_sep="&",
variable_sep="^") # get loadings for factor 1
variable_loadings.head()

# here we will just assign the size of the dots, but this can be replace by any other statistic
variable_loadings['size'] = 4.5

my_plot = li.pl.dotplot(liana_res = variable_loadings,
size='size',
colour='Factor1',
orderby='Factor1',
top_n=15,
source_labels= adata.obs['clusterName'].unique()[0:4],
orderby_ascending=False,
size_range=(0.1, 5),
figure_size=(8, 5)
)
# change colour, with mid as white
my_plot + p9.scale_color_gradient2(low='#1f77b4', mid='lightgray', high='#c20019')

model = mofa.mofa_model("models/mofatalk.h5ad")
model

# get variance explained by view and factor
rsq = model.get_r2()
factor1_rsq = rsq[rsq['Factor']=='Factor1']
# separate view column
factor1_rsq[['source', 'target']] = factor1_rsq['View'].str.split(pat='&', n=1, expand=True)

plot = (p9.ggplot(factor1_rsq.reset_index()) +
p9.aes(x='target', y='source') +
p9.geom_tile(p9.aes(fill='R2')) +
p9.scale_fill_gradient2(low='white', high='#c20019') +
p9.theme_bw(base_size=16) +
p9.theme(figure_size=(5, 4)) +
p9.labs(x='Target', y='Source', fill='R²') +
p9.theme(axis_text_x=p9.element_text(rotation=90, hjust=1))
)

plot.save("../../../../html_local/report_figures/test.freq.pdf", width=10, height=10, dpi=300)


# Pathway enrichment
# load PROGENy pathways
net = dc.get_progeny(organism='Mouse', top=5000)
# Doesn't work
msigdb = dc.get_resource('MSigDB')
# Filter by hallmark
msigdb = msigdb[msigdb['collection']=='hallmark']

# Remove duplicated entries
msigdb = msigdb[~msigdb.duplicated(['geneset', 'genesymbol'])]
msigdb

# Remove duplicated entries

mouse_msigdb = dc.translate_net(msigdb, target_organism = 'mouse', unique_by = ('geneset', 'genesymbol'))

type(mouse_msigdb)

# load full list of ligand-receptor pairs
lr_pairs = li.resource.select_resource('consensus')
lr_pairs = dc.translate_net(lr_pairs, target_organism = 'mouse')



lr_progeny = li.rs.generate_lr_geneset(lr_pairs, mouse_msigdb, lr_sep="^")




## old

# create dictionary of markers for each cell type
# This doesn't work at present
# markers = {}
# top_n = 25
# top_n = 5
# for clusterName in mdata.mod.keys():
#   markers[clusterName] = (sc.get.rank_genes_groups_df(adata, group=clusterName).
#   sort_values("scores", key=abs, ascending=False).
#   head(top_n)['names'].
#   tolist()
#   )

mu.tl.mofa(
  mdata,
  use_obs='union',
  convergence_mode='medium',
  n_factors=5,
  seed=1337,
  outfile='../../../../data/models/mofacellx.h5ad',
  use_var='highly_variable'
)

## Step missing to infer number of meaningful n_factors - elbow procedure

## Why 4?
mu.tl.mofa(mdata,
  use_obs='union',
  convergence_mode='medium',
  outfile='../../../../data/models/mofatalk.h5ad',
  n_factors=4
)



# obtain factor scores
factor_scores = li.ut.get_factor_scores(
  mdata,
  obsm_key='X_mofa',
  obs_keys=[condition_key])

factor_scores.head()

from scipy.stats import ttest_rel

# split in control and stimulated
group1 = factor_scores[factor_scores[condition_key]=='Ctrl']
group2 = factor_scores[factor_scores[condition_key]=='Il33']

# get all columns that contain factor & loop
factors = [col for col in factor_scores.columns if 'Factor' in col]
for factor in factors:
  print(ttest_rel(group1[factor], group2[factor]))

# scatterplot
my_plot = (p9.ggplot(factor_scores) +
p9.aes(x=condition_key, colour=condition_key, y='Factor1') +
p9.geom_violin() +
p9.geom_jitter(size=4, width=0.2) +
p9.theme_bw(base_size=16) +
p9.theme(figure_size=(5, 4)) +
p9.scale_colour_manual(values=['#1f77b4', '#c20019']) +
p9.labs(x='Condition', y='Factor 1')
)

my_plot.save("../../../../html_local/report_figures/test.scatterplot.pdf", width=10, height=10, dpi=300)

my_plot = (p9.ggplot(factor_scores) +
p9.aes(x=condition_key, colour=condition_key, y='Factor1') +
p9.geom_violin() +
p9.geom_jitter(size=4, width=0.2) +
p9.theme_bw(base_size=16) +
p9.theme(figure_size=(5, 4)) +
p9.scale_colour_manual(values=['#1f77b4', '#c20019']) +
p9.labs(x='Condition', y='Factor 1')
)

my_plot.save("../../../../html_local/report_figures/test.scatterplot.pdf", width=10, height=10, dpi=300)

my_plot = (p9.ggplot(factor_scores) +
p9.aes(x=condition_key, colour=condition_key, y='Factor2') +
p9.geom_violin() +
p9.geom_jitter(size=4, width=0.2) +
p9.theme_bw(base_size=16) +
p9.theme(figure_size=(5, 4)) +
p9.scale_colour_manual(values=['#1f77b4', '#c20019']) +
p9.labs(x='Condition', y='Factor 3')
)

my_plot.save("../../../../html_local/report_figures/test.scatterplot2.pdf", width=10, height=10, dpi=300)


my_plot = (p9.ggplot(factor_scores) +
p9.aes(x=condition_key, colour=condition_key, y='Factor3') +
p9.geom_violin() +
p9.geom_jitter(size=4, width=0.2) +
p9.theme_bw(base_size=16) +
p9.theme(figure_size=(5, 4)) +
p9.scale_colour_manual(values=['#1f77b4', '#c20019']) +
p9.labs(x='Condition', y='Factor 3')
)

my_plot.save("../../../../html_local/report_figures/test.scatterplot3.pdf", width=10, height=10, dpi=300)


variable_loadings =  li.ut.get_variable_loadings(
  mdata,
  varm_key='LFs',
  view_sep=':',
  pair_sep="&",
  variable_sep="^"
) # get loadings for factor 1

variable_loadings.head()


# get top genes with highest absolute loadings across all views
top_genes = variable_loadings['variable'].head(30)
top_loadings = variable_loadings[variable_loadings['variable'].isin(top_genes)]
# ^ Note that the genes with the lowest loadings are equally interesting

# here we will just assign the size of the dots, but this can be replace by any other statistic
variable_loadings['size'] = 4.5

# get top genes with highest absolute loadings across all views
top_genes = variable_loadings['variable'].head(30)
top_loadings = variable_loadings[variable_loadings['variable'].isin(top_genes)]
# ^ Note that the genes with the lowest loadings are equally interesting

# plot them
# dotplot of variable, view, loadings
(p9.ggplot(top_loadings) +
p9.aes(x='view', y='variable', fill='Factor1') +
p9.geom_tile() +
p9.scale_fill_gradient2(low='#1f77b4', mid='lightgray', high='#c20019') +
p9.theme_minimal() +
p9.theme(axis_text_x=p9.element_text(angle=90, hjust=0.5), figure_size=(5, 5))
)




my_plot = li.pl.dotplot(liana_res = variable_loadings,
size='size',
colour='Factor1',
orderby='Factor1',
top_n=15,
#source_labels=['NK', 'B', 'CD4T', 'CD8T', 'CD14'],
orderby_ascending=False,
size_range=(0.1, 5),
figure_size=(8, 5)
)

my_plot + p9.scale_color_gradient2(low='#1f77b4', mid='lightgray', high='#c20019')

model = mofa.mofa_model("models/mofatalk.h5ad")
model

# get variance explained by view and factor
rsq = model.get_r2()
factor1_rsq = rsq[rsq['Factor']=='Factor1']
# separate view column
factor1_rsq[['source', 'target']] = factor1_rsq['View'].str.split(pat='&', n=1, expand=True)

my_plot = (p9.ggplot(factor1_rsq.reset_index()) +
p9.aes(x='target', y='source') +
p9.geom_tile(p9.aes(fill='R2')) +
p9.scale_fill_gradient2(low='white', high='#c20019') +
p9.theme_bw(base_size=16) +
p9.theme(figure_size=(5, 4)) +
p9.labs(x='Target', y='Source', fill='R²')
)
my_plot.save("../../../../html_local/report_figures/test.source.target.pdf", width=10, height=10, dpi=200)



## Done MOFA
###################################################