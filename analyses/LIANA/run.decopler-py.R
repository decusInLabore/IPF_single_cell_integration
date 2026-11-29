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

## Create h5ad file
## Option A (works better) for anndata object creation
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

########################################################
## Switch to

## Start decoupler-py
## On in python
python3

import decoupler as dc

# Only needed for visualization:
import matplotlib.pyplot as plt
import seaborn as sns
import scanpy as sc

# get h5ad file
import os
files = os.listdir("../../../../data")
found = []
for file in files:
  if 'h5ad' in file:
    found.append(file)



# Load data
OsC =  sc.read_h5ad("../../../../data/" + found[0] )

#####################################################################
# First workflow: Celltype annotation from marker genes
import scanpy as sc
import decoupler as dc
import numpy as np

# Plotting settings
sc.set_figure_params(dpi=200, frameon=True)
sc.set_figure_params(dpi=200, dpi_save=200, format='pdf', frameon=True)
sc.set_figure_params(figsize=(4, 4))

# Data for this part
adata = OsC

sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
adata.layers['log_norm'] = adata.X.copy()
# Marker genes
markers = dc.get_resource('PanglaoDB')
# Filter for mouse markers
markers = markers[markers['mouse'] & markers['canonical_marker'] & (markers['mouse_sensitivity'] > 0.5)]

# Remove duplicated entries
markers = markers[~markers.duplicated(['cell_type', 'genesymbol'])]
mouse_markers = dc.translate_net(markers, target_organism = 'mouse', unique_by = ('geneset', 'genesymbol'))
mouse_markers = mouse_markers[~mouse_markers.duplicated(['cell_type', 'genesymbol'])]
type(mouse_markers)



dc.run_ora(
  mat=adata,
  net=mouse_markers,
  source='cell_type',
  target='genesymbol',
  min_n=3,
  verbose=True,
  use_raw=False
)

adata.obsm['ora_estimate']

acts = dc.get_acts(adata, obsm_key='ora_estimate')

# We need to remove inf and set them to the maximum value observed for pvals=0
acts_v = acts.X.ravel()
max_e = np.nanmax(acts_v[np.isfinite(acts_v)])
acts.X[~np.isfinite(acts.X)] = max_e

acts

acts = dc.get_acts(adata, obsm_key='ora_estimate')

## Create dfExpr for plotting ##
import pandas as pd
import numpy as np
import scanpy as sc

# Make into long format
df = adata.obsm['ora_estimate']
column_names = df.columns.tolist()
df.reset_index(inplace=True)  # Convert row names into a column named 'index'
df.columns = df.columns.str.replace(' ', '_')
long_format_df = pd.melt(df, id_vars=['index'], value_vars=[column_names])


df = pd.DataFrame(subset.todense(), index=subset.obs_names, columns=subset.var_names)

def subset_fun(adata, cell_ids):
  subset = adata[cell_ids, :]
  long_format_df = pd.melt(df, id_vars=['YourIDColumn'], value_vars=['ColumnToMelt1', 'ColumnToMelt2'])

df = pd.DataFrame(subset.X.todense(), index=subset.obs_names, columns=subset.var_names)
# 'YourIDColumn' is the column that you want to keep constant
df = df.stack().reset_index()
# 'ColumnToMelt1', 'ColumnToMelt2' are the columns that you want to convert to the long format

# Assuming 'adata' is your AnnData object equivalent to the Seurat object 'OsC'

# Get the cell IDs
cells = adata.obs_names.tolist()

# Split the cells into chunks of 10000 cells each
cell_chunks = [cells[i:i + 10000] for i in range(0, len(cells), 10000)]

# Define the helper function
def subset_fun(adata, cell_ids):
  subset = adata[cell_ids, :]
  df = pd.DataFrame(subset.X.todense(), index=subset.obs_names, columns=subset.var_names)
  df = df.stack().reset_index()
  df.columns = ['cellID', 'gene', 'lg10Expr']
  df = df[df['lg10Expr'] > 0]
  return df

# Apply the helper function to each chunk of cells
df_expr = pd.concat([subset_fun(adata, chunk) for chunk in cell_chunks], ignore_index=True)

## Done creating df_expr

df = dc.rank_sources_groups(acts, groupby='clusterName', reference='rest', method='t-test_overestim_var')

n_ctypes = 3
ctypes_dict = df.groupby('group').head(n_ctypes).groupby('group')['names'].apply(lambda x: list(x)).to_dict()
ctypes_dict

dftopn = df.groupby('group').head(n_ctypes)
dftopn.to_csv('../../../../html_local/report_tables/top3.celltype.suggestions.csv')

ctypevec = np.concatenate(list(ctypes_dict.values()))
len(ctypevec)

sc.pl.matrixplot(acts, ctypes_dict, 'clusterName', dendrogram=True, standard_scale='var',
colorbar_title='Z-scaled scores', cmap='RdBu_r', show=False)
fn = "../../../../html_local/report_figures/celltypematrix.pdf"
plt.savefig(fn, bbox_inches="tight")



annotation_dict = df.groupby('group').head(1).set_index('group')['names'].to_dict()
annotation_dict

df = pd.DataFrame.from_dict([annotation_dict])
df = df.transpose()
df.index.name = 'seurat_clusters'
df.reset_index(inplace=True)
df.columns = ['seurat_clusters', 'clusterName']
df['clusterName'] = df['clusterName'].str.replace('/', '_')
df['clusterName'] = df['clusterName'].str.replace(' ', '_')
df['clusterName'] = df['clusterName'].str.replace('__', '_')

adata.obs['auto_cell_type'] = [annotation_dict[clust] for clust in adata.obs['clusterName']]
adata.obs['auto_cell_type'] = adata.obs['auto_cell_type'].str.replace('/', '_')
adata.obs['auto_cell_type'] = adata.obs['auto_cell_type'].str.replace(' ', '_')
adata.obs['auto_cell_type'] = adata.obs['auto_cell_type'].str.replace('__', '_')
adata.obs[['clusterName', 'auto_cell_type']]

ctypevec = np.char.replace(ctypevec, '/', '_')
ctypevec = np.char.replace(ctypevec, ' ', '_')
ctypevec = np.char.replace(ctypevec, '__', '_')
len(ctypevec)


sc.pl.violin(
acts, keys=ctypevec,
groupby='cell_type',
show=False
)

fn = "../../../../html_local/report_figures/sc.cellType.umap.pdf"
plt.savefig(fn, bbox_inches="tight")



## Create color dict
df_colors = acts.obs[["clusterName", "clusterColor"]].drop_duplicates()
cdict = dict(zip(df_colors["clusterName"], df_colors["clusterColor"]))

sc.pl.umap(acts, color = 'clusterName', palette = cdict,cmap='RdBu_r', show =False)
FN = '../../../../html_local/report_figures/umap.marker.genes.pdf'
plt.savefig(FN)

#sc.pl.violin(acts, keys=['NK cells', 'B cells'], groupby='clusterName', palette = cdict, show=False)
#FN = '../../../../html_local/report_figures/umap.marker.B.NK.genes.pdf'
#plt.savefig(FN)




## Pathway activity interference
import scanpy as sc
import decoupler as dc

# Plotting options, change to your liking
sc.settings.set_figure_params(dpi=200, frameon=False)
sc.set_figure_params(dpi=200)
sc.set_figure_params(figsize=(4, 4))



# Doesn't work at present
# progeny
# progeny = dc.get_progeny(
#   organism='Mouse',
#   top=500
# )
#progeny = dc.get_progeny(organism='human', top=500)
# progeny

#####################################################################
## Transcription factor activity inference                         ##
## On in python                                                    ##

## Installing relevant packages
# pip install decoupler
# pip install matplotlib
# pip install seaborn
# pip install scanpy


python3

import decoupler as dc

# Only needed for visualization:
import matplotlib.pyplot as plt
import seaborn as sns
import scanpy as sc

# Load data
#adata =  sc.read_h5ad("../../../../data/il33myc.h5ad")
adata = OsC
net = dc.get_collectri(organism='mouse', split_complexes=False)
# type(net)

# net.to_csv('../../../../html_local/report_tables/activity.profiles.csv')

## output net gene set

dc.run_ulm(
  mat=adata,
  net=net,
  source='source',
  target='target',
  weight='weight',
  verbose=True,
  use_raw=False  # Added this to make it work on mouse data
)

adata.obsm['ulm_estimate']

adata.obsm['collectri_ulm_estimate'] = adata.obsm['ulm_estimate'].copy()
adata.obsm['collectri_ulm_pvals'] = adata.obsm['ulm_pvals'].copy()


acts = dc.get_acts(adata, obsm_key='ulm_estimate')
type(acts)

## Create color dict
df_colors = adata.obs[["clusterName", "clusterColor"]].drop_duplicates()
cdict = dict(zip(df_colors["clusterName"], df_colors["clusterColor"]))



df = dc.rank_sources_groups(acts, groupby='clusterName', reference='rest', method='t-test_overestim_var')
df

## Write transcription factor activities to file ##
df.to_csv('../../../../html_local/report_tables/tf.activity.per.cluster.csv')

## Top 3 per cluster
n_markers = 5
net = df.groupby('group').head(n_markers).groupby('group')['names'].apply(lambda x: list(x)).to_dict()
net

dftopn = df.groupby('group').head(n_ctypes)
dftopn.to_csv('../../../../html_local/report_tables/top5.tf.activities.csv')


## visualization
acts = dc.get_acts(adata, obsm_key='ulm_estimate')
acts

## Details on interesting TFs
#####################################################################
## Plot Myc
geneName = 'Ebf1'
sc.pl.umap(
acts,
color=[geneName, 'clusterName'],
cmap='RdBu_r',
palette=cdict,
vcenter=0,
show=False
)

fn = "../../../../html_local/report_figures/sc." + geneName + ".umap.pdf"
plt.savefig(fn, bbox_inches="tight")

sc.pl.violin(
acts,
keys=[geneName],
groupby='clusterName',
palette=cdict,
rotation=90,
show=False
)

fn2 = "../../../../html_local/report_figures/sc." + geneName + ".violin.pdf"
plt.savefig(fn2, bbox_inches="tight")

## End plotset
#####################################################################

#####################################################################
## Plot Myc
geneName = 'Stat3'
sc.pl.umap(
acts,
color=[geneName, 'clusterName'],
cmap='RdBu_r',
palette=cdict,
vcenter=0,
show=False
)

fn = "../../../../html_local/report_figures/sc." + geneName + ".umap.pdf"
plt.savefig(fn, bbox_inches="tight")

sc.pl.violin(
acts,
keys=[geneName],
groupby='clusterName',
palette=cdict,
rotation=90,
show=False
)

fn2 = "../../../../html_local/report_figures/sc." + geneName + ".violin.pdf"
plt.savefig(fn2, bbox_inches="tight")

## End plotset
#####################################################################


#####################################################################
## GSEA enrichment
OsC.obs.head()

## Enrichments
# Marker genes
msigdb = dc.get_resource('MSigDB')
# Filter by hallmark
msigdb = msigdb[msigdb['collection']=='hallmark']

# Remove duplicated entries
msigdb = msigdb[~msigdb.duplicated(['geneset', 'genesymbol'])]
msigdb

# Remove duplicated entries

mouse_msigdb = dc.translate_net(msigdb, target_organism = 'mouse', unique_by = ('geneset', 'genesymbol'))

type(mouse_msigdb)

dc.run_ora(
mat=adata,
net=mouse_msigdb,
source='geneset',
target='genesymbol',
verbose=True,
use_raw=False
)

adata.obsm['ora_estimate']

acts = dc.get_acts(adata, obsm_key='ora_estimate')

# We need to remove inf and set them to the maximum value observed
acts_v = acts.X.ravel()
max_e = np.nanmax(acts_v[np.isfinite(acts_v)])
acts.X[~np.isfinite(acts.X)] = max_e

acts

sc.pl.umap(acts, color=['HALLMARK_COAGULATION', 'louvain'], cmap='RdBu_r', show=False)
sc.pl.violin(acts, keys=['HALLMARK_COAGULATION'], groupby='louvain', rotation=90, show=False)

df = dc.rank_sources_groups(acts, groupby='clusterName', reference='rest', method='t-test_overestim_var')
FN = '../../../../html_local/report_tables/gsea.enrichments.csv'
df.to_csv(FN)

n_markers = 3
source_markers = df.groupby('group').head(n_markers).groupby('group')['names'].apply(lambda x: list(x)).to_dict()
source_markers

dftopn = df.groupby('group').head(n_ctypes)
dftopn.to_csv('../../../../html_local/report_tables/top3.gsea.hallmark.pathways.csv')


sc.pl.matrixplot(acts, source_markers, 'clusterName', dendrogram=True, standard_scale='var',
colorbar_title='Z-scaled scores', cmap='RdBu_r', show=False)
fn = "../../../../html_local/report_figures/gsea.enrichmentmatrix.pdf"
plt.savefig(fn, bbox_inches="tight")


## end new
##################################################################

##################################################################
## Differential concept analysis with pyDESEQ2
## TFactivity DGE

dfCount = adata.obsm['ulm_estimate']
mCount2 = np.round(2 ** dfCount)


dfMeta = adata.obs

DEdata = sc.AnnData(mCount2)
DEdata.obs = dfMeta

# Import DESeq2
from pydeseq2.dds import DeseqDataSet, DefaultInference
from pydeseq2.ds import DeseqStats

# Subset
sDEdata = DEdata[DEdata.obs['clusterName'].isin(['BasMast'])]
sDEdata.obs[['condition']] = sDEdata.obs[['meta_Treatment']]

# Build DESeq2 object
inference = DefaultInference(n_cpus=8)
dds = DeseqDataSet(
adata=sDEdata,
design_factors='condition',
refit_cooks=True,
inference=inference,
)

# Compute LFCs
dds.deseq2()

# Extract contrast between COVID-19 vs normal
stat_res = DeseqStats(
dds,
contrast=["condition", 'Il33', 'Ctrl'],
inference=inference
)

# Compute Wald test
stat_res.summary()

# Extract results
results_df = stat_res.results_df
results_df

results_df.to_csv("../../../../html_local/report_figures/DGE.table.BasMast.csv")



# Import DESeq2
from pydeseq2.dds import DeseqDataSet, DefaultInference
from pydeseq2.ds import DeseqStats

########################################################
## Make heatmap for a gene set

## Get gene set from TF activity
net = dc.get_collectri(organism='mouse', split_complexes=False)

## select just one source gene
variable = "Myc"
subset_df = net[net['source'] == variable]
catGenes = sorted(subset_df['target'].unique())
len(catGenes)

## Subset for genes present in anndata
gene_names = adata.var_names
len(catGenes)
catGenes = list(set(gene_names) & set(catGenes))
len(catGenes)



sc.pl.heatmap(
  adata,
  var_names=catGenes,
  groupby='clusterName',
  swap_axes=True,
  show = False,
  dendrogram = True #,
  #show_gene_labels=False
)

fn = "../../../../html_local/report_figures/heatmap.Myc.signature.pdf"
plt.savefig(fn, bbox_inches="tight")

mean_expression_by_cluster = adata.X.todense().mean(axis=0)

# Convert to DataFrame for easier manipulation
mean_expression_df = pd.DataFrame(mean_expression_by_cluster, columns=adata.var_names, index=adata.obs['clusterName'].cat.categories)

print(mean_expression_df)

sc.pl.dotplot(
  adata,
  catGenes,
  "clusterName",
  dendrogram=True,
  show = False,
  swap_axes=True,
)

fn = "../../../../html_local/report_figures/dotplot.Myc.signature.pdf"
plt.savefig(fn, bbox_inches="tight")