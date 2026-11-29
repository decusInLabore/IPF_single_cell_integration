## This comes after step no 5. 

## celltypist is used in the main analysis folder / renv


## Present 5A-celltype-annotataiton


data_path =  "/nemo/stp/babs/working/boeings/Projects/yunemvam/brintha.selvarajah/578_scRNAseq_IPF_integration_GSE136831_GSE136831_GSE128033/data/IPF.h5ad"
adams = sc.read(data_path)

adams.layers['counts'] = adams.X

adams = align_dataset(adams, ca.gene_order)

adams = lognorm_counts(adams)

adams.obsm["X_scimilarity"] = ca.get_embeddings(adams.X)

# Check 
gene_names = adata.var_names


sc.pp.neighbors(adams, use_rep="X_scimilarity")
sc.tl.umap(adams)

fn = "test2.pdf"
plt.savefig(fn)


sc.pl.umap(adams, color="clusterName", legend_fontsize=5)
fn = "test3.pdf"
plt.savefig(fn)


predictions, nn_idxs, nn_dists, nn_stats = ca.get_predictions_knn(
  adams.obsm["X_scimilarity"]
)

adams.obs["predictions_unconstrained"] = predictions.values

celltype_counts = adams.obs.predictions_unconstrained.value_counts()

well_represented_celltypes = celltype_counts[celltype_counts > 100].index

fn = "test4.pdf"
plt.savefig(fn)


ca.safelist_celltypes(well_represented_celltypes)

adams = ca.annotate_dataset(adams)

sc.pl.umap(adams, color="celltype_hint", legend_fontsize=5)
fn = "test5.pdf"
plt.savefig(fn)


## Celltypist
sc.tl.umap(adata)
fn = "test5.pdf"
plt.savefig(fn)

sc.pl.umap(adata, color = ['clusterName', 'predicted_labels', 'majority_voting'], legend_loc = 'on data')
fn = "test6.pdf"
plt.savefig(fn)


## Celltypist

## Cellhint
https://celltypist.readthedocs.io/en/latest/notebook/celltypist_tutorial.html

import scanpy as sc
import celltypist
from celltypist import models

adata_2000 = sc.read('celltypist_demo_folder/demo_2000_cells.h5ad', backup_url = 'https://celltypist.cog.sanger.ac.uk/Notebook_demo_data/demo_2000_cells.h5ad')



## Create anndata


OsCsub <- Seurat::DietSeurat(
  OsC,
  # counts = TRUE, # so, raw counts save to adata.layers['counts']
  layers = c("counts", "data"), # so, log1p counts save to adata.X when scale.data = False, else adata.layers['data']
  scale.data = FALSE, # if only scaled highly variable gene, the export to h5ad would fail. set to false
  features = rownames(OsC), # export all genes, not just top highly variable genes
  assays = "RNA",
  dimreducs = c("pca","umap"),
  graphs = c("RNA_nn", "RNA_snn"), # to RNA_nn -> distances, RNA_snn -> connectivities
  misc = TRUE
)

# sce <- Seurat::as.SingleCellExperiment(OsCsub, assay = "RNA")
sce <- Seurat::as.SingleCellExperiment(OsCsub)

#unlink("../../../../data/MYC.h5ad")

# Option A (faster)
outfile <- paste0("../../../../data/",Obio@parameterList$project_id,".h5ad")

if (!require("sceasy")){
  renv::install("cellgeni/sceasy")
}


sceasy::convertFormat(
  sce, 
  from = "sce",
  to = "anndata",
  outFile = outfile
)


## python
import scanpy as sc
import celltypist
from celltypist import models

# get h5ad file
import os
files = os.listdir("../../../../data")
found = []
for file in files:
  if 'h5ad' in file:
    found.append(file)



# Load data
adata =  sc.read_h5ad("../../../../data/" + found[0] )

adata.layers['counts'] = adata.X


sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)

#sc.pp.log1p(adata.X)

# Enabling `force_update = True` will overwrite existing (old) models.
models.download_models(force_update = True)

models.models_path

models.models_description()

# Indeed, the `model` argument defaults to `Immune_All_Low.pkl`.
# model = models.Model.load(model = 'Immune_All_Low.pkl')

Human_IPF_Lung.pkl
Human_PF_Lung.pkl
Human_Lung_Atlas.pkl

Healthy_Mouse_Liver.pkl




modVec = [
  'Developing_Human_Brain.pkl',
  'Developing_Human_Hippocampus.pkl',
  'Human_AdultAged_Hippocampus.pkl',
  'Human_Longitudinal_Hippocampus.pkl'
]

modSel = 'Healthy_Mouse_Liver.pkl'

model = models.Model.load(model = 'Healthy_Mouse_Liver.pkl')

model.cell_types

predictions = celltypist.annotate(adata, model = modSel , majority_voting = True)

## If pca dims are not sufficient
# Check the number of principal components
n_comps_required = 50  # Adjust this value as needed

# Rerun PCA with adjusted n_comps
sc.pp.pca(adata, n_comps=n_comps_required)
adata.obsm['X_pca'].shape
predictions = celltypist.annotate(adata, model = modSel , majority_voting = True)

predictions.predicted_labels


dotplot = celltypist.dotplot(predictions, use_as_reference = 'clusterName', use_as_prediction = 'predicted_labels')

import matplotlib.pyplot as plt
plt.savefig('../../../../html_local/report_figures/celltypist_dotplot.pdf', format='pdf')


######### Optional ##################
## Training

adata = sc.read('celltypist_demo_folder/gut_cell_atlas_James.h5ad', backup_url = 'https://cellgeni.cog.sanger.ac.uk/gutcellatlas/Colon_cell_atlas.h5ad')
data_James.obs.cell_type.unique()
sampled_cell_index = celltypist.samples.downsample_adata(adata_Elmentaite, mode = 'each', n_cells = 500, by = 'Integrated_05', return_index = True)

t_start = time.time()
model_fs = celltypist.train(adata_Elmentaite[sampled_cell_index], 'Integrated_05', n_jobs = 10, max_iter = 5, use_SGD = True)
t_end = time.time()
print(f"Time elapsed: {t_end - t_start} seconds")
gene_index = np.argpartition(np.abs(model_fs.classifier.coef_), -100, axis = 1)[:, -100:]
gene_index = np.unique(gene_index)
# Add `check_expression = False` to bypass expression check with only a subset of genes.
t_start = time.time()
model = celltypist.train(adata_Elmentaite[sampled_cell_index, gene_index], 'Integrated_05', check_expression = False, n_jobs = 10, max_iter = 100)
t_end = time.time()
print(f"Time elapsed: {(t_end - t_start)/60} minutes")
model.write('celltypist_demo_folder/model_from_Elmentaite_2021.pkl')
t_start = time.time()
predictions = celltypist.annotate(adata_James, model = 'celltypist_demo_folder/model_from_Elmentaite_2021.pkl')
t_end = time.time()
print(f"Time elapsed: {t_end - t_start} seconds")
t_start = time.time()
predictions = celltypist.annotate(adata_James, model = 'celltypist_demo_folder/model_from_Elmentaite_2021.pkl')
t_end = time.time()
print(f"Time elapsed: {t_end - t_start} seconds")

## Create a model 
max_iter = 300 
150 genes

############# done optional ##############################


## scanpy
import scanpy as sc

# Path to the Cell Ranger output files
matrix_dir = "/nemo/stp/babs/working/boeings/projects/evang/ben.lam/587_scRNAseq_cMyc_in_liver_regeneration_allsamples_SC24119all_bl725/FASTQ_files/LAM7058A2/outs/per_sample_outs/9_GEAW48_2a/count/sample_filtered_feature_bc_matrix/"


# Read the 10X data
adata = sc.read_10x_mtx(matrix_dir, var_names='gene_symbols', cache=True)




# Get an `AnnData` with predicted labels embedded into the cell metadata columns.
adata = predictions.to_adata()

adata.obs["clusterName"] = adata.obs["majority_voting"]

sc.pl.umap(adata, color = ['clusterName', 'majority_voting'], legend_loc = 'on data')

fn = "../../../../html_local/report_figures/test1.pdf"
import matplotlib.pyplot as plt
plt.savefig(fn, bbox_inches='tight', dpi = 50)

colVec = ['cellID', 'clusterName','predicted_labels', 'conf_score']

df = adata.obs[colVec]


## Get HEX colors
cluster_colors = adata.uns['clusterName_colors']


# Convert RGB colors to hex
import matplotlib.colors as mcolors
import pandas as pd

cluster_hex_colors = [mcolors.rgb2hex(color) for color in cluster_colors]


df_clusters = pd.DataFrame({
  'clusterName': adata.obs['clusterName'].cat.categories,
  'clusterColor': cluster_hex_colors
})



merged_df = pd.merge(df, df_clusters, on='clusterName')

fnOut = "../../../../data/celltypist.annotation.csv"
merged_df.to_csv(fnOut)


dotplot = celltypist.dotplot(predictions, use_as_reference = 'seurat_clusters', use_as_prediction = 'predicted_labels')

plt.savefig('../../../../html_local/report_figures/celltypist_dotplot.pdf', format='pdf')


## Back to R
df <- read.csv("../../../../data/celltypist.annotation.csv")
df$X <- NULL
row.names(df) <- df$cellID
df$cellID <- NULL
df$over_clustering = NULL

## Check for special characters. 
# Load necessary libraries
library(dplyr)
library(stringr)

# Define a function to clean column values
clean_column <- function(column) {
  column %>%
    str_replace_all(" ", "_") %>%  # Replace spaces with underscores
    str_replace_all("[^[:alnum:]_]", "")  # Remove non-standard characters
}

# Example usage with a data frame `df` and a column `columnName`
df <- df %>%
  mutate(clusterName = clean_column(clusterName)) %>%
  mutate(predicted_labels = clean_column(predicted_labels))



unique(df$clusterName)
df$conf_score <- round(df$conf_score, 3)


OsC <- biologicToolsSC::addDf2seuratMetaData(obj = OsC, dfAdd = df)

Obio@parameterList$clusterNameOrder <- unique(sort(OsC@meta.data$clusterName))


save(OsC,
     file = paste0(
       Obio@parameterList$localWorkDir,
       Obio@parameterList$project_id,
       ".Seurat.Robj"
     )
)

file = paste0(
  Obio@parameterList$localWorkDir,
  Obio@parameterList$project_id,
  ".SeuratV5.obj.Rds"
)

saveRDS(
  object = OsC,
  file = file
)


```{r, eval=TRUE, echo=F, results=FALSE, message = FALSE, warning = FALSE}
tempDir <- "../../../../workdir/temp/"

if (!dir.exists(tempDir)){
  dir.create(tempDir, recursive = T)
}

if (exists("whiteListWorkspace")){
  rm(list = setdiff(ls(), whiteListWorkspace))
}

FN <- "../../../../workdir/temp/temp.workspace.RData"
save.image(FN)

```

## Create loop file

if (!require("loupeR")){
  renv::install("10XGenomics/loupeR")
}

# Gene Expression RNA assay
assay <- OsC[["RNA"]]

# get counts matrix from either the old or newer formats of assay
counts <- loupeR::counts_matrix_from_assay(assay)

# convert the count matrix, clusters, and projections into a Loupe file

## Preselect cluster slot
OsC@meta.data$clusterName <- gsub("_", "", OsC@meta.data$clusterName)

Seurat::Idents(OsC) <- "clusterName"

L1 <- loupeR::select_clusters(OsC)
L1 <- L1[c("clusterName", "sampleName")]

P1 <- loupeR::select_projections(OsC)
P1 <- P1["umap"]

loupeR::create_loupe(
  count_mat = counts,
  clusters = L1,
  projections = P1,
  output_name = "loupe_object"
)


###################################
## Trying cellhint


import cellhint

cellhint.integrate(
  adata = adata, 
  cell_type = 'clusterName'
)

sc.pl.umap(adata, color = 'clusterName')

cellhint.integrate(
  adata = adata, 'Dataset', 'Curated_annotation')

sc.pl.umap(adata, color = 'clusterName')

import matplotlib.pyplot as plt
fn = "../../../../html_local/report_figures/test1.pdf"
plt.savefig(fn, dpi = 50)

sc.pl.umap(adata, color = 'sampleName')


fn = "../../../../html_local/report_figures/test2.pdf"
plt.savefig(fn, dpi = 50)

