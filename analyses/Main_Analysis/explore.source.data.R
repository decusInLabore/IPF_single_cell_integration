


# ml Singularity/3.6.4
# singularity shell --bind  /nemo:/nemo,/camp:/camp /nemo/stp/babs/working/boeings/singularity_images/r431.ubuntu.22.04.sif;
# R

## Load workspace, in case OsC / Obio exists and this is about updating the report.
if (file.exists("renv.lock")){
  renv::restore(prompt = FALSE)
}

if (file.exists("renv.lock")){
  renv::restore(prompt = FALSE)
}

list.files("../../../../data")


# Downloaded:

# Downloads:
# https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE136831

# GSE136831_AllCells.cellBarcodes.txt.gz
# GSE136831_AllCells.GeneIDs.txt.gz
# GSE136831_AllCells.Samples.CellType.MetadataTable.txt.gz
# GSE136831_RawCounts_Sparse.mtx.gz

# gunzip GSE136831_*

# GSE136831_AllCells.cellBarcodes.txt
# GSE136831_AllCells.Samples.CellType.MetadataTable.txt
# GSE136831_AllCells.GeneIDs.txt
# GSE136831_RawCounts_Sparse.mtx

##

barcodes <- read.delim("../../../../data/GSE136831_AllCells.cellBarcodes.txt", sep="\t")

dfMeta <- read.delim("../../../../data/GSE136831_AllCells.Samples.CellType.MetadataTable.txt", sep="\t")
names(dfMeta) <- gsub("CellBarcode_Identity", "cellID", names(dfMeta))
row.names(dfMeta) <- dfMeta$cellID
names(dfMeta) <- gsub("CellType_Category", "meta_CellType_Category", names(dfMeta))
names(dfMeta) <- gsub("Manuscript_Identity", "meta_Manuscript_Identity", names(dfMeta))
names(dfMeta) <- gsub("Subclass_Cell_Identity", "meta_Subclass_Cell_Identity", names(dfMeta))
names(dfMeta) <- gsub("Disease_Identity", "meta_Disease_Identity", names(dfMeta))
names(dfMeta) <- gsub("Subject_Identity", "meta_Subject_Identity", names(dfMeta))
countCols <- read.delim("../../../../data/GSE136831_AllCells.cellBarcodes.txt", sep="\t", header=F)[,1]
countRows <- read.delim("../../../../data/GSE136831_AllCells.GeneIDs.txt", sep="\t", header=T)[,1]

dfGeneIDs <- read.delim("../../../../data/GSE136831_AllCells.GeneIDs.txt", sep="\t")
# dfGeneIDs <- na.omit(dfGeneIDs)
row.names(dfGeneIDs) <- dfGeneIDs$Ensembl_GeneID
dfGeneIDs <- dfGeneIDs[countRows,]

dfCounts <- data.frame(Matrix::readMM("../../../../data/GSE136831_RawCounts_Sparse.mtx"))
rownames(dfCounts) <- dfGeneIDs$HGNC_EnsemblAlt_GeneID
colnames(dfCounts) <- countCols


OsC <- Seurat::CreateSeuratObject(
  counts = dfCounts
)

# Step 4: Add metadata to Seurat object
dfMeta <- dfMeta[countCols, ]
OsC <- Seurat::AddMetaData(OsC, metadata = dfMeta)
OsC@meta.data$sampleID <- OsC@meta.data$sampleName


##
OsC@meta.data[["sampleName"]] <- paste0(OsC@meta.data$meta_Disease_Identity,  OsC@meta.data$meta_Subject_Identity)
OsC@meta.data[["clusterName"]] <- OsC@meta.data$meta_Manuscript_Identity
OsC@meta.data[["meta_dataset"]] <- "GSE136831"
OsC@meta.data[["meta_Patient"]] <- OsC@meta.data$meta_Subject_Identity
OsC@meta.data[["meta_Diagnosis"]] <- OsC@meta.data$meta_Disease_Identity

###############################################################################
## Save integrated object                                                    ##
file = paste0(
  "../../../../data/input_GSE136831.SeuratV5.obj.Rds"
)

saveRDS(
  object = OsC,
  file = file
)


print("OsC object saved.")


## Done                                                                      ##
###############################################################################

## Create metadata section
dfOut <- unique(OsC@meta.data[,c("sampleName", names(OsC@meta.data)[grep("meta_", names(OsC@meta.data))])])
dfOut$meta_Celltype <- NULL
dfOut$meta_Population <- NULL
dfOut$Manuscript_Identity <- NULL
dfOut$meta_Subclass_Cell_Identity <- NULL
dfOut$meta_CellType_Category <- NULL
dfOut$meta_Manuscript_Identity <- NULL
dfOut <- dfOut[order(dfOut$meta_Diagnosis),]



row.names(dfOut) <- NULL
dfOut <- unique(dfOut)
dfOut <- t(dfOut)
write.table(dfOut, "../../../../basedata/metadata_GSE136831.txt", sep = "\t", quote = FALSE)


OsC@meta.data[["cellID"]] <- row.names(OsC@meta.data)

Seurat::DefaultAssay(OsC) <- "RNA"

## Add UMAP coordinates to Metadata ##
dfAdd <- data.frame(OsC@reductions$umap@cell.embeddings)

OsC <- biologicToolsSC::addDf2seuratMetaData(
  obj = OsC,
  dfAdd = dfAdd
)


nCellsSketch <- 20000
if (nCellsSketch > ncol(OsC@assays$RNA)){
nCellsSketch <- ncol(OsC@assays$RNA)
}

OsC <- Seurat::NormalizeData(OsC)
OsC <- Seurat::FindVariableFeatures(OsC)
OsC[["sketch"]] <- NULL
OsC <- Seurat::SketchData(
  object = OsC,
  ncells = nCellsSketch,
  method = "LeverageScore",
  sketched.assay = "sketch"
)

cell_ids_sketch <- colnames(OsC@assays$sketch)
#print(cell_ids_sketch)


OsC <- subset(OsC, subset = cellID %in% cell_ids_sketch)



params <- biologicViewerSC::scanObjParams(
  OsC,
  NmaxSplit = 50,
  NcatColorMax = 50
)


## Ensure all categories column
OsC@meta.data[["all"]] <- "all"
geneDefault <- "KRT19"


shinyBasePath <- "/nemo/stp/babs/www/shiny/internal/users/boeings/"

###############################################################################
## Set db access credentials                                                 ##
if (dir.exists("/Volumes/babs/working/boeings/")){
hpc.mount <- "/Volumes/babs/working/boeings/"
} else if (dir.exists("Y:/working/boeings/")){
hpc.mount <- "Y:/working/boeings/"
} else if (dir.exists("/camp/stp/babs/working/boeings/")){
hpc.mount <- "/camp/stp/babs/working/boeings/"
} else {
hpc.mount <- ""
}

## Loading the BABS password ##
FN <- paste0(hpc.mount, "Projects/reference_data/pwd_folder/babs.txt")
dbTable <- read.delim(
FN,
header = F,
sep = "\t",
stringsAsFactors = F
)

db.pwd <- as.vector(dbTable[1,1])


## Done                                                                      ##
###############################################################################

biologicViewerSC::seuratObjectToViewer(
  params = params,
  project_id = "bs767",
  projectPath = shinyBasePath,
  OsC = OsC,
  dataMode = "MySQL",
  host = "<DB_HOST_1>",
  dbname = "sc_data",
  db.pwd = db.pwd,
  db.user = "<DB_USER>",
  appDomains = c("shiny-bioinformatics.crick.ac.uk","10.%", "bioinformatics.crick.ac.uk"),
  geneDefault = geneDefault,
  dfExpr = NULL
)




## Propoal start
-	Preparation of single-cell data from GEO repositories
-	GSE135893 Analysis of over 114,000 cells from 20 PF and 10 control lungs identified 31 distinct cell types.
-
-	GSE136831 Single Cell RNAseq of Whole Lung Dissociates from IPF, COPD and control lungs (78 samples)    From this project only these selected samples will be used:
-	GSM4058900
-	133C scRNAseq
-	GSM4058901
-	1372C scRNAseq
-	GSM4058902
-	034C scRNAseq
-	GSM4058903
-	218C scRNAseq
-	GSM4058904
-	226C scRNAseq
-	GSM4058905
-	244C scRNAseq
-	GSM4058906
-	098C scRNAseq
-	GSM4058907
-	465C scRNAseq
-	GSM4058908
-	396C scRNAseq
-	GSM4058909
-	296C scRNAseq
-	GSM4058910
-	208C scRNAseq
-	GSM4058911
-	222C scRNAseq
-	GSM4058912
-	160C scRNAseq
-	GSM4058913
-	092C scRNAseq
-	GSM4058914
-	439C scRNAseq
-	GSM4058915
-	065C scRNAseq
-	GSM4058916
-	388C scRNAseq
-	GSM4058917
-	192C scRNAseq
-	GSM4058918
-	483C scRNAseq
-	GSM4058919
-	001C scRNAseq
-	GSM4058920
-	002C scRNAseq

-	GSE121611 lung tissue from eight lung transplant donors and eight patients with pulmonary fibrosis. (16 samples)
-
-	GSE128033 We investigated IPF pathogenesis using single cell RNA-sequencing of fresh lung explants, comparing human IPF fibrotic lower lobes reflecting late disease, upper lobes reflecting early disease and normal lungs. IPF lower lobes showed increased fibroblasts, and basal, ciliated, goblet and club cells, but decreased alveolar epithelial cells, and marked alterations in inflammatory cells. (18 samples)
