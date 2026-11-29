
## Run this module in /scripts/scRNAseq/analyses/Main_Analysis

```{bash, eval=FALSE, echo=TRUE, results=FALSE, echo=FALSE}

ml Singularity/3.6.4
singularity shell --bind  /nemo:/nemo,/camp:/camp /nemo/stp/babs/working/boeings/singularity_images/r431.ubuntu.22.04.sif;
R
```
###############################################################################
# module purge;source /camp/stp/babs/working/software/modulepath_new_software_tree_2018-08-13;module load pandoc/2.2.3.2-foss-2016b;ml R/4.0.3-foss-2020a;
###############################################################################

## This procedure is run in the /Main_Analysis folder to use the renv setup there.

###############################################################################
## Initialise renv

if (!requireNamespace("remotes")){
  install.packages("remotes")
}

remotes::install_github("rstudio/renv")

if (!file.exists("renv.lock")){
    renv::init()
} else {
    renv::restore(prompt=FALSE)
}


###############################################################################
## Prepare subset for sub-clustering                                         ##
library(Seurat)
## load Seurat object with basedata

baseDir <- "/nemo/stp/babs/working/boeings/projects/papayannopoulosv/drinalda.cela/569_scRNAseq_subset_neutrophils_neutrophils_in_colitis_subneutSC24010_c659/"
FN <- paste0(baseDir, "workdir/subneutSC24010.Seurat.Robj")
FN <- "../../../../basedata/MouseGliaIfngrKO.rds"
OsC <- readRDS(FN)

## Data selection for subsetting:
#sampleID: primaryTumor

# 3.	To subcluster Neutrophil (19), Hepatocyte (8) and B_cell (5) clusters in samples 1-5 

## Review table
OsC@meta.data[["clusterName"]] <- OsC@meta.data$shortName
OsC@meta.data[["sampleName"]] <- OsC@meta.data$genotype

unique(OsC@meta.data[,c("clusterName", "seurat_clusters")])


# Select only cluster 1
selClusters <- c(24)
Seurat::DefaultAssay(OsC) <- "RNA"

OsC@meta.data$S_Score.1 <- NULL
OsC@meta.data$G2M_Score.1 <- NULL
OsC@meta.data$old_ident.1 <- NULL

duplicated(names(OsC@meta.data))
OsC@meta.data$seurat_clusters <- as.numeric(OsC@meta.data$seurat_clusters)

OsC_sel1 <- subset(x = OsC, subset = seurat_clusters %in% selClusters)

## Remove skin sample ##
#sampleIDs <- sampleIDs[sampleIDs != "Skin01sub"]

outDataDir <- paste0(baseDir, "basedata/")

if (!dir.exists(outDataDir)){
dir.create(outDataDir)
}


## write out subset data
# FNsubsetOut  <- paste0(
#     outDataDir,
#     "subset2SC24010_C",
#     paste0(selClusters, collapse = "C"),
#     ".Rds"
# )
#
# saveRDS(
#     OsC_sel1,
#     FNsubsetOut
# )
#

# sampleIDs <- unique(OsC_sel1@meta.data$sampleName)


sampleIDs <- unique(OsC@meta.data$sampleName)

sampleVec <- as.vector(NULL, mode = "character")
pathVec   <- as.vector(NULL, mode = "character")




#nrow(OsC@meta.data[OsC_sel1@meta.data$sampleName == sampleIDs[i],])


for (i in 1:length(sampleIDs)){
    # FNout <- paste0(
    #   outDataDir,
    #   "input_",
    #   sampleIDs[i],
    #   "_C",
    #   paste0(selClusters, collapse = "C"),
    #   ".txt"
    # )
    
    


    # Assign row names to the OsC_sel1 object based on the sampleName column

    #dfMat <- OsC_sel1@meta.data
    #dfMat <- dfMat[dfMat$sampleName == sampleIDs[i],]
    #cellIDs <- dfMat$cellID


    #selID <- sampleIDs[i]
    #$OsC_temp <- subset(x= OsC_sel1, subset = sampleName ==  sampleIDs[i])
    #dfMatrix <- OsC_temp[["RNA"]]@counts
    #dfMatrix <- OsC_temp@assays$RNA$counts

    #dfMatrix <- dfMatrix[!(Matrix::rowSums(dfMatrix) == 0),]
    #print(paste0(sampleIDs[i], ": ", ncol(dfMatrix)))
    
    ## Only samples with more than 100 cells will be carried forward ##
    if (length(ncol(dfMatrix)) > 0 && ncol(dfMatrix) > 80){
        write.table(dfMatrix, FNout, sep = "\t")
        print(paste0(sampleIDs[i], " written to file."))
        
        pathVec <- c(
            pathVec,
            FNout
        )
        
        sampleVec <- c(
            sampleVec,
            sampleIDs[i]
        )
    }
    
    
    
}


# save(
#   OsC, 
#   file = FN
# )

## Create text template with file paths
dfTemplate <- data.frame(t(data.frame(sample=sampleVec, path=pathVec)))

FnT <- "../../design/pathTemplate.ifng.txt"
write.table(
    dfTemplate,
    FnT, 
    sep ="\t"
)



