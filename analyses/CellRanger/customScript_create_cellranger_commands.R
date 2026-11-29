
# Set up the environment
# ml Singularity/3.11.3
# singularity shell --bind  /nemo:/nemo,/camp:/camp /nemo/stp/babs/working/boeings/singularity_images/r431.ubuntu.22.04.sif;
#R
################################################################################
## R-function to make cellranger count commands                               ##

cmdVec <- "ml CellRanger/7.2.0"
transcriptome <- "/flask/reference/Genomics/10x/10x_transcriptomes/refdata-gex-GRCh38-2020-A/"

folderVec <- c(
  "/nemo/stp/babs/working/boeings/projects/bonfantip/roberta.ragazzini/560_scRNAseq_adult_human_thumi_rr707_SC19153_SC21201_SC23353/FASTQ_files/"
)


## Cellranger count requires a certain fastq naming convention
# [SampleNAme]_S1_L00[LabeNumber]_[Read Type]_001.fastq.gz
# From cellranger 4 on the lane number can be ommited.

# Editing file names in linux
# for file in *r_1.fq.gz; do  mv "$file" "${file//r_1.fq.gz/R1.fastq.gz}"; done

## organise folders for experiment SC21201

baseFolder <- "/nemo/stp/sequencing/outputs/babs/data/bonfantip/roberta.ragazzini/SC21201/primary_data/"
seqFolders <- list.files(baseFolder)

folderVec <- paste0(baseFolder, seqFolders, "/fastq/")

rawDataFolderVec <- paste0(baseFolder, seqFolders, "/fastq/")

fileList <- list()

fileList <- sapply(folderVec, function(x) list.files(x))

fileList <- lapply(fileList, function(x) sapply(x, function(y) unlist(strsplit(y, "_"))[1] ))

fileVecList <- lapply(fileList, function(x) unique(as.vector(x)))

allIDs <- sort(unique(unlist(fileVecList)))

IDsForThisProject <- c(
  "RAG4463A1",
  "RAG4463A2",
  "RAG4463A7",
  "RAG4463A8"
)

allIDs <- allIDs[allIDs %in% IDsForThisProject]

for (i in 1:length(allIDs)){
    sampleID <- allIDs[i]

    foldersForTag <- c()
    for (folder in rawDataFolderVec){
        filenames <- list.files(folder)

        # Check if the tag is present in any of the filenames
        if (any(grepl(sampleID, filenames))) {
            # If the tag is found, add the folder to the vector for this tag
            foldersForTag <- c(foldersForTag, folder)
        }


    }


    if (length(foldersForTag) > 0){
          folderString <- paste0(foldersForTag, collapse = ",")
    } else {
        stop("No folder found for sample ", sampleID)
    }

    cmd <- paste0(
        'sbatch --time=72:00:00 --wrap "cellranger count --id=',
        sampleID,
        ' --transcriptome=',
        transcriptome,
        ' --fastqs=',
        folderString,
        ' --sample=',
        sampleID,
        '" --job-name="'
        ,sampleID,
        '" -p ncpu -c 16 --mem-per-cpu=7000 -o CR.',sampleID,'.slurm >> commands.txt'
    )

    cmdVec <- c(
        cmdVec,
        cmd
    )

}

## write to file
if (!dir.exists("../../../../FASTQ_files")){
    dir.create("../../../../FASTQ_files")
}

sink("../../../../FASTQ_files/cellranger.commands.SC21201.sh")

for (i in 1:length(cmdVec)){
    cat(cmdVec[i]); cat("\n")
}

sink()

## Create file list template for single-cel analysis
FNc <- "/nemo/stp/babs/working/boeings/projects/bonfantip/roberta.ragazzini/560_scRNAseq_adult_human_thumi_rr707_SC19153_SC21201_SC23353/inputs/SC23353-Samples_list_renamed_20240411.txt"
dfC <- read.delim(FNc, header = TRUE, sep = "\t")

names(dfC) <- gsub("Sample.limsid", "limsID", names(dfC))
names(dfC) <- gsub("sample.RENAMED", "sampleName", names(dfC))
dfC$Sample.Name <- NULL
dfC$present <- NULL

## Create dataframe with file locations
FnPart1 = "/nemo/stp/babs/working/boeings/projects/bonfantip/roberta.ragazzini/560_scRNAseq_adult_human_thumi_rr707_SC19153_SC21201_SC23353/FASTQ_files/"
seqDirs <- list.files(FnPart1)
seqDirs <- c(
  seqDirs[grep("RAG", seqDirs)]
)
FnPart2 <- "/outs/filtered_feature_bc_matrix"

dfAdd <- data.frame(
  limsID = seqDirs,
  path = paste0(FnPart1, seqDirs, FnPart2)
)

dfPath <- dplyr::inner_join(dfC, dfAdd, by = "limsID")
dfPath[["type"]] <- "TenX"
dfPath[["gene.column"]] <- rep(2, nrow(dfPath))
dfPath[["singleCellSeuratMtCutoff"]] <- rep(50, nrow(dfPath))
dfPath[["SeuratNrnaMaxFeatures"]] <- rep(10000, nrow(dfPath))
dfPath[["SeuratNrnaMinFeatures"]] <- rep(200, nrow(dfPath))
dfAdd <- dfPath[0,]
dfAdd <- rbind(
  dfAdd,
  colnames(dfAdd)
)
names(dfAdd) <- names(dfPath)
dfPath <- rbind(dfAdd, dfPath

orderVec <-
  c(
    names(dfPath)[grep("meta_", names(dfPath))],
    "sampleName",
    "limsID",
    "type",
    "gene.column",
    "path",
    "singleCellSeuratMtCutoff",
    "SeuratNrnaMaxFeatures",
    "SeuratNrnaMinFeatures"
    )

dfPath <- dfPath[, orderVec]

dfPathOut <- data.frame(t(dfPath))
FNout <- "/nemo/stp/babs/working/boeings/projects/bonfantip/roberta.ragazzini/560_scRNAseq_adult_human_thumi_rr707_SC19153_SC21201_SC23353/inputs/input.for.design.file.sample.section.txt"
write.table(dfPathOut, file= FNout, sep = "\t", quote = FALSE, row.names = FALSE)