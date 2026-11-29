## Back up every existing BioLOGIC entry of project_id IPF before it is replaced (analysis_V2/03_biologic).
## - data tables in sc_data: copied to <table>_bak<date> (the live site keeps working until replacement)
## - operational rows (experiments, settings, reports, report_revisions, permissions): written to workdir backup files
suppressMessages({library(DBI); library(RMySQL); library(jsonlite)})
PROJECT_ID <- Sys.getenv("BIOLOGIC_PROJECT_ID", "IPF")
STAMP <- Sys.getenv("BACKUP_STAMP", format(Sys.Date(), "%Y%m%d"))
ROOT <- Sys.getenv("PROJECT_DIR")
OUT <- file.path(ROOT, "workdir", "analysis_V2", "biologic", paste0("backup_", STAMP))
dir.create(OUT, recursive = TRUE, showWarnings = FALSE)
pw <- as.vector(read.delim("/nemo/stp/babs/working/boeings/Projects/reference_data/pwd_folder/babs.txt", header = FALSE, sep = "\t", stringsAsFactors = FALSE)[1, 1])
host <- "<DB_HOST_4>"; port <- 6008
## operational rows
op <- dbConnect(RMySQL::MySQL(), user = "<DB_USER>", password = pw, host = host, port = port, dbname = "operational")
exp <- dbGetQuery(op, sprintf("SELECT * FROM experiments WHERE experiment_code = '%s'", PROJECT_ID))
stopifnot(nrow(exp) == 1)
eid <- exp$id
rows <- list(
  experiments = exp,
  settings = dbGetQuery(op, sprintf("SELECT * FROM settings WHERE experiment_code = '%s'", PROJECT_ID)),
  reports = dbGetQuery(op, sprintf("SELECT * FROM reports WHERE experiment_id = %d", eid)),
  permissions = dbGetQuery(op, sprintf("SELECT * FROM permissions WHERE authable_type = 'experiments' AND authable_id = %d", eid))
)
rr <- try(dbGetQuery(op, sprintf("SELECT * FROM report_revisions WHERE report_id IN (%s)", paste(rows$reports$id, collapse = ","))), silent = TRUE)
if (!inherits(rr, "try-error")) rows$report_revisions <- rr
for (n in names(rows)) {
  saveRDS(rows[[n]], file.path(OUT, paste0("operational_", n, ".rds")))
  writeLines(toJSON(rows[[n]], dataframe = "rows", auto_unbox = TRUE, digits = NA, null = "null", na = "null"), file.path(OUT, paste0("operational_", n, ".json")))
  cat("operational", n, ":", nrow(rows[[n]]), "row(s)\n")
}
dbDisconnect(op)
## data tables
settings <- fromJSON(rows$settings$experiment_settings[1])
dataDB <- settings$data_db_name
dc <- dbConnect(RMySQL::MySQL(), user = "<DB_USER>", password = pw, host = host, port = port, dbname = dataDB); rm(pw)
tabs <- dbGetQuery(dc, sprintf("SELECT table_name AS t FROM information_schema.tables WHERE table_schema = '%s' AND table_name LIKE '%s\\_%%' AND table_name NOT LIKE '%%\\_bak%%'", dataDB, PROJECT_ID))$t
tabs <- tabs[grepl(paste0("^", PROJECT_ID, "_(PCA|sc_rna_seq_table|cat_reference_db_table|geneID_tb|gene_expr_tb)$"), tabs)]
log <- data.frame()
for (t in tabs) {
  b <- paste0(t, "_bak", STAMP)
  dbExecute(dc, sprintf("DROP TABLE IF EXISTS `%s`", b))
  dbExecute(dc, sprintf("CREATE TABLE `%s` LIKE `%s`", b, t))
  dbExecute(dc, sprintf("INSERT INTO `%s` SELECT * FROM `%s`", b, t))
  n0 <- dbGetQuery(dc, sprintf("SELECT COUNT(*) n FROM `%s`", t))$n; n1 <- dbGetQuery(dc, sprintf("SELECT COUNT(*) n FROM `%s`", b))$n
  stopifnot(n0 == n1)
  log <- rbind(log, data.frame(db = dataDB, table = t, backup = b, rows = n0))
  cat(t, "->", b, n0, "rows\n")
}
dbDisconnect(dc)
write.csv(log, file.path(OUT, "data_table_backups.csv"), row.names = FALSE)
cat("BACKUP_OK", OUT, "\n")
