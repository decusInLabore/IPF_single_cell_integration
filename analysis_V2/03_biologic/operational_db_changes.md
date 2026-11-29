# BioLOGIC operational database changes for project `IPF`

Date: 2026-11-29T07:32:29. Database `operational` on `<DB_HOST_4>:6008`
(notebook `03_biologic/04_biologic_operational_db.ipynb`, analysis mode `geosketch`).
Backups of the previous rows: `workdir/analysis_V2/biologic/backup_20261122/operational_*.json|rds`; previous data tables:
`sc_data.IPF_*_bak20261122`; previous app `IPF_app_bak_20261122`; previous web files
`bioLOGIC_external/data/IPF/html_bak_20261122`.

| table | id | change |
|---|---|---|
| `settings` | 347 | `experiment_settings` = `workdir/analysis_V2/biologic/geosketch/IPF_settings.json` |
| `experiments` | 349 | name "IPF single-cell integration (GSE136831, GSE135893, GSE128033)", main question, description |
| `reports` | 407 | new report description (previous text saved as `report_revisions` id 1734) |
| `permissions` | - | unchanged |

Data tables in `sc_data` replaced by notebooks 01-02: `IPF_PCA`, `IPF_sc_rna_seq_table`,
`IPF_cat_reference_db_table`, `IPF_geneID_tb`, `IPF_gene_expr_tb`.

## Undo

1. Data tables (in `sc_data`), for each table T: `DROP TABLE T; RENAME TABLE T_bak20261122 TO T;`
2. Operational rows: restore `experiment_settings` (settings 347), name/main_question/description (experiments 349) and
   `content` (reports 407) from the backup JSON files, e.g. in R:
   `s <- readRDS("operational_settings.rds"); dbExecute(con, sprintf("UPDATE settings SET experiment_settings = %s WHERE id = 347", dbQuoteString(con, s$experiment_settings)))`
   and `DELETE FROM report_revisions WHERE id = 1734;`
3. Files: move `IPF_app_bak_20261122` back to `IPF_app` and `html_bak_20261122` back to `html`.
