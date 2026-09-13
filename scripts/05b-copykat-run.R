· R
#!/usr/bin/env Rscript
args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript 05b-copykat-run.R <cnv_group_id>")
GROUP_ID <- args[1]

library(Seurat)
library(readr)
library(dplyr)
library(here)
library(copykat)

options(bitmapType = "cairo")

seu <- read_rds(here("write", "checkpoints", "05-seu-cnvgroups.rds"))
seu <- JoinLayers(seu)
group_summary <- read_csv(
  here("write", "tables", "05-infercnv-prep", "05-infercnv-group-summary.csv"),
  show_col_types = FALSE
)
ref_source <- group_summary$ref_source[group_summary$cnv_group == GROUP_ID]

obs_cells <- colnames(seu)[which(seu$cnv_group == GROUP_ID & seu$cnv_role == "observation")]
this_dataset <- unique(seu$dataset[seu$cnv_group == GROUP_ID])[1]

ref_cells <- if (ref_source == "within_group") {
  colnames(seu)[which(seu$cnv_group == GROUP_ID & seu$cnv_role == "reference")]
} else {
  colnames(seu)[which(seu$dataset == this_dataset & seu$cnv_role == "reference")]
}

message(sprintf(
  "Group %s: %d observation cells, %d reference cells (%s)",
  GROUP_ID, length(obs_cells), length(ref_cells), ref_source
))

cells_use <- c(obs_cells, ref_cells)
counts_mat <- as.matrix(GetAssayData(seu, layer = "counts")[, cells_use])

project_root <- here()

# copykat() dumps a bunch of intermediate files (distance matrices, its own
# heatmap PDFs, etc.) straight into the working directory — with 12 of these
# running at once via the array job, that means giving each group its own
# scratch folder so they don't overwrite each other's output
scratch_dir <- file.path("/tmp", "copykat_scratch", GROUP_ID)
dir.create(scratch_dir, recursive = TRUE, showWarnings = FALSE)
setwd(scratch_dir)

# wrapped in tryCatch so one group failing (too few cells, no CNV signal,
# whatever) doesn't take the rest of the array job down with it
copykat_result <- tryCatch(
  copykat(
    rawmat          = counts_mat,
    id.type         = "S",
    ngene.chr       = 5,
    win.size        = 25,
    KS.cut          = 0.1,
    sam.name        = GROUP_ID,
    distance        = "euclidean",
    norm.cell.names = ref_cells,
    n.cores         = 4,
    plot.genes      = FALSE
  ),
  error = function(e) {
    message("copykat() did not finish for ", GROUP_ID, ": ", conditionMessage(e))
    NULL
  }
)

# step back onto solid ground before touching the scratch folder — never
# delete the directory you're currently sitting inside
setwd(project_root)

final_out_dir <- here("write", "copykat", GROUP_ID)
dir.create(final_out_dir, recursive = TRUE, showWarnings = FALSE)

pred_txt <- file.path(scratch_dir, paste0(GROUP_ID, "_copykat_prediction.txt"))
if (file.exists(pred_txt)) {
  file.copy(pred_txt, final_out_dir, overwrite = TRUE)
}

unlink(scratch_dir, recursive = TRUE)

if (is.null(copykat_result)) {
  stop("Group ", GROUP_ID, " did not complete.")
}

saveRDS(copykat_result$prediction, file.path(final_out_dir, "copykat_prediction.rds"))
message(sprintf("Group %s complete.", GROUP_ID))
