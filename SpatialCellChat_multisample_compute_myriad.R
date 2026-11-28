#!/usr/bin/env Rscript

# ---- Reproduction notes ----
#
# This script reads one multi-donor Seurat RDS and processes one condition and
# one signalling class per run. Set these environment variables in your shell
# or Myriad job script:
#   PROJECT_DIR     project folder used by the default input and output paths
#   INPUT_RDS       full path to the multi-donor Seurat RDS
#   OUTPUT_DATA_DIR folder for the final SpatialCellChat RDS files
#   CONDITION_ID    condition to process: control or disease
#   SIGNALING_TYPE  signalling class to process: contact or secreted
#
# Example:
# PROJECT_DIR=/path/to/project INPUT_RDS=/path/to/object.rds \
# OUTPUT_DATA_DIR=/path/to/output CONDITION_ID=control \
# SIGNALING_TYPE=contact Rscript this_script.R
#
# If donor IDs or condition groups change:
#   1. Update condition_donors below to match obj@meta.data$donor.
#   2. Update the condition and signalling-task mapping in the Myriad job script.
#   3. Submit one task for each condition and signalling-class combination.

# Load the packages used for SpatialCellChat analysis and sparse matrices.
suppressPackageStartupMessages({
  library(SpatialCellChat)
  library(Matrix)
  library(Seurat)
})

options(
  stringsAsFactors = FALSE,
  future.globals.maxSize = 16 * 1024^3
)

# Run sequentially because SpatialCellChat progress handlers can conflict with
# parallel future plans on a cluster node.
future::plan("sequential")

# ---- Myriad inputs and outputs ----

# Paths and run settings are supplied by the job script through environment
# variables. The defaults allow the script to run from the project directory.
project_dir <- Sys.getenv("PROJECT_DIR", unset = getwd())

# Keep communication within each donor; model parameters are unchanged.
# Include Scripts/spatial_boundary_patch/boundary_patch.R when copying to Myriad.
source(file.path(project_dir, "Scripts", "spatial_boundary_patch", "boundary_patch.R"))

input_rds <- Sys.getenv(
  "INPUT_RDS",
  unset = file.path(project_dir, "Data", "Spatial_Xenium_six_donors_Myometrium.rds")
)
output_dir <- Sys.getenv(
  "OUTPUT_DATA_DIR",
  unset = file.path(project_dir, "Output", "Data", "multi_sample_cellchat_scale5")
)
condition_id <- tolower(Sys.getenv("CONDITION_ID", unset = ""))
signal_type <- tolower(Sys.getenv("SIGNALING_TYPE", unset = ""))
pathway_thresh <- as.numeric(Sys.getenv("PATHWAY_THRESH", unset = "0.05"))

# Define the donors included in each condition-level analysis.
condition_donors <- list(
  control = c("FVB", "FVQ"),
  disease = c("FCM", "FEP", "FVS", "FAM")
)
stopifnot(file.exists(input_rds))
stopifnot(condition_id %in% names(condition_donors))
stopifnot(signal_type %in% c("contact", "secreted"))
stopifnot(is.finite(pathway_thresh), pathway_thresh > 0, pathway_thresh <= 1)

donors <- condition_donors[[condition_id]]
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# ---- Ligand-receptor databases ----

# Retain the project's custom CLEC11A-KIT secreted-signalling hypothesis.
make_db <- function(signal_type) {
  custom_lr <- data.frame(
    ligand = "CLEC11A",
    receptor = "KIT",
    pathway_name = "CLEC11A",
    interaction_name = "CLEC11A_KIT",
    interaction_name_2 = "CLEC11A - KIT",
    annotation = "Secreted Signaling",
    evidence = paste(
      "NicheNet-predicted EVT-to-artery interaction;",
      "Greenbaum et al., Nature 2023, Fig. 6h;",
      "doi:10.1038/s41586-023-06298-9"
    ),
    stringsAsFactors = FALSE
  )
  custom_db <- SpatialCellChat::updateCellChatDB(
    db = custom_lr,
    merged = TRUE,
    species_target = "human"
  )

  switch(
    signal_type,
    contact = SpatialCellChat::subsetDB(
      CellChatDB.human,
      search = "Cell-Cell Contact",
      key = "annotation"
    ),
    secreted = SpatialCellChat::subsetDB(
      custom_db,
      search = "Secreted Signaling",
      key = "annotation"
    )
  )
}

# Use the same file naming scheme as the downstream comparison workflow.
output_path <- function() {
  suffix <- switch(
    signal_type,
    contact = "contactRange20",
    secreted = "secreted_range250"
  )
  file.path(
    output_dir,
    paste0("cellchat_", condition_id, "_multi_", suffix, "_final.rds")
  )
}

# Write to a temporary file first so that an interrupted job does not leave a
# partial final RDS.
save_rds <- function(object, path) {
  tmp <- paste0(path, ".tmp.", Sys.getpid())
  saveRDS(object, tmp)
  stopifnot(file.exists(tmp), file.info(tmp)$size > 0)
  stopifnot(file.rename(tmp, path))
}

# ---- Network centrality ----

# Use SpatialCellChat's degree-only calculation and reshape in R because its
# public wrapper requires Python/NumPy even for this R-only calculation.
add_centrality <- function(chat) {
  metrics <- c("outdeg_unweighted", "indeg_unweighted", "outdeg", "indeg", "page_rank")

  for (slot_name in c("net", "netP")) {
    slot_data <- methods::slot(chat, slot_name)
    prob <- slot_data$prob
    stopifnot(length(dim(prob)) == 3L)
    if (!is.null(slot_data$pval)) {
      prob[slot_data$pval >= pathway_thresh] <- 0
    }

    # An empty pathway set is valid: retain an array with zero pathways.
    group_centr <- array(
      0, dim = c(length(metrics), dim(prob)[1], dim(prob)[3]),
      dimnames = list(metrics, dimnames(prob)[[1]], dimnames(prob)[[3]])
    )
    for (i in seq_len(dim(prob)[3])) {
      network <- matrix(prob[, , i], nrow = dim(prob)[1], ncol = dim(prob)[2])
      group_centr[, , i] <- SpatialCellChat:::computeCentralityLocal(
        network, degree.only = TRUE
      )
    }
    slot_data$centr <- group_centr

    # Keep individual-cell networks sparse and use the same node order as prob.cell.
    cell_networks <- slot_data$tmp$prob.cell
    stopifnot(!is.null(cell_networks), !is.null(slot_data$prob.cell))
    cell_names <- dimnames(slot_data$prob.cell)[[1]]
    cell_centr <- array(
      0, dim = c(length(metrics), dim(slot_data$prob.cell)[1], length(cell_networks)),
      dimnames = list(metrics, cell_names, names(cell_networks))
    )
    for (i in seq_along(cell_networks)) {
      cell_centr[, , i] <- SpatialCellChat:::computeCentralityLocal(
        cell_networks[[i]], degree.only = TRUE
      )
    }
    slot_data$centr.cell <- cell_centr
    methods::slot(chat, slot_name) <- slot_data
  }
  chat
}

# ---- Load and subset the six-donor Seurat object ----

obj <- readRDS(input_rds)
required_cols <- c("donor", "CellTypeManual.l2", "centroid_X_1", "centroid_X_2")
stopifnot(all(required_cols %in% colnames(obj@meta.data)))
stopifnot("Xenium" %in% Seurat::Assays(obj))
stopifnot(all(donors %in% unique(as.character(obj@meta.data$donor))))

# Keep only the donors assigned to this condition.
cells <- rownames(obj@meta.data)[obj@meta.data$donor %in% donors]
obj <- subset(obj, cells = cells)

# ---- Prepare the multi-sample expression data ----

# Normalize the combined condition subset and join Seurat v5 assay layers.
DefaultAssay(obj) <- "Xenium"
obj <- Seurat::NormalizeData(
  obj,
  assay = "Xenium",
  normalization.method = "LogNormalize",
  scale.factor = 10000,
  verbose = FALSE
)
if (inherits(obj[["Xenium"]], "Assay5")) {
  obj <- SeuratObject::JoinLayers(obj, assay = "Xenium")
}

# The boundary correction uses samples to keep donor coordinates apart;
# labels define the cell-group identity.
obj$samples <- factor(as.character(obj$donor), levels = donors)
obj$labels <- factor(obj$CellTypeManual.l2)

# Supply the Seurat v5 data layer as a sparse expression matrix. Cell metadata
# and coordinates must follow the same column order.
expr <- SeuratObject::LayerData(obj, assay = "Xenium", layer = "data")
stopifnot(setequal(colnames(expr), colnames(obj)))
meta <- obj@meta.data[colnames(expr), , drop = FALSE]
coords <- meta[colnames(expr), c("centroid_X_1", "centroid_X_2")]
colnames(coords) <- c("x", "y")
stopifnot(all(is.finite(as.matrix(coords))), !anyNA(meta$labels))

# Xenium coordinates are already in micrometres. Each donor therefore uses a
# ratio of 1 and a tolerance of 5 micrometres.
chat <- SpatialCellChat::createSpatialCellChat(
  object = expr,
  meta = meta,
  group.by = "labels",
  datatype = "spatial",
  coordinates = coords,
  spatial.factors = data.frame(
    ratio = rep(1, length(donors)),
    tol = rep(5, length(donors)),
    row.names = donors
  )
)

# Keep only genes represented in the selected ligand-receptor database.
chat@DB <- make_db(signal_type)
chat <- SpatialCellChat::subsetData(chat)

# The Xenium panel is small, so retain signalling genes detected in at least
# 10 cells instead of selecting spatially variable genes.
expressed_cells <- Matrix::rowSums(chat@data.signaling > 0)
keep_genes <- names(expressed_cells[expressed_cells >= 10])
stopifnot(length(keep_genes) > 0)

# Run ALRA preprocessing, then supply the small-panel feature set directly.
set.seed(1L)
chat <- SpatialCellChat::preProcessing(chat)
chat@var.features$features <- keep_genes
chat@var.features$features.info <- data.frame(
  features = names(expressed_cells),
  n_cells_expressed = as.numeric(expressed_cells),
  selected = expressed_cells >= 10,
  row.names = names(expressed_cells),
  stringsAsFactors = FALSE
)
chat <- SpatialCellChat::identifyOverExpressedInteractions(
  chat,
  variable.both = FALSE
)

# ---- Infer cell-cell communication ----

# Compute individual-cell ligand-receptor probabilities. Both analyses use a
# 250-micrometre interaction range; contact signalling also requires spatial
# contact within 20 micrometres. Retain the project's multi-sample distance
# scale of 5.0 for both conditions.
chat <- switch(
  signal_type,
  contact = computeCommunProb_boundary(
    chat,
    distance.use = TRUE,
    scale.distance = 5.0,
    contact.dependent = TRUE,
    interaction.range = 250,
    contact.range = 20
  ),
  secreted = computeCommunProb_boundary(
    chat,
    distance.use = TRUE,
    scale.distance = 5.0,
    contact.dependent = FALSE,
    interaction.range = 250
  )
)

# Filter individual-cell links before averaging by source and target cell type.
chat <- SpatialCellChat::filterProbability(chat)
chat <- SpatialCellChat::filterCommunication(
  chat, min.cells = NULL, min.links = 10, min.cells.sr = 10
)
chat <- SpatialCellChat::computeAvgCommunProb(
  chat,
  avg.type = "avg",
  min.percent = 0.1,
  min.cells.sr = 10,
  do.permutation = TRUE,
  nboot = 100,
  seed.use = 1L
)
chat <- SpatialCellChat::filterCommunication(
  chat, min.cells = 10, min.links = NULL, min.cells.sr = NULL
)

# Infer signalling-pathway probabilities at both cell-group and individual-cell
# levels, then aggregate networks and compute centrality at both levels.
chat <- SpatialCellChat::computeCommunProbPathway(
  chat,
  thresh = pathway_thresh,
  do.group = TRUE,
  do.cell = TRUE
)
chat <- SpatialCellChat::aggregateNet(chat, thresh = pathway_thresh)
chat <- add_centrality(chat)

# Stop before saving if individual-cell pathway results are missing.
stopifnot("pathways.cell" %in% names(chat@netP))
stopifnot("prob.cell" %in% names(chat@netP))
stopifnot("tmp" %in% names(chat@netP))
stopifnot("prob.cell" %in% names(chat@netP$tmp))

stopifnot(all(c("centr", "centr.cell") %in% names(chat@net)))
stopifnot(all(c("centr", "centr.cell") %in% names(chat@netP)))

chat@options$reproduction <- list(
  donors = donors, condition = condition_id, signal = signal_type, seed = 1L,
  pathway_thresh = pathway_thresh,
  input_md5 = unname(tools::md5sum(input_rds)),
  package = utils::packageDescription("SpatialCellChat")[c("Version", "RemoteSha")]
)
save_rds(chat, output_path())
writeLines(capture.output(sessionInfo()), file.path(
  output_dir, paste0("session_", condition_id, "_", signal_type, ".txt")
))
