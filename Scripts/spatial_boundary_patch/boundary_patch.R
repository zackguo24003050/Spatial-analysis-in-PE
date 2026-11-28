# Project-local patch for SpatialCellChat 0.1.0, commit
# be88f300464cf970b36a6165ea7d2e41a47a7511 (upstream GPL-3).
# Does not modify the installed namespace or change label permutations.

# Match each donor to its coordinate conversion and distance tolerance.
boundary_parameter <- function(value, sample, factor.names, name) {
  if (length(value) == 1L) return(rep(value, length(sample)))
  if (is.null(names(value))) names(value) <- factor.names
  if (is.null(names(value)) || anyDuplicated(names(value)) ||
      !all(sample %in% names(value))) {
    stop(name, " must be scalar or named by samples in spatial.factors")
  }
  unname(value[sample])
}

boundary_domains <- function(meta, boundary.by = "samples") {
  fields <- unique(c("samples", boundary.by))
  stopifnot(all(fields %in% names(meta)))
  if (anyNA(meta[, fields, drop = FALSE])) {
    stop("Missing sample or independent spatial-domain identifiers")
  }
  # Integer codes keep repeated or punctuation-containing ROI names distinct.
  codes <- lapply(meta[fields], function(x) match(x, unique(x)))
  do.call(interaction, c(unname(codes), list(drop = TRUE, lex.order = TRUE)))
}

# Build neighbours separately for each donor or independent section.
computeCellDistance_boundary <- function(coordinates, interaction.range = 250,
                                         contact.range = 10, ratio = 1, tol = 5,
                                         domains, samples = domains) {
  xy <- as.matrix(coordinates)
  stopifnot(ncol(xy) == 2L, all(is.finite(xy)), nrow(xy) > 0L,
            length(domains) == nrow(xy), length(samples) == nrow(xy),
            !anyNA(domains), !anyNA(samples))
  domains <- as.character(domains)
  samples <- as.character(samples)
  ids <- split(seq_len(nrow(xy)), factor(domains, levels = unique(domains)))
  result <- lapply(ids, function(idx) {
    sample <- unique(samples[idx])
    if (length(sample) != 1L) stop("A spatial domain cannot contain multiple donors")
    r <- if (length(ratio) == 1L) ratio else ratio[[sample]]
    t <- if (length(tol) == 1L) tol else tol[[sample]]
    stopifnot(length(r) == 1L, is.finite(r), r > 0,
              length(t) == 1L, is.finite(t), t >= 0)
    # Exact radius search avoids allocating a dense donor-by-donor matrix.
    nn <- BiocNeighbors::findNeighbors(
      xy[idx, , drop = FALSE], threshold = (interaction.range + t) / r,
      BNPARAM = BiocNeighbors::KmknnParam()
    )
    i <- unlist(nn$index, use.names = FALSE)
    j <- rep(seq_along(idx), lengths(nn$index))
    x <- unlist(nn$distance, use.names = FALSE)
    keep <- x > 0 & x <= (interaction.range + t) / r
    list(i = idx[i[keep]], j = idx[j[keep]], x = x[keep] * r,
         contact = x[keep] * r <= contact.range + t)
  })
  field <- function(nm) unlist(lapply(result, `[[`, nm), use.names = FALSE)
  i <- field("i"); j <- field("j"); x <- field("x")
  contact <- field("contact")
  rm(result, field)
  dims <- rep(nrow(xy), 2L)
  distance <- Matrix::sparseMatrix(i = i, j = j, x = x, dims = dims)
  adjacency <- Matrix::sparseMatrix(i = i[contact], j = j[contact],
                                    x = rep(1, sum(contact)), dims = dims)
  Matrix::diag(adjacency) <- 1
  list(d.spatial = distance, adj.contact = adjacency)
}

boundary_graph <- function(object, coordinates, ratio, tol, interaction.range,
                           contact.range, boundary.by) {
  cells <- colnames(object@data.signaling)
  stopifnot(identical(rownames(object@meta), cells),
            identical(rownames(coordinates), cells),
            all(c("samples", boundary.by) %in% names(object@meta)))
  meta <- object@meta
  samples <- as.character(meta$samples)
  domains <- boundary_domains(meta, boundary.by)
  factor.names <- rownames(object@images$spatial.factors)
  sample.ids <- unique(samples)
  ratio <- setNames(boundary_parameter(ratio, sample.ids, factor.names, "ratio"), sample.ids)
  tol <- setNames(boundary_parameter(tol, sample.ids, factor.names, "tol"), sample.ids)
  computeCellDistance_boundary(coordinates, interaction.range, contact.range,
                               ratio, tol, domains, samples)
}

sparse_edge_indices <- function(mat) {
  list(i = mat@i + 1L, j = rep.int(seq_len(ncol(mat)), diff(mat@p)))
}

# Calculate the original L-R formula only where a spatial edge exists.
masked_crossprod <- function(x, y, spatial) {
  # Only candidate edges survive multiplication by P.spatial. Evaluate the
  # same outer product there, without materializing all n_cells^2 pairs.
  edge <- sparse_edge_indices(spatial)
  i <- edge$i; j <- edge$j
  values <- as.numeric(x)[i] * as.numeric(y)[j]
  keep <- values != 0
  Matrix::sparseMatrix(i = i[keep], j = j[keep], x = values[keep],
                       dims = dim(spatial))
}

fast_hill <- function(dataLR, Kh, n) {
  powered <- dataLR@x^n
  dataLR@x <- powered / (Kh^n + powered)
  dataLR
}

fast_cofactor_product <- function(SparseMat, DenseVec) {
  edge <- sparse_edge_indices(SparseMat)
  SparseMat@x <- SparseMat@x * (as.numeric(DenseVec)[edge$i] * as.numeric(DenseVec)[edge$j])
  SparseMat
}

replace_call_once <- function(fun, old, new) {
  hits <- 0L
  walk <- function(node) {
    if (identical(node, old)) {
      hits <<- hits + 1L
      return(new)
    }
    if (is.call(node) || is.expression(node)) {
      for (k in seq_along(node)) {
        # Missing arguments (e.g. matrix[i, ]) are symbols too.
        if (!identical(node[[k]], quote(expr = ))) node[k] <- list(walk(node[[k]]))
      }
    }
    node
  }
  body(fun) <- walk(body(fun))
  if (hits != 1L) stop("Source mismatch: expected exactly one kernel call, got ", hits)
  fun
}

# Return a private computeCommunProb function; the installed package stays unchanged.
make_boundary_compute <- function(boundary.by = "samples", sparse.kernel = TRUE) {
  namespace <- asNamespace("SpatialCellChat")
  sha <- utils::packageDescription("SpatialCellChat")$RemoteSha
  if (!identical(sha, "be88f300464cf970b36a6165ea7d2e41a47a7511")) {
    stop("Patch has only been validated against SpatialCellChat be88f300")
  }
  fun <- get("computeCommunProb", namespace)
  env <- new.env(parent = namespace)
  env$boundary.by <- boundary.by
  env$boundary_graph <- boundary_graph
  # One explicit source substitution supplies metadata to the spatial graph.
  fun <- replace_call_once(fun,
    quote(computeCellDistance(coordinates = data.spatial, ratio = ratio,
      interaction.range = interaction.range, contact.range = contact.range, tol = tol)),
    quote(boundary_graph(object, data.spatial, ratio, tol, interaction.range,
                         contact.range, boundary.by)))
  if (sparse.kernel) {
    fun <- replace_call_once(fun, quote(Matrix::crossprod(x_, y_)),
                            quote(masked_crossprod(x_, y_, P.spatial)))
    env$masked_crossprod <- masked_crossprod
    env$HillFunctionFordataLR <- fast_hill
    env$myElementwiseProduct <- fast_cofactor_product
  }
  env$createPspatialFrom_dspatial <- function(d.spatial, distance.use = TRUE) {
    if (!length(d.spatial@x)) {
      if (distance.use) stop("No positive within-domain distances; spatial scaling is undefined")
      Matrix::diag(d.spatial) <- 1
      return(d.spatial)
    }
    get("createPspatialFrom_dspatial", namespace)(d.spatial, distance.use)
  }
  environment(fun) <- env
  fun
}

# Use in place of computeCommunProb; all model arguments pass through unchanged.
# Independent sections can be separated with boundary.by = c("samples", "section_id").
computeCommunProb_boundary <- function(object, ..., boundary.by = "samples") {
  compute <- make_boundary_compute(boundary.by = boundary.by)
  object <- compute(object, ...)
  assert_no_cross_edges(object, boundary.by = boundary.by)
  object
}

edge_stats <- function(chat, domain = chat@meta$samples) {
  arr <- chat@net$prob.cell
  stopifnot(length(domain) == nrow(chat@meta), !anyNA(domain),
            identical(dimnames(arr)[[1]], rownames(chat@meta)),
            identical(dimnames(arr)[[2]], rownames(chat@meta)))
  cross <- domain[arr$i] != domain[arr$j]
  c(nonzero_entries = sum(arr$x != 0), cross_entries = sum(cross & arr$x != 0),
    cell_weight = sum(arr$x), cross_weight = sum(arr$x[cross]))
}

# Check both stored graph formats and both L-R probability representations.
assert_no_cross_edges <- function(chat, domain = NULL, boundary.by = "samples") {
  cells <- colnames(chat@data.signaling)
  if (is.null(domain)) domain <- boundary_domains(chat@meta, boundary.by)
  stopifnot(identical(rownames(chat@meta), cells))
  stats <- edge_stats(chat, domain)
  audit <- function(mat) {
    edge <- sparse_edge_indices(mat)
    nonzero <- mat@x != 0
    c(nonzero = sum(nonzero), cross = sum(nonzero & domain[edge$i] != domain[edge$j]))
  }
  out <- lapply(chat@images$result.computeCellDistance, audit)
  out <- c(out, lapply(chat@net$tmp$prob.cell, audit))
  if (any(vapply(out, function(x) x[["cross"]] != 0, logical(1)))) {
    stop("Cross-domain edges detected")
  }
  stopifnot(stats[["cross_entries"]] == 0)
  invisible(out)
}

# Recompute cell-group roles, keeping singleton groups as matrices.
group_centrality <- function(chat, thresh = 0.05) {
  metrics <- c("outdeg_unweighted", "indeg_unweighted", "outdeg", "indeg", "page_rank")
  for (slot.name in c("net", "netP")) {
    net <- methods::slot(chat, slot.name)
    prob <- net$prob
    if (!is.null(net$pval)) prob[net$pval >= thresh] <- 0
    centr <- array(0, c(length(metrics), dim(prob)[1], dim(prob)[3]),
                   dimnames = list(metrics, dimnames(prob)[[1]], dimnames(prob)[[3]]))
    for (k in seq_len(dim(prob)[3])) {
      network <- matrix(prob[, , k], nrow = dim(prob)[1], ncol = dim(prob)[2])
      centr[, , k] <- SpatialCellChat:::computeCentralityLocal(network, degree.only = TRUE)
    }
    net$centr <- centr
    methods::slot(chat, slot.name) <- net
  }
  chat
}
