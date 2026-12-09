# Hooks are named R functions for conversions the op list cannot express.
# Signature: function(node, params, ctx) -> data for the part, or
# .hook_result(data, to = list(...)) to also set target keys that depend on
# the data. ctx$x is the source object; ctx$add_loss() records losses that
# depend on the data (e.g. a recovered parameter).

.HOOKS <- list(
    seurat_graph_to_nn = list(
        fn = function(node, params, ctx) .hook_graph_to_nn(node, params, ctx),
        packages = c("Matrix", "SeuratObject"),
        description = "Seurat Graph -> nearest-neighbour edges; type, name and k from the FindNeighbors record"
    ),
    seurat_visium_to_um = list(
        fn = function(node, params, ctx) .hook_visium_to_um(node, params, ctx),
        packages = c("Seurat", "SeuratObject"),
        description = "VisiumV1/V2 spot/bin centers in full-resolution pixels -> microns"
    ),
    anndata_distances_to_nn = list(
        fn = function(node, params, ctx) .hook_distances_to_nn(node, params, ctx),
        packages = c("hdf5r", "Matrix"),
        description = "AnnData obsp kNN distances (+ connectivities) -> nearest-neighbour edges with a connectivity column; name and k from the uns neighbors record"
    ),
    seurat_reduction_misc = list(
        fn = function(node, params, ctx) .hook_seurat_reduction_misc(node, params, ctx),
        packages = "SeuratObject",
        description = "Seurat reduction loadings and standard deviations -> dimObj misc (as runPCA stores them)"
    ),
    anndata_pca_misc = list(
        fn = function(node, params, ctx) .hook_anndata_pca_misc(node, params, ctx),
        packages = "hdf5r",
        description = "AnnData varm/PCs and uns/pca/variance -> dimObj misc of X_pca"
    ),
    anndata_spatial_network = list(
        fn = function(node, params, ctx) .hook_anndata_spatial_network(node, params, ctx),
        packages = c("hdf5r", "Matrix"),
        description = "AnnData obsp spatial graph (squidpy) -> spatial network; Giotto name from the spatial_neighbors record"
    ),
    spe_reduction_misc = list(
        fn = function(node, params, ctx) .hook_spe_reduction_misc(node, params, ctx),
        packages = "SingleCellExperiment",
        description = "scater reduction attributes (rotation, varExplained) -> dimObj misc"
    ),
    spe_visium_to_um = list(
        fn = function(node, params, ctx) .hook_spe_visium_to_um(node, params, ctx),
        packages = "SpatialExperiment",
        description = "VisiumIO spot/bin centers in full-resolution pixels -> microns"
    ),
    sf_to_vertices = list(
        fn = function(node, params, ctx) .hook_sf_to_vertices(node, params, ctx),
        packages = "sf",
        description = "sf polygons (SFE colGeometry) -> vertex table x, y, poly_ID"
    ),
    listw_to_network = list(
        fn = function(node, params, ctx) .hook_listw_to_network(node, params, ctx),
        packages = "SpatialExperiment",
        description = "spdep listw (SFE spatialGraph) -> spatial network edges, distances from spatialCoords"
    ),
    giotto_polygons_to_vertices = list(
        fn = function(node, params, ctx) .hook_polygons_to_vertices(node),
        packages = c("GiottoClass", "terra"),
        description = "giottoPolygon (in memory or GiottoDisk) -> vertex table x, y, cell"
    ),
    giotto_points_to_molecules = list(
        fn = function(node, params, ctx) .hook_points_to_molecules(node),
        packages = c("GiottoClass", "terra"),
        description = "giottoPoints (in memory or GiottoDisk) -> molecule table x, y, gene for a Seurat FOV"
    ),
    giotto_nn_to_graph = list(
        fn = function(node, params, ctx) .hook_nn_to_graph(node, params, ctx),
        packages = c("GiottoClass", "Matrix"),
        description = "Giotto nearest-neighbour edges -> cells x cells adjacency for a Seurat Graph"
    ),
    giotto_polygons_to_sf = list(
        fn = function(node, params, ctx) .hook_polygons_to_sf(node),
        packages = c("GiottoClass", "terra", "sf"),
        description = "giottoPolygon (in memory or GiottoDisk) -> sf polygons named by cell, image space (y down)"
    ),
    giotto_points_to_table = list(
        fn = function(node, params, ctx) .points_table(node),
        packages = c("GiottoClass", "terra"),
        description = "giottoPoints (in memory or GiottoDisk) -> transcript table x, y, feat_ID"
    ),
    giotto_image_to_array = list(
        fn = function(node, params, ctx) .hook_giotto_image_to_array(node, params, ctx),
        packages = c("GiottoClass", "terra"),
        description = "giottoLargeImage -> RGB array from the origin and its scale (px per unit)"
    ),
    seurat_visium_image = list(
        fn = function(node, params, ctx) .hook_seurat_visium_image(node, params, ctx),
        packages = c("SeuratObject", "terra"),
        description = "VisiumV1/V2 lowres image -> SpatRaster placed in the locs units"
    ),
    spe_image = list(
        fn = function(node, params, ctx) .hook_spe_image(node, params, ctx),
        packages = c("SpatialExperiment", "terra"),
        description = "SpatialExperiment imgData image -> SpatRaster in spatialCoords units"
    ),
    spe_visium_image = list(
        fn = function(node, params, ctx) .hook_spe_image(node, params, ctx, to_um = TRUE),
        packages = c("SpatialExperiment", "terra"),
        description = "VisiumIO imgData image -> SpatRaster in microns"
    ),
    anndata_spatial_image = list(
        fn = function(node, params, ctx) .hook_anndata_spatial_image(node, params, ctx),
        packages = "terra",
        description = "scanpy uns/spatial hires/lowres image -> SpatRaster in obsm/spatial units"
    ),
    spe_colpair_to_network = list(
        fn = function(node, params, ctx) .hook_colpair_to_network(node, params, ctx),
        packages = "SingleCellExperiment",
        description = "colPair SelfHits -> network edges; Giotto name and type from metadata when present"
    )
)

#' @title Registered mapping hooks
#' @name hookRegistry
#' @description List the hooks a mapping can reference, the packages each
#' needs and whether those packages are installed.
#' @returns data.frame with columns `hook`, `packages`, `available`,
#' `description`
#' @examples
#' hookRegistry()
#' @export
hookRegistry <- function() {
    data.frame(
        hook = names(.HOOKS),
        packages = vapply(.HOOKS, function(h) paste(h$packages, collapse = ", "), character(1)),
        available = vapply(.HOOKS, function(h) {
            all(vapply(h$packages, requireNamespace, logical(1), quietly = TRUE))
        }, logical(1)),
        description = vapply(.HOOKS, `[[`, character(1), "description"),
        row.names = NULL, stringsAsFactors = FALSE
    )
}

.hook_get <- function(name) {
    h <- .HOOKS[[name]]
    if (is.null(h)) stop(wrap_txt(sprintf("Unknown hook '%s'", name)), call. = FALSE)
    for (p in h$packages) package_check(p)
    h$fn
}

.hook_result <- function(data, to = list()) {
    structure(list(data = data, to = to), class = "giottoHookResult")
}

# Edges from a (possibly self-including) sparse adjacency; self edges are
# dropped. A binary graph is a kNN, a weighted one an sNN. When Seurat's
# FindNeighbors record lists this graph, the network is named
# "<type>.<reduction>", k comes from k.param (which counts the cell itself)
# and kNN distances are recomputed in the recorded reduction, dims and metric;
# weights then follow Giotto's 1 / (1 + distance). Without a record the Seurat
# graph name is kept and distances/weights are NA.
.hook_graph_to_nn <- function(node, params, ctx) {
    m <- methods::as(node, "CsparseMatrix")
    ids <- rownames(m)
    if (is.null(ids)) stop(wrap_txt("Graph has no cell names"), call. = FALSE)
    tr <- Matrix::summary(m)
    keep <- tr$i != tr$j
    n_self <- sum(!keep)
    tr <- tr[keep, , drop = FALSE]
    binary <- all(tr$x == 1)
    nn_type <- if (binary) "kNN" else "sNN"
    edges <- data.table::data.table(from = ids[tr$i], to = ids[tr$j],
        weight = NA_real_, distance = NA_real_)

    graph <- ctx$part_spec$to$name %null% params$nn_graph
    rec <- .seurat_neighbors_record(ctx$x, graph)
    if (!is.null(rec)) {
        name <- paste(nn_type, rec$reduction, sep = ".")
        k_note <- if (binary && !is.null(rec$k.param)) {
            sprintf("; k = %d neighbours (k.param %d includes the cell itself)",
                as.integer(rec$k.param) - 1L, as.integer(rec$k.param))
        } else ""
        ctx$add_loss("recovered_from_parameters", "name", sprintf(
            "%s built by %s on '%s'%s", graph, rec$command, rec$reduction, k_note))
    } else {
        name <- graph
        ctx$add_loss("ambiguous", "name", sprintf(
            "no FindNeighbors record for %s; its reduction is unknown, Seurat name kept", graph))
        if (binary) {
            k <- stats::median(tabulate(tr$i, nbins = nrow(m)))
            ctx$add_loss("recovered_from_parameters", "k", sprintf(
                "k = %s recovered from out-degree (%d self edges removed)", k, n_self))
        }
    }

    if (binary && !is.null(rec)) {
        d <- .neighbor_distances(ctx$x, rec, edges$from, edges$to)
        edges$distance <- d$distance
        edges$weight <- 1 / (1 + d$distance)
        ctx$add_loss("recovered_from_parameters", "distance", sprintf(
            "recomputed in %s dims %s (%s%s); weight = 1 / (1 + distance) replaces the binary adjacency",
            rec$reduction, d$dims, d$metric, if (isTRUE(d$l2)) ", L2-normalised" else ""))
    } else {
        ctx$add_loss("dropped", "distance", if (binary) {
            "Seurat graphs store adjacency only and no FindNeighbors record gives the space; distances are NA"
        } else {
            "sNN graphs carry shared-neighbour weights, not distances; distances are NA"
        })
        ctx$add_loss("dropped", "weight", "Giotto derives weights from distances; weights are NA")
    }
    .hook_result(edges, to = list(nn_type = nn_type, name = name))
}

# distances between neighbour pairs in the space FindNeighbors used
.neighbor_distances <- function(x, rec, from, to) {
    SO <- asNamespace("SeuratObject")
    emb <- SO$Embeddings(x, reduction = rec$reduction)
    dims <- rec$dims %null% seq_len(ncol(emb))
    emb <- emb[, dims, drop = FALSE]
    l2 <- isTRUE(rec$l2.norm)
    if (l2) emb <- emb / sqrt(rowSums(emb^2))
    metric <- rec$annoy.metric %null% "euclidean"
    a <- emb[from, , drop = FALSE]
    b <- emb[to, , drop = FALSE]
    distance <- switch(metric,
        euclidean = sqrt(rowSums((a - b)^2)),
        cosine = sqrt(pmax(0, 2 - 2 * rowSums(a * b) / sqrt(rowSums(a^2) * rowSums(b^2)))),
        manhattan = rowSums(abs(a - b)),
        stop(wrap_txt(sprintf("Unsupported FindNeighbors metric '%s'", metric)), call. = FALSE)
    )
    rng <- range(dims)
    list(distance = unname(distance), metric = metric, l2 = l2,
        dims = if (identical(dims, seq(rng[1], rng[2]))) sprintf("%d:%d", rng[1], rng[2]) else
            paste(dims, collapse = ","))
}

# the FindNeighbors command that produced `graph`, or NULL
.seurat_neighbors_record <- function(x, graph) {
    if (is.null(x) || is.null(graph)) return(NULL)
    SO <- asNamespace("SeuratObject")
    cmds <- grep("^FindNeighbors\\.", SO$Command(x), value = TRUE)
    for (cmd in rev(cmds)) {
        prm <- methods::slot(SO$Command(x, command = cmd), "params")
        if (graph %in% prm$graph.name) {
            return(list(command = cmd, reduction = prm$reduction, k.param = prm$k.param,
                dims = prm$dims, annoy.metric = prm$annoy.metric, l2.norm = prm$l2.norm))
        }
    }
    NULL
}

# VisiumV2 centers are full-resolution pixels. Visium HD bins: the image's
# "spot" scale factor is the bin size in pixels, and the bin size in microns
# is in the image/assay name Load10X_Spatial gives it ("slice1.016um").
# Standard Visium: spots sit on a 100 um center-to-center grid, so the pixel
# size comes from the measured nearest-neighbour spacing.
.hook_visium_to_um <- function(node, params, ctx) {
    u <- .visium_um_per_px(node, params, ctx)
    ctx$add_loss("recovered_from_parameters", "units", u$how)
    xy <- u$xy
    xy$x <- xy$x * u$um
    xy$y <- xy$y * u$um
    xy
}

# microns per full-resolution pixel of a VisiumV1 / VisiumV2 image (1 for
# coordinates giottoToSeurat() wrote, already in Giotto units)
.visium_um_per_px <- function(node, params, ctx) {
    if (methods::is(node, "VisiumV1")) {
        # VisiumV1 keeps full-resolution imagerow (y) / imagecol (x)
        v1 <- asNamespace("SeuratObject")$GetTissueCoordinates(node, scale = NULL)
        xy <- data.frame(x = v1$imagecol, y = v1$imagerow, cell = rownames(v1),
            stringsAsFactors = FALSE)
    } else {
        xy <- asNamespace("SeuratObject")$GetTissueCoordinates(node)
    }
    if (!is.null(tryCatch(methods::slot(ctx$x, "misc")$giottoConnect, error = function(e) NULL))) {
        return(list(um = 1, xy = xy, how = "coordinates written by giottoToSeurat(), kept in Giotto units"))
    }
    sf <- methods::slot(node, "scale.factors")
    bin <- regmatches(params$image, regexpr("(?<=\\.)\\d+(?=um$)", params$image, perl = TRUE))
    if (length(bin)) {
        um_per_px <- as.numeric(bin) / sf[["spot"]]
        how <- sprintf("%s um bins / spot scale factor %.4f px", bin, sf[["spot"]])
    } else {
        nn_px <- .median_nn_spacing(as.matrix(xy[, c("x", "y")]))
        um_per_px <- 100 / nn_px
        how <- sprintf("100 um spot pitch / measured spacing %.2f px", nn_px)
    }
    list(um = um_per_px, xy = xy, how = sprintf("%.5f um per px (%s)", um_per_px, how))
}

# median distance from a sample of points to their nearest neighbour among all
# points
.median_nn_spacing <- function(m, n = 500L) {
    m <- as.matrix(m)[, 1:2, drop = FALSE]
    use <- if (nrow(m) > n) as.integer(seq(1L, nrow(m), length.out = n)) else seq_len(nrow(m))
    nn <- vapply(use, function(i) {
        d2 <- (m[, 1] - m[i, 1])^2 + (m[, 2] - m[i, 2])^2
        d2[i] <- Inf
        sqrt(min(d2))
    }, numeric(1))
    stats::median(nn)
}

# outer ring vertices of each polygon (holes are dropped), in Giotto's
# y-up convention; the mapping's ops flip y back
.hook_polygons_to_vertices <- function(node) {
    sv <- if (inherits(node[], "SpatVector")) node[] else GiottoClass::as.terra(node[])
    geo <- as.data.frame(terra::geom(sv))
    geo <- geo[geo$hole == 0 & geo$part == 1, , drop = FALSE]
    data.frame(x = geo$x, y = geo$y, cell = sv$poly_ID[geo$geom], stringsAsFactors = FALSE)
}

# Seurat kNN graphs are binary and count each cell as its own neighbour;
# sNN graphs carry the edge weights
.hook_nn_to_graph <- function(node, params, ctx) {
    cells <- GiottoClass::spatIDs(ctx$x, spat_unit = params$spat_unit)
    e <- as.data.frame(node)
    i <- match(e$from, cells)
    j <- match(e$to, cells)
    to <- ctx$part_spec$to
    knn <- if (!is.null(to$nn_type)) identical(to$nn_type, "kNN") else grepl("_nn$", to$graph %null% "")
    if (knn) {
        i <- c(i, seq_along(cells))
        j <- c(j, seq_along(cells))
        x <- rep(1, length(i))
        ctx$add_loss("estimated", "weight", "kNN graph written as binary adjacency with self edges (Seurat convention); distances dropped")
    } else {
        x <- e$weight
        ctx$add_loss("ambiguous", "weight", "Giotto sNN weights are not Seurat's Jaccard shared-neighbour weights")
    }
    m <- Matrix::sparseMatrix(i = i, j = j, x = x, dims = c(length(cells), length(cells)),
        dimnames = list(cells, cells))
    m@x[m@x > 1 & knn] <- 1
    m
}

# scanpy kNN distances (obs x obs, rows = from) -> edges without self pairs,
# weight 1 / (1 + distance). Whether the cell itself is stored depends on the
# scanpy version, so k is counted. The uns record whose distances_key names
# this matrix gives the space: use_rep, else X_pca when n_pcs != 0 and there
# are more than 50 variables (scanpy's choice), else X. The network is named
# "kNN.<space>" (X_ prefix dropped). Its connectivities, UMAP's fuzzy graph,
# are Giotto's `connectivity` column; the weight stays distance-based.
.hook_distances_to_nn <- function(node, params, ctx) {
    m <- methods::as(node, "CsparseMatrix")
    ids <- rownames(m)
    tr <- Matrix::summary(m)
    tr <- tr[tr$i != tr$j, , drop = FALSE]
    edges <- data.table::data.table(from = ids[tr$i], to = ids[tr$j],
        weight = 1 / (1 + tr$x), distance = tr$x)
    key <- params$nn_dist %null% ctx$part_spec$to$name
    h5 <- .h5ad_open(.h5ad_path(ctx$x))
    on.exit(h5$close_all())
    rec <- .h5ad_neighbors_record(h5, key)
    conn <- if (!is.null(rec$connectivities_key) &&
        .h5ad_exists(h5, paste0("obsp/", rec$connectivities_key))) {
        .h5ad_obsp(h5, paste0("obsp/", rec$connectivities_key))[cbind(tr$i, tr$j)]
    }
    if (!is.null(rec$giotto)) {
        # written by giottoToAnnData(): name, type, and the column its
        # connectivities hold (weight in files written before it said)
        col <- as.character(rec$giotto$connectivities %null% "weight")
        if (!is.null(conn)) data.table::set(edges, j = col, value = conn)
        if (identical(col, "connectivity")) {
            ctx$add_loss("recovered_from_parameters", "weight",
                "weight recomputed as 1 / (1 + distance); obsp connectivities hold the connectivity column")
        }
        ctx$add_loss("recovered_from_parameters", "name", sprintf("%s %s from the uns/%s record",
            rec$giotto$type, rec$giotto$name, rec$key))
        return(.hook_result(edges, to = list(nn_type = as.character(rec$giotto$type),
            name = as.character(rec$giotto$name))))
    }
    if (!is.null(conn)) edges$connectivity <- conn
    k <- stats::median(tabulate(tr$i, nbins = nrow(m)))
    if (is.null(rec)) {
        name <- paste0("kNN.", key)
        ctx$add_loss("ambiguous", "name", sprintf(
            "no uns neighbors record names obsp/%s; its space is unknown, kNN.%s used", key, key))
        ctx$add_loss("recovered_from_parameters", "k", sprintf("k = %s recovered from out-degree", k))
    } else {
        p <- rec$params
        rep <- p$use_rep %null% {
            n_var <- length(.h5ad_index(h5, "var"))
            if (identical(as.integer(p$n_pcs), 0L) || n_var <= 50L) "X" else "X_pca"
        }
        name <- paste0("kNN.", sub("^X_", "", rep))
        ctx$add_loss("recovered_from_parameters", "name", sprintf(
            "uns/%s: %s neighbours on %s%s (%s, n_neighbors %s); k = %s non-self neighbours stored",
            rec$key, p$method %null% "scanpy", rep,
            if (is.null(p$n_pcs)) "" else sprintf(", %s PCs", p$n_pcs),
            p$metric %null% "euclidean", p$n_neighbors %null% "?", k))
    }
    .hook_result(edges, to = list(nn_type = "kNN", name = name))
}

# the uns entry (scanpy neighbors / key_added) whose distances_key is `key`
.h5ad_neighbors_record <- function(h5, key) .h5ad_graph_record(h5, key, "distances_key")

# the uns entry whose `field` (distances_key / connectivities_key) is `key`
.h5ad_graph_record <- function(h5, key, field) {
    if (!.h5ad_exists(h5, "uns")) return(NULL)
    for (k in names(h5[["uns"]])) {
        dk <- paste("uns", k, field, sep = "/")
        if (!.h5ad_exists(h5, dk) || !identical(as.character(.h5ad_value(h5, dk)), key)) next
        pp <- paste("uns", k, "params", sep = "/")
        gp <- paste("uns", k, "giotto", sep = "/")
        ck <- paste("uns", k, "connectivities_key", sep = "/")
        return(list(key = k, params = if (.h5ad_exists(h5, pp)) .h5ad_value(h5, pp) else list(),
            # written by giottoToAnnData(): the Giotto name and type
            giotto = if (.h5ad_exists(h5, gp)) .h5ad_value(h5, gp),
            connectivities_key = if (.h5ad_exists(h5, ck)) as.character(.h5ad_value(h5, ck))))
    }
    NULL
}

# PCA (or other reduction) loadings and eigenvalues, laid out as Giotto's
# runPCA() stores them in the dimObj misc
.reduction_misc <- function(loadings, eigenvalues) {
    misc <- list()
    if (length(eigenvalues)) misc$eigenvalues <- as.numeric(eigenvalues)
    if (!is.null(loadings) && length(loadings)) {
        colnames(loadings) <- paste0("Dim.", seq_len(ncol(loadings)))
        misc$loadings <- loadings
    }
    misc
}

.hook_seurat_reduction_misc <- function(node, params, ctx) {
    SO <- asNamespace("SeuratObject")
    red <- ctx$part_spec$to$name
    misc <- .reduction_misc(SO$Loadings(ctx$x, reduction = red), SO$Stdev(ctx$x, reduction = red)^2)
    if (!length(misc)) return(node)
    .hook_result(node, to = list(misc = misc))
}

# only X_pca has loadings (varm/PCs) and eigenvalues (uns/pca/variance)
.hook_anndata_pca_misc <- function(node, params, ctx) {
    if (!identical(ctx$part_spec$to$method, "pca")) return(node)
    h5 <- .h5ad_open(.h5ad_path(ctx$x))
    on.exit(h5$close_all())
    load <- if (.h5ad_exists(h5, "varm/PCs")) {
        m <- .h5ad_read_array(h5[["varm/PCs"]])
        rownames(m) <- .h5ad_feat_ids(h5, "var")
        m
    }
    ev <- if (.h5ad_exists(h5, "uns/pca/variance")) .h5ad_value(h5, "uns/pca/variance")
    misc <- .reduction_misc(load, ev)
    if (!length(misc)) return(node)
    .hook_result(node, to = list(misc = misc))
}

# squidpy spatial graph (obs x obs) -> undirected edges with Giotto's
# spatial network columns: distance from spatial_distances when present,
# else Euclidean in obsm coordinates; weight = 1 / distance
.hook_anndata_spatial_network <- function(node, params, ctx) {
    m <- methods::as(node, "CsparseMatrix")
    ids <- rownames(m)
    sym <- Matrix::isSymmetric(m)
    tr <- Matrix::summary(m)
    tr <- tr[tr$i != tr$j & (!sym | tr$i < tr$j), , drop = FALSE]
    h5 <- .h5ad_open(.h5ad_path(ctx$x))
    on.exit(h5$close_all())
    key <- params$spatial_net %null% ctx$part_spec$to$name
    rec <- .h5ad_graph_record(h5, key, "connectivities_key")
    dkey <- if (!is.null(rec) && .h5ad_exists(h5, paste0("uns/", rec$key, "/distances_key"))) {
        as.character(.h5ad_value(h5, paste0("uns/", rec$key, "/distances_key")))
    }
    d <- if (!is.null(dkey) && .h5ad_exists(h5, paste0("obsp/", dkey))) {
        dm <- .h5ad_obsp(h5, paste0("obsp/", dkey))
        dm[cbind(tr$i, tr$j)]
    } else if (!is.null(params$spatial)) {
        xy <- .h5ad_obsm(h5, paste0("obsm/", params$spatial))
        sqrt(rowSums((xy[tr$i, 1:2, drop = FALSE] - xy[tr$j, 1:2, drop = FALSE])^2))
    } else {
        rep(NA_real_, nrow(tr))
    }
    w <- if (!is.null(rec$giotto)) tr$x else 1 / d
    edges <- data.table::data.table(from = ids[tr$i], to = ids[tr$j], distance = d, weight = w)
    # every cell is a node, also cells without a neighbour
    attr(edges, "nodes") <- ids
    if (!is.null(rec$giotto)) {
        ctx$add_loss("recovered_from_parameters", "name", sprintf("spatial network %s from the uns/%s record",
            rec$giotto$name, rec$key))
        return(.hook_result(edges, to = list(name = as.character(rec$giotto$name))))
    }
    name <- if (is.null(rec)) key else .squidpy_network_name(h5, rec$key)
    ctx$add_loss("recovered_from_parameters", "name", sprintf("%s from %s%s", name,
        if (is.null(rec)) paste0("obsp/", key) else paste0("uns/", rec$key),
        if (is.null(dkey)) "; distances computed from the coordinates" else ""))
    .hook_result(edges, to = list(name = name))
}

# squidpy spatial_neighbors params -> Giotto network name
.squidpy_network_name <- function(h5, key) {
    p <- paste0("uns/", key, "/params")
    if (!.h5ad_exists(h5, p)) return(key)
    has <- function(x) .h5ad_exists(h5, paste0(p, "/", x))
    val <- function(x) if (has(x)) .h5ad_value(h5, paste0(p, "/", x))
    if (identical(as.character(val("coord_type")), "grid")) return(key)
    if (isTRUE(as.logical(val("delaunay")))) return("Delaunay_network")
    if (has("n_neighbors") && !has("radius")) return("kNN_network")
    if (!has("n_neighbors") && !length(val("radius"))) return("Delaunay_network")
    key
}

# scater keeps loadings (rotation) and variances (varExplained) as attributes
# of the reduction matrix
.hook_spe_reduction_misc <- function(node, params, ctx) {
    misc <- .reduction_misc(attr(node, "rotation"), attr(node, "varExplained"))
    m <- node
    attributes(m) <- attributes(node)[c("dim", "dimnames")]
    if (!length(misc)) return(m)
    .hook_result(m, to = list(misc = misc))
}

# VisiumIO keeps full-resolution pixel positions; microns from the bin size
# (Visium HD) or the 100 um spot pitch over the measured spacing
.hook_spe_visium_to_um <- function(node, params, ctx) {
    u <- .spe_um_per_px(ctx$x, node)
    ctx$add_loss("recovered_from_parameters", "units", u$how)
    node[, 1:2] * u$um
}

# microns per full-resolution pixel of VisiumIO coordinates (1 for those
# giottoToSpatialExperiment() wrote, already in Giotto units)
.spe_um_per_px <- function(x, coords) {
    if (!is.null(S4Vectors::metadata(x)$giottoConnect)) {
        return(list(um = 1, how = "coordinates written by giottoToSpatialExperiment(), kept in Giotto units"))
    }
    cd <- asNamespace("SummarizedExperiment")$colData(x)
    bin <- if ("bin_size" %in% names(cd)) suppressWarnings(as.numeric(cd$bin_size[1L])) else NA_real_
    nn_px <- .median_nn_spacing(as.matrix(coords[, 1:2]))
    pitch <- if (is.na(bin)) 100 else bin
    um <- pitch / nn_px
    list(um = um, how = sprintf("%.5f um per px (%s / measured spacing %.2f px)", um,
        if (is.na(bin)) "100 um spot pitch" else sprintf("%s um bins", bin), nn_px))
}

# sf POLYGON / MULTIPOLYGON -> outer-ring vertices with the row names as poly_ID
.hook_sf_to_vertices <- function(node, params, ctx) {
    geo <- sf::st_geometry(node)
    # mixed POLYGON / MULTIPOLYGON columns
    if (inherits(geo, "sfc_GEOMETRY")) geo <- sf::st_cast(geo, "MULTIPOLYGON")
    xy <- sf::st_coordinates(geo)
    lcols <- grep("^L[0-9]$", colnames(xy), value = TRUE)
    feat <- xy[, lcols[length(lcols)]]
    holes <- xy[, "L1"] > 1
    if (any(holes)) {
        ctx$add_loss("dropped", "geometry", sprintf("%d hole vertices dropped (outer rings kept)", sum(holes)))
    }
    ids <- rownames(node) %null% as.character(seq_len(nrow(node)))
    data.frame(x = xy[!holes, "X"], y = xy[!holes, "Y"], poly_ID = ids[feat[!holes]],
        stringsAsFactors = FALSE)
}

# spdep listw -> undirected edges (each pair once) with Euclidean distances in
# spatialCoords and weight = 1 / distance, as Giotto's spatial networks
.hook_listw_to_network <- function(node, params, ctx) {
    nb <- node$neighbours
    ids <- attr(nb, "region.id") %null% colnames(ctx$x)
    from <- rep(seq_along(nb), lengths(nb))
    to <- unlist(nb)
    keep <- to > 0L
    from <- from[keep]
    to <- to[keep]
    a <- pmin(from, to)
    b <- pmax(from, to)
    dup <- duplicated(paste(a, b))
    a <- a[!dup]
    b <- b[!dup]
    xy <- asNamespace("SpatialExperiment")$spatialCoords(ctx$x)
    d <- sqrt(rowSums((xy[a, 1:2, drop = FALSE] - xy[b, 1:2, drop = FALSE])^2))
    giotto <- attr(node, "giotto")
    w <- if (is.null(giotto)) 1 / d else {
        # weights of a Giotto network written by giottoToSpatialExperiment()
        mapply(function(k, l) node$weights[[k]][match(l, nb[[k]])], a, b)
    }
    edges <- data.table::data.table(from = ids[a], to = ids[b], distance = d, weight = w)
    attr(edges, "nodes") <- ids
    if (!is.null(giotto)) return(.hook_result(edges, to = list(name = as.character(giotto$name))))
    ctx$add_loss("recovered_from_parameters", "distance",
        "distances recomputed in spatialCoords; weight = 1 / distance (spdep weights not kept)")
    edges
}

# transcripts -> x, y, gene (Seurat's feature names: "_" becomes "-")
.hook_points_to_molecules <- function(node) {
    d <- .points_table(node)
    data.frame(x = d$x, y = d$y, gene = .seurat_feat(d$feat_ID), stringsAsFactors = FALSE)
}

# transcripts -> x, y, feat_ID
.points_table <- function(node) {
    sv <- if (inherits(node[], "SpatVector")) node[] else GiottoClass::as.terra(node[])
    xy <- terra::crds(sv)
    data.frame(x = xy[, 1], y = xy[, 2], feat_ID = sv$feat_ID, stringsAsFactors = FALSE)
}

# polygons -> sf named by poly_ID, flipped to image space (y down) as
# spatialCoords
.hook_polygons_to_sf <- function(node) {
    sv <- if (inherits(node[], "SpatVector")) node[] else GiottoClass::as.terra(node[])
    g <- sf::st_as_sf(sv)
    geo <- sf::st_geometry(g) * matrix(c(1, 0, 0, -1), 2L)
    # one geometry type per column (multi-part cells make all MULTIPOLYGON)
    if (length(unique(sf::st_geometry_type(geo))) > 1L) geo <- sf::st_cast(geo, "MULTIPOLYGON")
    out <- sf::st_sf(geometry = geo)
    rownames(out) <- sv$poly_ID
    out
}

# colPair SelfHits -> edges; distance and weight from the hits' columns when
# present (else distances in spatialCoords and weight = 1 / distance), the
# Giotto name and nn type from metadata(<hits>)$giotto
.hook_colpair_to_network <- function(node, params, ctx) {
    ids <- colnames(ctx$x)
    i <- S4Vectors::from(node)
    j <- S4Vectors::to(node)
    mc <- S4Vectors::mcols(node)
    d <- if ("distance" %in% names(mc)) as.numeric(mc$distance) else {
        xy <- asNamespace("SpatialExperiment")$spatialCoords(ctx$x)
        sqrt(rowSums((xy[i, 1:2, drop = FALSE] - xy[j, 1:2, drop = FALSE])^2))
    }
    w <- if ("weight" %in% names(mc)) as.numeric(mc$weight) else if ("value" %in% names(mc)) {
        as.numeric(mc$value)
    } else {
        1 / d
    }
    edges <- data.table::data.table(from = ids[i], to = ids[j], distance = d, weight = w)
    attr(edges, "nodes") <- ids
    giotto <- S4Vectors::metadata(node)$giotto
    if (is.null(giotto)) {
        ctx$add_loss("recovered_from_parameters", "weight", "colPair without a Giotto record: weights from the hits, distances in spatialCoords when absent")
        return(edges)
    }
    to <- list(name = as.character(giotto$name))
    if (ctx$part_spec$part == "nn_network" && length(giotto$type)) to$nn_type <- as.character(giotto$type)
    .hook_result(edges, to = to)
}

