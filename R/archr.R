#' @import GiottoClass
#' @import GiottoUtils
NULL

## ArchR ####

#' Create an ArchR project and run LSI dimension reduction
#'
#' @description
#' Runs ArchR's first steps on scATAC input: adds the reference genome, creates
#' the Arrow files, builds an ArchR project and runs its iterative LSI. The
#' project can then be converted with [archrToGiotto()].
#'
#' ArchR is installed from GitHub (`GreenleafLab/ArchR`). If you use it, please
#' cite Granja et al. (2021).
#'
#' @param fragmentsPath A character vector containing the paths to the input
#' files to use to generate the ArrowFiles.
#' These files can be in one of the following formats: (i) scATAC tabix files,
#' (ii) fragment files, or (iii) bam files.
#' @param genome A string indicating the default genome to be used for all ArchR
#' functions. Currently supported values include "hg19","hg38","mm9", and
#' "mm10".
#' This value is stored as a global environment variable, not part of the
#' ArchRProject.
#' This can be overwritten on a per-function basis using the given function's
#' geneAnnotationand genomeAnnotation parameter. For something other than one of
#' the currently supported, see createGeneAnnnotation() and
#' createGenomeAnnnotation()
#' @param createArrowFiles_params list of parameters passed to
#' `ArchR::createArrowFiles`
#' @param ArchRProject_params list of parameters passed to `ArchR::ArchRProject`
#' @param addIterativeLSI_params list of parameters passed to
#' `ArchR::addIterativeLSI`
#' @param threads number of threads to use. Default = `ArchR::getArchRThreads()`
#' @param force Default = FALSE
#' @param verbose Default = TRUE
#'
#' @returns An ArchR project with GeneScoreMatrix, TileMatrix, and
#' TileMatrix-based LSI
#' @references Granja JM, Corces MR, Pierce SE, et al. ArchR is a scalable
#' software package for integrative single-cell chromatin accessibility
#' analysis. Nat Genet. 2021;53:403-411. \doi{10.1038/s41588-021-00790-6}
#' @seealso [archrToGiotto()]
#' @export
createArchRProj <- function(fragmentsPath,
    genome = c("hg19", "hg38", "mm9", "mm10"),
    createArrowFiles_params = list(
        sampleNames = "sample1",
        minTSS = 0,
        minFrags = 0,
        maxFrags = 1e+07,
        minFragSize = 10,
        maxFragSize = 2000,
        offsetPlus = 0,
        offsetMinus = 0,
        TileMatParams = list(tileSize = 5000)
    ),
    ArchRProject_params = list(
        outputDirectory = getwd(),
        copyArrows = FALSE
    ),
    addIterativeLSI_params = list(),
    threads = ArchR::getArchRThreads(),
    force = FALSE,
    verbose = TRUE) {
    package_check("ArchR", repository = "github:GreenleafLab/ArchR")

    ## Add reference genome
    message("Loading reference genome")
    ArchR::addArchRGenome(genome)

    # Creating Arrow Files
    message("Creating Arrow files")
    ArrowFiles <- do.call(
        ArchR::createArrowFiles,
        c(
            inputFiles = fragmentsPath,
            verbose = verbose,
            force = force,
            createArrowFiles_params
        )
    )

    # Creating an ArchRProject
    message("Creating ArchRProject")
    proj <- do.call(
        ArchR::ArchRProject,
        c(list(ArrowFiles = ArrowFiles),
            threads = threads,
            ArchRProject_params
        )
    )

    # Data normalization and dimensionality reduction
    message("Running dimension reduction")
    proj <- do.call(
        ArchR::addIterativeLSI,
        c(
            ArchRProj = proj,
            verbose = verbose,
            name = "IterativeLSI",
            threads = threads,
            force = force,
            addIterativeLSI_params
        )
    )
}

#' Create a Giotto object from an ArchR project
#'
#' @description
#' Converts an ArchR project into a Giotto object: its GeneScoreMatrix becomes
#' an expression matrix and its iterative LSI a dimension reduction named
#' `"lsi"`. Optionally adds an RNA expression matrix and spatial locations
#' read from files.
#'
#' ArchR is installed from GitHub (`GreenleafLab/ArchR`). If you use it, please
#' cite Granja et al. (2021).
#'
#' @param archRproj ArchR project
#' @param expression expression information
#' @param expression_feat Giotto object available features (e.g. atac, rna, ...)
#' @param spatial_locs data.table or data.frame with coordinates for cell
#' centroids
#' @param sampleNames A character vector containing the ArchR project sample
#' name
#' @param ... additional arguments passed to `createGiottoObject`
#'
#' @returns A Giotto object with at least an atac or epigenetic modality
#' @references Granja JM, Corces MR, Pierce SE, et al. ArchR is a scalable
#' software package for integrative single-cell chromatin accessibility
#' analysis. Nat Genet. 2021;53:403-411. \doi{10.1038/s41588-021-00790-6}
#' @seealso [createArchRProj()]
#' @export
archrToGiotto <- function(archRproj,
    expression = NULL,
    expression_feat = "atac",
    spatial_locs = NULL,
    sampleNames = "sample1",
    ...) {
    package_check("ArchR", repository = "github:GreenleafLab/ArchR")

    # extract GeneScoreMatrix
    GeneScoreMatrix_summarizedExperiment <- ArchR::getMatrixFromProject(
        archRproj
    )
    GeneScoreMatrix <- slot(
        slot(
            GeneScoreMatrix_summarizedExperiment, "assays"
        ),
        "data"
    )[["GeneScoreMatrix"]]

    ## get cell names
    cell_names <- colnames(GeneScoreMatrix)
    cell_names <- gsub(paste0(sampleNames, "#"), "", cell_names)
    cell_names <- gsub("-1", "", cell_names)

    ## get gene names
    gene_names <- slot(
        GeneScoreMatrix_summarizedExperiment,
        "elementMetadata"
    )[["name"]]

    ## replace colnames with cell names
    colnames(GeneScoreMatrix) <- cell_names

    ## replace rownames with gene names
    rownames(GeneScoreMatrix) <- gene_names


    if (!is.null(expression)) {
        expression_matrix <- data.table::fread(expression)

        expression_cell_names <- colnames(expression_matrix)
        cell_names <- intersect(cell_names, expression_cell_names)

        expression_matrix <- Matrix::Matrix(as.matrix(expression_matrix[, -1]),
            dimnames = list(
                expression_matrix[[1]],
                colnames(expression_matrix[, -1])
            ),
            sparse = TRUE
        )

        expression <- expression_matrix[, cell_names]

        GeneScoreMatrix <- GeneScoreMatrix[, cell_names]
    }


    ## filter spatial locations
    if (!is.null(spatial_locs)) {
        x <- utils::read.csv(spatial_locs)
        x <- x[x$cell_ID %in% cell_names, ]
        spatial_locs <- x
    }

    # Creating GiottoObject
    message("Creating GiottoObject")

    if (!is.null(expression)) {
        gobject <- GiottoClass::createGiottoObject(
            expression = list(
                GeneScoreMatrix = GeneScoreMatrix,
                raw = expression
            ),
            expression_feat = expression_feat,
            spatial_locs = spatial_locs,
            ...
        )
    } else {
        gobject <- GiottoClass::createGiottoObject(
            expression = list(GeneScoreMatrix = GeneScoreMatrix),
            expression_feat = expression_feat,
            spatial_locs = spatial_locs,
            ...
        )
    }

    # add LSI dimension reduction
    coordinates <- slot(archRproj, "reducedDims")[["IterativeLSI"]][["matSVD"]]

    ## clean cell names
    lsi_cell_names <- rownames(coordinates)
    lsi_cell_names <- gsub(paste0(sampleNames, "#"), "", lsi_cell_names)
    lsi_cell_names <- gsub("-1", "", lsi_cell_names)

    rownames(coordinates) <- lsi_cell_names

    coordinates <- coordinates[cell_names, ]

    dimension_reduction <- GiottoClass::createDimObj(
        coordinates = coordinates,
        name = "lsi",
        spat_unit = "cell",
        feat_type = expression_feat[1],
        method = "lsi"
    )
    gobject <- GiottoClass::setDimReduction(gobject,
        dimension_reduction,
        spat_unit = "cell",
        feat_type = expression_feat[1],
        name = "lsi",
        reduction_method = "lsi"
    )

    return(gobject)
}
