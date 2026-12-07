# Phase 2, lot 4A: instrumented B1 controls; calibration remains pending.
predict.adaptive.space <- function(object, newdata,
        metric = c("genomic.pca", "gea"),
        coordinates = c("genetic", "environmental"),
        type = c("scores", "displacement"),
        reference = NULL, axes = NULL,
        offset = c("full", "support", "selected", "all"), ...) {
    tryCatch({
    design <- .adaptive_projection_object(object)
    dots <- list(...)
    if (length(dots)) .adaptive_stop("Nonempty ... is not supported.")
    metric <- match.arg(metric)
    coordinates <- match.arg(coordinates)
    type <- match.arg(type)
    offset <- match.arg(offset)
    if (type == "scores" && offset != "full")
        .adaptive_stop("offset must be 'full' (inactive) for type='scores'.")
    if (identical(object[[metric]]$status, "not_requested"))
        .adaptive_stop("Requested metric was not constructed: ", metric, ".")
    support <- if (!is.null(object$reference$covariance)) .adaptive_projection_support(object) else NULL
    if (metric == "genomic.pca" && is.null(support))
        .adaptive_stop("Genomic PCA requires fitting environmental moments; no reference covariance.")
    if (offset %in% c("support","all") && is.null(support))
        .adaptive_stop("Support offsets require the fitting reference covariance.")
    map <- if (metric == "genomic.pca") .adaptive_projection_pca(object, support) else NULL
    axes <- .adaptive_projection_axes(axes,
        if (is.null(map)) design$d else ncol(map$environmental))
    if (type == "scores" && !is.null(reference))
        .adaptive_stop("reference must be NULL for type='scores'.")
    if (type == "displacement" && is.null(reference))
        .adaptive_stop("reference is required for type='displacement'.")
    if (type == "scores" && is.null(object$reference$mean))
        .adaptive_stop("Absolute scores require the fitted mean; supply original training data to adaptive.space().")
    prepared <- .adaptive_projection_design(newdata, design, "newdata")
    matched <- list(newdata = prepared$matching, reference = NULL)
    other <- NULL
    if (type == "displacement") {
        other <- .adaptive_projection_design(reference, design, "reference")
        m <- nrow(prepared$X)
        if (!nrow(other$X) %in% c(1L, m))
            .adaptive_stop("reference must have one row or m paired rows.")
        matched$reference <- other$matching
        if (nrow(other$X) == 1L) other$X <- other$X[rep(1L, m), , drop = FALSE]
        D <- prepared$X - other$X
    } else D <- sweep(prepared$X, 2L, object$reference$mean, "-")
    D <- .adaptive_projection_finite(D, "Centered environment/displacement")
    if (any(unlist(matched) == "asserted_position"))
        warning("Projection asserts fitted positional order and units; data identity cannot be verified.", call. = FALSE)
    result <- if(is.null(map)) .adaptive_projection_gea(object$gea, D, axes, coordinates) else
        .adaptive_projection_pca_scores(map, D, axes, coordinates)
    spectrum <- if(is.null(map)) object$gea else map$component
    quantities <- list(offsets=NULL, decomposition=NULL)
    if (type == "displacement") {
        selected <- NULL
        if (offset %in% c("selected","all")) {
            selected <- if (coordinates == "genetic") result$scores else
                if(is.null(map)) .adaptive_projection_gea(object$gea, D, axes, "genetic")$scores else
                    .adaptive_projection_pca_scores(map, D, axes, "genetic")$scores
        }
        quantities <- .adaptive_projection_offsets(object, D, support, selected, offset)
    }
    list(scores = result$scores, metric = metric,
        axis.system = if(is.null(map)) "gea" else map$axis.system,
        coordinates = coordinates, type = type, axes = axes, offset = offset,
        loadings = result$loadings, environmental.directions = result$directions,
        spectrum = list(eigenvalues.system = spectrum$eigenvalues,
            eigenvalues.selected = spectrum$eigenvalues[axes],
            proportion.system = spectrum$proportion,
            proportion.selected = spectrum$proportion[axes],
            cumulative.system = spectrum$cumulative, rank.system = spectrum$rank,
            axes.threshold.system = spectrum$axes.threshold,
            spectral.effective.rank.system = spectrum$spectral.effective.rank),
        reference.info = object$reference,
        provenance = c(object$provenance, list(projection.coordinate.match = matched)),
        diagnostics = list(precision = .adaptive_b1_certificate(object,map,support,
                result,axes,coordinates,metric,D,quantities),
            offsets = list(available = type == "displacement",
                reason = if(type == "scores") "not_requested" else NULL),
            support = if(is.null(support)) list(available=FALSE, reason="no_reference",
                rank=NULL, threshold=NULL, eigenvalues.retained=NULL, eigenvalues.discarded=NULL,
                discarded.trace=NULL, Cbz.residual.absolute=NULL, Cbz.residual.relative=NULL) else support$diagnostics,
            outside.support = .adaptive_projection_diagnostics(object, prepared$X,
                if(is.null(other)) NULL else other$X, D, support, type),
            decomposition = quantities$decomposition,
            decomposition.reason = if(!is.null(quantities$decomposition)) NULL else
                if(is.null(support)) "no_reference" else "not_requested"),
        offsets = quantities$offsets)
    },error=function(e) {
        frame <- parent.env(environment())
        active <- if(exists("map",envir=frame,inherits=FALSE)) get("map",envir=frame) else NULL
        .adaptive_b1_context(e,object,metric[1L],
            if(is.null(active)) metric[1L] else active$axis.system,
            if(!is.null(active) && active$axis.system=="genomic.pca.supported") "Pi Cb Pi" else "Cb",axes)
    })
}
