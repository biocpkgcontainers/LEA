# Private offset adapters. Shared LFMM2/adaptive-space kernels remain unchanged.
.genetic_offset_K <- function(K) {
    if (!.adaptive_count(K))
        .adaptive_stop("K must be one finite positive integer; multiple K values are not supported.")
    K
}
.genetic_offset_loci <- function(loci, L) {
    if (is.null(loci)) return(NULL)
    if (!.adaptive_numeric(loci) || !is.null(dim(loci)) || !length(loci) ||
        any(!is.finite(loci)) || any(loci != floor(loci)) ||
        any(loci < 1 | loci > L) || anyDuplicated(loci))
        .adaptive_stop("candidate.loci must contain distinct finite positive integer indices within the fitted loci.")
    loci
}
.genetic_offset_env <- function(x, label) {
    if (is.character(x)) {
        if (length(x) != 1L || is.na(x) || !nzchar(x))
            .adaptive_stop(label, " must be one environmental file path.")
        x <- read.env(x)
    }
    if (is.data.frame(x)) .lfmm2_numeric_frame(x)
    else {
        if (!.adaptive_numeric(x) || (!is.null(dim(x)) && !is.matrix(x)))
            .adaptive_stop(label, " must be numeric environmental data or a supported file.")
        x <- as.matrix(x)
    }
    if (nrow(x) < 1L || ncol(x) < 1L || any(!is.finite(as.matrix(x))))
        .adaptive_stop(label, " must contain finite environmental values and nonempty dimensions.")
    x
}
.genetic_offset_design <- function(x, design, label, historical = FALSE) {
    x <- .genetic_offset_env(x, label)
    # Raw calls historically accepted unnamed endpoint matrices by position.
    # Named endpoints are aligned; supplied conflicting names are never ignored.
    if (historical && is.null(design$spec)) {
        if (is.null(design$labels)) x <- as.matrix(x)
        else if (is.null(colnames(x)) && ncol(x) == design$d)
            colnames(x) <- design$labels
    }
    .adaptive_projection_design(x, design, label)$X
}
.genetic_offset_model <- function(fit, loci) {
    if (!.adaptive_count(fit@K) || !.adaptive_scalar(fit@lambda) || fit@lambda <= 0 ||
        !.adaptive_numeric(fit@U) || !.adaptive_numeric(fit@V) ||
        nrow(fit@U) < 1L || nrow(fit@V) < 1L || ncol(fit@U) != fit@K ||
        ncol(fit@V) != fit@K || any(!is.finite(fit@U)) || any(!is.finite(fit@V)))
        .adaptive_stop("Invalid LFMM2 fitted dimensions or latent-factor metadata.")
    n <- nrow(fit@U); L <- nrow(fit@V)
    loci <- .genetic_offset_loci(loci, L)
    B <- fit@B; retained <- !identical(B, matrix(NA))
    if (retained && (!.adaptive_numeric(B) || !ncol(B) || nrow(B) != L || any(!is.finite(B))))
        .adaptive_stop("Invalid retained LFMM2 coefficients.")
    cache <- attr(fit, "gea.metric", exact = TRUE)
    if (!is.null(cache)) {
        .adaptive_keys(cache, c("version", "Cb"), "gea.metric")
        if (!identical(cache$version, 1L)) .adaptive_stop("Unsupported gea.metric version.")
        C <- cache$Cb
        if (!is.matrix(C) || !.adaptive_numeric(C) || !ncol(C) ||
            nrow(C) != ncol(C) || any(!is.finite(C)))
            .adaptive_stop("Invalid cached Cb.")
        d <- ncol(C)
    } else if (retained) d <- ncol(B)
    else .adaptive_stop("Neither a usable cached GEA metric nor retained coefficients are available.")
    if (retained && ncol(B) != d) .adaptive_stop("B and cached Cb dimensions disagree.")
    tol <- .adaptive_tol(NULL, d)
    labels <- NULL
    reconcile <- function(x, label) {
        x <- .adaptive_labels(x, d, label)
        if (!is.null(x)) {
            if (!is.null(labels) && !identical(labels, x))
                .adaptive_stop("Predictor names/order disagree in ", label, ".")
            labels <<- x
        }
    }
    if (!is.null(cache)) { reconcile(rownames(C), "Cb rows"); reconcile(colnames(C), "Cb columns") }
    if (retained) reconcile(colnames(B), "B")
    spec <- .lfmm2_env_spec(fit)
    if (!is.null(spec)) {
        if (spec$n != n || spec$d != d) .adaptive_stop("env.spec dimensions disagree with fit.")
        reconcile(spec$predictors, "env.spec")
    }
    info <- attr(fit, "fit.info", exact = TRUE)
    if (!is.null(info)) {
        if (is.null(.lfmm2_fit_info(fit)) || !identical(info$version, 1L) ||
            any(info$fitted.dimensions != c(n,d)) || any(info$genotype$dimensions != c(n,L)))
            .adaptive_stop("Invalid or contradictory fit.info metadata.")
        reconcile(info$predictors, "fit.info")
        if (!identical(info$formula, if(is.null(spec)) NULL else spec$formula))
            .adaptive_stop("Formula metadata disagree.")
    }
    moments <- attr(fit, "env.moments", exact = TRUE)
    if (!is.null(moments)) {
        reconcile(moments$predictors, "env.moments")
        moments <- .adaptive_validate_moments(moments, n, d, labels, tol)
    }
    if (!is.null(loci)) {
        if (!retained)
            .adaptive_stop("candidate.loci requires retained per-locus coefficients; refit explicitly with effect.sizes=TRUE. No automatic refitting is performed.")
        C <- .adaptive_gram(B[loci, , drop = FALSE], length(loci), "Selected coefficient metric")
    } else if (is.null(cache)) C <- .adaptive_gram(B, L, "Coefficient metric")
    else if (retained) .adaptive_close(C, .adaptive_gram(B, L, "Coefficient metric"),
        100*.Machine$double.eps*max(n,L,d), "Cb cache and B")
    .adaptive_psd(C, tol, "Genetic offset metric")
    list(Cb=C, tol=tol, d=d, n=n, labels=labels, spec=spec, moments=moments)
}

# An exactly zero SVD value is not accepted as evidence of a structural zero.
# Bareiss elimination on the represented, binary-scaled operands uses the
# existing expansion arithmetic. No numerical rank/support cutoff is involved.
# Invoked only when a nonzero product has an exactly zero singular value.
.genetic_offset_exact_rank <- function(X) {
    label <- "Displacement spectrum zero-mode check"
    E <- .adaptive_el(X)
    rows <- seq_len(nrow(X)); columns <- seq_len(ncol(X))
    denominator <- 1; rank <- 0L
    while (length(rows) && length(columns)) {
        pivots <- expand.grid(i=rows, j=columns)
        magnitudes <- vapply(seq_len(nrow(pivots)), function(k)
            abs(sum(E[[pivots$i[k], pivots$j[k]]])), numeric(1))
        if (!any(magnitudes > 0)) break
        p <- which.max(magnitudes)
        i <- pivots$i[p]; j <- pivots$j[p]; pivot <- E[[i,j]]
        remaining.rows <- setdiff(rows, i)
        remaining.columns <- setdiff(columns, j)
        for (a in remaining.rows) for (b in remaining.columns) {
            update <- .adaptive_expansion(c(
                .adaptive_ep(pivot, E[[a,b]], label),
                -.adaptive_ep(E[[a,j]], E[[i,b]], label)))
            E[[a,b]] <- .adaptive_divide(update, denominator, label, exact=TRUE)
        }
        rank <- rank + 1L
        denominator <- pivot
        rows <- remaining.rows; columns <- remaining.columns
    }
    rank
}

.genetic_offset_spectrum <- function(H, Cb, tol, offsets) {
    m <- nrow(H); d <- ncol(H)
    # No centering: the denominator is m, including when m=1.
    Mh <- .adaptive_gram(H, m, "Displacement second moment")
    checked <- .adaptive_psd(Cb, tol, "Displacement coefficient metric")
    factor <- .adaptive_factor(Cb, checked, tol, "Displacement coefficient factor")
    # F has at most d rows, so this is m-by-r, never m-by-L.
    A <- .adaptive_matmult(H, t(factor$factor), "Displacement spectral product")
    values <- numeric(d)
    power <- 0; residual <- 0; zero.check <- NULL
    r <- nrow(factor$factor); size <- min(m,r)
    rotation <- diag(r); left <- matrix(0,m,size); physical <- numeric(size)
    if (any(A != 0)) {
        power <- floor(log2(max(abs(A))))
        normalized <- .adaptive_binary(A, -power, "Displacement SVD scaling")
        size <- min(dim(normalized))
        decomposition <- svd(normalized, nu=size, nv=r)
        rotation <- decomposition$v; left <- decomposition$u
        singular <- decomposition$d
        if (any(!is.finite(singular)) || any(singular < 0))
            .adaptive_stop("Displacement spectrum: invalid SVD result.")
        if (any(singular == 0)) {
            zero.check <- .genetic_offset_exact_rank(normalized)
            if (zero.check > sum(singular > 0))
                .adaptive_stop("Displacement spectrum: numerical precision insufficient; SVD lost a positive mode.")
        }
        reconstructed <- sweep(decomposition$u, 2L, singular, "*") %*%
            t(decomposition$v[,seq_len(size),drop=FALSE])
        residual <- max(abs(reconstructed-normalized)) / max(abs(normalized))
        if (!is.finite(residual) || residual > tol$psd)
            .adaptive_stop("Displacement spectrum: SVD reconstruction exceeds the existing PSD tolerance.")
        # Restore singular values BEFORE squaring. Squaring normalized values
        # first would erase/distort weak modes even when physical values fit.
        physical <- .adaptive_binary(singular, power, "Displacement singular values")
        roots <- physical / sqrt(m)
        if (any(singular > 0 & (roots == 0 | !is.finite(roots))))
            .adaptive_stop("Displacement spectrum: numerical-range error in mean-scaled singular values.")
        values[seq_along(roots)] <- vapply(roots, function(x)
            .adaptive_projection_sum_products(x, x,
                "Displacement eigenvalue squared")$value, numeric(1))
    }
    # Only dimension-forced zeros are appended. Positive SVD values, including
    # values below the descriptive rank tolerance, are never thresholded.
    values <- sort(values, decreasing=TRUE)
    total <- .adaptive_projection_sum_products(values, rep(1,d),
        "Displacement spectral trace")
    mean.offset <- mean(offsets)
    direct <- .adaptive_projection_sum_products(as.vector(Cb), as.vector(Mh),
        "Displacement independent trace")
    comparisons <- list(
        mean.offset=.adaptive_close(total$value, mean.offset, tol$psd,
            "Spectral trace and mean quadratic offset"),
        second.moment=.adaptive_close(total$value, direct$value, tol$psd,
            "Spectral trace and trace(Cb Mh)"))
    proportion <- cumulative <- rep(NA_real_, d)
    participation <- NA_real_; rank <- 0L; weak <- integer()
    if (total$value > 0) {
        scaled <- values/max(values)
        if (any(values > 0 & scaled == 0))
            .adaptive_stop("Displacement spectrum: relative contribution normalization underflow.")
        proportion <- scaled/sum(scaled)
        if (any(values > 0 & proportion == 0))
            .adaptive_stop("Displacement spectrum: unrepresentable positive spectral contribution.")
        cumulative <- cumsum(proportion)
        if (abs(cumulative[d]-1) <= tol$psd) cumulative[d] <- 1
        participation <- 1/.adaptive_projection_sum_products(proportion, proportion,
            "Displacement participation ratio denominator")$value
        rank <- as.integer(sum(scaled > tol$rank))
        weak <- which(values > 0 & scaled <= tol$rank)
    }
    projection <- .genetic_offset_projection(H,Cb,factor$factor,A,rotation,values,
        offsets,total$value,tol,left,physical)
    list(displacement.second.moment=Mh, eigenvalues=values,
         mean.offset=mean.offset, trace=total$value, proportion=proportion,
         cumulative=cumulative, rank=rank, spectral.effective.rank=participation,
         diagnostics=list(status=if(total$value > 0) "ok" else "zero_trace",
             method="coefficient factor and binary-scaled displacement SVD",
             dimensions=c(m=m,d=d), coefficient.factor=factor$diagnostics,
             svd=list(binary.exponent=power, reconstruction.residual.relative=residual,
                 zero.mode.exact.rank=zero.check,
                 below.rank.tolerance=weak,
                 accuracy="Measured normwise reconstruction and trace checks; no uniform per-mode relative guarantee"),
             trace.comparisons=comparisons, trace.rounding=total,
             quadratic.trace=direct, tolerances=tol, projection=projection$diagnostics),
         projection=projection$projection)
}
