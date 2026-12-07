# Phase 1 only: fit validation and small-matrix spectral analysis. No prediction.
.adaptive_stop <- function(...) stop(..., call. = FALSE)
.adaptive_numeric <- function(x) (is.double(x) || is.integer(x)) && !is.object(x)
.adaptive_scalar <- function(x) .adaptive_numeric(x) && length(x) == 1L &&
    is.null(dim(x)) && is.finite(x)
.adaptive_count <- function(x) .adaptive_scalar(x) && x >= 1 && x == floor(x)
.adaptive_keys <- function(x, keys, label) {
    if (!is.list(x) || is.object(x) || !is.null(dim(x)) ||
        is.null(names(x)) || anyNA(names(x)) || anyDuplicated(names(x)) ||
        length(x) != length(keys) || !setequal(names(x), keys))
        .adaptive_stop("Invalid ", label, ": unexpected schema.")
}
.adaptive_labels <- function(x, d, label) {
    if (!is.null(x) && (!is.character(x) || !is.null(dim(x)) || length(x) != d))
        .adaptive_stop("Invalid predictor labels in ", label, ".")
    x
}
.adaptive_tol <- function(tol, d) {
    keys <- c("psd", "rank", "support", "projection")
    if (is.null(tol)) return(list(psd = 100 * .Machine$double.eps * max(1, d),
        rank = 100 * .Machine$double.eps * max(1, d),
        support = 100 * .Machine$double.eps * max(1, d),
        projection = sqrt(.Machine$double.eps)))
    .adaptive_keys(tol, keys, "tol")
    if (any(!vapply(tol, function(x) .adaptive_scalar(x) && x > 0 && x < 1,
                    logical(1))) ||
        any(unlist(tol[c("psd", "rank", "support")]) < .Machine$double.eps))
        .adaptive_stop("Invalid tol: finite relative tolerances in (0,1) required; psd/rank/support must be at least machine epsilon.")
    tol[keys]
}

# Restore a scale without requiring its square/product to be representable.
.adaptive_restore <- function(x, log.scale, label) {
    nonzero <- x != 0
    if (!any(nonzero)) return(x)
    factor <- exp(log.scale)
    y <- x * factor
    if (any(!is.finite(factor)) || any(factor == 0) || any(!is.finite(y)) ||
        any(y[nonzero] == 0)) {
        y <- x
        y[nonzero] <- sign(x[nonzero]) * exp(log(abs(x[nonzero])) + rep(log.scale, length.out = length(x))[nonzero])
    }
    if (any(!is.finite(y)) || any(y[nonzero] == 0))
        .adaptive_stop(label, " exceeds reliable finite numeric range (overflow/underflow).")
    y
}
.adaptive_gram <- function(X, denominator, label, center = NULL) {
    # Bounded row blocks; column scales preserve heterogeneous predictor units.
    scales <- vapply(seq_len(ncol(X)), function(j) {
        x <- X[, j]
        if (!is.null(center)) x <- x - center[j]
        if (any(!is.finite(x))) .adaptive_stop(label, ": centering overflow.")
        max(abs(x))
    }, numeric(1))
    scales[scales == 0] <- 1
    gram <- matrix(0, ncol(X), ncol(X))
    block <- max(1L, floor(1e6 / ncol(X)))
    for (first in seq.int(1L, nrow(X), by = block)) {
        last <- min(nrow(X), first + block - 1L)
        chunk <- X[seq.int(first, last), , drop = FALSE]
        if (!is.null(center)) chunk <- sweep(chunk, 2L, center, "-")
        Z <- sweep(chunk, 2L, scales, "/")
        if (any(chunk != 0 & Z == 0)) .adaptive_stop(label, ": normalization underflow.")
        gram <- gram + crossprod(Z) / denominator
    }
    dimnames(gram) <- if (is.null(colnames(X))) NULL else list(colnames(X), colnames(X))
    .adaptive_restore(gram, outer(log(scales), log(scales), "+"), label)
}

# Called on the prepared fitting design, without changing the fitting path.
.lfmm2_env_moments <- function(X) {
    if (!is.matrix(X) || !.adaptive_numeric(X) || nrow(X) < 2L || ncol(X) < 1L ||
        any(!is.finite(X)))
        .adaptive_stop("Fitting environmental moments require a finite numeric design with n >= 2 and d >= 1; infinite or missing values are not allowed.")
    mu <- colMeans(X) # same centering reference as scale(X, scale = FALSE)
    covariance <- .adaptive_gram(X, nrow(X) - 1, "Environmental covariance", center = mu)
    list(version = 1L, n = nrow(X), d = ncol(X), predictors = colnames(X),
         mean = mu, covariance = covariance, denominator = "n-1",
         coordinates = "fitted_design", source = "lfmm2_fit")
}

.adaptive_psd <- function(C, tol, label) {
    if (!is.matrix(C) || !.adaptive_numeric(C) || !nrow(C) ||
        nrow(C) != ncol(C) || any(!is.finite(C)))
        .adaptive_stop(label, " must be a finite numeric square matrix.")
    a <- max(abs(C))
    N <- if (a > 0) C / a else C
    if (any(C != 0 & N == 0)) .adaptive_stop(label, ": normalization underflow.")
    asymmetry <- max(abs(N - t(N)))
    if (asymmetry > tol$psd) .adaptive_stop(label, " is materially asymmetric.")
    N <- (N + t(N)) / 2
    eig <- eigen(N, symmetric = TRUE)
    bound <- tol$psd * max(abs(eig$values))
    if (any(eig$values < -bound)) .adaptive_stop(label, " has materially negative eigenvalues.")
    correction <- max(c(0, -eig$values))
    values <- pmax(eig$values, 0)
    for (j in seq_len(ncol(eig$vectors))) {
        i <- which.max(abs(eig$vectors[, j]))
        if (eig$vectors[i, j] < 0) eig$vectors[, j] <- -eig$vectors[, j]
    }
    reconstructed <- tcrossprod(sweep(eig$vectors, 2L, values, "*"), eig$vectors)
    residual <- max(abs(reconstructed - N))
    if (correction > 0) N <- reconstructed
    list(normalized = N, scale = a, values = values, vectors = eig$vectors,
         diagnostics = list(scale = a, asymmetry.relative = asymmetry,
             negative.correction.relative = correction,
             reconstruction.residual.relative = residual,
             psd.relative = tol$psd, psd.absolute = bound * a))
}
.adaptive_spectrum <- function(C, tol, threshold, labels, prefix, factor = NULL) {
    e <- .adaptive_psd(C, tol, paste0(prefix, " metric"))
    if (!is.null(factor) && e$scale > 0) {
        # Use right singular vectors/values of the certified Gram factor. An
        # eigensolve of its rounded Gram matrix would square the condition
        # number and lose positive modes a second time at the output stage.
        normalized <- factor / sqrt(e$scale)
        if (any(factor != 0 & normalized == 0))
            .adaptive_stop("Cbz factor normalization: numerical-range error.")
        decomposition <- svd(normalized, nu=0L, nv=ncol(C))
        e$values <- c(decomposition$d^2, rep(0, ncol(C)-length(decomposition$d)))
        if (any(decomposition$d != 0 & decomposition$d^2 == 0))
            .adaptive_stop("Cbz singular values: numerical-range error.")
        e$vectors <- decomposition$v
        for (j in seq_len(ncol(C))) {
            i <- which.max(abs(e$vectors[,j]))
            if (e$vectors[i,j] < 0) e$vectors[,j] <- -e$vectors[,j]
        }
    }
    values <- if (e$scale > 0) .adaptive_restore(e$values, log(e$scale), "Eigenvalues") else e$values
    total <- sum(e$values)
    trace <- if (e$scale > 0) .adaptive_restore(total, log(e$scale), "Metric trace") else 0
    d <- length(values)
    proportion <- cumulative <- rep(NA_real_, d)
    count <- NA_integer_; participation <- NA_real_
    eta <- 100 * .Machine$double.eps * max(1, d)
    if (total > 0) {
        proportion <- e$values / total
        cumulative <- cumsum(proportion)
        if (abs(cumulative[d] - 1) <= eta) cumulative[d] <- 1
        count <- which(cumulative >= threshold - eta)[1L]
        participation <- 1 / sum(proportion^2)
    }
    rank <- sum(e$values > tol$rank * max(e$values))
    dimnames(e$vectors) <- list(labels, paste0(prefix, seq_len(d)))
    matrix <- if (e$scale > 0) .adaptive_restore(e$normalized, log(e$scale), "Metric") else C
    dimnames(matrix) <- list(labels, labels)
    list(status = if (total > 0) "ok" else "zero_trace", matrix = matrix,
         eigenvalues = values, vectors = e$vectors, trace = trace,
         proportion = proportion, cumulative = cumulative, axes.threshold = count,
         spectral.effective.rank = participation, rank = as.integer(rank),
         tolerances = list(relative = tol, rank.absolute = tol$rank * max(values),
                           concentration.boundary = eta),
         diagnostics = c(e$diagnostics, list(unresolved.axis.gaps =
             which(abs(diff(e$values)) <= tol$rank * max(e$values)))))
}
.adaptive_close <- function(a, b, relative, label) {
    if (!identical(dim(a), dim(b)) || length(a) != length(b) ||
        any(!is.finite(a)) || any(!is.finite(b)))
        .adaptive_stop(label, " disagree.")
    scale <- max(abs(a), abs(b))
    error <- if (scale > 0) max(abs(a / scale - b / scale)) else 0
    if (error > relative) .adaptive_stop(label, " disagree.")
    list(relative.error = error, relative.tolerance = relative,
         absolute.tolerance = scale * relative)
}

# Floating expansions retain cancellation residuals before taking square roots.
# Binary rescaling is exact unless a required term leaves the exponent range.
.adaptive_binary <- function(x, exponent, label) {
    while (exponent != 0) {
        step <- max(-512, min(512, exponent))
        y <- x * 2^step
        if (any(!is.finite(y)) || any(x != 0 & (y == 0 | y / 2^step != x)))
            .adaptive_stop(label, ": numerical-range/precision error in binary scaling.")
        x <- y
        exponent <- exponent - step
    }
    x
}
.adaptive_expansion <- function(terms) {
    partials <- numeric()
    for (v in terms) {
        next.partials <- numeric()
        for (w in partials) {
            if (abs(v) < abs(w)) { tmp <- v; v <- w; w <- tmp }
            high <- v + w
            if (!is.finite(high)) .adaptive_stop("Numerical-range error in expansion sum.")
            low <- w - (high - v)
            if (low != 0) next.partials <- c(next.partials, low)
            v <- high
        }
        partials <- c(next.partials, v)
    }
    partials[partials != 0]
}
.adaptive_products <- function(x, y, label, rounded = FALSE) {
    active <- x != 0 & y != 0
    if (!any(active)) return(numeric())
    x <- x[active]; y <- y[active]
    ex <- pmax(-1022, pmin(1023, floor(log2(abs(x)))))
    ey <- pmax(-1022, pmin(1023, floor(log2(abs(y)))))
    mx <- x / 2^ex; my <- y / 2^ey
    product <- mx * my
    split <- 134217729
    cx <- split * mx; hx <- cx - (cx - mx); lx <- mx - hx
    cy <- split * my; hy <- cy - (cy - my); ly <- my - hy
    error <- ((hx * hy - product) + hx * ly + lx * hy) + lx * ly
    exponent <- ex + ey
    top <- max(exponent)
    terms <- numeric()
    for (i in seq_along(product)) {
        terms <- c(terms, .adaptive_binary(c(error[i], product[i]), exponent[i] - top, label))
    }
    terms <- .adaptive_expansion(terms)
    # Cancel before restoring the physical exponent: an intermediate product
    # may overflow even though its exactly summed result is representable.
    .adaptive_binary(if (rounded) sum(terms) else terms, top, label)
}
.adaptive_dot <- function(x, y, label) sum(.adaptive_products(x, y, label, rounded = TRUE))
.adaptive_ep <- function(x, y, label) {
    if (!length(x) || !length(y)) return(numeric())
    .adaptive_products(rep(x, times = length(y)), rep(y, each = length(x)), label)
}
.adaptive_divide <- function(x, y, label, exact = FALSE) {
    # Four quotient corrections give about 200 significant bits. Residuals are
    # retained, never compared with a support/rank cutoff. Certification below
    # is against the original supplied entries, not this division's accuracy.
    q <- numeric()
    for (i in seq_len(if (exact) 512L else 4L)) {
        r <- .adaptive_expansion(c(x, -.adaptive_ep(q, y, label)))
        if (!length(r)) break
        term <- sum(r) / sum(y)
        if (!is.finite(term) || term == 0)
            .adaptive_stop(label, ": numerical-range/precision error in LDL division.")
        q <- .adaptive_expansion(c(q, term))
    }
    if (exact && length(.adaptive_expansion(c(x, -.adaptive_ep(q, y, label)))))
        .adaptive_stop(label, ": exact Schur division unresolved at numerical precision.")
    q
}
.adaptive_matmult <- function(A, B, label) {
    result <- matrix(0, nrow(A), ncol(B))
    for (i in seq_len(nrow(A))) for (j in seq_len(ncol(B)))
        result[i, j] <- .adaptive_dot(A[i, ], B[, j], label)
    result
}

# Fraction-free LDL (Bareiss) Schur complements precede square roots.
# Exact minor arithmetic retains positive pivots. Power-of-two equilibration does
# not introduce the sqrt(diag)^2 round trip which erased F4's positive pivot.
.adaptive_factor <- function(C, checked, tol, label) {
    d <- nrow(C)
    if (any(diag(C) < 0))
        C <- .adaptive_restore(checked$normalized, log(checked$scale), label)
    else if (checked$diagnostics$asymmetry.relative > 0) C <- C / 2 + t(C) / 2
    diagonal <- diag(C)
    if (any(diagonal < 0)) .adaptive_stop(label, ": negative factor diagonal.")
    powers <- rep(0, d)
    positive <- diagonal > 0
    powers[positive] <- floor(log2(diagonal[positive]) / 2)
    scales <- 2^powers
    if (any(C[!positive, , drop = FALSE] != 0))
        .adaptive_stop(label, ": unresolved zero diagonal in PSD factor.")
    R <- matrix(vector("list", d*d), d, d)
    for (i in seq_len(d)) for (j in seq_len(d))
        R[[i,j]] <- .adaptive_binary(C[i,j], -powers[i]-powers[j], label)
    metric.factor <- matrix(0, d, d)
    remaining <- seq_len(d); rows <- 0L; negative <- 0
    denominator <- 1
    bound <- max(tol$psd, 32 * .Machine$double.eps * d) * max(diagonal / scales^2)
    while (length(remaining)) {
        residual <- vapply(remaining, function(i)
            sum(.adaptive_divide(R[[i,i]], denominator, label)), numeric(1))
        candidates <- which(residual > 0 & residual >= max(residual)/4)
        # Prefer an exactly representable root among comparably sized pivots.
        # This improves near-orthogonal products without dropping any pivot.
        root.error <- vapply(candidates, function(k) {
            root <- sqrt(residual[k])
            abs(sum(.adaptive_expansion(c(.adaptive_divide(R[[remaining[k],remaining[k]]], denominator, label),
                -.adaptive_products(root, root, label))))) / residual[k]
        }, numeric(1))
        p <- if (length(candidates)) remaining[candidates[which.min(root.error)]] else remaining[which.max(residual)]
        numerator <- R[[p,p]]
        pivot <- .adaptive_divide(numerator, denominator, label)
        negative <- max(negative, -min(residual))
        if (sum(pivot) <= 0) break
        rows <- rows + 1L
        root <- sqrt(sum(pivot))
        metric.factor[rows,p] <- root
        others <- setdiff(remaining, p)
        for (j in others) metric.factor[rows,j] <- sum(.adaptive_divide(R[[p,j]], numerator, label)) * root
        for (i in others) for (j in others[others >= i]) {
            # Bareiss: the quotient is a dyadic minor, so division must finish
            # exactly. No rounded quotient enters a later pivot decision.
            update <- .adaptive_expansion(c(.adaptive_ep(numerator, R[[i,j]], label),
                -.adaptive_ep(R[[i,p]], R[[p,j]], label)))
            R[[i,j]] <- .adaptive_divide(update, denominator, label, exact=TRUE)
            R[[j,i]] <- R[[i,j]]
        }
        denominator <- numerator
        remaining <- others
    }
    if (negative > bound)
        .adaptive_stop(label, ": PSD factorization is unresolved at numerical precision.")
    metric.factor <- metric.factor[seq_len(rows), , drop = FALSE]
    if (rows) for (j in seq_len(d)) metric.factor[,j] <- .adaptive_binary(metric.factor[,j], powers[j], label)
    residual <- max(abs(crossprod(sweep(metric.factor, 2L, scales, "/")) -
        C / outer(scales, scales)))
    if (!is.finite(residual) || residual > bound)
        .adaptive_stop(label, ": PSD factorization is unresolved at numerical precision.")
    list(factor = metric.factor, diagnostics = list(rows = rows,
        correlation.residual = residual, correlation.error.bound = bound,
        negative.pivot.correction = negative))
}

# Residual entries are expansions of the *original* entries minus Gram entries.
# Thus the certificate detects both partial and total loss after weighting.
.adaptive_factor_error <- function(C, metric.factor, label) {
    d <- nrow(C)
    E <- matrix(vector("list", d*d), d, d)
    for (i in seq_len(d)) for (j in seq_len(d))
        E[[i,j]] <- .adaptive_expansion(c(C[i,j], -.adaptive_products(metric.factor[,i], metric.factor[,j], label)))
    E
}
.adaptive_em <- function(A, B, label) {
    out <- matrix(vector("list", nrow(A)*ncol(B)), nrow(A), ncol(B))
    for (i in seq_len(nrow(A))) for (j in seq_len(ncol(B))) {
        terms <- numeric()
        for (k in seq_len(ncol(A))) terms <- .adaptive_expansion(c(terms,
            .adaptive_ep(A[[i,k]], B[[k,j]], label)))
        out[[i,j]] <- terms
    }
    out
}
.adaptive_el <- function(A) matrix(lapply(as.vector(A), function(x) x), nrow(A), ncol(A))
.adaptive_certificate <- function(Cb, Sigma, b, s, output.scale) {
    label <- "Cbz full-spectrum certificate"
    # Exact binary coordinate changes put residuals in output units. Inactive
    # Cb coordinates contribute exactly zero; huge variation there must not
    # cause intermediate range loss (F1). No statistical reference is changed.
    d <- nrow(Cb)
    active <- diag(Cb) > 0
    powers <- rep(0, d)
    powers[active] <- floor(log2(diag(Cb)[active]) / 2)
    output.power <- if (output.scale > 0) floor(log2(output.scale)/2) else 0
    Rb <- W <- matrix(0, d, d)
    bn <- b; sn <- s
    for (i in seq_len(d)) {
        bn[,i] <- if (active[i]) .adaptive_binary(b[,i], -powers[i], label) else 0
        sn[,i] <- if (active[i]) .adaptive_binary(s[,i], powers[i]-output.power, label) else 0
        for (j in seq_len(d)) if (active[i] && active[j]) {
            Rb[i,j] <- .adaptive_binary(Cb[i,j], -powers[i]-powers[j], label)
            W[i,j] <- .adaptive_binary(Sigma[i,j], powers[i]+powers[j]-2*output.power, label)
        }
    }
    Cb <- Rb; Sigma <- W; b <- bn; s <- sn
    Eb <- .adaptive_factor_error(Cb, b, label)
    Es <- .adaptive_factor_error(Sigma, s, label)
    # Weyl, telescoped through Sigma_hat = Fs'Fs:
    # ||Fs Eb Fs'||_2 + ||Cb^(1/2) Es Cb^(1/2)||_F bounds every
    # ordered eigenvalue error. The second square is tr((Cb Es)^2), evaluated
    # by expansions without forming a cancellation-prone square root of Cb.
    first <- .adaptive_em(.adaptive_em(.adaptive_el(s), Eb, label), .adaptive_el(t(s)), label)
    first.bound <- sum(vapply(first, function(x) sum(abs(x)), numeric(1)))
    product <- .adaptive_em(.adaptive_el(Cb), Es, label)
    magnitude <- max(vapply(product, function(x) if (length(x)) max(abs(x)) else 0, numeric(1)))
    exponent <- if (magnitude > 0) floor(log2(magnitude)) else 0
    for (i in seq_along(product)) product[[i]] <- .adaptive_binary(product[[i]], -exponent, label)
    square <- numeric()
    for (i in seq_len(nrow(Cb))) for (j in seq_len(nrow(Cb)))
        square <- .adaptive_expansion(c(square, .adaptive_ep(product[[i,j]], product[[j,i]], label)))
    squared <- sum(square)
    if (squared < 0 || !is.finite(first.bound))
        .adaptive_stop(label, ": unresolved numerical precision.")
    second.bound <- .adaptive_binary(sqrt(squared), exponent, label)
    list(coefficient.weighted.bound = first.bound,
         covariance.weighted.bound = second.bound,
         eigenvalue.error.bound = first.bound + second.bound,
         output.binary.exponent = 2*output.power,
         units = "metric divided by 2^output.binary.exponent")
}
.adaptive_congruence <- function(Cb, Sigma, cb.checked, cov.checked, tol) {
    b <- .adaptive_factor(Cb, cb.checked, tol, "Cb factor")
    s <- .adaptive_factor(Sigma, cov.checked, tol, "Covariance factor")
    d <- ncol(Cb)
    diagnostics <- list(method = "expansion LDL and certified factor-Gram",
        coefficient.factor = b$diagnostics, covariance.factor = s$diagnostics)
    if (!nrow(b$factor) || !nrow(s$factor))
        return(list(matrix = matrix(0, d, d), diagnostics = diagnostics))
    decomposition <- svd(s$factor, nu = nrow(s$factor), nv = nrow(s$factor))
    if (any(decomposition$d == 0))
        .adaptive_stop("Cbz: covariance factor SVD unresolved at numerical precision.")
    cross <- .adaptive_matmult(b$factor, t(s$factor), "Cbz cross-factor product")
    if (!any(cross != 0)) {
        zero <- .adaptive_matmult(Cb, Sigma, "Cbz zero certificate")
        if (any(zero != 0))
            .adaptive_stop("Cbz: numerical-range/precision error; zero factors do not certify an exactly zero congruence.")
        diagnostics$zero.certificate <- "compensated Cb Sigma product"
    }
    polar <- decomposition$u %*% t(decomposition$v)
    M <- .adaptive_matmult(cross, polar, "Cbz factor rotation")
    result <- .adaptive_gram(M, 1, "Cbz Gram matrix")
    scale <- max(abs(result))
    certificate <- .adaptive_certificate(Cb, Sigma, b$factor, s$factor, scale)
    scaled.output <- .adaptive_binary(scale, -certificate$output.binary.exponent, "Certificate output scale")
    # This is an output-accuracy gate, independent of the supplied PSD and
    # covariance-support tolerances. It bounds the whole spectrum, not trace.
    allowed <- 512 * .Machine$double.eps * max(1,d)^2
    if ((scale == 0 && certificate$eigenvalue.error.bound != 0) ||
        (scale > 0 && certificate$eigenvalue.error.bound / scaled.output > allowed))
        .adaptive_stop("Cbz: numerical precision insufficient to certify the full weighted spectrum.")
    output.power <- certificate$output.binary.exponent/2
    scaled.cross <- .adaptive_binary(cross, -output.power, "Cbz spectral reference")
    reference <- c(svd(scaled.cross, nu=0L, nv=0L)$d^2,
                   rep(0, d-min(dim(cross))))
    obtained <- eigen(.adaptive_binary(result, -2*output.power, "Cbz spectral comparison"),
                      symmetric=TRUE, only.values=TRUE)$values
    spectral.error <- max(abs(reference - obtained))
    trace.reference <- .adaptive_dot(as.vector(Cb), as.vector(Sigma), "Cbz independent trace")
    trace.error <- abs(.adaptive_binary(trace.reference, -2*output.power,
        "Cbz trace comparison") - sum(diag(.adaptive_binary(result, -2*output.power, "Cbz trace"))))
    if (max(spectral.error, trace.error) > allowed*scaled.output)
        .adaptive_stop("Cbz: numerical precision insufficient in full-spectrum/trace verification.")
    certificate$rotation.spectral.error <- spectral.error
    certificate$independent.trace <- trace.reference
    certificate$trace.error <- trace.error
    certificate$relative.tolerance <- allowed
    certificate$relative.error.bound <- if (scale > 0) certificate$eigenvalue.error.bound / scaled.output else 0
    diagnostics$full.spectrum.certificate <- certificate
    diagnostics$svd.relative.residual <- max(abs(
        sweep(decomposition$u, 2L, decomposition$d / max(abs(s$factor)), "*") %*%
        t(decomposition$v) - s$factor / max(abs(s$factor))))
    list(matrix = result, factor = M, diagnostics = diagnostics)
}

.adaptive_entry_close <- function(a, b, relative, absolute, label) {
    if (!identical(dim(a), dim(b)) || length(a) != length(b) ||
        any(!is.finite(a)) || any(!is.finite(b)) || any(!is.finite(absolute)))
        .adaptive_stop(label, ": numerical-range error or invalid comparison inputs.")
    magnitude <- pmax(abs(a), abs(b))
    total <- relative * magnitude + absolute
    if (any(!is.finite(total))) .adaptive_stop(label, ": numerical-range error in comparison bounds.")
    scale <- pmax(magnitude, total)
    error <- limit <- a * 0
    nonzero <- scale > 0
    error[nonzero] <- abs(a[nonzero] / scale[nonzero] - b[nonzero] / scale[nonzero])
    limit[nonzero] <- total[nonzero] / scale[nonzero]
    if (any(error > limit)) {
        index <- which(error > limit)[1L]
        .adaptive_stop(label, " disagree at coordinate/entry ", index, ".")
    }
    list(absolute.error = abs(a - b), relative.tolerance = relative,
        relative.scale = magnitude, absolute.tolerance = absolute,
        total.tolerance = total)
}
.adaptive_moment_bounds <- function(a, b, n, d) {
    relative <- 100 * .Machine$double.eps * max(n, d)
    rounding <- 8 * .Machine$double.eps * max(n, d)
    sd <- pmax(sqrt(pmax(diag(a$covariance), 0)), sqrt(pmax(diag(b$covariance), 0)))
    level <- pmax(abs(a$mean), abs(b$mean))
    # mean(|X|) <= |mean(X)| + sample SD. This bounds centering error in each
    # coordinate without borrowing a different predictor's units or location.
    centering <- rounding * level + rounding * sd
    centering[sd == 0] <- 0
    covariance <- outer(sd * sqrt(relative), sd * sqrt(relative)) +
        (n / (n - 1)) * (outer(centering, sd) + outer(sd, centering) +
                         outer(centering, centering))
    list(relative = relative, mean = relative * sd, covariance = covariance,
         sd = centering, centering = centering, rounding = rounding)
}
.adaptive_compare_moments <- function(a, b, n, d) {
    bounds <- .adaptive_moment_bounds(a, b, n, d)
    list(mean = .adaptive_entry_close(a$mean, b$mean, bounds$relative,
            bounds$mean, "Fitting means and supplied env"),
         covariance = .adaptive_entry_close(a$covariance, b$covariance,
            bounds$relative, bounds$covariance, "Fitting covariance and supplied env"),
         training.moments.sd = .adaptive_entry_close(sqrt(pmax(diag(a$covariance), 0)),
            sqrt(pmax(diag(b$covariance), 0)), bounds$relative, bounds$sd,
            "Fitting SDs and supplied env"),
         centering.error.bound = bounds$centering,
         centering.relative.bound = bounds$rounding)
}
.adaptive_compare_sd <- function(sd, moments, n, d) {
    bounds <- .adaptive_moment_bounds(moments, moments, n, d)
    .adaptive_entry_close(sd, sqrt(pmax(diag(moments$covariance), 0)),
        bounds$relative, bounds$sd, "Fitted SDs and environmental covariance")
}

.adaptive_validate_moments <- function(m, n, d, labels, tol) {
    .adaptive_keys(m, c("version", "n", "d", "predictors", "mean", "covariance",
        "denominator", "coordinates", "source"), "env.moments")
    if (!identical(m$version, 1L) || !.adaptive_count(m$n) || m$n < 2 ||
        !.adaptive_count(m$d) || m$n != n || m$d != d ||
        !identical(m$denominator, "n-1") || !identical(m$coordinates, "fitted_design") ||
        !identical(m$source, "lfmm2_fit")) .adaptive_stop("Invalid env.moments metadata.")
    .adaptive_labels(m$predictors, d, "env.moments")
    if (!identical(m$predictors, labels) || !.adaptive_numeric(m$mean) ||
        !is.null(dim(m$mean)) || length(m$mean) != d || any(!is.finite(m$mean)) ||
        !identical(names(m$mean), labels) ||
        !identical(dim(m$covariance), c(as.integer(d), as.integer(d))) ||
        !identical(rownames(m$covariance), labels) ||
        !identical(colnames(m$covariance), labels))
        .adaptive_stop("Invalid env.moments means, covariance dimensions or predictor names.")
    .adaptive_psd(m$covariance, tol, "Environmental covariance")
    m
}

.adaptive_training_design <- function(env, spec, labels, n, d) {
    if (is.data.frame(env)) .lfmm2_numeric_frame(env)
    else if (!is.matrix(env) || !.adaptive_numeric(env))
        .adaptive_stop("env must be a numeric matrix or ordinary numeric data.frame of original fitting predictors.")
    positional <- is.null(labels) || anyNA(labels) || any(!nzchar(labels)) || anyDuplicated(labels) > 0L
    if (!is.null(spec) && !is.null(spec$formula)) {
        X <- .lfmm2_prepare_env(env, spec = spec)$X
        matching <- "formula"
    } else {
        X <- as.matrix(env)
        if (ncol(X) != d) .adaptive_stop("Training env must have exactly d design columns.")
        if (positional) {
            if (!is.matrix(env)) .adaptive_stop("Unnamed or ambiguous fitted coordinates require an explicit positional matrix env.")
            warning("Training env asserts fitted positional order and units; data identity cannot be verified.", call. = FALSE)
            colnames(X) <- labels
            matching <- "asserted_position"
        } else {
            supplied <- colnames(X)
            if (is.null(supplied) || anyNA(supplied) || any(!nzchar(supplied)) ||
                anyDuplicated(supplied) || !setequal(supplied, labels))
                .adaptive_stop("Training env requires the fitted predictor names.")
            X <- X[, match(labels, supplied), drop = FALSE]
            matching <- "names"
        }
    }
    if (!identical(dim(X), c(as.integer(n), as.integer(d))) || !.adaptive_numeric(X) || any(!is.finite(X)))
        .adaptive_stop("Training env must match fitted n and d and contain finite predictors.")
    list(X = X, matching = matching)
}

adaptive.space <- function(object, env = NULL,
                           metric = c("genomic.pca", "gea", "both"),
                           threshold = 0.99, tol = NULL) {
    if (!is(object, "lfmm2Class")) .adaptive_stop("object must be an lfmm2Class fit.")
    metric <- match.arg(metric)
    if (!.adaptive_scalar(threshold) || threshold <= 0 || threshold > 1)
        .adaptive_stop("threshold must be a finite scalar in (0,1].")
    if (length(object@K) != 1L || is.na(object@K) || object@K < 1L ||
        !.adaptive_scalar(object@lambda) || object@lambda <= 0 ||
        !.adaptive_numeric(object@U) || !.adaptive_numeric(object@V) ||
        nrow(object@U) < 1L || nrow(object@V) < 1L ||
        ncol(object@U) != object@K || ncol(object@V) != object@K ||
        any(!is.finite(object@U)) || any(!is.finite(object@V)))
        .adaptive_stop("Contradictory or invalid LFMM2 slot dimensions/values.")
    n <- nrow(object@U); L <- nrow(object@V)
    B <- object@B
    placeholder <- identical(B, matrix(NA))
    if (!placeholder && (!.adaptive_numeric(B) || !ncol(B) || nrow(B) != L || any(!is.finite(B))))
        .adaptive_stop("Invalid retained B coefficients.")
    cache <- attr(object, "gea.metric", exact = TRUE)
    if (!is.null(cache)) {
        .adaptive_keys(cache, c("version", "Cb"), "gea.metric")
        if (!identical(cache$version, 1L)) .adaptive_stop("Unsupported gea.metric version.")
        Cb <- cache$Cb
        if (!is.matrix(Cb) || !.adaptive_numeric(Cb) || !ncol(Cb) || nrow(Cb) != ncol(Cb) || any(!is.finite(Cb)))
            .adaptive_stop("Invalid cached Cb.")
        source <- "gea.metric"
    } else {
        if (placeholder) .adaptive_stop("Neither cached Cb nor retained coefficients are available.")
        Cb <- .adaptive_gram(B, L, "Coefficient metric")
        source <- "retained B"
    }
    d <- ncol(Cb)
    if (!placeholder && ncol(B) != d) .adaptive_stop("B and Cb dimensions disagree.")
    tol <- .adaptive_tol(tol, d)
    cb.eig <- .adaptive_psd(Cb, tol, "Cb")
    comparison.tol <- 100 * .Machine$double.eps * max(n, L, d)
    comparisons <- list()
    if (!is.null(cache) && !placeholder)
        comparisons$cache.B <- .adaptive_close(Cb, .adaptive_gram(B, L, "Coefficient metric"), comparison.tol, "Cb cache and B")
    spec <- .lfmm2_env_spec(object)
    info <- attr(object, "fit.info", exact = TRUE)
    m <- attr(object, "env.moments", exact = TRUE)
    labels <- NULL
    reconcile <- function(x, label) {
        x <- .adaptive_labels(x, d, label)
        if (!is.null(x)) {
            if (!is.null(labels) && !identical(labels, x))
                .adaptive_stop("Predictor names/order disagree in ", label, ".")
            labels <<- x
        }
    }
    reconcile(rownames(Cb), "Cb rows"); reconcile(colnames(Cb), "Cb columns")
    if (!placeholder) reconcile(colnames(B), "B")
    if (!is.null(spec)) {
        if (spec$n != n || spec$d != d) .adaptive_stop("env.spec dimensions disagree with fit.")
        reconcile(spec$predictors, "env.spec")
    }
    if (!is.null(info)) {
        .adaptive_keys(info, c("version", "genotype", "environment", "fitted.dimensions",
            "predictors", "formula", "predictor.sd"), "fit.info")
        dimensions <- function(x) .adaptive_numeric(x) && length(x) == 2L &&
            all(is.finite(x)) && all(x >= 1) && all(x == floor(x))
        input <- function(x) is.list(x) && is.character(x$label) && length(x$label) == 1L &&
            !is.na(x$label) && is.character(x$mode) && length(x$mode) == 1L &&
            !is.na(x$mode) && x$mode %in% c("file", "matrix", "data.frame") && dimensions(x$dimensions)
        if (!identical(info$version, 1L) || !input(info$genotype) || !input(info$environment) ||
            !dimensions(info$fitted.dimensions) || any(info$fitted.dimensions != c(n, d)) ||
            any(info$genotype$dimensions != c(n, L)) || info$environment$dimensions[1L] != n ||
            !.adaptive_numeric(info$predictor.sd) || length(info$predictor.sd) != d ||
            any(!is.finite(info$predictor.sd)) || any(info$predictor.sd < 0) ||
            (!is.null(info$formula) && (!is.character(info$formula) || length(info$formula) != 1L || is.na(info$formula))))
            .adaptive_stop("Invalid or contradictory fit.info metadata.")
        if (!is.null(spec) && !identical(info$formula, spec$formula))
            .adaptive_stop("Formula metadata disagree.")
        if (is.null(spec) && !is.null(info$formula))
            .adaptive_stop("Formula fit.info requires valid env.spec.")
        reconcile(info$predictors, "fit.info")
        reconcile(names(info$predictor.sd), "fit.info predictor.sd")
    }
    if (!is.null(m)) {
        .adaptive_keys(m, c("version", "n", "d", "predictors", "mean", "covariance",
            "denominator", "coordinates", "source"), "env.moments")
        reconcile(m$predictors, "env.moments")
        m <- .adaptive_validate_moments(m, n, d, labels, tol)
    }
    moment.source <- if (is.null(m)) "unavailable" else "lfmm2_fit"
    matching <- if (is.null(labels)) "unlabelled" else "stored_order"
    if (!is.null(env)) {
        training <- .adaptive_training_design(env, spec, labels, n, d)
        supplied <- .lfmm2_env_moments(training$X)
        matching <- training$matching
        if (!is.null(m)) {
            verified <- .adaptive_compare_moments(m, supplied, n, d)
            comparisons <- c(comparisons, verified)
            if (!is.null(info)) comparisons$training.sd <- .adaptive_compare_sd(info$predictor.sd, supplied, n, d)
        } else {
            m <- supplied
            moment.source <- "user_supplied_fitting_env"
        }
    }
    cov.eig <- NULL
    if (!is.null(m)) {
        cov.eig <- .adaptive_psd(m$covariance, tol, "Environmental covariance")
        if (!is.null(info)) comparisons$sd <- .adaptive_compare_sd(info$predictor.sd, m, n, d)
    }
    if (metric != "gea" && is.null(m))
        .adaptive_stop("genomic.pca requires fitting environmental moments; supply the original training env.")
    display.labels <- if (is.null(labels)) paste0("Predictor", seq_len(d)) else labels
    omitted <- list(status = "not_requested", matrix = NULL, eigenvalues = NULL,
                    vectors = NULL)
    gea <- genomic <- omitted
    if (metric != "genomic.pca") gea <- .adaptive_spectrum(Cb, tol, threshold, display.labels, "GEA")
    covariance.diagnostics <- NULL
    if (!is.null(cov.eig)) {
        keep <- cov.eig$values > tol$support * max(cov.eig$values)
        positive <- cov.eig$values[cov.eig$values > 0]
        retained <- cov.eig$values[keep]
        covariance.diagnostics <- c(cov.eig$diagnostics, list(
            eigenvalues = if (cov.eig$scale > 0) .adaptive_restore(cov.eig$values, log(cov.eig$scale), "Covariance eigenvalues") else cov.eig$values,
            rank = as.integer(sum(keep)), support.relative = tol$support,
            support.absolute = tol$support * max(cov.eig$values) * cov.eig$scale,
            condition = if (length(positive) < d) Inf else max(positive) / min(positive),
            retained.condition = if (length(retained)) max(retained) / min(retained) else NA_real_,
            ill.conditioned = sum(keep) < d))
        if (metric != "gea") {
            derived <- .adaptive_congruence(Cb, m$covariance, cb.eig, cov.eig, tol)
            genomic <- .adaptive_spectrum(derived$matrix, tol, threshold, display.labels, "GPC", factor=derived$factor)
            genomic$diagnostics$congruence <- derived$diagnostics
        }
    }
    reference <- if (is.null(m)) list(available = FALSE, reason = "Fitting means and covariance were not recorded.",
        mean = NULL, covariance = NULL, n = n, denominator = "n-1", design = spec) else
        list(available = TRUE, reason = NULL, mean = m$mean, covariance = m$covariance,
             n = n, denominator = "n-1", design = spec)
    structure(list(version = 1L, requested = metric, threshold = threshold,
        dimensions = c(n = n, L = L, d = d), predictors = labels,
        display.labels = display.labels, fit = list(K = object@K, lambda = object@lambda,
            K.interpretation = "nuisance factors"),
        provenance = list(Cb.source = source, loci = "all_fitted_loci", denominator = L,
            moments.source = moment.source, identity.verified = FALSE,
            coordinate.match = matching), reference = reference,
        coefficient.metric = list(matrix = Cb, source = source, denominator = L),
        genomic.pca = genomic, gea = gea,
        projection = list(status = "not_implemented_phase_1", score.maps = NULL,
            supported.spectrum = NULL, reference.available = !is.null(m)),
        diagnostics = list(tolerances = tol, comparisons = comparisons,
            coefficient = cb.eig$diagnostics, covariance = covariance.diagnostics,
            warnings = if (matching == "asserted_position") "Fitted positional order and units asserted by user." else character())),
        class = "adaptive.space")
}

print.adaptive.space <- function(x, ...) {
    cat("Adaptive space: spectral analysis\n")
    for (key in c("genomic.pca", "gea")) {
        s <- x[[key]]
        if (s$status == "not_requested") next
        cat(if (key == "genomic.pca") "Genomic PCA (Cbz)" else "GEA coefficient spectrum (Cb)", "\n")
        if (s$status == "zero_trace") cat("  Zero trace: proportions, threshold count and participation rank are undefined.\n")
        else cat("  Axes at ", format(x$threshold), ": ", s$axes.threshold,
            "; numerical rank: ", s$rank, "; participation rank: ",
            format(s$spectral.effective.rank), "\n", sep = "")
    }
    if (!x$reference$available) cat("Fitting reference unavailable: ", x$reference$reason, "\n", sep = "")
    cat("Projections and genomic offsets are available via predict().\nSpectral concentration does not estimate latent adaptive traits or establish adaptation.\n")
    invisible(x)
}
summary.adaptive.space <- function(object, ...) {
    class(object) <- c("summary.adaptive.space", "adaptive.space")
    object
}
print.summary.adaptive.space <- print.adaptive.space
