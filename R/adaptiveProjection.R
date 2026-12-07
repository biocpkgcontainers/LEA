# Phase 2, lots 1-4A: maps, offsets and proposed B1 instrumentation.
.adaptive_projection_object <- function(object) {
    if (!inherits(object, "adaptive.space") || !is.list(object))
        .adaptive_stop("object must be an adaptive.space result.")
    .adaptive_keys(unclass(object), c("version", "requested", "threshold",
        "dimensions", "predictors", "display.labels", "fit", "provenance",
        "reference", "coefficient.metric", "genomic.pca", "gea", "projection",
        "diagnostics"), "adaptive.space object")
    if (!identical(object$version, 1L))
        .adaptive_stop("Unsupported adaptive.space version.")
    dims <- object$dimensions
    if (!.adaptive_numeric(dims) || !is.null(dim(dims)) ||
        !identical(names(dims), c("n", "L", "d")) ||
        any(!is.finite(dims)) || any(dims < 1 | dims != floor(dims)) ||
        dims["d"] > .Machine$integer.max)
        .adaptive_stop("Invalid adaptive.space dimensions.")
    d <- as.integer(dims["d"])
    labels <- .adaptive_labels(object$predictors, d, "adaptive.space")
    .adaptive_labels(object$display.labels, d, "adaptive.space display")
    Cb <- object$coefficient.metric$matrix
    if (!is.matrix(Cb) || !.adaptive_numeric(Cb) ||
        !identical(dim(Cb), c(d, d)) || any(!is.finite(Cb)))
        .adaptive_stop("Invalid adaptive.space coefficient metric.")
    ref <- object$reference
    .adaptive_keys(ref, c("available", "reason", "mean", "covariance", "n",
                         "denominator", "design"), "projection reference")
    if (!is.logical(ref$available) || length(ref$available) != 1L ||
        is.na(ref$available) || !.adaptive_count(ref$n) || ref$n != dims["n"] ||
        !identical(ref$denominator, "n-1"))
        .adaptive_stop("Invalid projection reference metadata.")
    if (!is.null(ref$mean) && (!.adaptive_numeric(ref$mean) ||
        !is.null(dim(ref$mean)) || length(ref$mean) != d ||
        any(!is.finite(ref$mean)) || !identical(names(ref$mean), labels)))
        .adaptive_stop("Invalid fitted mean in projection reference.")
    if (ref$available && is.null(ref$mean))
        .adaptive_stop("Available projection reference has no fitted mean.")
    # Reuse the existing metadata/language validator on a local attribute
    # carrier. The S3 result stores this record in reference$design, not env.spec.
    spec <- .lfmm2_env_spec(structure(list(), env.spec = ref$design))
    if (!is.null(spec) && (spec$n != dims["n"] || spec$d != d ||
                          !identical(spec$predictors, labels)))
        .adaptive_stop("Projection design metadata disagree with fitted coordinates.")
    list(d = d, labels = labels, spec = spec)
}

.adaptive_projection_finite <- function(X, label, term = NULL) {
    bad <- which(!is.finite(X), arr.ind = TRUE)
    if (length(bad)) {
        if (is.matrix(X)) {
            row <- bad[1L, 1L]
            if (is.null(term)) term <- paste0("column ", bad[1L, 2L])
        } else row <- bad[1L]
        .adaptive_stop(label, ": non-finite value for ", term, " at row ", row, ".")
    }
    X
}

.adaptive_projection_design <- function(data, design, label) {
    if (is.data.frame(data)) .lfmm2_numeric_frame(data)
    else if (!is.matrix(data) || !.adaptive_numeric(data))
        .adaptive_stop(label, " must be a numeric matrix or ordinary numeric data.frame.")
    if (nrow(data) < 1L || ncol(data) < 1L)
        .adaptive_stop(label, " must contain at least one row and one column.")
    spec <- design$spec
    if (!is.null(spec) && !is.null(spec$formula)) {
        if (!is.data.frame(data))
            .adaptive_stop(label, ": formula projection requires a numeric data.frame.")
        vars <- names(data)
        if (is.null(vars) || anyNA(vars) || any(!nzchar(vars)) || anyDuplicated(vars))
            .adaptive_stop(label, ": formula variables require unique nonempty names.")
        compiled <- .lfmm2_formula_terms(stats::as.formula(spec$formula, env = baseenv()))
        required <- vapply(compiled$terms, function(x) x$variable, character(1))
        absent <- setdiff(required, vars)
        if (length(absent))
            .adaptive_stop(label, ": missing formula variables: ", paste(absent, collapse = ", "), ".")
        values <- lapply(compiled$terms, function(term) {
            x <- .adaptive_projection_finite(data[[term$variable]], label, term$label)
            x <- suppressWarnings(switch(term$op, identity = x,
                power = x ^ term$exponent, log = log(x), sqrt = sqrt(x)))
            .adaptive_projection_finite(x, label, term$label)
        })
        X <- do.call(cbind, values)
        dimnames(X) <- list(rownames(data), compiled$labels)
        return(list(X = X, matching = "formula"))
    }
    if (ncol(data) != design$d)
        .adaptive_stop(label, " must have exactly d fitted design columns.")
    labels <- design$labels
    positional <- is.null(labels) || anyNA(labels) || any(!nzchar(labels)) ||
                  anyDuplicated(labels) > 0L
    if (positional) {
        if (!is.matrix(data))
            .adaptive_stop(label, ": unnamed or ambiguous fitted coordinates require an explicit positional matrix.")
        X <- data
        colnames(X) <- labels
        matching <- "asserted_position"
    } else {
        vars <- colnames(data)
        if (is.null(vars) || anyNA(vars) || any(!nzchar(vars)) ||
            anyDuplicated(vars) || !setequal(vars, labels))
            .adaptive_stop(label, " requires exactly the fitted predictor names.")
        X <- as.matrix(data)[, match(labels, vars), drop = FALSE]
        matching <- "names"
    }
    list(X = .adaptive_projection_finite(X, label), matching = matching)
}

.adaptive_projection_axes <- function(axes, d) {
    if (is.null(axes)) return(seq_len(d))
    if (!.adaptive_numeric(axes) || !is.null(dim(axes)) || !length(axes) ||
        any(!is.finite(axes)) || any(axes < 1 | axes > d | axes != floor(axes)) ||
        anyDuplicated(axes))
        .adaptive_stop("axes must be nonempty, unique positive integer indices in range.")
    as.integer(axes)
}

.adaptive_projection_gea <- function(component, D, axes, coordinates) {
    d <- ncol(D)
    P <- component$vectors
    lambda <- component$eigenvalues
    if (!component$status %in% c("ok", "zero_trace") ||
        !is.matrix(P) || !.adaptive_numeric(P) || !identical(dim(P), c(d, d)) ||
        any(!is.finite(P)) || !.adaptive_numeric(lambda) ||
        !is.null(dim(lambda)) || length(lambda) != d ||
        any(!is.finite(lambda)) || any(lambda < 0))
        .adaptive_stop("Invalid retained GEA eigensystem.")
    directions <- P[, axes, drop = FALSE]
    loadings <- directions
    if (coordinates == "genetic") {
        loadings <- sweep(directions, 2L, sqrt(lambda[axes]), "*")
        positive <- directions != 0 & rep(lambda[axes] > 0, each = d)
        if (any(!is.finite(loadings)) || any(positive & loadings == 0))
            .adaptive_stop("GEA loadings: numerical-range error (overflow/underflow).")
    }
    scores <- .adaptive_matmult(D, loadings, "GEA projection")
    axis.names <- colnames(P)[axes]
    if (is.null(axis.names)) axis.names <- paste0("GEA", axes)
    dimnames(scores) <- list(rownames(D), axis.names)
    colnames(loadings) <- colnames(directions) <- axis.names
    list(scores = scores, loadings = loadings, directions = directions)
}

# Scaling columns directly avoids forming an inverse covariance or squaring
# tiny standard deviations. Positive values are never thresholded here.
.adaptive_projection_scale <- function(A, scales, label) {
    result <- sweep(A, 2L, scales, "*")
    if (any(!is.finite(result)) || any(A != 0 & result == 0))
        .adaptive_stop(label, ": numerical-range error (overflow/underflow).")
    result
}

.adaptive_projection_support <- function(object) {
    Sigma <- object$reference$covariance
    d <- as.integer(object$dimensions["d"])
    if (is.null(Sigma))
        .adaptive_stop("Genomic PCA requires fitting environmental moments; no reference covariance.")
    if (!is.matrix(Sigma) || !identical(dim(Sigma), c(d,d)))
        .adaptive_stop("Invalid fitting covariance dimensions.")
    tol <- .adaptive_tol(object$diagnostics$tolerances, d)
    e <- .adaptive_psd(Sigma, tol, "Projection fitting covariance")
    keep <- e$values > tol$support * max(e$values)
    r <- sum(keep)
    R <- e$vectors[, keep, drop = FALSE]
    roots <- sqrt(e$values[keep]) * sqrt(e$scale)
    if (any(!is.finite(roots) | roots == 0))
        .adaptive_stop("Whitening: numerical-range error in covariance roots.")
    inverse <- 1 / roots
    if (any(!is.finite(inverse)))
        .adaptive_stop("Whitening: numerical-range error in inverse roots.")
    forward <- .adaptive_projection_scale(R, roots, "Covariance roots")
    backward <- .adaptive_projection_scale(R, inverse, "Whitening")
    Cb <- object$coefficient.metric$matrix
    G <- metric.factor <- b <- NULL
    if (r > 0L && r < d) {
        checked <- .adaptive_psd(Cb, tol, "Projection coefficient metric")
        b <- .adaptive_factor(Cb, checked, tol, "Supported coefficient factor")$factor
        metric.factor <- .adaptive_matmult(b, forward, "Supported spectral factor")
        G <- if (nrow(metric.factor)) .adaptive_gram(metric.factor, 1, "Supported Gram") else matrix(0,r,r)
    }
    full <- object$genomic.pca$matrix
    if (is.null(full)) full <- .adaptive_congruence(Cb, Sigma,
        .adaptive_psd(Cb, tol, "Projection coefficient metric"), e, tol)$matrix
    supported <- if (r == d) full else if (r == 0L) matrix(0,d,d) else
        .adaptive_matmult(.adaptive_matmult(R, G, "Supported Cbz"), t(R), "Supported Cbz")
    residual <- max(abs(full - supported))
    if (!is.finite(residual)) .adaptive_stop("Support comparison: numerical-range error.")
    environmental <- if(e$scale > 0) .adaptive_restore(e$values, log(e$scale),
        "Environmental eigenvalues") else e$values
    discarded <- if(e$scale > 0) .adaptive_restore(sum(e$values[!keep]), log(e$scale),
        "Discarded environmental trace") else 0
    full.scale <- max(abs(full))
    diagnostics <- list(available = TRUE, reason = NULL, rank = as.integer(r),
        threshold = tol$support * max(environmental),
        eigenvalues.retained = environmental[keep], eigenvalues.discarded = environmental[!keep],
        discarded.trace = discarded, Cbz.residual.absolute = residual,
        Cbz.residual.relative = if(full.scale > 0) residual/full.scale else if(residual == 0) 0 else Inf,
        status = if(r == 0L) "zero_support" else if(r < d) "reduced_support" else "full_support")
    list(r=r, R=R, roots=roots, forward=forward, backward=backward,
        G=G, factor=metric.factor, coefficient.factor=b, diagnostics=diagnostics,
        tolerance=tol$projection,
        covariance.norm = sqrt(e$scale) * sqrt(sum(e$values)))
}

.adaptive_projection_pca <- function(object, support = NULL) {
    if (is.null(support)) support <- .adaptive_projection_support(object)
    d <- as.integer(object$dimensions["d"])
    r <- support$r; R <- support$R
    forward <- support$forward; backward <- support$backward
    tol <- object$diagnostics$tolerances
    if (r == d) {
        component <- object$genomic.pca
        Q <- component$vectors
        if (!is.matrix(Q) || !.adaptive_numeric(Q) ||
            !identical(dim(Q), c(d,d)) || any(!is.finite(Q)) ||
            !component$status %in% c("ok", "zero_trace") ||
            !.adaptive_numeric(component$eigenvalues) ||
            !is.null(dim(component$eigenvalues)) || length(component$eigenvalues) != d ||
            any(!is.finite(component$eigenvalues) | component$eigenvalues < 0))
            .adaptive_stop("Invalid retained Genomic PCA eigensystem.")
        rotated <- .adaptive_matmult(t(R), Q, "Whitening axes")
        N <- .adaptive_matmult(backward, rotated, "Full whitening map")
        directions <- .adaptive_matmult(forward, rotated, "Full environmental directions")
        system <- "genomic.pca"
    } else if (r > 0L) {
        G <- support$G; metric.factor <- support$factor
        component <- .adaptive_spectrum(G, tol, object$threshold,
            paste0("Support", seq_len(r)), "GPCS", factor = if(nrow(metric.factor)) metric.factor else NULL)
        N <- .adaptive_matmult(backward, component$vectors, "Supported whitening map")
        directions <- .adaptive_matmult(forward, component$vectors, "Supported environmental directions")
        system <- "genomic.pca.supported"
    } else {
        component <- list(status = "zero_support", eigenvalues = numeric(),
            vectors = matrix(numeric(),0,0), proportion = numeric(), cumulative = numeric(),
            rank = 0L, axes.threshold = NA_integer_, spectral.effective.rank = NA_real_)
        N <- directions <- matrix(numeric(),d,0)
        system <- "genomic.pca.supported"
    }
    rownames(N) <- rownames(directions) <- object$display.labels
    colnames(N) <- colnames(directions) <- if (r) colnames(component$vectors) else character()
    list(component = component, environmental = N, directions = directions,
        axis.system = system, support = support$diagnostics)
}

.adaptive_projection_pca_scores <- function(map, D, axes, coordinates) {
    N <- map$environmental[, axes, drop = FALSE]
    directions <- map$directions[, axes, drop = FALSE]
    loadings <- N
    if (coordinates == "genetic") {
        weights <- sqrt(map$component$eigenvalues[axes])
        # Zero genetic modes have exactly zero scores, while their unweighted
        # environmental axes remain available.
        loadings[, weights == 0] <- 0
        positive <- which(weights > 0)
        if (length(positive)) loadings[,positive] <- .adaptive_projection_scale(
            N[,positive,drop=FALSE], weights[positive], "Genomic PCA loadings")
    }
    scores <- .adaptive_matmult(D, loadings, "Genomic PCA projection")
    dimnames(scores) <- list(rownames(D), colnames(N))
    list(scores = scores, loadings = loadings, directions = directions)
}

# No m-by-L matrix: the independent metric factor has at most d rows.
.adaptive_projection_squares <- function(X, label, details=FALSE) {
    bounds<-lapply(seq_len(nrow(X)),function(i)
        .adaptive_projection_sum_products(X[i,],X[i,],label))
    result<-vapply(bounds,function(x)x$value,numeric(1))
    names(result)<-rownames(X)
    if(details) list(value=result,bounds=bounds) else result
}

.adaptive_projection_in_support <- function(D, support) {
    if (support$r == ncol(D)) return(D)
    .adaptive_matmult(.adaptive_matmult(D, support$R, "Support coordinates"),
        t(support$R), "Supported displacement")
}

.adaptive_projection_offsets <- function(object, D, support, selected, offset) {
    wanted <- if (offset == "all") c("full","support","selected") else offset
    result <- list(); decomposition <- NULL; rounding <- list()
    if (any(wanted %in% c("full","support"))) {
        tol <- object$diagnostics$tolerances
        Cb <- object$coefficient.metric$matrix
        metric.factor <- if (!is.null(support)) support$coefficient.factor else NULL
        if (is.null(metric.factor)) metric.factor <- .adaptive_factor(Cb, .adaptive_psd(Cb, tol,
            "Offset coefficient metric"), tol, "Offset coefficient factor")$factor
        if ("full" %in% wanted) {
            sums<-.adaptive_projection_squares(.adaptive_matmult(D,t(metric.factor),"Full offset"),
                "Full offset squared",details=TRUE)
            result$full<-sums$value;rounding$full<-sums$bounds
        }
        if ("support" %in% wanted) {
            U <- .adaptive_projection_in_support(D, support)
            V <- D - U
            UF <- .adaptive_matmult(U, t(metric.factor), "Support offset")
            VF <- .adaptive_matmult(V, t(metric.factor), "Perpendicular offset")
            sums<-.adaptive_projection_squares(UF,"Support offset squared",details=TRUE)
            result$support<-sums$value;rounding$support<-sums$bounds
            rounding$cross<-lapply(seq_len(nrow(D)),function(i)
                .adaptive_projection_sum_products(UF[i,],VF[i,],"Cross offset",shift=1L))
            cross<-vapply(rounding$cross,function(x)x$value,numeric(1))
            names(cross)<-rownames(D)
            sums<-.adaptive_projection_squares(VF,"Perpendicular offset squared",details=TRUE)
            rounding$perp<-sums$bounds
            decomposition<-list(perp=sums$value,cross=cross)
        }
    }
    if ("selected" %in% wanted) {
        sums<-.adaptive_projection_squares(selected,"Selected offset squared",details=TRUE)
        result$selected<-sums$value;rounding$selected<-sums$bounds
    }
    result <- lapply(result[wanted], function(x) { names(x) <- rownames(D); x })
    if (!is.null(decomposition)) names(decomposition$perp) <- rownames(D)
    list(offsets=result,decomposition=decomposition,rounding=rounding)
}

# A scaled Euclidean norm does not require the squared norm to be representable.
.adaptive_projection_norms <- function(X) {
    vapply(seq_len(nrow(X)), function(i) {
        a <- max(c(0,abs(X[i,])))
        if (a == 0) 0 else a * sqrt(sum((X[i,]/a)^2))
    }, numeric(1))
}

.adaptive_projection_outside <- function(D, support) {
    residual <- D - .adaptive_projection_in_support(D, support)
    norms <- .adaptive_projection_norms(residual)
    total <- .adaptive_projection_norms(D)
    # These norms are expressed in the fitted design's coordinate units.
    threshold <- support$tolerance * pmax(total, support$covariance.norm)
    if (any(!is.finite(norms)) || any(!is.finite(total)) || any(!is.finite(threshold)))
        .adaptive_stop("Outside-support norms: numerical-range error.")
    names(norms) <- names(total) <- names(threshold) <- rownames(D)
    list(outside.support = norms > threshold, residual.norm = norms,
        total.norm = total, threshold = threshold, units = "fitted_design",
        interpretation = "Geometric diagnostic; not a bound on genomic offset error.")
}

.adaptive_projection_diagnostics <- function(object, prepared, other, D, support, type) {
    values <- list(newdata=NULL, reference=NULL, displacement=NULL)
    reasons <- list(newdata=NULL, reference="not_requested", displacement="not_requested")
    endpoints <- list(newdata=prepared, reference=other)
    for (key in names(endpoints)) {
        X <- endpoints[[key]]
        if (is.null(X)) next
        if (is.null(support)) reasons[[key]] <- "no_reference"
        else if (is.null(object$reference$mean)) reasons[[key]] <- "missing_mean"
        else {
            centered <- .adaptive_projection_finite(sweep(X, 2L,
                object$reference$mean, "-"), paste(key,"centering"))
            values[key] <- list(.adaptive_projection_outside(centered, support))
            reasons[key] <- list(NULL)
        }
    }
    if (type == "displacement") {
        if (is.null(support)) reasons$displacement <- "no_reference" else {
            values$displacement <- .adaptive_projection_outside(D, support)
            reasons["displacement"] <- list(NULL)
        }
    }
    c(values, list(reasons=reasons))
}

# B1/4A: a posteriori controls for represented binary64 matrices. The
# acceptance envelope below is PROPOSED, not calibrated or release-approved.
.adaptive_b1_gamma <- function(n) {
    u <- .Machine$double.eps / 2
    if (n*u >= 1) .adaptive_stop("B1: accumulation bound outside reliable range.")
    n*u/(1-n*u)
}
.adaptive_b1_values <- function(A) {
    matrix(vapply(A, sum, numeric(1)), nrow(A), ncol(A))
}
.adaptive_b1_difference <- function(A, B) {
    if (!identical(dim(A),dim(B))) .adaptive_stop("B1: incompatible residual dimensions.")
    matrix(lapply(seq_along(A), function(i)
        .adaptive_expansion(c(A[[i]],-B[[i]]))),nrow(A),ncol(A))
}
# Directed one-ulp enclosure on represented IEEE binary64 numbers. Bounds
# use these operations, not an empirically inflated residual. Reject overflow.
.adaptive_b1_next <- function(x, direction=1) {
    if(length(x)!=1L || !is.finite(x) || !direction %in% c(-1,1))
        .adaptive_stop("B1: unavailable directed enclosure.")
    if(x==0) return(direction * .Machine$double.xmin * .Machine$double.eps)
    bytes <- as.integer(writeBin(x,raw(),size=8L,endian="little"))
    change <- direction * sign(x)
    for(i in 1:8) {
        z <- bytes[i]+change
        bytes[i] <- z %% 256
        if(z>=0 && z<256) break
    }
    value <- readBin(as.raw(bytes),"double",n=1,size=8L,endian="little")
    if(!is.finite(value)) .adaptive_stop("B1: nonrepresentable enclosure; numerical range.")
    value
}
.adaptive_b1_add <- function(a,b) {
    if(a==0) return(b)
    if(b==0) return(a)
    .adaptive_b1_next(a+b)
}
.adaptive_b1_mul <- function(a,b) {
    if(a==0 || b==0) return(0)
    if(a<0 || b<0) .adaptive_stop("B1: invalid nonnegative enclosure.")
    .adaptive_b1_next(a*b)
}
.adaptive_b1_div <- function(a,b) {
    if(a==0) return(0)
    if(a<0 || b<=0) .adaptive_stop("B1: invalid bound quotient.")
    .adaptive_b1_next(a/b)
}
.adaptive_b1_norm_bound <- function(entry, nr, nc) {
    # Dimensions are doubles BEFORE multiplication: no integer overflow.
    if(length(entry)!=1L || !is.finite(entry) || entry<0 ||
       any(!is.finite(c(nr,nc))) || any(c(nr,nc)<0) || any(c(nr,nc)!=floor(c(nr,nc))))
        .adaptive_stop("B1: invalid norm bound operands.")
    count <- as.double(nr)*as.double(nc)
    if(!is.finite(count) || count>=2^53 || count<0)
        .adaptive_stop("B1: unrepresentable dimension bound.")
    if(entry==0 || count==0) return(0)
    .adaptive_b1_mul(.adaptive_b1_next(sqrt(count)),entry)
}
.adaptive_b1_enclose <- function(x) {
    if(length(x)>2^20 || any(!is.finite(x)))
        .adaptive_stop("B1: invalid/overlong expansion enclosure.")
    z <- .adaptive_projection_sum_products(x,rep(1,length(x)),"B1 expansion evaluation")
    error <- if(is.null(z$error.bound)) .Machine$double.xmin*.Machine$double.eps else z$error.bound
    list(value=z$value,error=error,upper=.adaptive_b1_add(abs(z$value),error))
}
.adaptive_b1_compare <- function(A, B, mode="global", scale=NULL) {
    E <- .adaptive_b1_difference(A,B)
    if (!length(E)) return(list(absolute=0,normalized=0,evaluation.bound=0,evaluation.bound.normalized=0,
        operator.upper.bound=0,scale=0))
    evaluated <- lapply(E,.adaptive_b1_enclose)
    upper <- matrix(vapply(evaluated,function(z)z$upper,numeric(1)),nrow(E))
    uncertainty <- matrix(vapply(evaluated,function(z)z$error,numeric(1)),nrow(E))
    expected <- abs(.adaptive_b1_values(B))
    if (is.null(scale)) {
        scale <- if(mode=="columns") matrix(rep(apply(expected,2,max),each=nrow(B)),nrow(B)) else
            if(mode=="entry") expected else matrix(max(c(0,expected)),nrow(B),ncol(B))
        scale[scale==0] <- 1
    }
    if(any(!is.finite(scale)) || any(scale<=0)) .adaptive_stop("B1: invalid residual scale.")
    # Scale is an explicitly represented acceptance-policy quantity, not an
    # enclosure of an ideal norm. Quotients of upper bounds round outwards.
    ratios <- function(x) max(mapply(.adaptive_b1_div,as.numeric(x),as.numeric(scale)))
    list(absolute=max(upper), normalized=ratios(upper),
        evaluation.bound=max(uncertainty),evaluation.bound.normalized=ratios(uncertainty),
        operator.upper.bound=.adaptive_b1_norm_bound(max(upper),nrow(E),ncol(E)),scale=max(scale))
}
# For numeric R of full column rank, A=RR', P=R(R'R)^-1R'.
# If delta bounds ||R'R-I||<1, eta bounds ||A-P||. All arithmetic
# constructing eta and its metric correction is directed outwards.
.adaptive_b1_support_reference <- function(R,C) {
    em <- function(A,B) .adaptive_em(A,B,"B1 support reference")
    el <- .adaptive_el; r<-ncol(R)
    gram <- .adaptive_b1_compare(em(el(t(R)),el(R)),el(diag(r)))
    delta <- gram$operator.upper.bound
    if(delta>=1) .adaptive_stop("B1: support Gram not certifiably full rank; defect >= 1.")
    denominator <- if(delta==0) 1 else .adaptive_b1_next(1-delta,-1)
    eta <- .adaptive_b1_div(.adaptive_b1_mul(.adaptive_b1_add(1,delta),delta),denominator)
    A <- em(el(R),el(t(R)))
    zero <- function(X) matrix(rep(list(numeric()),length(X)),nrow(X),ncol(X))
    # Work in retained coordinates. A global ||C|| bound loses all
    # cancellation when C nearly annihilates the support (F2/F4).
    K <- em(em(el(t(R)),el(C)),el(R))
    kn <- .adaptive_b1_compare(K,zero(K))$operator.upper.bound
    beta <- .adaptive_b1_div(delta,denominator)
    correction <- .adaptive_b1_mul(.adaptive_b1_add(1,delta),
        .adaptive_b1_mul(.adaptive_b1_add(.adaptive_b1_mul(2,beta),
            .adaptive_b1_mul(beta,beta)),kn))
    list(gram=gram,delta=delta,projector.distance.upper=eta,
        metric.correction.upper=correction,A=A,
        reference="Exact orthogonal projector onto span of represented R columns")
}
.adaptive_b1_root_reference <- function(U,Sigma,roots,delta) {
    # U=R Dr R' is exactly PSD on represented operands. For full rank,
    # a <= lambda_min(U), b <= lambda_min(Sigma), and
    # ||U-sqrt(Sigma)|| <= ||U^2-Sigma||/(a+sqrt(b)).
    em<-function(A,B).adaptive_em(A,B,"B1 covariance root")
    residual<-.adaptive_b1_compare(em(U,U),.adaptive_el(Sigma))
    if(length(roots)!=nrow(Sigma) || nrow(Sigma)!=ncol(Sigma) ||
       any(!is.finite(roots)) || any(roots<=0))
        .adaptive_stop("B1: invalid full covariance root reference.")
    if(!length(roots)) return(list(residual=residual,distance.upper=0))
    a<-.adaptive_b1_next(.adaptive_b1_next(1-delta,-1)*min(roots),-1)
    aa<-if(a<=0) 0 else .adaptive_b1_next(a*a,-1)
    b<-if(aa<=0) 0 else .adaptive_b1_next(aa-residual$operator.upper.bound,-1)
    if(a<=0 || b<=0) .adaptive_stop("B1: principal covariance root distance not certifiable.")
    denominator<-.adaptive_b1_next(a+.adaptive_b1_next(sqrt(b),-1),-1)
    coarse<-.adaptive_b1_div(residual$operator.upper.bound,denominator)
    # Refine by an a posteriori Sylvester correction. The eigensolver below
    # only supplies a candidate Z, never a bound. Its residual is enclosed
    # independently: ||L_U^-1 E||_F <= ||Z||_F + ||L_U Z-E||_F/(2a).
    # Delta=S-U satisfies L_U Delta=-E-Delta^2, and ||Delta||<=coarse.
    el<-.adaptive_el
    E<-.adaptive_b1_difference(em(U,U),el(Sigma))
    uhat<-.adaptive_b1_values(U); ehat<-.adaptive_b1_values(E)
    eig<-eigen(uhat,symmetric=TRUE)
    refinement<-NULL; distance<-coarse
    if(all(is.finite(eig$values)) && all(eig$values>0)) {
        V<-eig$vectors
        Z<-V%*%((t(V)%*%ehat%*%V)/outer(eig$values,eig$values,"+"))%*%t(V)
        if(all(is.finite(Z))) {
            uz<-em(U,el(Z));zu<-em(el(Z),U)
            lhs<-matrix(lapply(seq_along(uz),function(i)
                .adaptive_expansion(c(uz[[i]],zu[[i]]))),nrow(uz))
            defect<-.adaptive_b1_compare(lhs,E)
            zn<-.adaptive_b1_norm_bound(max(abs(Z)),nrow(Z),ncol(Z))
            twice.a<-.adaptive_b1_next(2*a,-1)
            linear<-.adaptive_b1_add(zn,.adaptive_b1_div(defect$operator.upper.bound,twice.a))
            refined<-.adaptive_b1_add(linear,
                .adaptive_b1_div(.adaptive_b1_mul(coarse,coarse),twice.a))
            distance<-min(coarse,refined)
            refinement<-list(sylvester.residual=defect,candidate.norm.upper=zn,
                linear.solution.upper=linear,distance.upper=refined)
        }
    }
    list(residual=residual,distance.upper=distance,coarse.upper=coarse,
        sylvester.refinement=refinement)
}
.adaptive_b1_add_error <- function(check,extra,scale) {
    check$absolute<-.adaptive_b1_add(check$absolute,extra)
    check$operator.upper.bound<-.adaptive_b1_add(check$operator.upper.bound,extra)
    check$normalized<-.adaptive_b1_add(check$normalized,.adaptive_b1_div(extra,scale))
    check$reference.correction.upper<-extra
    check
}
.adaptive_b1_certificate <- function(object, map, support, result, axes,
        coordinates, metric, D, quantities) {
    system <- if(is.null(map)) "gea" else map$axis.system
    target.name <- if(system=="genomic.pca.supported") "Pi Cb Pi" else "Cb"
    label <- paste("B1",metric,system,"target",target.name)
    # Every failure, including range errors in a protected kernel, has context.
    tryCatch(.adaptive_b1_controls(object,map,support,result,axes,coordinates,
        metric,D,quantities,system,target.name,label), error=function(e) {
            if(inherits(e,"adaptive.b1.error")) stop(e)
            stop(structure(list(message=paste0(label,": residual=unresolved; scale=",format(max(c(0,abs(object$coefficient.metric$matrix))),digits=17),"; ",
                "budget=",format(64*.adaptive_b1_gamma(8*as.integer(object$dimensions["d"])+16),digits=17),
                " (proposed normalized); axes=",paste(axes,collapse=","),"; ",conditionMessage(e)),
                call=NULL),class=c("adaptive.b1.error","error","condition")))
        })
}
.adaptive_b1_controls <- function(object,map,support,result,axes,coordinates,
        metric,D,quantities,system,target.name,label) {
    d <- as.integer(object$dimensions["d"])
    component <- if(is.null(map)) object$gea else map$component
    k <- length(component$eigenvalues)
    empty <- matrix(0,1,d)
    N <- if(is.null(map)) .adaptive_projection_gea(component,empty,seq_len(k),"environmental")$loadings else map$environmental
    M <- if(is.null(map)) .adaptive_projection_gea(component,empty,seq_len(k),"genetic")$loadings else
        .adaptive_projection_pca_scores(map,empty,seq_len(k),"genetic")$loadings
    directions <- if(is.null(map)) component$vectors else map$directions
    V <- component$vectors
    lambda <- component$eigenvalues
    C <- object$coefficient.metric$matrix
    el <- .adaptive_el
    em <- function(A,B) .adaptive_em(A,B,label)
    mm <- function(A,B) em(el(A),el(B))
    cmp <- .adaptive_b1_compare
    support.reference <- if(is.null(support)) NULL else
        .adaptive_b1_support_reference(support$R,C)
    target <- el(C)
    if(system=="genomic.pca.supported") {
        Pi <- mm(support$R,t(support$R))
        target <- em(em(Pi,target),Pi)
    }
    magnitude <- max(c(0,abs(.adaptive_b1_values(target))))
    power <- if(magnitude>0) floor(log2(magnitude)/2) else 0
    for(i in seq_along(target)) target[[i]] <- .adaptive_binary(target[[i]],-2*power,label)
    Mn <- .adaptive_binary(M,-power,label)
    gram <- mm(Mn,t(Mn))
    checks <- list(reconstruction=cmp(gram,target))
    if(!is.null(support.reference)) checks$support.orthogonality <- support.reference$gram
    if(system=="genomic.pca.supported") {
        correction <- .adaptive_binary(support.reference$metric.correction.upper,-2*power,label)
        checks$reconstruction$operator.upper.bound <- .adaptive_b1_add(
            checks$reconstruction$operator.upper.bound,correction)
        checks$reconstruction$absolute <- .adaptive_b1_add(checks$reconstruction$absolute,correction)
        checks$reconstruction$orthogonal.reference.correction <- correction
        checks$reconstruction$normalized <- .adaptive_b1_add(checks$reconstruction$normalized,
            .adaptive_b1_div(correction,if(magnitude==0) 1 else .adaptive_binary(magnitude,-2*power,label)))
    }
    # Coordinatewise diagonals and independent energy probes supplement a
    # global norm check. Rank/support tolerances never remove a probe.
    diagonal <- function(A) matrix(lapply(seq_len(nrow(A)),function(i) A[[i,i]]),ncol=1)
    checks$coordinate.energy <- cmp(diagonal(gram),diagonal(target),"entry")
    probe <- if(system=="genomic.pca.supported") support$R else
        .adaptive_psd(C,object$diagnostics$tolerances,"B1 coefficient probes")$vectors
    coefficient.factor <- .adaptive_factor(C,.adaptive_psd(C,object$diagnostics$tolerances,label),
        object$diagnostics$tolerances,label)
    witness.factor <- if(system=="genomic.pca.supported") NULL else
        .adaptive_binary(coefficient.factor$factor,-power,label)
    checks$weak.energy <- .adaptive_b1_weak_energy(gram,target,probe,witness.factor,8*d+16)
    I <- diag(k)
    checks$basis <- cmp(mm(t(V),V),el(I))
    groups <- list()
    if(k>0L) {
        # Use the existing unresolved-gap convention only for grouping, never
        # to drop a positive mode. Compare projectors, not arbitrary signs or
        # eigenvectors within an unresolved multiple eigenspace.
        group.id <- cumsum(c(1L,abs(diff(lambda))>
            object$diagnostics$tolerances$rank*max(lambda)))
        groups <- split(seq_len(k),group.id)
        reference.basis <- .adaptive_psd(component$matrix,object$diagnostics$tolerances,
            "B1 reference eigenspaces")$vectors
        for(g in seq_along(groups)) {
            j<-groups[[g]]
            checks[[paste0("subspace.",g)]] <- cmp(mm(V[,j,drop=FALSE],t(V[,j,drop=FALSE])),
                mm(reference.basis[,j,drop=FALSE],t(reference.basis[,j,drop=FALSE])))
        }
    }
    root.reference <- NULL
    if(is.null(map)) {
        checks$environmental <- cmp(el(N),el(V),"columns")
        expected <- matrix(0,nrow(V),k)
        expected[,lambda>0] <- .adaptive_projection_scale(V[,lambda>0,drop=FALSE],
            .adaptive_binary(sqrt(lambda[lambda>0]),-power,label),label)
        checks$axes <- cmp(el(Mn),el(expected),"columns")
        checks$directions <- cmp(el(directions),el(V),"columns")
    } else {
        # U N = V, including null genetic columns. U is S for a full system
        # and Dr Rr' for a supported one. No division by a genetic weight.
        # Exact products of represented R and roots; no rounded forward
        # matrix is silently treated as the exact principal covariance root.
        Dr <- diag(support$roots,nrow=support$r)
        forward.exact <- mm(support$R,Dr)
        U <- if(support$r==d) em(forward.exact,el(t(support$R))) else mm(Dr,t(support$R))
        checks$environmental <- cmp(em(U,el(N)),el(V),"columns")
        if(support$r<d) {
            leak <- cmp(el(N),em(support.reference$A,el(N)),"columns",
                scale=if(k==0) matrix(numeric(),d,0) else
                    matrix(rep(pmax(apply(abs(N),2,max),.Machine$double.xmin),each=d),d,k))
            normN <- .adaptive_b1_norm_bound(max(c(0,abs(N))),d,k)
            extra <- .adaptive_b1_mul(support.reference$projector.distance.upper,normN)
            leak$operator.upper.bound <- .adaptive_b1_add(leak$operator.upper.bound,extra)
            leak$absolute <- .adaptive_b1_add(leak$absolute,extra)
            leak$orthogonal.reference.correction <- extra
            # For each column scale s_j, ||N_j||_2 <= sqrt(d)*s_j.
            # Keep the same scales as cmp, including tiny and null columns.
            leak$normalized <- .adaptive_b1_add(leak$normalized,
                if(k==0L) 0 else .adaptive_b1_norm_bound(
                    support.reference$projector.distance.upper,d,1))
            checks$environmental.outside.support <- leak
        }
        weighted <- .adaptive_projection_scale(V[,lambda>0,drop=FALSE],
            .adaptive_binary(sqrt(lambda[lambda>0]),-power,label),label)
        expected <- matrix(0,nrow(V),k); expected[,lambda>0] <- weighted
        checks$axes <- cmp(em(U,el(Mn)),el(expected),"columns")
        expected.directions <- em(if(support$r==d) U else forward.exact,el(V))
        checks$directions <- cmp(el(directions),expected.directions,"columns")
        if(support$r==d) {
            root.reference <- .adaptive_b1_root_reference(U,object$reference$covariance,
                support$roots,support.reference$delta)
            rho<-root.reference$distance.upper
            column.norm<-function(X) max(c(0,vapply(seq_len(ncol(X)),function(j)
                .adaptive_b1_norm_bound(max(abs(X[,j])),nrow(X),1),numeric(1))))
            column.scale<-function(X) min(apply(abs(X),2,function(x)max(c(0,x))))
            checks$environmental <- .adaptive_b1_add_error(checks$environmental,
                .adaptive_b1_mul(rho,column.norm(N)),column.scale(V))
            # The exact reference is S; the weights/axis order stay frozen.
            axis.scale<-min(apply(abs(expected),2,function(x) {a<-max(c(0,x));if(a==0) 1 else a}))
            checks$axes <- .adaptive_b1_add_error(checks$axes,
                .adaptive_b1_mul(rho,column.norm(Mn)),axis.scale)
            checks$directions <- .adaptive_b1_add_error(checks$directions,
                .adaptive_b1_mul(rho,column.norm(V)),max(.Machine$double.xmin,column.scale(directions)))
        }
        # Covariance in public units is evaluated from the original frozen
        # matrix, not a reconstruction manufactured from the score map.
        covariance <- em(em(el(t(M)),el(object$reference$covariance)),el(M))
        checks$score.covariance <- cmp(covariance,el(diag(lambda,nrow=k)),"entry")
    }
    # Verify the maps actually returned for the requested order/subset.
    public <- if(coordinates=="environmental") N else M
    checks$returned.map <- cmp(el(result$loadings),el(public[,axes,drop=FALSE]),"columns")
    checks$returned.directions <- cmp(el(result$directions),el(directions[,axes,drop=FALSE]),"columns")
    score.expected <- mm(D,public[,axes,drop=FALSE])
    score.scale <- abs(D)%*%abs(public[,axes,drop=FALSE]); score.scale[score.scale==0]<-1
    checks$scores <- cmp(el(result$scores),score.expected,scale=score.scale)
    # Coefficient factor uncertainty is checked independently of spectral maps.
    metric.factor <- coefficient.factor$factor
    # Coordinate equilibration, rather than a single global scale, protects
    # crossed-scale F1 factors even when the supported metric is exactly zero.
    cp <- rep(0,d); active <- diag(C)>0
    cp[active] <- floor(log2(diag(C)[active])/2)
    Fn <- metric.factor; Cfactor <- C
    for(j in seq_len(d)) Fn[,j] <- .adaptive_binary(metric.factor[,j],-cp[j],label)
    for(i in seq_len(d)) for(j in seq_len(d))
        Cfactor[i,j] <- .adaptive_binary(C[i,j],-cp[i]-cp[j],label)
    factor.check <- cmp(mm(t(Fn),Fn),el(Cfactor))
    checks$coefficient.factor <- factor.check
    covariance.check <- NULL
    if (!is.null(support)) {
        projected <- em(em(el(t(support$R)),el(object$reference$covariance)),el(support$R))
        Dr <- diag(support$roots,nrow=length(support$roots))
        covariance.check <- cmp(projected,mm(Dr,Dr),"entry")
        checks$covariance.factor <- covariance.check
    }
    # Direct row quadratic forms, without an m-by-m or m-by-L matrix.
    if("selected" %in% names(quantities$offsets)) {
        genetic.expected <- mm(D,M[,axes,drop=FALSE])
        genetic.computed <- .adaptive_matmult(D,M[,axes,drop=FALSE],label)
        genetic.scale <- abs(D)%*%abs(M[,axes,drop=FALSE]);genetic.scale[genetic.scale==0]<-1
        checks$selected.scores <- cmp(el(genetic.computed),genetic.expected,scale=genetic.scale)
    }
    for(name in names(quantities$offsets)) {
        H <- if(name=="support") .adaptive_projection_in_support(D,support) else D
        expected <- vector("list",nrow(H)); scale <- numeric(nrow(H))
        reference.extra <- numeric(nrow(H))
        projected.exact <- if(name=="support") em(el(D),support.reference$A) else NULL
        for(i in seq_len(nrow(H))) {
            if(name=="selected") {
                # Compare directly with the exact action of the selected
                # represented genetic map, even for environmental output.
                z <- mm(H[i,,drop=FALSE],M[,axes,drop=FALSE])
                expected[[i]] <- .adaptive_expansion(unlist(lapply(z,
                    function(value) .adaptive_ep(value,value,label)),use.names=FALSE))
                scale[i] <- max(c(1,abs(.adaptive_b1_values(z))))^2
            } else {
                h.exact <- if(name=="support") projected.exact[i,,drop=FALSE] else el(H[i,,drop=FALSE])
                q <- em(em(h.exact,el(C)),t(h.exact))
                expected[[i]] <- q[[1]]
                if(name=="support") {
                    hn <- .adaptive_b1_enclose(.adaptive_products(D[i,],D[i,],label))$upper
                    reference.extra[i] <- .adaptive_b1_mul(support.reference$metric.correction.upper,hn)
                }
                # Quadratic evaluation scale; near-null offsets have an
                # absolute guarantee, never a uniform relative guarantee.
                # Support projection roundoff is measured against the input
                # displacement scale, not its possibly annihilated image.
                scale.h <- if(name=="support") D[i,] else H[i,]
                row.bound<-vapply(seq_len(d),function(j)
                    .adaptive_projection_sum_products(abs(C[j,]),abs(scale.h),label)$value,numeric(1))
                scale[i]<-.adaptive_projection_sum_products(abs(scale.h),row.bound,label)$value*
                    (1+.adaptive_b1_gamma(4))
                if(scale[i]==0) scale[i]<-1
            }
        }
        check <- cmp(el(matrix(quantities$offsets[[name]],ncol=1)),
            matrix(expected,ncol=1),scale=matrix(scale,ncol=1))
        check$absolute <- .adaptive_b1_add(check$absolute,max(reference.extra))
        check$normalized <- .adaptive_b1_add(check$normalized,
            max(mapply(.adaptive_b1_div,reference.extra,scale)))
        check$operator.upper.bound <- .adaptive_b1_add(check$operator.upper.bound,
            .adaptive_b1_norm_bound(max(reference.extra),length(reference.extra),1))
        check$reference.correction.per.row <- reference.extra
        check$target <- switch(name,full="h' Cb h",support="h' Pi Cb Pi h (orthogonal Pi)",
            selected="Exact selected represented genetic map applied to represented h")
        checks[[paste0("offset.",name)]] <- check
    }
    # A fixed, explicitly provisional policy. gamma is an accumulation model;
    # 64 is an uncalibrated safety margin, NOT a proven eigensolver constant.
    operations <- 8*d+16
    base <- 64*.adaptive_b1_gamma(operations)
    observed <- vapply(checks,function(x) x$normalized,numeric(1))
    failed <- names(observed)[!is.finite(observed)|observed>base]
    if(length(failed)) {
        reason <- paste0(label,": residual=",format(max(observed),digits=17),
            "; scale=metric/2^",2*power,"; budget=",format(base,digits=17),
            "; axes=",paste(axes,collapse=","),"; controls=",paste(failed,collapse=","))
        stop(structure(list(message=reason,call=NULL,checks=checks,budget=base),
            class=c("adaptive.b1.error","error","condition")))
    }
    inverse <- if(is.null(support)||!length(support$roots)) 0 else .adaptive_b1_next(max(1/support$roots))
    list(status="passed_proposed_budget",target=target.name,
        scale=list(metric.binary.exponent=2*power,metric.units="Cb / 2^exponent",
            environmental.units="fitted_design",inverse.root.norm=inverse,
            coefficient.column.binary.exponents=cp),
        reconstruction.residual=checks$reconstruction,
        environmental.residual=checks$environmental,axis.residual=checks$axes,
        axis.groups=groups,
        allowed.bound=list(normalized=base,operations=operations,safety.margin=64,
            calibrated=FALSE),
        budget.components=list(support.reference=support.reference,covariance.root=root.reference,
            coefficient.factor=factor.check,
            covariance.psd=list(validation=object$diagnostics$covariance,
                retained.factor=covariance.check),
            products=list(evaluation.bound=vapply(checks,function(x)x$evaluation.bound,numeric(1)),
                normalized.bound=vapply(checks,function(x)x$evaluation.bound.normalized,numeric(1)),
                model="Exact base-2^24 evaluation of expansion; directed binary64 enclosures; conditional IEEE754"),
            inverse.roots=list(norm=inverse,
                propagated.covariance.envelope=if(is.null(covariance.check)) NULL else
                    if(covariance.check$operator.upper.bound==0) 0 else
                        .adaptive_b1_mul(.adaptive_b1_mul(covariance.check$operator.upper.bound,inverse),inverse),
                role="worst-case amplification indicator; not an acceptance allowance"),
            restitution=list(binary.exponent=2*power,scaling="checked reversible powers of two"),
            offset.accumulation=quantities$rounding,
            reconstruction.and.axes=checks),
        offset.error.bound=list(operator.upper.bound=checks$reconstruction$operator.upper.bound,
            binary.exponent=2*power,multiplier="||h||^2",uniform.relative=FALSE,
            axes.certified=seq_len(k),axes.returned=axes,
            scope="Exact action of complete represented map; score roundoff separate; not a bound for truncated offsets.",
            returned.offsets=checks[grep("^offset[.]",names(checks))],
            prepared.data="Bounds start at represented prepared displacement; transformations not covered",
            decomposition.scope="perp/cross accumulation bounds concern computed operands; no separate orthogonal-Pi error bound is claimed for those diagnostics",
            environmental.reference="Full: principal root of frozen covariance with bounded root correction; reduced: represented Dr Rr' plus orthogonal leakage enclosure"),
        reason="B1 a posteriori checks pass the proposed budget; experimental validation is complete for tested cases on the reference platform. Guarantees are conditional on the stated arithmetic assumptions; the budget is not calibrated for production.")
}


.adaptive_b1_context <- function(e,object,metric,system,target,axes) {
    if(inherits(e,"adaptive.b1.error") ||
        !grepl("numerical|underflow|overflow|precision|range",conditionMessage(e),ignore.case=TRUE)) stop(e)
    d <- as.integer(object$dimensions["d"])
    budget <- 64*.adaptive_b1_gamma(8*d+16)
    scale <- max(c(0,abs(object$coefficient.metric$matrix)))
    stop(structure(list(message=paste0("B1 ",metric," ",system," target ",target,
        ": residual=unresolved; scale=",format(scale,digits=17),
        "; budget=",format(budget,digits=17)," (proposed normalized); axes=",
        if(is.null(axes)) "all" else paste(axes,collapse=","),"; ",conditionMessage(e)),call=NULL),
        class=c("adaptive.b1.error","error","condition")))
}

# Exact binary superaccumulation local to phase 2. Base-2^24 digits and
# 24-bit digit products are exact integers in binary64; carry after each add.
# Covers all finite binary64 products, including subnormal product tails.
.adaptive_projection_sum_products <- function(x,y,label,shift=0L) {
    if(length(x)!=length(y)||any(!is.finite(x))||any(!is.finite(y))||
        length(shift)!=1L||!shift%in%c(0L,1L))
        .adaptive_stop(label,": invalid finite product operands.")
    # Fail closed if the basic arithmetic model is unavailable. These probes
    # are necessary checks, not a proof of compiler/processor conformance.
    if(.Machine$double.base!=2 || .Machine$double.digits!=53 ||
       .Machine$double.xmin*.Machine$double.eps==0 ||
       1+.Machine$double.eps/2!=1 || 1-.Machine$double.eps/4!=1 ||
       (1+.Machine$double.eps)+.Machine$double.eps/2!=1+2*.Machine$double.eps)
        .adaptive_stop(label,": IEEE binary64 nearest-even/gradual underflow required.")
    radix<-2^24; origin<--2304L; size<-208L
    pos<-neg<-numeric(size)
    add<-function(a,integer,index) {
        while(integer!=0) {
            if(index<1L||index>size) .adaptive_stop(label,": accumulator range error.")
            q<-floor(integer/radix); digit<-integer-q*radix
            total<-a[index]+digit
            carry<-floor(total/radix)
            a[index]<-total-carry*radix
            integer<-q+carry;index<-index+1L
        }
        a
    }
    digits<-function(z) {
        exponent<-floor(log2(z))
        m<-.adaptive_binary(z,-exponent,label)
        # Correct a possible boundary rounding of log2 without logarithmic
        # rescaling of the original represented input.
        if(m>=2){m<-m/2;exponent<-exponent+1}
        if(m<1){m<-m*2;exponent<-exponent-1}
        integer<-m*2^52; result<-numeric(3)
        for(j in 1:3) {q<-floor(integer/radix);result[j]<-integer-q*radix;integer<-q}
        if(integer!=0 || any(result!=floor(result)) ||
           result[1]+radix*result[2]+radix^2*result[3]!=m*2^52)
            .adaptive_stop(label,": unverified binary mantissa decomposition.")
        list(digits=result,exponent=exponent-52L)
    }
    active<-which(x!=0 & y!=0)
    for(i in active) {
        a<-digits(abs(x[i]));b<-digits(abs(y[i]))
        exponent<-a$exponent+b$exponent+shift-origin
        index<-floor(exponent/24)+1L; offset<-exponent%%24
        positive<-sign(x[i])==sign(y[i])
        accumulator<-if(positive) pos else neg
        for(j in 1:3) for(k in 1:3) {
            # The shifted product has at most 48 significant bits. Split it
            # before addition, so distant digits never absorb each other.
            p<-a$digits[j]*b$digits[k]*2^offset
            accumulator<-add(accumulator,p,index+j+k-2L)
        }
        if(positive) pos<-accumulator else neg<-accumulator
    }
    compare<-function(a,b) {
        nz<-which(a!=b)
        if(!length(nz)) 0 else sign(a[max(nz)]-b[max(nz)])
    }
    subtract<-function(a,b) {
        borrow<-0
        for(j in seq_len(size)) {
            v<-a[j]-b[j]-borrow;borrow<-as.numeric(v<0)
            a[j]<-if(v<0) v+radix else v
        }
        if(borrow!=0) .adaptive_stop(label,": accumulator borrow error.")
        a
    }
    polarity<-compare(pos,neg)
    if(polarity==0) return(list(value=0,error.bound=0,error.log2=-Inf,
        relative.bound=0,relative.log2=-Inf,method="exact base-2^24 products; nearest-even final rounding"))
    magnitude<-if(polarity>0) subtract(pos,neg) else subtract(neg,pos)
    highest<-function(a) {
        nz<-which(a!=0)
        if(!length(nz)) return(-Inf)
        j<-max(nz); bit<-floor(log2(a[j]))
        while(2^bit>a[j]) bit<-bit-1
        while(2^(bit+1)<=a[j]) bit<-bit+1
        origin+24*(j-1L)+bit
    }
    bit<-function(at) {
        index<-floor((at-origin)/24)+1L
        if(index<1||index>size) return(0)
        floor(magnitude[index]/2^((at-origin)%%24))%%2
    }
    lower<-function(at) {
        index<-floor((at-origin)/24)+1L
        if(index<=1) return(if(index<1) FALSE else magnitude[1]%%2^((at-origin)%%24)!=0)
        if(index>size) return(any(magnitude!=0))
        any(magnitude[seq_len(index-1L)]!=0)||magnitude[index]%%2^((at-origin)%%24)!=0
    }
    top<-highest(magnitude)
    if(top>1023||top< -1074) .adaptive_stop(label,": numerical-range error in final product sum.")
    quantum<-max(top-52L,-1074L)
    integer<-0
    for(j in seq.int(top,quantum)) integer<-2*integer+bit(j)
    if(bit(quantum-1L)!=0 && (lower(quantum-1L)||integer%%2!=0)) integer<-integer+1
    rounded<-.adaptive_binary(integer,quantum,label)
    if(!is.finite(rounded)||rounded==0) .adaptive_stop(label,": numerical-range error in rounded sum.")
    # Exact remainder after rounding, used for a certified power-of-two tail
    # bound. Tiny positive tails are recorded logarithmically, never as zero.
    a<-digits(rounded); rounded.bins<-numeric(size)
    for(j in 1:3) {
        exponent<-a$exponent+24*(j-1L)-origin
        rounded.bins<-add(rounded.bins,a$digits[j]*2^(exponent%%24),floor(exponent/24)+1L)
    }
    relation<-compare(magnitude,rounded.bins)
    remainder<-if(relation>=0) subtract(magnitude,rounded.bins) else subtract(rounded.bins,magnitude)
    e<-highest(remainder)
    log.bound<-if(is.finite(e)) e+1 else -Inf
    relative<-if(!is.finite(e)) 0 else if(log.bound-top < -1074) NULL else 2^(log.bound-top)
    if(is.finite(e) && log.bound-top > log2(.adaptive_b1_gamma(4)))
        .adaptive_stop(label,": numerical precision insufficient for final subnormal rounding.")
    bound<-if(!is.finite(e)) 0 else if(log.bound>= -1074 && log.bound<=1023)
        .adaptive_binary(1,log.bound,label) else NULL
    list(value=polarity*rounded,error.bound=bound,error.log2=log.bound,
        relative.bound=relative,relative.log2=log.bound-top,
        method="exact base-2^24 products; nearest-even final rounding")
}

# Relax only a proven structural kernel, never a rank-tolerance decision.
# Equality F'F == target is checked with expansions; full-row factors cannot
# enable this rule for a genuinely positive weak direction.
.adaptive_b1_weak_energy <- function(gram,target,probe,factor=NULL,operations) {
    el<-.adaptive_el;em<-function(A,B) .adaptive_em(A,B,"B1 weak-energy witness")
    pt<-em(em(el(t(probe)),target),el(probe))
    pg<-em(em(el(t(probe)),gram),el(probe))
    diagonal<-function(A) matrix(lapply(seq_len(nrow(A)),function(i) A[[i,i]]),ncol=1)
    expected<-diagonal(pt);observed<-diagonal(pg)
    energy<-vapply(expected,function(x)abs(.adaptive_b1_enclose(x)$value),numeric(1))
    scale<-energy;scale[scale==0]<-1
    reason<-ifelse(energy==0,"absolute_zero","relative_positive")
    distance<-rep(NA_real_,length(energy));radius<-rep(NA_real_,length(energy))
    witness<-FALSE;lower<-0;trace.upper<-0
    if(!is.null(factor)&&nrow(factor)>0&&nrow(factor)<ncol(factor)) {
        residual<-.adaptive_b1_difference(em(el(t(factor)),el(factor)),target)
        witness<-all(vapply(residual,length,integer(1))==0L)
        if(witness) {
            row.gram<-em(el(factor),el(t(factor)))
            enclosed<-lapply(row.gram,.adaptive_b1_enclose)
            A<-matrix(vapply(enclosed,function(z)z$value,numeric(1)),nrow(row.gram))
            error<-matrix(vapply(enclosed,function(z)z$error,numeric(1)),nrow(A))
            upper<-matrix(vapply(enclosed,function(z)z$upper,numeric(1)),nrow(A));diag(upper)<-0
            row.lower<-vapply(seq_len(nrow(A)),function(i) {
                radius.sum<-Reduce(.adaptive_b1_add,upper[i,],init=0)
                .adaptive_b1_next(.adaptive_b1_next(A[i,i]-error[i,i],-1)-radius.sum,-1)
            },numeric(1))
            lower<-min(row.lower)
            trace.upper<-Reduce(.adaptive_b1_add,vapply(seq_len(nrow(A)),function(i)
                .adaptive_b1_add(abs(A[i,i]),error[i,i]),numeric(1)),init=0)
        }
    }
    if(witness&&is.finite(lower)&&lower>0) for(j in seq_along(energy)) {
        energy.upper<-.adaptive_b1_enclose(expected[[j]])$upper
        norm<-.adaptive_projection_sum_products(probe[,j],probe[,j],"B1 probe norm")
        norm.error<-if(is.null(norm$error.bound)) .Machine$double.xmin*.Machine$double.eps else norm$error.bound
        norm.upper<-.adaptive_b1_add(norm$value,norm.error)
        norm.lower<-max(0,.adaptive_b1_next(norm$value-norm.error,-1))
        # Upper distance is compared to a LOWER enclosure of the policy
        # radius; sqrt/quotient underflow cannot create a false kernel proof.
        radius[j]<-if(norm.lower==0) 0 else max(0,.adaptive_b1_next(
            .adaptive_b1_gamma(operations)*max(0,.adaptive_b1_next(sqrt(norm.lower),-1)),-1))
        distance[j]<-if(energy.upper==0) 0 else
            .adaptive_b1_next(sqrt(.adaptive_b1_div(energy.upper,lower)))
        if(distance[j]<=radius[j]) {
            scale[j]<-.adaptive_b1_mul(trace.upper,norm.upper)
            reason[j]<-"absolute_verified_structural_kernel_within_probe_roundoff"
        }
    }
    check<-.adaptive_b1_compare(observed,expected,scale=matrix(scale,ncol=1))
    diff<-.adaptive_b1_difference(observed,expected)
    enclosed<-lapply(diff,.adaptive_b1_enclose)
    num<-vapply(enclosed,function(z) abs(z$value),numeric(1))
    eval<-vapply(enclosed,function(z) z$error,numeric(1))
    check$per.mode<-data.frame(mode=seq_along(energy),target.energy=energy,
        numerator=num,denominator=scale,evaluation.error=eval,
        normalization=reason,kernel.distance.upper=distance,probe.radius=radius)
    check$structural.witness<-list(exact.gram.identity=witness,range.lower.bound=lower)
    check
}
