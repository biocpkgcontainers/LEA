# Lot 3C: measured a posteriori consistency, not a new B1 certificate.
# Only the factor pair F,V is authoritative; the ordinary map is secondary.
.genetic_offset_projection_fail <- function(what) {
    .adaptive_stop("Displacement projection: ", what, ".")
}
.genetic_offset_projection_max <- function(x) max(c(0, abs(x)))
.genetic_offset_projection_log <- function(x) if (x == 0) -Inf else log2(abs(x))
.genetic_offset_projection_scalar <- function(x) {
    if (x == -Inf) return(0)
    if (!is.finite(x) || x < -1074 || x > 1023) return(NULL)
    2^x
}
# Streaming checks avoid a second m-by-r or m-by-d reference array. Equality
# checks the unchanged compensated kernel's application, not an external oracle.
.genetic_offset_projection_faithful <- function(X, A, B) {
    if (!identical(dim(X), c(nrow(A), ncol(B)))) return(FALSE)
    for (i in seq_len(nrow(X))) for (j in seq_len(ncol(X)))
        if (X[i,j] != .adaptive_dot(A[i,], B[,j], "Displacement projection evaluation"))
            return(FALSE)
    TRUE
}

# Exceptional path only: no numerical-rank cutoff. A rank bound alone does
# not establish that the particular numerical right vector is in the kernel.
.genetic_offset_projection_null <- function(H, metric.factor, A, V, axis) {
    label <- "Displacement projection structural-null witness"
    em <- function(X,Y) .adaptive_em(X,Y,label)
    zero <- function(X) all(vapply(X,length,integer(1)) == 0L)
    v <- .adaptive_el(V[,axis,drop=FALSE])
    exact.A <- em(.adaptive_el(H), .adaptive_el(t(metric.factor)))
    if (!zero(em(exact.A,v)) || !zero(em(.adaptive_el(A),v)))
        .genetic_offset_projection_fail("positive mode lost without an exact null application")
    # Exact rank of H is also a bound for the ORIGINAL H Cb H', regardless
    # of the rounding of F. A rounded-A rank alone is never such a witness.
    power <- if (any(H != 0)) floor(log2(max(abs(H)))) else 0
    rank.H <- .genetic_offset_exact_rank(.adaptive_binary(H,-power,label))
    if (axis <= rank.H)
        .genetic_offset_projection_fail("structural nullity of the original displacement is not established")
    list(axis=axis, rank.bound=rank.H, method="exact represented-H rank bound and exact product kernel",
         scope="Original represented H (hence H Cb H'); exact represented H F' and A applied to the identified V column",
         original.product.null=TRUE, represented.A.null=TRUE,
         rounded.A.rank.alone=FALSE, eigenvalue.changed=FALSE)
}

# Sequential normalization avoids lambda_i*lambda_j and m*lambda overflow.
# Global residuals are accumulated logarithmically; no tiny residual is silently
# changed into zero. Per-axis q is evaluated in physical units independently.
.genetic_offset_projection_axes <- function(coordinates, values, trace, tau) {
    m <- nrow(coordinates); d <- ncol(coordinates); positive <- values > 0
    standard <- coordinates; q <- numeric(d); energy <- relative <- numeric(d)
    for (j in seq_len(d)) {
        root <- if (positive[j]) sqrt(values[j]) else sqrt(trace)
        if (root > 0) standard[,j] <- (coordinates[,j]/root)/sqrt(m)
        else standard[,j] <- 0
        if (any(!is.finite(standard[,j])) || any(coordinates[,j] != 0 & standard[,j] == 0))
            .genetic_offset_projection_fail("numerical-range error in spectral coordinate normalization")
        energy[j] <- .adaptive_projection_sum_products(standard[,j],standard[,j],
            "Displacement relative mode energy")$value
        scaled <- coordinates[,j]/sqrt(m)
        if (any(coordinates[,j] != 0 & scaled == 0))
            .genetic_offset_projection_fail("numerical-range error in coordinate second moment")
        q[j] <- .adaptive_projection_sum_products(scaled,scaled,
            "Displacement coordinate second moment")$value
        relative[j] <- if (positive[j]) abs(q[j]/values[j]-1) else energy[j]
    }
    largest <- max(values); logs <- rep(-Inf,d); cross <- list()
    if (largest > 0) for (j in seq_len(d))
        logs[j] <- .genetic_offset_projection_log(relative[j]) +
            log2(if (positive[j]) values[j] else trace) - log2(largest)
    separation <- numeric(d)
    for (j in seq_len(d)) for (k in seq_len(d)) if (j < k) {
        value <- .adaptive_projection_sum_products(standard[,j],standard[,k],
            "Displacement spectral cross term")$value
        separation[c(j,k)] <- pmax(separation[c(j,k)],abs(value))
        global <- if (value == 0 || largest == 0) -Inf else
            log2(abs(value)) + log2(if (positive[j]) values[j] else trace)/2 +
            log2(if (positive[k]) values[k] else trace)/2 - log2(largest)
        logs <- c(logs,global)
        cross[[length(cross)+1L]] <- data.frame(first=j,second=k,
            spectral.scaled=value,both.positive=positive[j] && positive[k],global.residual.log2=global)
    }
    status <- ifelse(relative <= tau & separation <= tau,"ok","limited")
    list(axis=data.frame(axis=seq_len(d),eigenvalue=values,energy=q,
             relative.energy=ifelse(positive,relative,NA_real_),
             null.normalized.energy=ifelse(positive,NA_real_,energy),
             cross.maximum=separation,status=status),
         cross=if (length(cross)) do.call(rbind,cross) else
             data.frame(first=integer(),second=integer(),spectral.scaled=numeric(),
                 both.positive=logical(),global.residual.log2=numeric()),
         global.log2=max(logs),normalized.energy=energy)
}

.genetic_offset_projection_check <- function(H, Cb, F, A, V, T, values, offsets,
                                             trace, tol, U, singular) {
    fail <- .genetic_offset_projection_fail; mx <- .genetic_offset_projection_max
    m <- nrow(H); d <- ncol(H); r <- nrow(F); tau <- tol$psd
    if (!identical(dim(F),c(r,d)) || !identical(dim(A),c(m,r)) ||
        !identical(dim(V),c(r,r)) || !identical(dim(T),c(m,d)) ||
        any(!is.finite(c(F,A,V,T))) || length(values) != d)
        fail("incomplete or invalid factor/basis/coordinate dimensions")
    gram <- .adaptive_matmult(t(F),F,"Displacement factor Gram")
    scale <- mx(Cb)
    metric <- if (scale > 0) mx(gram/scale-Cb/scale) else mx(gram)
    # Reuse the factor's coordinate equilibration to check small genetic
    # units separately, rather than hiding them behind the largest Cb entry.
    powers <- numeric(d); positive <- diag(Cb) > 0
    powers[positive] <- floor(log2(diag(Cb)[positive])/2)
    scaled.F <- F; scaled.C <- Cb
    for (j in seq_len(d)) {
        scaled.F[,j] <- .adaptive_binary(F[,j],-powers[j],"Displacement factor check")
        for (i in seq_len(d)) scaled.C[i,j] <- .adaptive_binary(Cb[i,j],
            -powers[i]-powers[j],"Displacement factor check")
    }
    correlation <- mx(.adaptive_matmult(t(scaled.F),scaled.F,"Displacement scaled factor Gram")-
        scaled.C)/max(1,mx(scaled.C))
    column <- if (r) mx(.adaptive_matmult(t(V),V,"Displacement right basis")-diag(r)) else 0
    row <- if (r) mx(.adaptive_matmult(V,t(V),"Displacement complete basis")-diag(r)) else 0
    if (metric > tau || correlation > tau || column > tau || row > tau)
        fail("metric or complete right-basis reconstruction failed")
    if (!.genetic_offset_projection_faithful(A,H,t(F)) ||
        !.genetic_offset_projection_faithful(T[,seq_len(r),drop=FALSE],A,V) ||
        (r < d && any(T[,seq.int(r+1L,d),drop=FALSE] != 0)))
        fail("coordinate evaluation disagrees with the compensated factorized application")
    # Transient UD is a diagnostic only, never the returned coordinates.
    UD <- .adaptive_matmult(U,diag(singular,nrow=length(singular)),
        "Displacement diagnostic UD")
    reconstructed <- .adaptive_matmult(UD,t(V[,seq_along(singular),drop=FALSE]),
        "Displacement projection SVD reconstruction")
    svd.error <- if (mx(A) > 0) mx(reconstructed/mx(A)-A/mx(A)) else mx(reconstructed)
    if (!is.finite(svd.error) || svd.error > tau)
        fail("SVD/right-axis consistency failed")
    energies <- .adaptive_projection_squares(T,"Displacement coordinate row energy")
    pos <- offsets > 0
    row.error <- if (any(pos)) max(abs(energies[pos]/offsets[pos]-1)) else 0
    if (row.error > tau || any(energies[!pos] != 0) || any(T[!pos,,drop=FALSE] != 0))
        fail("individual quadratic offset reconstruction failed")
    mean.error <- if (trace > 0) abs(mean(energies)/trace-1) else 0
    if (mean.error > tau || (trace == 0 && any(T != 0)))
        fail("mean energy or zero-spectrum reconstruction failed")
    axes <- .genetic_offset_projection_axes(T,values,trace,tau)
    if (axes$global.log2 > log2(tau)) fail("global coordinate second moment failed")
    zeros <- values == 0
    if (any(axes$normalized.energy[zeros] > tau^2)) fail("null-axis RMS policy failed")
    witnesses <- list()
    for (j in which(values > 0 & axes$axis$energy == 0)) {
        if (any(T[,j] != 0)) fail("positive coordinate energy is not representable")
        witnesses[[length(witnesses)+1L]] <- .genetic_offset_projection_null(H,F,A,V,j)
        axes$axis$status[j] <- "structural.zero"
    }
    # The measured SVD residual and faithful application support LIMITED mode
    # diagnostics only after every mandatory gate passes. No eigenvalue cutoff.
    app <- numeric(d)
    for (j in seq_len(d)) {
        root <- if (values[j] > 0) sqrt(values[j]) else sqrt(trace)
        reference <- if (j <= length(singular)) UD[,j] else numeric(m)
        delta <- if (root > 0) ((T[,j]-reference)/root)/sqrt(m) else numeric(m)
        if (root > 0) app[j] <- sqrt(.adaptive_projection_sum_products(
            delta,delta,
            "Displacement AV UD diagnostic")$value)
    }
    axes$axis$AV.UD.relative <- app
    status <- if (length(witnesses)) "structural.zero" else
        if (any(axes$axis$status == "limited")) "limited" else "ok"
    list(status=status,mandatory=list(status="passed",tolerance=tau,
             method="measured consistency; not a new B1 certificate"),
         metric=list(relative.residual=metric,equilibrated.residual=correlation,scale=scale),
         basis=list(complete=TRUE,columns.residual=column,rows.residual=row),
         evaluation=list(status="passed",method="agreement with existing compensated product kernel"),
         svd=list(reconstruction.relative=svd.error,UD.role="diagnostic only; no fallback"),
         offsets=list(maximum.relative.error=row.error,mean.trace.relative.error=mean.error,
             zero.rows.exact=TRUE),
         global.spectrum=list(normalized.residual=.genetic_offset_projection_scalar(axes$global.log2),
             residual.log2=axes$global.log2,scale=max(values)),
         axis=axes$axis,cross=axes$cross,structural.null=witnesses)
}

# Catch only expected secondary numerical range limitations. Other defects
# propagate, rather than being silently reclassified as unavailable maps.
.genetic_offset_projection_map <- function(H, Cb, metric.factor, V, coordinates, values, trace, tol, P=NULL) {
    mx <- .genetic_offset_projection_max; r <- nrow(metric.factor); d <- ncol(H)
    tryCatch({
        if (is.null(P)) {
            P <- matrix(0,d,d)
            P[,seq_len(r)] <- .adaptive_matmult(t(metric.factor),V,"Displacement explicit map")
        }
        if (!identical(dim(P),c(d,d)) || any(!is.finite(P)) ||
            !.genetic_offset_projection_faithful(P[,seq_len(r),drop=FALSE],t(metric.factor),V) ||
            (r < d && any(P[,seq.int(r+1L,d),drop=FALSE] != 0)))
            return(list(map=NULL,diagnostics=list(status="unavailable",reason="unfaithful secondary materialization")))
        gram <- .adaptive_matmult(P,t(P),"Displacement explicit map metric")
        metric <- if (mx(Cb) > 0) mx(gram/mx(Cb)-Cb/mx(Cb)) else mx(gram)
        if (metric > tol$psd)
            return(list(map=NULL,diagnostics=list(status="unavailable",reason="secondary metric validation failed",metric.relative=metric)))
        applied <- .adaptive_matmult(H,P,"Displacement explicit map reapplication")
        residual <- if (trace > 0) mx(applied-coordinates)/sqrt(trace) else mx(applied-coordinates)
        axes <- .genetic_offset_projection_axes(applied,values,trace,tol$psd)
        status <- if (residual <= tol$psd && all(axes$axis$status == "ok")) "ok" else "limited"
        list(map=P,diagnostics=list(status=status,reason="observed-H check only; no arbitrary-future-displacement guarantee",
             metric.relative=metric,reapplication.absolute=mx(applied-coordinates),
             reapplication.relative=residual,axis=axes$axis,cross=axes$cross))
    },error=function(e) {
        if (!grepl("numerical-range|Numerical-range|finite numeric range|accumulator range",conditionMessage(e))) stop(e)
        list(map=NULL,diagnostics=list(status="unavailable",reason=conditionMessage(e)))
    })
}

.genetic_offset_projection <- function(H, Cb, metric.factor, A, V, values, offsets, trace, tol, U, singular) {
    d <- ncol(H); r <- nrow(metric.factor); axes <- paste0("Axis",seq_len(d))
    coordinates <- matrix(0,nrow(H),d)
    coordinates[,seq_len(r)] <- .adaptive_matmult(A,V,"Displacement factorized coordinates")
    diagnostics <- .genetic_offset_projection_check(H,Cb,metric.factor,A,V,coordinates,values,offsets,trace,tol,U,singular)
    secondary <- .genetic_offset_projection_map(H,Cb,metric.factor,V,coordinates,values,trace,tol)
    dimnames(metric.factor) <- list(if (r) paste0("Factor",seq_len(r)) else character(),colnames(H))
    dimnames(V) <- list(rownames(metric.factor),axes[seq_len(r)])
    dimnames(coordinates) <- list(rownames(H),axes)
    if (!is.null(secondary$map)) dimnames(secondary$map) <- list(colnames(H),axes)
    diagnostics$map <- secondary$diagnostics
    list(projection=list(factor=metric.factor,rotation=V,coordinates=coordinates,map=secondary$map),diagnostics=diagnostics)
}
