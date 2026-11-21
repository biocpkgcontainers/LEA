# Independent regression oracles for pre-commit audit findings F1--F3.
asc_fixture <- function(Cb, Sigma, X = NULL, labels = NULL) {
    n <- if (is.null(X)) 5L else nrow(X)
    if (!is.null(X)) { Sigma <- cov(X); labels <- colnames(X) }
    d <- ncol(Cb)
    dimnames(Cb) <- dimnames(Sigma) <- if (is.null(labels)) NULL else list(labels, labels)
    mu <- if (is.null(X)) rep(0, d) else colMeans(X)
    names(mu) <- labels
    f <- new("lfmm2Class", K = 1L, lambda = .1, B = matrix(NA),
             U = matrix(0, n, 1), V = matrix(0, 3, 1))
    attr(f, "gea.metric") <- list(version = 1L, Cb = Cb)
    attr(f, "env.moments") <- list(version = 1L, n = n, d = d,
        predictors = labels, mean = mu, covariance = Sigma, denominator = "n-1",
        coordinates = "fitted_design", source = "lfmm2_fit")
    f
}

test_that("F1 crossed scales preserve representable positive Cbz rather than zero", {
    cases <- list(c(1e200, 1e-120, 1e200, 1e-120),
                  c(1e150, 1e-150, 1e150, 1e-150),
                  c(1e100, 1e-100, 1e100, 1e-100),
                  c(1e200, 1e-120, 1e200, 1e130),
                  c(1e300, 1e-20, 1e300, 1e-20))
    for (v in cases) {
        Cb <- diag(c(v[1], 0, v[2])); Sigma <- diag(c(0, v[3], v[4]))
        # Independent diagonal multiplication in the original physical units.
        expected <- v[2] * v[4]
        for (order in list(1:3, c(3,1,2))) {
            f <- asc_fixture(Cb[order,order], Sigma[order,order])
            a <- adaptive.space(f)
            expect_identical(a$genomic.pca$status, "ok")
            expect_equal(a$genomic.pca$eigenvalues / expected, c(1,0,0), tolerance=1e-11)
            expect_equal(unname(a$genomic.pca$matrix) / expected,
                         diag(c(0,0,1))[order,order], tolerance=1e-11)
            expect_equal(a$genomic.pca$trace / expected, 1, tolerance=1e-11)
            expect_equal(a$genomic.pca$rank, 1L)
            expect_equal(a$genomic.pca$axes.threshold, 1L)
            expect_equal(a$genomic.pca$spectral.effective.rank, 1)
            expect_equal(a$genomic.pca$proportion, c(1,0,0))
        }
    }
})

test_that("F2 exact annihilation and genuine zeros retain zero-trace conventions", {
    Cb <- matrix(c(9,12,12,16),2)
    Sigma <- matrix(c(16,-12,-12,9),2)
    expect_equal(Cb %*% Sigma, matrix(0,2,2))
    for (pair in list(list(Cb,Sigma),list(matrix(0,2,2),Sigma),
                      list(Cb,matrix(0,2,2)))) {
        a <- adaptive.space(asc_fixture(pair[[1]],pair[[2]]))$genomic.pca
        expect_identical(a$status,"zero_trace")
        expect_equal(unname(a$matrix),matrix(0,2,2))
        expect_equal(a$trace,0)
        expect_equal(a$rank,0L)
        expect_true(all(is.na(a$proportion)))
        expect_true(all(is.na(a$cumulative)))
        expect_true(is.na(a$axes.threshold))
        expect_true(is.na(a$spectral.effective.rank))
    }
})

test_that("F2 near annihilation retains small positive PSD products", {
    v <- c(3,4)
    # Dyadic deltas keep every entry of ww' exact in binary64. Decimal
    # deltas can introduce a real positive mode or an indefinite matrix; their
    # represented-input oracles are tested separately in the F4 regression file.
    for (delta in 2^-c(4,12,20,24)) {
        w <- c(4,-3+delta)
        # Cb=vv', Sigma=ww': S=ww'/||w||, hence Cbz=(v'w)^2 ww'/||w||^2.
        expected <- sum(v*w)^2 * outer(w,w) / sum(w^2)
        trace <- sum(diag(expected))
        a <- adaptive.space(asc_fixture(outer(v,v),outer(w,w)))$genomic.pca
        expect_identical(a$status,"ok")
        expect_equal(unname(a$matrix)/trace,expected/trace,tolerance=1e-10)
        expect_equal(a$trace/trace,1,tolerance=1e-10)
        expect_equal(a$rank,1L)
        expect_equal(a$axes.threshold,1L)
        expect_equal(a$spectral.effective.rank,1,tolerance=1e-12)
    }
    # Small positive, full-rank products are not clipped using an absolute floor.
    a <- adaptive.space(asc_fixture(diag(c(3,1))*1e-120,diag(2)*1e-120))$genomic.pca
    expect_equal(a$eigenvalues/1e-240,c(3,1),tolerance=1e-11)
    expect_equal(a$rank,2L)
    expect_equal(a$spectral.effective.rank,1.6,tolerance=1e-12)
})

test_that("F1 and F2 still reject invalid supplied inputs and unrepresentable results", {
    for (bad in list(matrix(c(1,0,1,1),2),diag(c(1,-.1)))) {
        expect_error(adaptive.space(asc_fixture(bad,diag(2))))
        expect_error(adaptive.space(asc_fixture(diag(2),bad)))
    }
    expect_error(adaptive.space(asc_fixture(matrix(1e-250),matrix(1e-250))),"range")
    expect_error(adaptive.space(asc_fixture(matrix(1e250),matrix(1e250))),"range")
    # A positive covariance mode remains in the full result below support cutoff.
    f <- asc_fixture(diag(c(1e-100,1)),diag(c(1e100,1)))
    a <- adaptive.space(f)
    tol <- a$diagnostics$tolerances; tol$support <- 1e-3
    b <- adaptive.space(f,tol=tol)
    expect_equal(a$genomic.pca$eigenvalues,c(1,1),tolerance=1e-11)
    expect_identical(a$genomic.pca$matrix,b$genomic.pca$matrix)
})

test_that("F3 rejects the actual-fit shifted-mean example", {
    i <- 1:20
    X <- cbind(a=1e6+sin(i),b=1e-11*cos(i))
    Y <- outer(sin(i),seq(.1,.8,length.out=6))+outer(cos(i),seq(-.4,.2,length.out=6))
    f <- lfmm2(Y,X,1L,lambda=.1)
    changed <- X; changed[,"b"] <- changed[,"b"]+1e-8
    expect_gt(1e-8/sd(X[,"b"]),1400)
    expect_error(adaptive.space(f,env=changed),"means.*disagree")
    valid <- adaptive.space(f,env=X)
    bounds <- valid$diagnostics$comparisons$mean
    expect_length(bounds$total.tolerance,2L)
    expect_named(bounds$total.tolerance,c("a","b"))
    expect_lt(bounds$total.tolerance["b"],1e-20)
    expect_lt(bounds$total.tolerance["b"],bounds$total.tolerance["a"]*1e-12)
    expect_true(all(bounds$absolute.error <= bounds$total.tolerance))
    expect_false(valid$provenance$identity.verified)
    expect_silent(adaptive.space(f,env=X[20:1,])) # equal moments do not prove row identity
})

test_that("F3 covariance and SD checks use coordinate-specific units", {
    X <- cbind(a=c(-1,1,0,0,0)*sqrt(2)*1e20,
               b=c(0,0,-1,1,0)*sqrt(2))
    f <- asc_fixture(diag(c(1e-40,1)),NULL,X=X)
    a <- adaptive.space(f,env=X)
    expect_equal(a$genomic.pca$eigenvalues,c(1,1),tolerance=1e-12)
    changed <- X; changed[,"b"] <- changed[,"b"]*2
    expect_error(adaptive.space(f,env=changed),"covariance.*disagree")
    bounds <- a$diagnostics$comparisons$covariance
    expect_equal(dim(bounds$total.tolerance),c(2L,2L))
    expect_lt(bounds$total.tolerance[2,2],1e-10)
    expect_gt(bounds$total.tolerance[1,1],1e20)
    # A real fit can use these units with a correspondingly large ridge parameter.
    Y <- outer(sin(1:5),seq(.1,.6,length.out=6))
    actual <- lfmm2(Y,X,1L,lambda=1e40)
    info <- attr(actual,"fit.info"); info$predictor.sd[2] <- info$predictor.sd[2]*2
    attr(actual,"fit.info") <- info
    expect_error(adaptive.space(actual),"SDs.*disagree")
})

test_that("F3 covariance-pair bounds cover centering and accumulation cancellation", {
    i <- 1:40
    X <- cbind(a=1e12+i/16,b=1e-8*sin(i),c=1e8*cos(i))
    f <- asc_fixture(diag(3),NULL,X=X)
    a <- adaptive.space(f,env=X,metric="gea")
    b <- adaptive.space(f,env=X[40:1,c(3,1,2)],metric="gea")
    expect_identical(a$reference$mean,b$reference$mean)
    expect_identical(a$reference$covariance,b$reference$covariance)
    check <- b$diagnostics$comparisons$covariance
    expect_true(all(is.finite(check$total.tolerance)))
    expect_true(all(check$absolute.error <= check$total.tolerance))
    expect_equal(dim(check$absolute.tolerance),c(3L,3L))
    changed <- X; changed[,"b"] <- changed[,"b"]*1.01
    expect_error(adaptive.space(f,env=changed,metric="gea"),"means.*disagree|covariance.*disagree")
    # Zero variances require no unrelated absolute unit floor.
    Z <- cbind(a=rep(1e100,5),b=rep(0,5))
    zero <- adaptive.space(asc_fixture(diag(2),NULL,X=Z),env=Z)
    expect_identical(zero$genomic.pca$status,"zero_trace")
    expect_equal(unname(zero$diagnostics$comparisons$covariance$total.tolerance),matrix(0,2,2))
})

test_that("F2 weak positive pivots are not replaced by unit diagonal or rank cutoff", {
    delta <- .Machine$double.eps
    Cb <- matrix(c(1,-1,-1,1),2)
    Sigma <- matrix(c(1,1,1,1+delta),2)
    # tr(Cb Sigma)=delta exactly for these represented input entries.
    a <- adaptive.space(asc_fixture(Cb,Sigma))$genomic.pca
    expect_identical(a$status,"ok")
    expect_gt(a$trace,0)
    expect_equal(a$trace/delta,1,tolerance=1e-12)
    expect_equal(a$rank,1L)
    # The transposed conditioning can be unresolved by a rounded factor. It
    # must either retain the signal or explicitly report uncertainty, never zero.
    f <- asc_fixture(Cb,Sigma[2:1,2:1])
    result <- tryCatch(adaptive.space(f),error=function(e)e)
    if (inherits(result,"error")) expect_match(conditionMessage(result),"precision|range")
    else {
        expect_identical(result$genomic.pca$status,"ok")
        expect_gt(result$genomic.pca$trace,0)
    }
})
