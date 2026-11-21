# Analytical full-spectrum oracles; no production factor/root is used as reference.
f4_fixture <- function(Cb, Sigma) {
    d <- nrow(Cb)
    f <- new("lfmm2Class", K=1L, lambda=.1, B=matrix(NA),
             U=matrix(0,5,1), V=matrix(0,3,1))
    attr(f,"gea.metric") <- list(version=1L,Cb=Cb)
    attr(f,"env.moments") <- list(version=1L,n=5L,d=d,predictors=NULL,
        mean=rep(0,d),covariance=Sigma,denominator="n-1",
        coordinates="fitted_design",source="lfmm2_fit")
    f
}
f4_roots <- function(alpha, delta) {
    tr <- 2+delta+alpha*delta
    det <- (1+2*alpha)*delta
    large <- (tr+sqrt(tr*tr-4*det))/2
    c(large,det/large)
}

test_that("F4 exact dyadic counterexample retains the complete weighted spectrum", {
    alpha <- 2^50; delta <- 2^-52
    Cb <- matrix(c(alpha+1,-alpha,-alpha,alpha+1),2)
    Sigma <- matrix(c(1+delta,1,1,1),2)
    expected <- f4_roots(alpha,delta)
    expect_equal(expected,c(2,.25),tolerance=1e-14)
    for (order in list(1:2,2:1)) for (sign in list(c(1,1),c(1,-1),c(-1,1),c(-1,-1))) {
        D <- diag(sign)
        f <- f4_fixture(D %*% Cb[order,order] %*% D,
                        D %*% Sigma[order,order] %*% D)
        a <- adaptive.space(f)$genomic.pca
        expect_identical(a$status,"ok")
        expect_equal(a$eigenvalues,expected,tolerance=1e-12)
        expect_equal(a$trace,2+delta+alpha*delta,tolerance=1e-12)
        expect_equal(prod(a$eigenvalues),(1+2*alpha)*delta,tolerance=1e-12)
        expect_equal(a$proportion,c(8/9,1/9),tolerance=1e-12)
        expect_equal(a$cumulative,c(8/9,1),tolerance=1e-12)
        expect_identical(a$rank,2L)
        expect_identical(a$axes.threshold,2L)
        expect_equal(a$spectral.effective.rank,81/65,tolerance=1e-12)
        cert <- a$diagnostics$congruence$full.spectrum.certificate
        expect_lte(cert$relative.error.bound,cert$relative.tolerance)
        expect_equal(cert$independent.trace,2.25,tolerance=1e-14)
        expect_equal(a$diagnostics$congruence$covariance.factor$rows,2L)
    }
})

test_that("F4 strong and weak modes coexist below covariance support tolerance", {
    for (alpha in 2^c(20,40,50,52)) for (delta in 2^-c(40,48,52)) {
        Cb <- matrix(c(alpha+1,-alpha,-alpha,alpha+1),2)
        Sigma <- matrix(c(1+delta,1,1,1),2)
        expected <- f4_roots(alpha,delta)
        for (order in list(1:2,2:1)) {
            a <- adaptive.space(f4_fixture(Cb[order,order],Sigma[order,order]))
            expect_equal(a$genomic.pca$eigenvalues/expected,c(1,1),tolerance=1e-10)
            expect_equal(a$genomic.pca$trace/sum(expected),1,tolerance=1e-12)
            expect_equal(a$genomic.pca$spectral.effective.rank,
                         sum(expected)^2/sum(expected^2),tolerance=1e-12)
            expect_equal(a$diagnostics$covariance$rank,if (delta == 2^-40) 2L else 1L)
        }
    }
    # Embed the counterexample alongside a separate mode and an exact null axis.
    Cb <- diag(c(0,0,3,0)); Sigma <- diag(c(0,0,2,0))
    Cb[1:2,1:2] <- matrix(c(2^50+1,-2^50,-2^50,2^50+1),2)
    Sigma[1:2,1:2] <- matrix(c(1+2^-52,1,1,1),2)
    for (order in list(1:4,4:1,c(3,1,4,2))) {
        a <- adaptive.space(f4_fixture(Cb[order,order],Sigma[order,order]))$genomic.pca
        expect_equal(a$eigenvalues,c(6,2,.25,0),tolerance=1e-11)
        expect_equal(a$rank,3L)
        expect_equal(a$axes.threshold,3L)
    }
})

test_that("F4 representable very small positives are retained without support clipping", {
    for (small in c(2^-100,2^-800,1e-240)) for (order in list(1:2,2:1)) {
        a <- adaptive.space(f4_fixture(diag(c(1,small))[order,order],diag(2)))$genomic.pca
        expect_gt(a$eigenvalues[2],0)
        expect_equal(a$eigenvalues/c(1,small),c(1,1),tolerance=1e-11)
        expect_equal(a$rank,1L) # numerical rank is deliberately separate
        expect_equal(a$spectral.effective.rank,1,tolerance=1e-12)
    }
})

test_that("F4 weighted certificate bounds spectral errors even at equal trace", {
    # The wrong covariance factor gives (3,2) instead of (4,1), with trace 5
    # in both cases. A trace-only guard cannot detect the lost spectral shape.
    certificate <- get(".adaptive_certificate",envir=environment(adaptive.space))
    out <- certificate(diag(c(4,1)),diag(2),diag(c(2,1)),
                       diag(c(sqrt(.75),sqrt(2))),3)
    expect_gte(out$eigenvalue.error.bound,1-1e-14)
    # Directly reproduce partial mode loss, independently of pivot selection.
    alpha <- 2^50; delta <- 2^-52
    Cb <- matrix(c(alpha+1,-alpha,-alpha,alpha+1),2)
    Sigma <- matrix(c(1+delta,1,1,1),2)
    Fb <- rbind(c(1,0),c(0,1),sqrt(alpha)*c(1,-1))
    Fs <- matrix(c(1,1),1)
    out <- certificate(Cb,Sigma,Fb,Fs,2)
    expect_gte(out$eigenvalue.error.bound,.25-1e-14)
    expect_gt(out$covariance.weighted.bound,0)
})

test_that("F4 rounded decimal outer products use represented-input oracles", {
    # Independent Python decimal (100 digits), Decimal.from_float on each raw
    # binary64 entry; S=(Sigma+sqrt(det(Sigma))*I)/sqrt(tr(Sigma)+2*sqrt(det)).
    # Cbz=(Sv)(Sv)' since Cb=vv' exactly. These are NOT ideal ww' oracles.
    v <- c(3,4)
    reference <- list(
        matrix(c(1.0242639526629031e-5,-7.6792296473349623e-6,
                 -7.6792296473349623e-6,5.7573604756074167e-6),2),
        matrix(c(1.0385339295873636e-11,-7.6370759225596589e-12,
                 -7.6370759225596589e-12,5.6160831134438206e-12),2))
    for (i in 1:2) {
        w <- c(4,-3+c(1e-3,1e-6)[i])
        expected <- reference[[i]]; trace <- sum(diag(expected))
        a <- adaptive.space(f4_fixture(outer(v,v),outer(w,w)))$genomic.pca
        expect_identical(a$status,"ok")
        expect_equal(unname(a$matrix)/trace,expected/trace,tolerance=1e-10)
        expect_equal(a$trace/trace,1,tolerance=1e-10)
        expect_equal(a$rank,1L)
        expect_equal(a$axes.threshold,1L)
        expect_equal(a$spectral.effective.rank,1,tolerance=1e-12)
    }
    # The other two former decimal fixtures are actually slightly indefinite.
    # Their roundoff correction is amplified relative to the requested output;
    # accepting an invented rank-one spectrum would defeat the new certificate.
    for (delta in c(1e-10,1e-12)) {
        w <- c(4,-3+delta)
        expect_error(adaptive.space(f4_fixture(outer(v,v),outer(w,w))),"precision")
    }
})

test_that("F4 unresolved precision and exponent ranges produce explicit errors", {
    for (scale in c(1e-250,1e250)) {
        expect_error(adaptive.space(f4_fixture(matrix(scale),matrix(scale))),"range")
    }
    for (bad in list(matrix(c(1,.1,.2,1),2),diag(c(1,-.01)))) {
        expect_error(adaptive.space(f4_fixture(bad,diag(2))))
        expect_error(adaptive.space(f4_fixture(diag(2),bad)))
    }
    # Retain the exact orthogonal integer supports under sign/order changes.
    Cb <- matrix(c(9,12,12,16),2); Sigma <- matrix(c(16,-12,-12,9),2)
    for (order in list(1:2,2:1)) for (sign in list(c(1,1),c(1,-1))) {
        D <- diag(sign)
        a <- adaptive.space(f4_fixture(D%*%Cb[order,order]%*%D,D%*%Sigma[order,order]%*%D))$genomic.pca
        expect_identical(a$status,"zero_trace")
        expect_equal(a$trace,0)
        expect_equal(a$rank,0L)
        expect_true(is.na(a$spectral.effective.rank))
    }
})
