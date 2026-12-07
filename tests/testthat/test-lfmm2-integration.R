test_that("packaged vignette data preserve fitting and full association results", {
    env <- new.env(parent = emptyenv())
    data("offset_example", package = "LEA", envir = env)
    dat <- env$offset_example
    fit <- lfmm2(dat$geno, dat$env, 2L, effect.sizes = TRUE)
    old <- historical_lfmm2(dat$geno, dat$env, 2L, effect.sizes = TRUE)
    expect_numeric_close(tcrossprod(fit@U, fit@V), tcrossprod(old@U, old@V))
    expect_numeric_close(fit@B, old@B)
    expect_result_close(lfmm2.test(fit, dat$geno, dat$env, full = TRUE),
                         historical_test(fit, dat$geno, dat$env, full = TRUE))
})

test_that("effect sizes reproduce downstream genetic gap and offset outputs", {
    dat <- lfmm_fixtures$multi
    prediction <- sweep(dat$X, 2, c(0.2, -0.1, 0.3), "+")
    loci <- 1:20
    # Single-K quadratic oracle remains the frozen LFMM2 coefficient fit.
    for (K in c(1L, 2L)) {
        B <- historical_lfmm2(dat$Y, dat$X, K, effect.sizes = TRUE)@B
        B <- B[loci, , drop = FALSE]
        difference <- (dat$X - prediction) %*% t(B)
        for (fun in list(genetic.gap, genetic.offset)) {
            ans <- fun(dat$Y, dat$X, pred.env = prediction,
                       K = K, candidate.loci = loci)
            expect_numeric_close(ans$offset, rowMeans(difference^2))
            expect_identical(names(ans), c("offset","displacement.second.moment","eigenvalues","mean.offset","trace",
        "proportion","cumulative","rank","spectral.effective.rank","diagnostics","projection"))
        }
    }
    expect_error(genetic.offset(dat$Y, dat$X, pred.env=prediction, K=c(1L,2L)),
                 "multiple K")
})
