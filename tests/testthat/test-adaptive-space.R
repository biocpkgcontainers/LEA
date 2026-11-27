# All small matrices/reference moments are constructed independently of the kernel.
as_fixture <- function(Cb = NULL, B = NULL, X = NULL, Sigma = NULL, mu = NULL,
                       n = 5L, L = 3L, labels = NULL) {
    if (!is.null(B)) { L <- nrow(B); d <- ncol(B) } else d <- ncol(Cb)
    if (!is.null(X)) { n <- nrow(X); Sigma <- cov(X); mu <- colMeans(X) }
    fit <- new("lfmm2Class", K = 1L, lambda = .1, U = matrix(0, n, 1),
               V = matrix(0, L, 1), B = if (is.null(B)) matrix(NA) else B)
    if (!is.null(Cb)) {
        dimnames(Cb) <- list(labels, labels)
        attr(fit, "gea.metric") <- list(version = 1L, Cb = Cb)
    }
    if (!is.null(Sigma)) {
        dimnames(Sigma) <- list(labels, labels)
        if (is.null(mu)) mu <- rep(0, d)
        names(mu) <- labels
        attr(fit, "env.moments") <- list(version = 1L, n = n, d = d,
            predictors = labels, mean = mu, covariance = Sigma,
            denominator = "n-1", coordinates = "fitted_design", source = "lfmm2_fit")
    }
    fit
}
as_reconstruct <- function(s) s$vectors %*%
    diag(s$eigenvalues, length(s$eigenvalues)) %*% t(s$vectors)

test_that("constructor defaults, classes and Phase 1 boundary are explicit", {
    fit <- as_fixture(diag(c(4, 1)), Sigma = diag(2))
    a <- adaptive.space(fit)
    expect_identical(a$requested, "genomic.pca")
    expect_identical(a$version, 1L)
    expect_s3_class(a, "adaptive.space")
    expect_identical(a$gea$status, "not_requested")
    expect_identical(a$projection$status, "not_implemented_phase_1")
    expect_null(a$projection$score.maps)
    expect_null(a$projection$supported.spectrum)
    expect_true(is.function(getS3method("predict", "adaptive.space", optional = TRUE)))
    expect_output(print(a), "Genomic PCA")
    expect_output(print(a), "participation rank")
    invisible(capture.output(visible <- withVisible(print(a))$visible))
    expect_false(visible)
    expect_s3_class(summary(a), "summary.adaptive.space")
    expect_identical(summary(a)$genomic.pca, a$genomic.pca)
    expect_output(print(summary(a)), "Projections and genomic offsets are available via predict")
    both <- adaptive.space(fit, metric = "both")
    expect_identical(both$genomic.pca, a$genomic.pca)
    expect_identical(adaptive.space(fit, metric = "gea")$genomic.pca$status, "not_requested")
    expect_error(adaptive.space(fit, metric = "whitened"))
    expect_error(adaptive.space(list()), "lfmm2Class")
    for (threshold in list(0, -1, 1.1, NA, Inf, c(.5, .9), "x"))
        expect_error(adaptive.space(fit, threshold = threshold), "threshold")
})

test_that("Cb uses L and uncentered coefficients including a single locus", {
    for (B in list(matrix(c(1, 3, 2, 4), 2),
                   matrix(rep(c(2, -3), each = 3), 3), matrix(7, 1, 1))) {
        a <- adaptive.space(as_fixture(B = B), metric = "gea")
        independent <- Reduce(`+`, lapply(seq_len(nrow(B)), function(i) outer(B[i, ], B[i, ]))) / nrow(B)
        expect_equal(unname(a$gea$matrix), independent, tolerance = 1e-14)
        expect_equal(unname(as_reconstruct(a$gea)), independent, tolerance = 1e-13)
        expect_equal(a$gea$eigenvalues, c(svd(B / sqrt(nrow(B)))$d^2,
            rep(0, max(0, ncol(B) - min(dim(B))))), tolerance = 1e-12)
        expect_equal(a$coefficient.metric$denominator, nrow(B))
        expect_null(a$predictors)
    }
    a <- adaptive.space(as_fixture(B = matrix(c(1,3,2,4),2)), metric = "gea")
    expect_equal(unname(a$gea$matrix), matrix(c(5,7,7,10),2))
})

test_that("sample covariance, identity and unequal dominant axes are analytical", {
    X <- matrix(c(-sqrt(3/2), sqrt(3/2), 0, 0,
                  0, 0, -sqrt(3/2), sqrt(3/2)), 4)
    expect_equal(cov(X), diag(2), tolerance = 1e-15)
    a <- adaptive.space(as_fixture(diag(c(4,1)), X = X), metric = "both")
    expect_equal(a$genomic.pca$matrix, a$gea$matrix, tolerance = 1e-14)
    expect_equal(a$genomic.pca$eigenvalues, a$gea$eigenvalues)
    b <- adaptive.space(as_fixture(diag(c(4,1)), Sigma = diag(c(1,9))), metric = "both")
    expect_equal(b$gea$eigenvalues, c(4,1))
    expect_equal(b$genomic.pca$eigenvalues, c(9,4), tolerance = 1e-14)
    expect_equal(abs(b$gea$vectors[,1]), c(1,0), ignore_attr = TRUE)
    expect_equal(abs(b$genomic.pca$vectors[,1]), c(0,1), ignore_attr = TRUE)
    # Population-style versus sample normalization changes only metric scale.
    small <- adaptive.space(as_fixture(diag(c(4,1)), Sigma = cov(X) * 3/4))
    expect_equal(a$genomic.pca$eigenvalues, small$genomic.pca$eigenvalues * 4/3)
    expect_equal(a$genomic.pca$proportion, small$genomic.pca$proportion)
    expect_equal(a$genomic.pca$spectral.effective.rank, small$genomic.pca$spectral.effective.rank)
})

test_that("independent predicted genomic PCA and SVD validate Cbz including singular designs", {
    B <- matrix(c(1,2,-1,3, 2,-1,4,0, 1,1,0,2), 4, 3)
    designs <- list(matrix(c(1,4,2,5,3, 2,1,4,3,6, 0,2,-1,3,1),5,3))
    designs[[2]] <- cbind(designs[[1]][,1], designs[[1]][,1] * 2, 7)
    for (X in designs) {
        fit <- as_fixture(B = B, X = X)
        a <- adaptive.space(fit, metric = "both")
        Xc <- sweep(X, 2, colMeans(X))
        H <- Xc %*% t(B)
        # No calls to the production covariance/root/spectrum helpers here.
        values <- eigen(cov(H) / nrow(B), symmetric = TRUE)$values
        singular <- svd(H / sqrt(nrow(B) * (nrow(X)-1)))$d^2
        positive <- values[values > 1e-10 * max(values)]
        got <- a$genomic.pca$eigenvalues
        expect_equal(got[got > 1e-10 * max(got)], positive, tolerance = 1e-12)
        expect_equal(head(got, length(positive)), head(singular, length(positive)), tolerance = 1e-12)
        expect_equal(a$genomic.pca$trace, sum(apply(H,2,var))/nrow(B), tolerance = 1e-12)
        expect_equal(crossprod(a$genomic.pca$vectors), diag(3), ignore_attr = TRUE, tolerance = 1e-13)
        expect_equal(unname(as_reconstruct(a$genomic.pca)), unname(a$genomic.pca$matrix), tolerance = 1e-12)
    }
})

test_that("participation ranks, thresholds and zero trace have separate conventions", {
    for (v in list(c(3,1), c(2,2,2), c(4,0), c(0,0), 3, c(99,1,0))) {
        for (scale in c(1, 1e-250, 1e250)) {
            a <- adaptive.space(as_fixture(diag(v * scale, length(v))), metric = "gea")$gea
            if (sum(v) > 0) {
                expect_equal(a$proportion, v / sum(v))
                expect_equal(a$spectral.effective.rank, sum(v)^2 / sum(v^2))
                expect_equal(a$axes.threshold, which(cumsum(v / sum(v)) >= .99)[1])
            } else {
                expect_identical(a$status, "zero_trace")
                expect_true(all(is.na(a$proportion)))
                expect_true(all(is.na(a$cumulative)))
                expect_true(is.na(a$axes.threshold))
                expect_true(is.na(a$spectral.effective.rank))
            }
            expect_equal(a$rank, sum(v > 0))
        }
    }
    a <- adaptive.space(as_fixture(diag(c(3,1))), metric = "gea", threshold = .7)$gea
    expect_equal(a$spectral.effective.rank, 1.6)
    expect_equal(a$axes.threshold, 1L)
    expect_equal(adaptive.space(as_fixture(diag(c(3,1,0))), metric="gea", threshold=1)$gea$axes.threshold, 2L)
})

test_that("covariance singularity and support cutoff do not redefine Cbz", {
    for (Sigma in list(matrix(c(1,2,2,4),2), diag(c(1,0)), matrix(0,2,2), diag(c(1,1e-16)))) {
        f <- as_fixture(diag(c(4,1)), Sigma = Sigma)
        a <- adaptive.space(f)
        tol <- a$diagnostics$tolerances; tol$support <- 1e-3
        b <- adaptive.space(f, tol = tol)
        expect_identical(a$genomic.pca$matrix, b$genomic.pca$matrix)
        expect_identical(a$genomic.pca$eigenvalues, b$genomic.pca$eigenvalues)
        expect_identical(a$genomic.pca$proportion, b$genomic.pca$proportion)
    }
})

test_that("PSD corrections, invalid metrics and numeric range are explicit", {
    for (C in list(matrix(Inf), matrix(NA_real_), matrix(1,2,3),
                   diag(c(1,-.01)), matrix(c(1,0,1,1),2)))
        expect_error(adaptive.space(as_fixture(C), metric = "gea"))
    a <- adaptive.space(as_fixture(diag(c(1,-1e-16))), metric = "gea")
    expect_equal(a$gea$eigenvalues, c(1,0))
    expect_gt(a$gea$diagnostics$negative.correction.relative, 0)
    expect_error(adaptive.space(as_fixture(diag(1e308,2)), metric="gea"), "range")
    expect_error(adaptive.space(as_fixture(matrix(1e250), Sigma=matrix(1e250))), "range")
    expect_error(adaptive.space(as_fixture(matrix(1e-250), Sigma=matrix(1e-250))), "range")
    # Opposite scales have a finite product even if a scale product would overflow/underflow.
    for (s in c(1e-250,1e250)) {
        a <- adaptive.space(as_fixture(diag(c(3,1))*s, Sigma=diag(2)/s))
        expect_equal(a$genomic.pca$eigenvalues, c(3,1), tolerance=1e-12)
    }
})

test_that("tolerance validation and covariance rank diagnostics are independent", {
    fit <- as_fixture(diag(2), Sigma = diag(c(1,1e-12)))
    a <- adaptive.space(fit)
    tol <- a$diagnostics$tolerances; tol$support <- 1e-8
    b <- adaptive.space(fit, tol = tol)
    expect_equal(a$diagnostics$covariance$rank, 2L)
    expect_equal(b$diagnostics$covariance$rank, 1L)
    expect_identical(a$genomic.pca$matrix, b$genomic.pca$matrix)
    expect_equal(b$genomic.pca$rank, 2L)
    for (bad in list(1e-8, list(psd=1e-8), replace(tol, "rank", list(0)),
                     c(tol,list(extra=.1)), replace(tol,"psd",list(1e-30))))
        expect_error(adaptive.space(fit, tol=bad), "tol")
})

test_that("moments retain the exact fitting design in both coefficient modes", {
    dat <- lfmm_fixtures$multi
    X <- dat$X + rep(c(2,3,4), each=nrow(dat$X)); colnames(X) <- c("a","b","c")
    for (retain in c(FALSE,TRUE)) {
        f <- lfmm2(dat$Y, X, dat$K, effect.sizes=retain)
        m <- attr(f,"env.moments")
        expect_named(m,c("version","n","d","predictors","mean","covariance","denominator","coordinates","source"))
        expect_identical(m$mean,colMeans(X))
        expect_equal(m$covariance,cov(X),tolerance=1e-14)
        expect_identical(m$denominator,"n-1")
        expect_identical(slotNames(f),c("K","lambda","B","U","V"))
        a <- adaptive.space(f,metric="both")
        old <- historical_lfmm2(dat$Y,X,dat$K,effect.sizes=TRUE)
        expect_numeric_close(a$gea$matrix,crossprod(old@B)/nrow(old@B))
        expect_numeric_close(tcrossprod(f@U,f@V),tcrossprod(old@U,old@V))
        expect_identical(a$provenance$moments.source,"lfmm2_fit")
        if (!retain) expect_identical(f@B,matrix(NA))
    }
})

test_that("formula moments and historical recovery respect used features and column names", {
    dat <- lfmm_fixtures$multi
    env <- data.frame(a=exp(dat$X[,1]),b=dat$X[,2]+5,unused=1)
    X <- cbind("I(b^2)"=env$b^2,"log(a)"=log(env$a))
    f <- lfmm2(dat$Y,env,2L,formula=~I(b^2)+log(a))
    expect_equal(attr(f,"env.moments")$mean,colMeans(X))
    expect_equal(attr(f,"env.moments")$covariance,cov(X))
    expected <- adaptive.space(f)
    attr(f,"env.moments") <- NULL
    recovered <- adaptive.space(f,env=env[,c("unused","b","a")])
    expect_equal(recovered$genomic.pca$matrix,expected$genomic.pca$matrix)
    expect_identical(recovered$provenance$moments.source,"user_supplied_fitting_env")
    expect_false(recovered$provenance$identity.verified)
    X <- dat$X; colnames(X) <- c("a","b","c")
    f <- lfmm2(dat$Y,X,2L)
    expect_equal(adaptive.space(f,env=X[,3:1])$reference$covariance,cov(X))
    expect_error(adaptive.space(f,env=X+1),"means.*disagree")
    expect_error(adaptive.space(f,env=X*2),"disagree")
    expect_error(adaptive.space(f,env=unname(X)),"predictor names")
    expect_error(adaptive.space(f,env=X[-1,]),"fitted n")
    expect_error(adaptive.space(f,env="path"),"matrix")
})

test_that("legacy objects, absent moments and asserted positional designs remain usable", {
    for (file in c("effect.rds","no_effect.rds","single.rds")) {
        old <- readRDS(test_path("..","lfmm2-s4",file))
        if (all(is.finite(old@B))) {
            a <- adaptive.space(old,metric="gea")
            expect_identical(a$reference$available,FALSE)
            expect_error(adaptive.space(old),"moments")
            expect_equal(unname(a$gea$matrix),unname(crossprod(old@B)/nrow(old@B)),tolerance=1e-12)
        } else expect_error(adaptive.space(old,metric="gea"),"Neither")
    }
    f <- as_fixture(B=matrix(c(1,2,3,4,5,6),3))
    X <- matrix(seq_len(10),5,2)
    expect_warning(a <- adaptive.space(f,env=X),"positional")
    expect_identical(a$provenance$coordinate.match,"asserted_position")
    expect_null(a$predictors)
    expect_equal(a$reference$covariance,cov(X))
    expect_error(adaptive.space(f,env=as.data.frame(X)),"positional matrix")
})

test_that("invalid and conflicting metadata never silently fall back", {
    dat <- lfmm_fixtures$multi
    X <- dat$X; colnames(X) <- c("a","b","c")
    good <- lfmm2(dat$Y,X,2L,effect.sizes=TRUE)
    changes <- list(
        list("gea.metric",list(version=2L,Cb=diag(3))),
        list("gea.metric",list(version=1L,Cb=diag(3))),
        list("env.moments",list(version=1L)),
        list("fit.info",list(version=1L)),
        list("env.spec",list(version=99L)))
    for (change in changes) {
        f <- good; attr(f,change[[1]]) <- change[[2]]
        expect_error(adaptive.space(f,env=X))
    }
    for (key in c("version","n","d","predictors","mean","covariance","denominator","coordinates","source")) {
        f <- good; m <- attr(f,"env.moments"); m[key] <- list(NULL); attr(f,"env.moments") <- m
        expect_error(adaptive.space(f), info=key)
    }
    f <- good; m <- attr(f,"env.moments"); m$covariance[1,1] <- -1; attr(f,"env.moments") <- m
    expect_error(adaptive.space(f),"negative")
    f <- good; m <- attr(f,"env.moments"); m$predictors <- rev(m$predictors); attr(f,"env.moments") <- m
    expect_error(adaptive.space(f),"names/order")
    f <- good; f@V <- f@V[-1,,drop=FALSE]; expect_error(adaptive.space(f),"B")
    f <- good; attr(f,"env.moments") <- NULL; bad <- X; bad[1,1] <- Inf
    expect_error(adaptive.space(f,env=bad),"finite")
})

test_that("RDS round trips preserve Phase 1 without changing caller or RNG", {
    dat <- lfmm_fixtures$multi
    f <- lfmm2(dat$Y,dat$X,2L)
    saved <- serialize(f,NULL)
    had.rng <- exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE)
    rng <- if (had.rng) get(".Random.seed", envir=.GlobalEnv) else NULL
    a <- adaptive.space(f,metric="both")
    expect_identical(serialize(f,NULL),saved)
    expect_identical(exists(".Random.seed", envir=.GlobalEnv, inherits=FALSE),had.rng)
    if (had.rng) expect_identical(get(".Random.seed", envir=.GlobalEnv),rng)
    path <- tempfile(); on.exit(unlink(path),add=TRUE)
    saveRDS(a,path); expect_identical(readRDS(path),a)
    saveRDS(f,path); expect_identical(adaptive.space(readRDS(path),metric="both"),a)
    expect_identical(names(summary(f)),c("genotypes","environment","fit.info","K","lambda",
        "predictors","coefficients.retained","coefficient.dimensions","formula","latent.factors","gea.spectrum"))
})

test_that("rotations, locus order, repeated axes and large means preserve identities", {
    B <- matrix(c(1,2,3,4,5,6),3)
    X <- cbind(c(0,2,1,4,3),c(2,0,3,1,5))
    R <- matrix(c(1,1,-1,1),2)/sqrt(2)
    a <- adaptive.space(as_fixture(B=B,X=X),metric="both")
    b <- adaptive.space(as_fixture(B=B %*% R,X=X %*% R),metric="both")
    for (key in c("gea","genomic.pca")) expect_equal(a[[key]]$eigenvalues,b[[key]]$eigenvalues,tolerance=1e-12)
    D <- diag(c(2,.5))
    b <- adaptive.space(as_fixture(B=B %*% solve(D),X=X %*% D),metric="both")
    expect_equal(a$genomic.pca$eigenvalues,b$genomic.pca$eigenvalues,tolerance=1e-12)
    expect_false(isTRUE(all.equal(a$gea$eigenvalues,b$gea$eigenvalues)))
    b <- adaptive.space(as_fixture(B=B[3:1,],X=X[5:1,]),metric="both")
    expect_equal(a$genomic.pca$eigenvalues,b$genomic.pca$eigenvalues,tolerance=1e-12)
    tied <- adaptive.space(as_fixture(diag(2)),metric="gea")$gea
    expect_equal(unname(as_reconstruct(tied)),diag(2))
    expect_length(tied$diagnostics$unresolved.axis.gaps,1L)
    dat <- lfmm_fixtures$simple
    x <- matrix(1e12 + seq_len(nrow(dat$X))/16,ncol=1)
    f <- lfmm2(dat$Y,x,1L)
    expect_equal(attr(f,"env.moments")$covariance,cov(x),tolerance=1e-12)
    # d>n is a numerical-kernel fixture, not a relaxation of fitting rules.
    a <- adaptive.space(as_fixture(diag(4),Sigma=diag(c(1,1,0,0)),n=3L))
    expect_equal(a$diagnostics$covariance$rank,2L)
})

test_that("strict schemas, positional assertions and extreme range failures are checked", {
    fit <- as_fixture(diag(c(3,1)),Sigma=diag(2),labels=c("a","b"))
    for (Sigma in list(matrix(c(1,0,1,1),2),diag(c(1,-.1)),matrix(Inf,2,2))) {
        f <- fit; m <- attr(f,"env.moments"); dimnames(Sigma) <- list(c("a","b"),c("a","b"))
        m$covariance <- Sigma; attr(f,"env.moments") <- m
        expect_error(adaptive.space(f))
    }
    f <- fit; m <- attr(f,"env.moments"); m$extra <- 1; attr(f,"env.moments") <- m
    expect_error(adaptive.space(f),"schema")
    f <- fit; attr(f,"env.moments") <- rev(attr(f,"env.moments"))
    expect_equal(adaptive.space(f)$genomic.pca$eigenvalues,c(3,1),tolerance=1e-14)
    f <- fit; m <- attr(f,"env.moments"); names(m$mean) <- c("b","a"); attr(f,"env.moments") <- m
    expect_error(adaptive.space(f),"names")
    f <- as_fixture(diag(2),labels=c("x","x"))
    X <- matrix(1:10,5,2)
    expect_warning(a <- adaptive.space(f,env=X),"positional")
    expect_identical(a$predictors,c("x","x"))
    expect_error(adaptive.space(as_fixture(matrix(1+1i)),metric="gea"),"Cb")
    expect_error(adaptive.space(as_fixture(diag(c(1e250,1e-250))),metric="gea"),"underflow")
    # A heterogeneously scaled B must not silently drop a representable small diagonal.
    B <- diag(c(1e100,1e-100))
    expect_error(adaptive.space(as_fixture(B=B),metric="gea"),"underflow")
    # The moments themselves retain both representable variances, before eigenanalysis.
    X <- cbind(c(-1,0,1)*1e100,c(-1,0,1)*1e-100)
    m <- LEA:::.lfmm2_env_moments(X)
    expect_equal(log(diag(m$covariance)),log(c(1e200,1e-200)),tolerance=1e-12)
})
