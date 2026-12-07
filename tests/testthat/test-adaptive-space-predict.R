# Self-contained fixtures: this file also runs with a predict-only filter.
lot1_space <- function(B = diag(c(2, 1)), mu = rep(0, ncol(B)),
                       moments = TRUE, labels = paste0("x", seq_len(ncol(B))),
                       metric = "gea", retained = FALSE, threshold = .99,
                       covariance = NULL, design = NULL) {
    d <- ncol(B)
    colnames(B) <- labels
    Cb <- crossprod(B) / nrow(B)
    fit <- new("lfmm2Class", K = 1L, lambda = .1,
        B = if (retained) B else matrix(NA), U = matrix(0, 5, 1),
        V = matrix(0, nrow(B), 1))
    attr(fit, "gea.metric") <- list(version = 1L, Cb = Cb)
    if (moments) {
        names(mu) <- labels
        Sigma <- if (is.null(covariance)) diag(d) else covariance
        dimnames(Sigma) <- list(labels, labels)
        attr(fit, "env.moments") <- list(version = 1L, n = 5L, d = d,
            predictors = labels, mean = mu, covariance = Sigma,
            denominator = "n-1", coordinates = "fitted_design", source = "lfmm2_fit")
    }
    attr(fit, "env.spec") <- design
    adaptive.space(fit, metric = metric, threshold = threshold)
}
lot1_matrix <- function(x, d = 2L) {
    X <- matrix(x, ncol = d)
    colnames(X) <- paste0("x", seq_len(d))
    X
}
lot1_formula_space <- function() {
    raw <- data.frame(temp = exp(c(0, .5, 1.5, .2, .7)),
                      rain = c(1,3,2,5,4), water = c(1,4,16,9,25))
    X <- cbind("log(temp)" = log(raw$temp), "I(rain^2)" = raw$rain^2,
               "sqrt(water)" = sqrt(raw$water))
    spec <- list(version = 1L,
        formula = "~ log(temp) + I(rain^2) + sqrt(water)", mode = "formula",
        predictors = colnames(X), n = 5L, d = 3L)
    lot1_space(B = diag(c(3,2,1)), mu = colMeans(X), labels = colnames(X),
               covariance = cov(X), design = spec)
}

test_that("lot 1 registers GEA prediction and rejects later branches explicitly", {
    a <- lot1_space()
    X <- lot1_matrix(c(1,2))
    expect_true(is.function(getS3method("predict", "adaptive.space")))
    expect_error(predict(a, X), "metric was not constructed")
    both <- lot1_space(metric = "both")
    expect_identical(predict(both, X)$axis.system, "genomic.pca")
    expect_null(predict(a, X, metric = "gea", offset = "full")$offsets)
    expect_error(predict(a, X, metric = "gea", extra = 1), "Nonempty")
    expect_error(predict(a, X, metric = "other"), "arg")
    expect_error(predict(a, X, metric = "gea", coordinates = "other"), "arg")
    expect_error(predict(a, X, metric = "gea", type = "other"), "arg")
    r <- predict(a, X, metric = "gea", coordinates = "environmental")
    expect_null(r$offsets)
    expect_identical(r$diagnostics$precision$status, "passed_proposed_budget")
    expect_false(r$diagnostics$offsets$available)
    expect_true(r$diagnostics$support$available)
    expect_identical(a$projection$status, "not_implemented_phase_1")
})

test_that("lot 1 GEA scores match analytical maps and direct genomic distances", {
    a <- lot1_space(mu = c(1,-2))
    X <- lot1_matrix(c(2,4,1,3)); rownames(X) <- c("a","b")
    centered <- sweep(X, 2, c(1,-2), "-")
    r <- predict(a, X[,2:1,drop=FALSE], metric = "gea", coordinates = "environmental")
    expect_equal(unname(r$scores), unname(centered), tolerance = 1e-13)
    expect_identical(rownames(r$scores), c("a","b"))
    expect_identical(colnames(r$scores), c("GEA1","GEA2"))
    expect_identical(r$axes, 1:2)
    expect_identical(r$axis.system, "gea")
    expect_equal(unname(r$loadings), diag(2))
    g <- predict(a, X, metric = "gea", coordinates = "genetic")
    expect_equal(unname(g$scores), unname(centered %*% diag(sqrt(c(2,.5)))), tolerance = 1e-13)
    h <- X[2,]-X[1,]
    independent <- sum((diag(c(2,1)) %*% h)^2)/2
    expect_equal(sum((g$scores[2,]-g$scores[1,])^2), independent, tolerance = 1e-13)
    expect_equal(unname(g$environmental.directions), diag(2))
    expect_equal(unname(g$loadings), diag(sqrt(c(2,.5))), tolerance = 1e-13)
    expect_identical(g$reference.info, a$reference)
})

test_that("lot 1 axes retain dimensions, requested order and small positive modes", {
    a <- lot1_space(threshold = .5)
    X <- lot1_matrix(c(3,4))
    r <- predict(a, X, metric = "gea", axes = c(2,1), coordinates = "environmental")
    expect_identical(dim(r$scores), c(1L,2L))
    expect_equal(unname(r$scores), matrix(c(4,3),1))
    expect_identical(colnames(r$scores), c("GEA2","GEA1"))
    expect_equal(r$spectrum$proportion.selected, c(.2,.8), tolerance = 1e-13)
    one <- predict(a, X, metric = "gea", axes = 2)
    expect_identical(dim(one$scores), c(1L,1L))
    expect_identical(dim(one$loadings), c(2L,1L))
    expect_equal(one$spectrum$proportion.selected, .2, tolerance = 1e-13)
    a2 <- lot1_space(threshold = 1)
    expect_identical(predict(a, X, metric = "gea", coordinates = "environmental")$scores,
                     predict(a2, X, metric = "gea", coordinates = "environmental")$scores)
    weak <- lot1_space(B = diag(c(1,1e-8)), threshold = .5)
    expect_equal(weak$gea$rank, 1L)
    w <- predict(weak, X, metric = "gea", coordinates = "genetic")
    expect_identical(dim(w$scores), c(1L,2L))
    expect_gt(w$scores[1,2], 0)
    expect_equal(unname(w$scores[1,2])/(4e-8/sqrt(2)), 1, tolerance = 1e-12)
    for (axes in list(integer(0), 0, -1, 3, c(1,1), 1.5, NA, Inf, "1", TRUE, matrix(1)))
        expect_error(predict(a, X, metric = "gea", axes = axes), "axes")
})

test_that("lot 1 displacements allow missing means and single or paired references", {
    a <- lot1_space(moments = FALSE)
    X <- lot1_matrix(c(3,5,4,7)); rownames(X) <- c("left","right")
    ref <- lot1_matrix(c(1,2))
    expect_error(predict(a, X, metric = "gea"), "fitted mean")
    r <- predict(a, X, metric = "gea", type = "displacement", reference = ref, coordinates = "environmental")
    expected <- sweep(X, 2, c(1,2), "-")
    expect_equal(unname(r$scores), unname(expected), tolerance = 1e-13)
    expect_identical(rownames(r$scores), rownames(X))
    g <- predict(a, X, metric = "gea", coordinates = "genetic",
                 type = "displacement", reference = ref)
    independent <- rowSums((expected %*% diag(c(2,1)))^2)/2
    expect_equal(unname(rowSums(g$scores^2)), unname(independent), tolerance = 1e-13)
    paired <- lot1_matrix(c(1,3,2,4))
    p <- predict(a, X, metric = "gea", type = "displacement", reference = paired[,2:1], coordinates = "environmental")
    expect_equal(unname(p$scores), unname(X-paired), tolerance = 1e-13)
    expect_error(predict(a, X, metric = "gea", type = "displacement"), "reference is required")
    expect_error(predict(a, X, metric = "gea", reference = ref), "must be NULL")
    expect_error(predict(a, X, metric = "gea", type = "displacement",
                         reference = lot1_matrix(1:6)), "one row or m")
})

test_that("lot 1 formula preparation transforms endpoints without fit constraints", {
    a <- lot1_formula_space()
    raw <- data.frame(water = 36, unused = 0, rain = 2, temp = exp(2))
    r <- predict(a, raw, metric = "gea", coordinates = "environmental")
    features <- c(2,4,6)
    expect_identical(dim(r$scores), c(1L,3L))
    expect_equal(unname(r$scores), matrix(features-a$reference$mean,1), tolerance = 1e-13)
    repeated <- raw[rep(1L,2),]
    expect_identical(dim(predict(a, repeated, metric = "gea")$scores), c(2L,3L))
    ref <- data.frame(temp = exp(1), rain = 1, water = 25)
    d <- predict(a, raw, metric = "gea", type = "displacement", reference = ref, coordinates = "environmental")
    expect_equal(unname(d$scores), matrix(c(1,3,1),1), tolerance = 1e-13)
    expect_false(isTRUE(all.equal(unname(d$scores[1,2]), (raw$rain-ref$rain)^2)))
    g <- predict(a, raw, metric = "gea", type = "displacement", reference = ref,
                 coordinates = "genetic")
    independent <- sum((diag(c(3,2,1)) %*% c(1,3,1))^2)/3
    expect_equal(sum(g$scores^2), independent, tolerance = 1e-12)
    expect_error(predict(a, raw[,c("rain","water")], metric = "gea"), "missing formula")
    expect_error(predict(a, as.matrix(raw), metric = "gea"), "data.frame")
    for (temp in c(0,-1,Inf,NA)) {
        bad <- raw; bad$temp <- temp
        expect_error(predict(a, bad, metric = "gea"), "newdata.*log\\(temp\\).*row 1")
    }
    bad <- raw; bad$water <- -1
    expect_error(predict(a, bad, metric = "gea"), "sqrt\\(water\\).*row 1")
    bad <- raw; bad$rain <- 1e200
    expect_error(predict(a, bad, metric = "gea"), "I\\(rain\\^2\\).*row 1")
    expect_error(predict(a, raw, metric = "gea", type = "displacement",
                         reference = bad), "reference.*row 1")
})

test_that("lot 1 validates objects, names and finite prepared inputs", {
    a <- lot1_space(); X <- lot1_matrix(c(1,2))
    expect_error(stats::predict(structure(list(),class="adaptive.space"),X,metric="gea"), "schema")
    bad <- a; bad$version <- 2L
    expect_error(predict(bad,X,metric="gea"), "version")
    bad <- a; bad$reference$mean[1] <- Inf
    expect_error(predict(bad,X,metric="gea"), "mean")
    bad <- a; bad$gea$vectors <- matrix(1,1)
    expect_error(predict(bad,X,metric="gea"), "eigensystem")
    bad <- a; bad$coefficient.metric$matrix <- matrix(1,1)
    expect_error(predict(bad,X,metric="gea"), "coefficient")
    formula <- lot1_formula_space()
    formula$reference$design$formula <- "~ stop('must not execute')"
    expect_error(predict(formula,data.frame(temp=1,rain=1,water=1),metric="gea"), "metadata")
    for (bad in list("file.env", c(1,2), data.frame(x1=factor("a"),x2=1),
                     X[FALSE,,drop=FALSE], X[,FALSE,drop=FALSE],
                     lot1_matrix(c(Inf,1)),lot1_matrix(c(NA,1)),matrix(1,1,3)))
        expect_error(predict(a,bad,metric="gea"))
    for (labels in list(NULL,c("x1","x1"),c("wrong","x2"),c("x1",NA))) {
        bad <- X; colnames(bad) <- labels
        expect_error(predict(a,bad,metric="gea"), "predictor names")
    }
    old <- lot1_space(moments=FALSE,labels=NULL)
    expect_warning(r <- predict(old,matrix(c(1,2),1),metric="gea",
        type="displacement",reference=matrix(0,1,2)), "positional")
    expect_identical(r$provenance$projection.coordinate.match$newdata,"asserted_position")
    expect_error(predict(old,data.frame(a=1,b=2),metric="gea",
        type="displacement",reference=matrix(0,1,2)),"positional matrix")
})

test_that("lot 1 zero weights and single predictors preserve the full axis system", {
    zero <- lot1_space(B=matrix(0,3,2))
    X <- lot1_matrix(c(3,4))
    z <- predict(zero,X,metric="gea",coordinates="genetic")
    expect_identical(dim(z$scores),c(1L,2L))
    expect_equal(unname(z$scores),matrix(0,1,2))
    expect_true(all(is.na(z$spectrum$proportion.system)))
    expect_true(is.na(z$spectrum$axes.threshold.system))
    expect_true(is.na(z$spectrum$spectral.effective.rank.system))
    rank1 <- lot1_space(B=matrix(c(2,0),1))
    expect_equal(unname(predict(rank1,X,metric="gea",coordinates="genetic")$scores[1,2]),0)
    single <- lot1_space(B=matrix(3,1),mu=2)
    one <- predict(single,lot1_matrix(4,1),metric="gea",coordinates="genetic")
    expect_identical(dim(one$scores),c(1L,1L))
    expect_equal(unname(one$scores),matrix(6,1,1))
})

test_that("lot 1 protects representability and leaves caller objects and RNG unchanged", {
    tiny <- lot1_space(B=diag(c(3,1))*1e-120)
    X <- lot1_matrix(c(1,2)*1e-120)
    g <- predict(tiny,X,metric="gea",coordinates="genetic")
    expect_equal(unname(g$scores)/1e-240,matrix(c(3,2)/sqrt(2),1),tolerance=1e-11)
    a <- lot1_space(B=matrix(1e-150,1))
    expect_error(predict(a,lot1_matrix(1e-200,1),metric="gea",coordinates="genetic"),"range")
    a <- lot1_space(); X <- lot1_matrix(c(3,4)); ref <- lot1_matrix(c(1,2))
    before <- serialize(list(a,X,ref),NULL)
    has.rng <- exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE)
    rng <- if(has.rng) get(".Random.seed",envir=.GlobalEnv) else NULL
    invisible(predict(a,X,metric="gea",type="displacement",reference=ref,coordinates="genetic"))
    expect_identical(serialize(list(a,X,ref),NULL),before)
    expect_identical(exists(".Random.seed",envir=.GlobalEnv,inherits=FALSE),has.rng)
    if(has.rng) expect_identical(get(".Random.seed",envir=.GlobalEnv),rng)
    cache <- lot1_space(); retained <- lot1_space(retained=TRUE)
    expect_identical(predict(cache,X,metric="gea", coordinates = "environmental"),predict(retained,X,metric="gea", coordinates = "environmental"))
})

test_that("lot 2 full whitening follows retained axes and the genomic metric", {
    B <- rbind(c(2,1), c(-1,3), c(1,0))
    S <- matrix(c(2,.5,.5,1),2)
    Sigma <- S %*% S
    a <- lot1_space(B=B, covariance=Sigma, mu=c(1,-2), metric="both")
    X <- lot1_matrix(c(3,4,5,7)); rownames(X) <- c("a","b")
    before <- serialize(list(a,X),NULL)
    t <- predict(a,X, coordinates = "environmental")
    g <- predict(a,X,coordinates="genetic")
    expect_identical(t$axis.system,"genomic.pca")
    expect_identical(t$axes,1:2)
    expect_identical(t$spectrum$eigenvalues.system,a$genomic.pca$eigenvalues)
    expect_equal(unname(S %*% t$loadings),unname(a$genomic.pca$vectors),tolerance=1e-12)
    expect_equal(unname(t$environmental.directions),unname(S %*% a$genomic.pca$vectors),tolerance=1e-12)
    expect_equal(unname(t$loadings),unname(solve(S,a$genomic.pca$vectors)),tolerance=1e-12)
    expect_equal(unname(tcrossprod(g$loadings)),crossprod(B)/3,tolerance=1e-12)
    h <- X[2,]-X[1,]
    expect_equal(sum((g$scores[2,]-g$scores[1,])^2),sum((B%*%h)^2)/3,tolerance=1e-12)
    expect_equal(unname(t$scores),unname(sweep(X,2,c(1,-2),"-") %*% solve(S,a$genomic.pca$vectors)),tolerance=1e-12)
    expect_identical(rownames(g$scores),rownames(X))
    expect_identical(colnames(g$scores),colnames(a$genomic.pca$vectors))
    expect_identical(serialize(list(a,X),NULL),before)
    one <- predict(a,X[1,,drop=FALSE],axes=2, coordinates = "environmental")
    expect_identical(dim(one$scores),c(1L,1L))
    expect_equal(one$scores,t$scores[1,2,drop=FALSE])
    expect_equal(predict(a,X,axes=c(2,1), coordinates = "environmental")$scores,t$scores[,2:1,drop=FALSE])
    expect_error(predict(a,X,axes=integer()),"axes")
    expect_identical(g$diagnostics$precision$status,"passed_proposed_budget")
    expect_null(g$offsets)
})

test_that("lot 2 weighted training scores agree with independent PCA of H", {
    Z <- rbind(c(sqrt(2),0),c(-sqrt(2),0),c(0,sqrt(2)),c(0,-sqrt(2)),c(0,0))
    S <- matrix(c(2,.5,.5,1),2)
    X <- Z %*% S; colnames(X) <- c("x1","x2")
    B <- rbind(c(2,1),c(-1,3),c(1,0))
    a <- lot1_space(B=B,covariance=cov(X),metric="both")
    g <- predict(a,X,coordinates="genetic")
    H <- X %*% t(B) / sqrt(nrow(B))
    independent <- svd(H,nu=2,nv=0)
    expected <- sweep(independent$u,2,independent$d[1:2],"*")
    # Signs are arbitrary; compare each independently fitted principal axis.
    for(j in 1:2) {
        sign <- if(sum(expected[,j]*g$scores[,j]) < 0) -1 else 1
        expect_equal(unname(g$scores[,j]),sign*expected[,j],tolerance=1e-11)
    }
    expect_equal(g$spectrum$eigenvalues.system,independent$d[1:2]^2/(nrow(X)-1),tolerance=1e-11)
    expect_equal(unname(cov(g$scores)),diag(g$spectrum$eigenvalues.system),tolerance=1e-11)
    environmental <- predict(a,X, coordinates = "environmental")
    expect_equal(unname(cov(environmental$scores)),diag(2),tolerance=1e-11)
    # Whitening stays frozen even for a single new row or a constant batch.
    expect_equal(predict(a,X[1,,drop=FALSE], coordinates = "environmental")$scores,environmental$scores[1,,drop=FALSE])
    repeated <- X[rep(1,3),,drop=FALSE]
    expect_equal(unname(predict(a,repeated, coordinates = "environmental")$scores),unname(environmental$scores[rep(1,3),,drop=FALSE]))
})

test_that("lot 2 reduced support has its own metric, axes and PCA", {
    B <- rbind(c(1,-1),c(2,1))
    Sigma <- diag(c(4,0))
    a <- lot1_space(B=B,covariance=Sigma,metric="both")
    X <- lot1_matrix(c(2,-2,0,0,0, 0,0,0,0,0))
    g <- predict(a,X,coordinates="genetic")
    t <- predict(a,X, coordinates = "environmental")
    Pi <- diag(c(1,0))
    expect_identical(g$axis.system,"genomic.pca.supported")
    expect_identical(dim(g$scores),c(5L,1L))
    expect_identical(g$axes,1L)
    expect_length(g$spectrum$eigenvalues.system,1)
    expect_length(a$genomic.pca$eigenvalues,2)
    expect_equal(unname(tcrossprod(g$loadings)),Pi%*%(crossprod(B)/2)%*%Pi,tolerance=1e-12)
    expect_equal(unname(t$loadings),matrix(c(.5,0),2),tolerance=1e-12)
    expect_equal(unname(t$environmental.directions),matrix(c(2,0),2),tolerance=1e-12)
    expect_equal(unname(2*t$loadings[1,,drop=FALSE]),matrix(1,1),tolerance=1e-12)
    expect_equal(g$spectrum$eigenvalues.system,10,tolerance=1e-12)
    expect_identical(g$diagnostics$support$rank,1L)
    expect_error(predict(a,X,axes=2),"axes")
    expect_error(predict(a,X,axes=integer()),"axes")
    direct <- X %*% Pi %*% t(B)/sqrt(2)
    expect_equal(unname(tcrossprod(g$scores)),tcrossprod(direct),tolerance=1e-12)
    # Correct training covariance for an independent exactly singular PCA case.
    a <- lot1_space(B=B,covariance=cov(X),metric="both")
    g <- predict(a,X,coordinates="genetic")
    ref <- svd(X%*%t(B)/sqrt(2),nu=1,nv=0)
    expect_equal(abs(unname(g$scores[,1])),abs(ref$u[,1]*ref$d[1]),tolerance=1e-12)
    expect_equal(g$spectrum$eigenvalues.system,ref$d[1]^2/4,tolerance=1e-12)
    # Projection ignores the orthogonal component; this is not a full offset.
    h <- lot1_matrix(c(1,1))
    r <- predict(a,h,type="displacement",reference=lot1_matrix(c(0,0)),coordinates="genetic")
    expect_equal(sum(r$scores^2),sum((B%*%c(1,0))^2)/2,tolerance=1e-12)
})

test_that("lot 2 null genetic modes and zero support retain matrix conventions", {
    X <- lot1_matrix(c(2,3))
    for(Sigma in list(diag(2),diag(c(4,0)))) {
        a <- lot1_space(B=matrix(0,3,2),covariance=Sigma,metric="genomic.pca")
        g <- predict(a,X,coordinates="genetic")
        t <- predict(a,X, coordinates = "environmental")
        expect_true(all(g$scores==0))
        expect_true(any(t$scores!=0))
        expect_true(all(is.na(g$spectrum$proportion.system)))
        expect_true(is.na(g$spectrum$axes.threshold.system))
        expect_true(is.na(g$spectrum$spectral.effective.rank.system))
        expect_identical(g$spectrum$rank.system,0L)
    }
    a <- lot1_space(covariance=matrix(0,2,2),metric="genomic.pca")
    before <- serialize(a,NULL)
    for(coords in c("environmental","genetic")) {
        z <- predict(a,X,coordinates=coords)
        expect_identical(dim(z$scores),c(1L,0L))
        expect_identical(dim(z$loadings),c(2L,0L))
        expect_identical(z$axes,integer())
        expect_length(z$spectrum$eigenvalues.system,0)
        expect_identical(z$diagnostics$support$status,"zero_support")
        expect_true(is.na(z$spectrum$axes.threshold.system))
        expect_error(predict(a,X,axes=1,coordinates=coords),"axes")
        expect_error(predict(a,X,axes=integer(),coordinates=coords),"axes")
    }
    expect_identical(serialize(a,NULL),before)
    a <- lot1_space(B=matrix(3,1),mu=2,covariance=matrix(4),metric="genomic.pca")
    expect_equal(unname(predict(a,lot1_matrix(4,1), coordinates = "environmental")$scores),matrix(1,1))
    expect_equal(unname(predict(a,lot1_matrix(4,1),coordinates="genetic")$scores),matrix(6,1))
    # An environmental axis is meaningful even with a zero genetic weight.
    a <- lot1_space(B=diag(c(1,0)),metric="genomic.pca")
    t <- predict(a,X, coordinates = "environmental"); g <- predict(a,X,coordinates="genetic")
    expect_equal(unname(tcrossprod(t$loadings)),diag(2),tolerance=1e-12)
    expect_equal(unname(g$scores[1,2]),0)
})

test_that("lot 2 small covariance modes and F4 keep the full spectrum immutable", {
    a <- lot1_space(B=diag(c(1,1e5)),covariance=diag(c(1,1e-10)),metric="both")
    X <- lot1_matrix(c(2,3))
    g <- predict(a,X,coordinates="genetic")
    expect_identical(g$axis.system,"genomic.pca")
    expect_equal(unname(tcrossprod(g$loadings)),diag(c(.5,5e9)),tolerance=1e-11)
    # Numerical support reduction: PCA now corresponds to Hr, not H.
    a <- lot1_space(B=diag(c(1,1e8)),covariance=diag(c(1,1e-16)),metric="both")
    before <- serialize(a,NULL)
    g <- predict(a,X,coordinates="genetic")
    expect_identical(g$axis.system,"genomic.pca.supported")
    expect_equal(g$spectrum$eigenvalues.system,.5,tolerance=1e-12)
    expect_equal(a$genomic.pca$eigenvalues,c(.5,.5),tolerance=1e-12)
    expect_gt(g$diagnostics$support$Cbz.residual.absolute,0)
    expect_identical(serialize(a,NULL),before)
    Z <- rbind(c(sqrt(2),0),c(-sqrt(2),0),c(0,sqrt(2)),c(0,-sqrt(2)),c(0,0))
    training <- Z %*% diag(c(1,1e-8)); colnames(training)<-c("x1","x2")
    supported <- predict(a,training,coordinates="genetic")
    Hr <- training %*% diag(c(1,0)) %*% diag(c(1,1e8))/sqrt(2)
    expect_equal(unname(tcrossprod(supported$scores)),tcrossprod(Hr),tolerance=1e-12)
    expect_equal(supported$spectrum$eigenvalues.system,svd(Hr,nu=0,nv=0)$d[1]^2/4,tolerance=1e-12)
    # Cache-only F4: exact represented matrices, independent trace/determinant oracle.
    alpha <- 2^50; delta <- 2^-52
    Cb <- matrix(c(alpha+1,-alpha,-alpha,alpha+1),2)
    Sigma <- matrix(c(1+delta,1,1,1),2)
    for(order in list(1:2,2:1)) for(signs in list(c(1,1),c(1,-1))) {
        D <- diag(signs)
        f <- new("lfmm2Class",K=1L,lambda=.1,B=matrix(NA),U=matrix(0,5,1),V=matrix(0,3,1))
        labels <- c("x1","x2")
        C <- D%*%Cb[order,order]%*%D; dimnames(C)<-list(labels,labels)
        E <- D%*%Sigma[order,order]%*%D; dimnames(E)<-list(labels,labels)
        attr(f,"gea.metric") <- list(version=1L,Cb=C)
        attr(f,"env.moments") <- list(version=1L,n=5L,d=2L,predictors=labels,
            mean=setNames(c(0,0),labels),covariance=E,denominator="n-1",
            coordinates="fitted_design",source="lfmm2_fit")
        a <- adaptive.space(f,metric="both")
        before <- serialize(a,NULL)
        r <- predict(a,X,coordinates="genetic")
        expect_equal(a$genomic.pca$eigenvalues,c(2,.25),tolerance=1e-12)
        expect_identical(r$diagnostics$support$rank,1L)
        expect_identical(dim(r$scores),c(1L,1L))
        expect_equal(r$spectrum$eigenvalues.system,2,tolerance=1e-11)
        expect_gt(r$diagnostics$support$Cbz.residual.absolute,.1)
        expect_identical(serialize(a,NULL),before)
    }
})

test_that("lot 2 formula, historical, tiny weights and validation paths are explicit", {
    a <- lot1_formula_space()
    # Constructor requires original fit, so make the full metric fixture separately.
    a <- lot1_space(B=diag(c(3,2,1)),mu=a$reference$mean,
        labels=a$predictors,covariance=a$reference$covariance,
        design=a$reference$design,metric="both")
    raw <- data.frame(temp=exp(2),rain=2,water=36)
    ref <- data.frame(temp=exp(1),rain=1,water=25)
    g <- predict(a,raw,type="displacement",reference=ref,coordinates="genetic")
    expect_equal(sum(g$scores^2),sum((diag(c(3,2,1))%*%c(1,3,1))^2)/3,tolerance=1e-11)
    old <- lot1_space(moments=FALSE)
    expect_error(predict(old,lot1_matrix(c(1,2))),"not constructed")
    bad <- lot1_space(metric="genomic.pca"); bad$reference["covariance"] <- list(NULL)
    expect_error(predict(bad,lot1_matrix(c(1,2))),"reference covariance")
    bad <- lot1_space(metric="genomic.pca"); bad$genomic.pca$vectors <- matrix(1,1)
    expect_error(predict(bad,lot1_matrix(c(1,2))),"eigensystem")
    a <- lot1_space(B=diag(c(1,1e-120)),metric="both")
    g <- predict(a,lot1_matrix(c(1,1)),coordinates="genetic")
    expect_identical(dim(g$scores),c(1L,2L))
    expect_gt(abs(g$scores[1,2]),0)
    expect_equal(abs(unname(g$scores[1,2]))/(1e-120/sqrt(2)),1,tolerance=1e-11)
    expect_equal(g$spectrum$rank.system,1L)
    # Tiny covariance is whitened without an intermediate covariance inverse.
    tiny <- lot1_space(B=matrix(1,1),covariance=matrix(1e-240),metric="genomic.pca")
    tiny.g <- predict(tiny,lot1_matrix(1e-120,1),coordinates="genetic")
    expect_equal(unname(tiny.g$scores)/1e-120,matrix(1,1),tolerance=1e-11)
    expect_equal(unname(predict(tiny,lot1_matrix(1e-120,1), coordinates = "environmental")$scores),matrix(1,1),tolerance=1e-11)
    # Exactly orthogonal and nearly orthogonal dyadic PSD supports.
    for(delta in c(0,2^-20)) {
        B <- matrix(c(1,-1+delta),1)
        orthogonal <- lot1_space(B=B,covariance=matrix(1,2,2),metric="genomic.pca")
        h <- lot1_matrix(c(1,1))
        scores <- predict(orthogonal,h,coordinates="genetic")$scores
        if(delta==0) expect_equal(unname(scores),matrix(0,1)) else
            expect_equal(sum(scores^2)/delta^2,1,tolerance=1e-10)
    }
    expect_error(predict(a,lot1_matrix(c(1,1)),offset="all"),"offset.*scores")
    expect_identical(predict(unserialize(serialize(a,NULL)),lot1_matrix(c(1,1)), coordinates = "environmental"),predict(a,lot1_matrix(c(1,1)), coordinates = "environmental"))
})

test_that("lot 2 rotated supported axes satisfy independent reduced eigen equations", {
    R <- cbind(c(1,1,0)/sqrt(2),c(0,0,1))
    Sigma <- matrix(c(2,2,0,2,2,0,0,0,1),3)
    B <- rbind(c(2,1,-1),c(1,-1,3),c(0,2,1))
    a <- lot1_space(B=B,covariance=Sigma,metric="both")
    X <- lot1_matrix(1:6,3)
    t <- predict(a,X, coordinates = "environmental")
    g <- predict(a,X,coordinates="genetic")
    Pi <- tcrossprod(R)
    C <- crossprod(B)/3
    Dr <- diag(c(2,1))
    # Independent 2x2 matrix, computed from coefficients and a known support.
    A <- B %*% R %*% Dr / sqrt(3)
    ref <- eigen(crossprod(A),symmetric=TRUE)
    W <- Dr %*% t(R) %*% t$loadings
    expect_identical(t$axis.system,"genomic.pca.supported")
    expect_equal(t$spectrum$eigenvalues.system,ref$values,tolerance=1e-11)
    expect_equal(unname(crossprod(W)),diag(2),tolerance=1e-11)
    expect_equal(unname(crossprod(A)%*%W),unname(W%*%diag(ref$values)),tolerance=1e-11)
    expect_equal(unname(t$environmental.directions),unname(R%*%Dr%*%W),tolerance=1e-11)
    expect_equal(unname(tcrossprod(g$loadings)),unname(Pi%*%C%*%Pi),tolerance=1e-11)
    h <- X[2,]-X[1,]
    expect_equal(sum((g$scores[2,]-g$scores[1,])^2),sum((B%*%Pi%*%h)^2)/3,tolerance=1e-11)
    expect_equal(t$spectrum$spectral.effective.rank.system,
        sum(ref$values)^2/sum(ref$values^2),tolerance=1e-11)
    expect_identical(t$spectrum$axes.threshold.system,2L)
    # Independent training data spanning this support: PCA of H exactly.
    Z <- rbind(c(sqrt(2),0),c(-sqrt(2),0),c(0,sqrt(2)),c(0,-sqrt(2)),c(0,0))
    training <- Z %*% Dr %*% t(R); colnames(training)<-c("x1","x2","x3")
    train <- predict(a,training,coordinates="genetic")
    H <- training%*%t(B)/sqrt(3)
    direct <- svd(H,nu=2,nv=0)
    expect_equal(train$spectrum$eigenvalues.system,direct$d[1:2]^2/4,tolerance=1e-11)
    expect_equal(unname(tcrossprod(train$scores)),tcrossprod(H),tolerance=1e-11)
    # Sign and permutation changes transform coordinates, preserving scores' metric.
    order <- c(3,1,2); signs <- c(1,-1,1); D <- diag(signs)
    other <- lot1_space(B=B[,order]%*%D,covariance=D%*%Sigma[order,order]%*%D,metric="both")
    new <- X[,order]%*%D; colnames(new)<-c("x1","x2","x3")
    changed <- predict(other,new,coordinates="genetic")
    expect_equal(changed$spectrum$eigenvalues.system,g$spectrum$eigenvalues.system,tolerance=1e-11)
    expect_equal(unname(tcrossprod(changed$scores)),unname(tcrossprod(g$scores)),tolerance=1e-11)
})

test_that("lot 3 offset choices have exact fields and leave scores unchanged", {
    B <- rbind(c(2,1),c(-1,3),c(1,0))
    a <- lot1_space(B=B,covariance=diag(c(1,4)),metric="both")
    X <- lot1_matrix(c(2,4,3,5)); ref <- lot1_matrix(c(1,1))
    rownames(X) <- c("a","b")
    h <- sweep(X,2,c(1,1),"-")
    direct <- rowSums((h%*%t(B))^2)/3
    for (metric in c("gea","genomic.pca")) for(coords in c("environmental","genetic")) {
        base <- predict(a,X,metric=metric,coordinates=coords,type="displacement",reference=ref)
        expect_identical(base$offset,"full")
        expect_identical(names(base$offsets),"full")
        expect_equal(base$offsets$full,direct,tolerance=1e-11)
        for(choice in c("full","support","selected","all")) {
            r <- predict(a,X,metric=metric,coordinates=coords,type="displacement",reference=ref,offset=choice)
            expect_identical(names(r$offsets),if(choice=="all") c("full","support","selected") else choice)
            for (x in r$offsets) expect_equal(x,direct,tolerance=1e-11)
            expect_identical(r$scores,base$scores)
            expect_identical(r$loadings,base$loadings)
            expect_identical(r$axes,base$axes)
            expect_identical(r$spectrum,base$spectrum)
        }
        absolute <- predict(a,X,metric=metric,coordinates=coords)
        expect_null(absolute$offsets)
        expect_identical(absolute$scores,predict(a,X,metric=metric,coordinates=coords,offset="full")$scores)
        for(choice in c("support","selected","all"))
            expect_error(predict(a,X,metric=metric,coordinates=coords,offset=choice),"offset.*scores")
    }
    expect_error(predict(a,X,metric="gea",offset="unknown"),"arg")
    expect_identical(names(predict(a,X)),c("scores","metric","axis.system","coordinates","type","axes","offset",
        "loadings","environmental.directions","spectrum","reference.info","provenance","diagnostics","offsets"))
})

test_that("lot 3 S1 and S2 preserve the signed out-of-support decomposition", {
    a <- lot1_space(B=matrix(c(1,-1),1),covariance=diag(c(1,0)),metric="both")
    ref <- lot1_matrix(c(0,0))
    for(metric in c("gea","genomic.pca")) {
        s1 <- predict(a,lot1_matrix(c(1,1)),metric=metric,type="displacement",reference=ref,offset="all", coordinates = "environmental")
        expect_equal(s1$offsets$full,0,tolerance=1e-13)
        expect_equal(s1$offsets$support,1,tolerance=1e-13)
        expect_equal(s1$diagnostics$decomposition$perp,1,tolerance=1e-13)
        expect_equal(s1$diagnostics$decomposition$cross,-2,tolerance=1e-13)
        expect_equal(s1$offsets$full,s1$offsets$support+s1$diagnostics$decomposition$perp+s1$diagnostics$decomposition$cross,tolerance=1e-13)
        expect_lt(s1$offsets$full-s1$offsets$support,0)
        expect_identical(names(s1$offsets),c("full","support","selected"))
        expect_identical(names(s1$diagnostics$decomposition),c("perp","cross"))
        s2 <- predict(a,lot1_matrix(c(0,1)),metric=metric,type="displacement",reference=ref,offset="all", coordinates = "environmental")
        expect_equal(s2$offsets$full,1,tolerance=1e-13)
        expect_equal(s2$offsets$support,0,tolerance=1e-13)
        expect_equal(s2$diagnostics$decomposition$perp,1,tolerance=1e-13)
        expect_equal(s2$diagnostics$decomposition$cross,0,tolerance=1e-13)
        target <- if(metric=="gea") "full" else "support"
        expect_equal(s1$offsets$selected,s1$offsets[[target]],tolerance=1e-13)
        expect_equal(s2$offsets$selected,s2$offsets[[target]],tolerance=1e-13)
    }
    # GEA-only objects derive support diagnostics without adding a PCA eigensystem.
    gea <- lot1_space(B=matrix(c(1,-1),1),covariance=diag(c(1,0)))
    before <- serialize(gea,NULL)
    r <- predict(gea,lot1_matrix(c(1,1)),metric="gea",type="displacement",reference=ref,offset="support", coordinates = "environmental")
    expect_identical(names(r$offsets),"support")
    expect_equal(r$offsets$support,1,tolerance=1e-13)
    expect_identical(r$diagnostics$support$rank,1L)
    expect_equal(r$diagnostics$support$Cbz.residual.absolute,0,tolerance=1e-13)
    expect_identical(gea$genomic.pca$status,"not_requested")
    expect_identical(serialize(gea,NULL),before)
})

test_that("lot 3 S4 endpoints and displacement have distinct geometric diagnostics", {
    a <- lot1_space(covariance=diag(c(4,0)),mu=c(10,20),metric="both")
    X <- lot1_matrix(c(13,15,25,25)); ref <- lot1_matrix(c(11,25))
    r <- predict(a,X,type="displacement",reference=ref,offset="all", coordinates = "environmental")
    out <- r$diagnostics$outside.support
    expect_identical(unname(out$newdata$outside.support),c(TRUE,TRUE))
    expect_identical(unname(out$reference$outside.support),c(TRUE,TRUE))
    expect_identical(unname(out$displacement$outside.support),c(FALSE,FALSE))
    expect_equal(unname(out$newdata$residual.norm),c(5,5),tolerance=1e-13)
    expect_equal(unname(out$newdata$total.norm),sqrt(c(3,5)^2+25),tolerance=1e-13)
    expected <- a$diagnostics$tolerances$projection*pmax(sqrt(c(3,5)^2+25),2)
    expect_equal(unname(out$newdata$threshold),expected,tolerance=1e-13)
    expect_equal(r$offsets$full,r$offsets$support,tolerance=1e-13)
    expect_equal(r$diagnostics$decomposition$perp,c(0,0),tolerance=1e-13)
    expect_equal(r$diagnostics$decomposition$cross,c(0,0),tolerance=1e-13)
    absolute <- predict(a,X, coordinates = "environmental")$diagnostics$outside.support
    expect_null(absolute$reference)
    expect_null(absolute$displacement)
    expect_identical(absolute$reasons$reference,"not_requested")
    expect_identical(absolute$reasons$displacement,"not_requested")
    expect_match(out$newdata$interpretation,"not a bound")
})

test_that("lot 3 selected offsets stay weighted and obey the available system", {
    B <- diag(c(3,1))
    for(Sigma in list(diag(c(1,4)),diag(c(1,0)),matrix(0,2,2))) {
        a <- lot1_space(B=B,covariance=Sigma,metric="both")
        X <- lot1_matrix(c(2,3)); ref <- lot1_matrix(c(0,0))
        for(metric in c("gea","genomic.pca")) {
            all <- predict(a,X,metric=metric,type="displacement",reference=ref,offset="all", coordinates = "environmental")
            target <- if(all$axis.system=="genomic.pca.supported") all$offsets$support else all$offsets$full
            expect_equal(all$offsets$selected,target,tolerance=1e-12)
            expect_true(all(vapply(all$offsets,function(x) all(x>=0),logical(1))))
            if(length(all$axes)) {
                for(coords in c("environmental","genetic")) {
                    one <- predict(a,X,metric=metric,coordinates=coords,type="displacement",reference=ref,axes=1,offset="all")
                    genetic <- predict(a,X,metric=metric,coordinates="genetic",type="displacement",reference=ref,axes=1,offset="selected")
                    expect_equal(one$offsets$selected,unname(rowSums(genetic$scores^2)),tolerance=1e-12)
                    expect_equal(one$offsets$full,all$offsets$full,tolerance=1e-12)
                    expect_lte(one$offsets$selected,target+1e-12)
                }
                reverse <- predict(a,X,metric=metric,type="displacement",reference=ref,axes=rev(all$axes),offset="all", coordinates = "environmental")
                expect_equal(reverse$offsets,all$offsets,tolerance=1e-12)
            } else {
                expect_identical(dim(all$scores),c(1L,0L))
                expect_equal(all$offsets$support,0)
                expect_equal(all$offsets$selected,0)
                expect_gt(all$offsets$full,0)
            }
        }
    }
})

test_that("lot 3 historical missing diagnostics are explicit NULL values", {
    a <- lot1_space(moments=FALSE)
    X <- lot1_matrix(c(2,3)); ref <- lot1_matrix(c(1,1))
    for(choice in c("full","selected")) {
        r <- predict(a,X,metric="gea",type="displacement",reference=ref,offset=choice, coordinates = "environmental")
        expect_equal(r$offsets[[choice]],4,tolerance=1e-13)
        expect_false(r$diagnostics$support$available)
        expect_identical(r$diagnostics$support$reason,"no_reference")
        expect_null(r$diagnostics$support$Cbz.residual.absolute)
        for(key in c("newdata","reference","displacement")) {
            expect_null(r$diagnostics$outside.support[[key]])
            expect_identical(r$diagnostics$outside.support$reasons[[key]],"no_reference")
        }
        expect_null(r$diagnostics$decomposition)
        expect_identical(r$diagnostics$decomposition.reason,"no_reference")
    }
    for(choice in c("support","all"))
        expect_error(predict(a,X,metric="gea",type="displacement",reference=ref,offset=choice),"reference covariance")
    # An incomplete historical reference may have covariance but no mean.
    a <- lot1_space(); a$reference$available <- FALSE; a$reference["mean"] <- list(NULL)
    r <- predict(a,X,metric="gea",type="displacement",reference=ref,offset="all", coordinates = "environmental")
    expect_null(r$diagnostics$outside.support$newdata)
    expect_null(r$diagnostics$outside.support$reference)
    expect_identical(r$diagnostics$outside.support$reasons$newdata,"missing_mean")
    expect_identical(r$diagnostics$outside.support$reasons$reference,"missing_mean")
    expect_false(r$diagnostics$outside.support$displacement$outside.support)
    expect_equal(r$offsets$full,r$offsets$support,tolerance=1e-13)
})

test_that("lot 3 F4 geometric flag does not certify the genomic approximation", {
    alpha <- 2^50; delta <- 2^-52
    # Separate B realization (subject to its own rounding); the cache below
    # fixes the original represented-input F4 matrices exactly.
    B <- sqrt(3)*rbind(c(1,0),c(0,1),sqrt(alpha)*c(1,-1))
    fit <- new("lfmm2Class",K=1L,lambda=.1,B=matrix(NA),U=matrix(0,5,1),V=matrix(0,3,1))
    labels <- c("x1","x2")
    Cb <- matrix(c(alpha+1,-alpha,-alpha,alpha+1),2,dimnames=list(labels,labels))
    Sigma <- matrix(c(1+delta,1,1,1),2,dimnames=list(labels,labels))
    attr(fit,"gea.metric") <- list(version=1L,Cb=Cb)
    attr(fit,"env.moments") <- list(version=1L,n=5L,d=2L,predictors=labels,
        mean=setNames(c(0,0),labels),covariance=Sigma,denominator="n-1",
        coordinates="fitted_design",source="lfmm2_fit")
    a <- adaptive.space(fit,metric="both")
    expect_equal(a$genomic.pca$eigenvalues,c(2,.25),tolerance=1e-12)
    X <- lot1_matrix(c(1e-8,-1e-8)); ref <- lot1_matrix(c(0,0))
    before <- serialize(a,NULL)
    r <- predict(a,X,type="displacement",reference=ref,offset="all", coordinates = "environmental")
    oracle <- 2e-16 + alpha*4e-16
    expect_equal(r$offsets$full,oracle,tolerance=1e-12)
    expect_equal(r$offsets$full,sum((B%*%c(1e-8,-1e-8))^2)/3,tolerance=1e-12)
    expect_false(r$diagnostics$outside.support$displacement$outside.support)
    expect_gt(r$offsets$full-r$offsets$support,.4)
    expect_equal(r$offsets$selected,r$offsets$support,tolerance=1e-12)
    expect_gt(r$diagnostics$support$Cbz.residual.absolute,.1)
    expect_identical(r$diagnostics$precision$status,"passed_proposed_budget")
    expect_identical(serialize(a,NULL),before)
})

test_that("lot 3 offsets agree with the fixed-B historical quadratic calculation", {
    B <- rbind(c(2,1),c(-1,3),c(1,0))
    fit <- new("lfmm2Class",K=1L,lambda=.1,B=B,U=matrix(0,5,1),V=matrix(0,3,1))
    # Avoid refitting: only this test's historical call gets the exact same B.
    local_mocked_bindings(lfmm2=function(...) fit,.package="LEA")
    X <- lot1_matrix(c(2,3,4,5)); ref <- lot1_matrix(c(0,1,1,2))
    historic <- genetic.offset(input=matrix(0,5,3),env=matrix(1:10,5,2),
        new.env=ref,pred.env=X,K=1,scale=FALSE)
    a <- lot1_space(B=B,metric="both")
    r <- predict(a,X,type="displacement",reference=ref,offset="full", coordinates = "environmental")
    expect_equal(r$offsets$full,unname(historic$offset),tolerance=1e-12)
    expect_equal(unname(historic$offset),rowMeans(((X-ref)%*%t(B))^2),tolerance=1e-12)
    expect_identical(names(historic), c("offset","displacement.second.moment","eigenvalues","mean.offset","trace",
        "proportion","cumulative","rank","spectral.effective.rank","diagnostics","projection"))
    snapshot <- serialize(list(a,X,ref),NULL)
    expect_identical(predict(unserialize(serialize(a,NULL)),X,type="displacement",reference=ref,offset="all", coordinates = "environmental"),
        predict(a,X,type="displacement",reference=ref,offset="all", coordinates = "environmental"))
    expect_identical(serialize(list(a,X,ref),NULL),snapshot)
})

# Lot 03: default-coordinate contracts, prepared for the next validation lot.
test_that("genetic coordinates are the documented prediction default", {
    method <- getS3method("predict", "adaptive.space")
    expect_identical(eval(formals(method)$coordinates), c("genetic", "environmental"))
    a <- lot1_space(metric="both")
    X <- lot1_matrix(c(2,3))
    implicit <- predict(a,X)
    expect_identical(implicit$coordinates,"genetic")
    expect_identical(implicit,predict(a,X,coordinates="genetic"))
    expect_identical(implicit,method(a,X,coordinates="genetic"))
    expect_identical(implicit,predict(a,X,coordinates="g"))
    expect_identical(implicit,predict(a,X,coordinates=NULL))
    expect_identical(implicit,predict(a,X,coordinates=c("genetic","environmental")))
    expect_identical(predict(a,X,coordinates="e"),predict(a,X,coordinates="environmental"))
    expect_identical(predict(a,X,"gea","genetic"),predict(a,X,metric="gea",coordinates="genetic"))
})

test_that("implicit genetic projection preserves complete results across metrics and supports", {
    X <- lot1_matrix(c(3,5,4,7)); rownames(X) <- c("left","right")
    ref <- lot1_matrix(c(1,2))
    # Full, reduced and zero environmental support; no fitted data are recomputed.
    for (Sigma in list(diag(c(4,1)),diag(c(4,0)),matrix(0,2,2))) {
        a <- lot1_space(B=diag(c(6,3)),mu=c(1,-2),covariance=Sigma,metric="both")
        frozen <- serialize(list(a,X,ref),NULL)
        for (metric in c("gea","genomic.pca")) {
            size <- if(metric=="gea") 2L else as.integer(sum(diag(Sigma)>0))
            selections <- list(NULL)
            if(size>0L) selections <- c(selections,list(1L))
            if(size==2L) selections <- c(selections,list(c(2L,1L)))
            for (axes in selections) for (type in c("scores","displacement")) {
                reference <- if(type=="displacement") ref else NULL
                offset <- if(type=="displacement") "all" else "full"
                implicit <- predict(a,X,metric=metric,type=type,reference=reference,axes=axes,offset=offset)
                genetic <- predict(a,X,metric=metric,coordinates="genetic",type=type,reference=reference,axes=axes,offset=offset)
                environmental <- predict(a,X,metric=metric,coordinates="environmental",type=type,reference=reference,axes=axes,offset=offset)
                # No call-dependent metadata are returned: compare the entire list exactly.
                expect_identical(implicit,genetic)
                expect_identical(implicit$coordinates,"genetic")
                expect_identical(environmental$coordinates,"environmental")
                count <- if(is.null(axes)) size else length(axes)
                expect_identical(dim(implicit$scores),c(2L,as.integer(count)))
                expect_identical(dim(implicit$loadings),c(2L,as.integer(count)))
                expect_identical(dimnames(implicit$scores),dimnames(environmental$scores))
                expect_identical(dimnames(implicit$loadings),dimnames(environmental$loadings))
                expect_identical(names(implicit),names(environmental))
                # Scores, loadings and the precision certificate depend on coordinates.
                invariant <- c("metric","axis.system","type","axes","offset",
                    "environmental.directions","spectrum","reference.info","provenance","offsets")
                expect_identical(implicit[invariant],environmental[invariant])
                diagnostics <- c("offsets","support","outside.support","decomposition","decomposition.reason")
                expect_identical(implicit$diagnostics[diagnostics],environmental$diagnostics[diagnostics])
                expect_identical(implicit$diagnostics$precision$status,"passed_proposed_budget")
                expect_identical(implicit$diagnostics$precision$allowed.bound$calibrated,FALSE)
            }
        }
        expect_identical(serialize(list(a,X,ref),NULL),frozen)
    }
})

test_that("explicit environmental coordinates keep their analytical unweighted maps", {
    a <- lot1_space(B=diag(c(6,3)),mu=c(1,-2),covariance=diag(c(4,1)),metric="both")
    X <- lot1_matrix(c(3,5,4,7))
    centered <- sweep(X,2,c(1,-2),"-")
    gea <- predict(a,X,metric="gea",coordinates="environmental")
    pca <- predict(a,X,coordinates="environmental")
    expect_identical(unname(gea$scores),unname(centered))
    expect_identical(unname(gea$loadings),diag(2))
    expect_identical(unname(pca$scores),unname(centered %*% diag(c(.5,1))))
    expect_identical(unname(pca$loadings),diag(c(.5,1)))
    # Null genetic weights separate weighted default scores from environmental axes.
    zero <- lot1_space(B=matrix(0,3,2),metric="both")
    for(metric in c("gea","genomic.pca")) {
        g <- predict(zero,X,metric=metric)
        e <- predict(zero,X,metric=metric,coordinates="environmental")
        expect_identical(g,predict(zero,X,metric=metric,coordinates="genetic"))
        expect_true(all(g$scores==0))
        expect_true(any(e$scores!=0))
    }
})

test_that("default genetic prediction retains formula preparation and paired displacements", {
    a <- lot1_formula_space()
    X <- data.frame(temp=exp(c(2,3)),rain=c(2,4),water=c(36,49))
    ref <- data.frame(temp=exp(c(1,2)),rain=c(1,3),water=c(25,36))
    for(type in c("scores","displacement")) {
        reference <- if(type=="displacement") ref else NULL
        implicit <- predict(a,X,metric="gea",type=type,reference=reference)
        expect_identical(implicit,predict(a,X,metric="gea",coordinates="genetic",type=type,reference=reference))
        expect_identical(dim(implicit$scores),c(2L,3L))
    }
})

test_that("default coordinate selection keeps relevant negative contracts", {
    a <- lot1_space(metric="both"); X <- lot1_matrix(c(2,3))
    expect_error(predict(a,X,coordinates="other"),"arg")
    expect_error(predict(a,X,coordinates=c("environmental","genetic")),"length 1")
    expect_error(predict(a,X,coordinates=character()),"length 1")
    expect_error(predict(a,X,coordinates=1),"character")
    expect_error(predict(a,X,axes=integer()),"axes")
    expect_error(predict(a,X,type="displacement"),"reference is required")
    expect_error(predict(a,X,reference=X),"must be NULL")
    expect_error(predict(a,X,offset="all"),"offset.*scores")
    expect_error(predict(a,X,extra=1),"Nonempty")
    tiny <- lot1_space(B=matrix(1e-150,1))
    expect_error(predict(tiny,lot1_matrix(1e-200,1),metric="gea"),"range")
})
