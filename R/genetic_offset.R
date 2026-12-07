# Complete quadratic offsets, uncentered displacement spectra and factorized
# spectral projections, with S3 presentation and optional calculation metadata.
genetic.offset <- function(input, env = NULL, new.env = NULL, pred.env,
                           K = NULL, scale = FALSE, candidate.loci = NULL) {
    if (!is.logical(scale) || length(scale) != 1L || is.na(scale))
        .adaptive_stop("scale must be one non-missing logical value.")
    if (missing(pred.env) || is.null(pred.env)) .adaptive_stop("pred.env is required.")
    fitted <- is(input, "lfmm2Class")
    if (fitted) {
        if (scale) .adaptive_stop("scale=TRUE is incompatible with a fitted LFMM2 object; supply environments in its fitted predictor coordinates.")
        if (!is.null(K)) {
            .genetic_offset_K(K)
            if (K != input@K) .adaptive_stop("K conflicts with the supplied LFMM2 fit.")
        }
        model <- .genetic_offset_model(input, candidate.loci)
        if (!is.null(env)) {
            env <- .genetic_offset_env(env, "env")
            original <- .adaptive_training_design(env, model$spec, model$labels, model$n, model$d)$X
            if (!is.null(model$moments))
                .adaptive_compare_moments(model$moments, .lfmm2_env_moments(original), model$n, model$d)
        }
        if (is.null(new.env)) {
            if (is.null(env)) .adaptive_stop("Supply explicit current environments in new.env or the original training env; fitting moments do not retain individual environments.")
            new.env <- env
        }
        design <- model[c("d","labels","spec")]
        current <- .genetic_offset_design(new.env, design, "new.env")
        future <- .genetic_offset_design(pred.env, design, "pred.env")
    } else {
        if (inherits(input, "adaptive.space")) .adaptive_stop("adaptive.space objects are not supported inputs; supply genotypes or an lfmm2Class fit.")
        if (is.null(K)) .adaptive_stop("K is required for raw genotype input.")
        .genetic_offset_K(K)
        if (is.null(env)) .adaptive_stop("env is required for raw genotype input.")
        training <- as.matrix(.genetic_offset_env(env, "env"))
        if (nrow(training) < 2L) .adaptive_stop("Fitting env requires at least two rows.")
        Y <- if (is.character(input)) {
            warning("Loading large input files with 'read.lfmm()' may be slow. See 'data.table::fread()' for fast import.")
            read.lfmm(input)
        } else as.matrix(input)
        if (!is.matrix(Y) || !.adaptive_numeric(Y) || !ncol(Y) ||
            any(!is.finite(Y)) || any(Y %in% c(9,-9)))
            .adaptive_stop("Genotype input must be finite numeric data without NA, 9 or -9 missing codes.")
        if (nrow(Y) != nrow(training)) .adaptive_stop("Genotypes and fitting env must have compatible row counts.")
        if (K > min(dim(Y))) .adaptive_stop("K exceeds the available genotype dimensions.")
        .genetic_offset_loci(candidate.loci, ncol(Y))
        design <- list(d=ncol(training),labels=colnames(training),spec=NULL)
        if (is.null(new.env)) new.env <- training
        current <- .genetic_offset_design(new.env, design, "new.env", historical=TRUE)
        future <- .genetic_offset_design(pred.env, design, "pred.env", historical=TRUE)
        if (scale) {
            mu <- colMeans(training); sds <- apply(training,2,stats::sd)
            if (any(!is.finite(sds) | sds<=0)) .adaptive_stop("scale=TRUE requires finite positive fitting standard deviations.")
            standardize <- function(X) {
                result <- t(t(X)-mu) %*% diag(1/sds,nrow=length(sds))
                dimnames(result) <- dimnames(X)
                .adaptive_projection_finite(result,"Standardized environments")
            }
            current <- standardize(current); future <- standardize(future)
            training <- standardize(training)
        }
        fit <- lfmm2(input=Y,env=training,K=K,effect.sizes=!is.null(candidate.loci))
        model <- .genetic_offset_model(fit,candidate.loci)
    }
    if (nrow(current) != nrow(future)) .adaptive_stop("Current and future environments must have compatible row counts; broadcasting is not supported.")
    if (!is.null(rownames(current)) && !is.null(rownames(future)) &&
        !identical(rownames(current),rownames(future)))
        .adaptive_stop("Current and future row names/order disagree; supply paired rows in matching order.")
    H <- .adaptive_projection_finite(future-current,"Environmental displacement")
    numerical <- list(coefficient.metric=list(matrix=model$Cb),diagnostics=list(tolerances=model$tol))
    offsets <- .adaptive_projection_offsets(numerical,H,NULL,NULL,"full")$offsets$full
    result <- c(list(offset=offsets), .genetic_offset_spectrum(H, model$Cb, model$tol, offsets))
    .genetic_offset_result(result,H,if (fitted) input else fit,fitted,scale,candidate.loci)
}

# genetic_gap.R sorts before this file. Bind the strict alias only after the
# implementation exists, without changing DESCRIPTION/Collate or NAMESPACE.
genetic.gap <- genetic.offset
