# Presentation only. Validated numerical fields and projection gates are untouched.
.genetic_offset_result <- function(result, H, fit, fitted, scaled, loci) {
    info <- list(version=1L, displacements=nrow(H), predictors=ncol(H),
        loci.used=if (is.null(loci)) nrow(fit@V) else length(loci),
        loci.total=nrow(fit@V), locus.selection=if (is.null(loci)) "all" else "candidate",
        K=fit@K, input.mode=if (fitted) "lfmm2_fit" else "raw_data",
        predictor.names=colnames(H),
        standardization=list(applied.by.call=!fitted && scaled,
            coordinates=if (fitted) "existing_fit_design" else
                if (scaled) "training_mean_sample_sd" else "caller_supplied_design",
            original.fit.preprocessing=if (fitted) NA_character_ else
                if (scaled) "training_mean_sample_sd" else "caller_supplied_design"))
    structure(result, class="genetic.offset", fit.info=info)
}
.genetic_offset_axes99 <- function(x) {
    if (x$trace == 0) return(NA_integer_)
    which(x$cumulative >= .99)[1L]
}
.genetic_offset_digits <- function(digits) {
    if (!is.numeric(digits) || length(digits)!=1L || !is.finite(digits) ||
        digits!=floor(digits) || digits<1 || digits>22)
        stop("digits must be an integer between 1 and 22.",call.=FALSE)
    as.integer(digits)
}
.genetic_offset_format <- function(x, digits) format(x,digits=digits,trim=TRUE)
.genetic_offset_description <- function(x) {
    info <- attr(x,"fit.info",exact=TRUE)
    if (!is.list(info) || !identical(info$version,1L)) info <- NULL
    list(info=info, dimensions=c(displacements=length(x$offset),predictors=length(x$eigenvalues)))
}
.genetic_offset_diagnostic_summary <- function(x) {
    p <- x$diagnostics$projection
    statuses <- p$axis$status
    list(mandatory=if (is.null(p$mandatory$status)) "unavailable" else p$mandatory$status,
        authoritative.status=if (is.null(p$status)) "unavailable" else p$status,
        relative.resolution=if (is.null(statuses)) "unavailable" else
            if (any(statuses=="limited")) "limited" else "ok",
        limited.axes=which(statuses=="limited"),
        structural.zero.axes=which(statuses=="structural.zero"),
        map=list(status=if (is.null(p$map$status)) "unavailable" else p$map$status,
            reason=if (is.null(p$map$reason)) "not recorded" else p$map$reason))
}
.genetic_offset_print_info <- function(info, dimensions, digits, detailed=FALSE) {
    fmt <- function(x) .genetic_offset_format(x,digits)
    for (key in names(dimensions)) {
        n <- dimensions[[key]]
        label <- if (key=="displacements") "Environmental displacement" else "Environmental predictor"
        cat(label,if(n==1) "" else "s",": ",fmt(n),"\n",sep="")
    }
    cat("Loci used: ",if(is.null(info$loci.used)) "unavailable" else fmt(info$loci.used),"\n",sep="")
    if (!detailed) return(invisible(NULL))
    if (!is.null(info$loci.total)) cat("Total fitted loci: ",fmt(info$loci.total),"\n",sep="")
    if (!is.null(info$locus.selection)) cat("Locus selection: ",
        if(info$locus.selection=="all") "all loci" else "candidate subset","\n",sep="")
    if (!is.null(info$K)) cat("K (LFMM2 latent factors): ",fmt(info$K),"\n",sep="")
    if (!is.null(info$input.mode)) cat("Input: ",
        if(info$input.mode=="lfmm2_fit") "existing LFMM2 fit" else "raw data","\n",sep="")
    s <- info$standardization
    if (!is.null(s$coordinates)) cat("Standardization: ",switch(s$coordinates,
        existing_fit_design="not applied by this call; original fit preprocessing unavailable",
        training_mean_sample_sd="training means and sample SDs applied by this call",
        caller_supplied_design="not applied by this call; caller-supplied predictor coordinates"),"\n",sep="")
    if (!is.null(info$predictor.names)) cat("Predictors: ",paste(info$predictor.names,collapse=", "),"\n",sep="")
    invisible(NULL)
}
.genetic_offset_print_axes99 <- function(n) {
    if (is.na(n)) cat("All genomic offsets are zero; the 99% axis count is not applicable.\n")
    else cat(n,if(n==1L) " axis accounts" else " axes account",
        " for at least 99% of mean genomic offset.\n",sep="")
}
.genetic_offset_print_diagnostics <- function(x, detailed=FALSE) {
    if (detailed) cat("Mandatory construction: ",x$mandatory,
        "\nAuthoritative projection: ",x$authoritative.status,
        "\nRelative spectral resolution: ",x$relative.resolution,"\n",sep="")
    if (length(x$limited.axes)) cat("Relative spectral resolution is limited on ",
        if(length(x$limited.axes)==1L) "axis " else "axes ",
        paste(x$limited.axes,collapse=", "),".\n",sep="")
    if (length(x$structural.zero.axes)) cat("Structural-zero qualification: numerical spectral ",
        if(length(x$structural.zero.axes)==1L) "value retained on axis " else "values retained on axes ",
        paste(x$structural.zero.axes,collapse=", ")," despite established structural nullity.\n",sep="")
    if (x$map$status=="limited")
        cat("Explicit map: limited for the observed displacements; use the retained factorized representation.\n")
    else if (x$map$status=="unavailable")
        cat("Explicit map: unavailable; the authoritative factorized projection remains available.\n")
    else if (detailed) cat("Explicit map: available (observed-displacement checks only).\n")
    invisible(NULL)
}

print.genetic.offset <- function(x, digits=max(3L,getOption("digits")-3L), ...) {
    digits <- .genetic_offset_digits(digits)
    desc <- .genetic_offset_description(x)
    cat("Genomic offset\n\n")
    .genetic_offset_print_info(desc$info,desc$dimensions,digits)
    cat("\nMean genomic offset: ",.genetic_offset_format(x$mean.offset,digits),
        "\nNumerical spectral rank: ",x$rank,
        "\nSpectral effective rank: ",.genetic_offset_format(x$spectral.effective.rank,digits),"\n\n",sep="")
    .genetic_offset_print_axes99(.genetic_offset_axes99(x))
    .genetic_offset_print_diagnostics(.genetic_offset_diagnostic_summary(x))
    cat("\nIndividual offsets: $offset\nSpectral coordinates: $projection$coordinates\n")
    invisible(x)
}

summary.genetic.offset <- function(object, ...) {
    desc <- .genetic_offset_description(object)
    # Type-7 convex interpolation on finite NONNEGATIVE offsets avoids the
    # overflowing sums in naive quartile/median implementations. Mean is stored.
    q <- stats::quantile(object$offset,c(0,.25,.5,.75,1),names=FALSE,type=7)
    axis <- colnames(object$projection$coordinates)
    if (is.null(axis)) axis <- paste0("Axis",seq_along(object$eigenvalues))
    structure(list(fit.info=desc$info,dimensions=desc$dimensions,
        offset.summary=c(Minimum=q[1],`First quartile`=q[2],Median=q[3],Mean=object$mean.offset,
            `Third quartile`=q[4],Maximum=q[5]),
        spectrum=data.frame(axis=axis,eigenvalue=object$eigenvalues,
            proportion=object$proportion,cumulative=object$cumulative),
        trace=object$trace,rank=object$rank,spectral.effective.rank=object$spectral.effective.rank,
        axes99=.genetic_offset_axes99(object),diagnostics=.genetic_offset_diagnostic_summary(object)),
        class="summary.genetic.offset")
}

print.summary.genetic.offset <- function(x, digits=max(3L,getOption("digits")-3L), ...) {
    digits <- .genetic_offset_digits(digits)
    fmt <- function(y) .genetic_offset_format(y,digits)
    cat("Genomic offset\n\nCalculation information\n")
    .genetic_offset_print_info(x$fit.info,x$dimensions,digits,detailed=TRUE)
    cat("\nSummary of individual offsets\n")
    print(vapply(x$offset.summary,fmt,character(1)),quote=FALSE)
    cat("\nSpectral decomposition of genomic offset\nContribution to mean genomic offset\n")
    # Format eigenvalues scientifically, independently of column magnitude:
    # small positive values must never look like exact zeros in a scree table.
    table <- data.frame(Axis=x$spectrum$axis,
        Eigenvalue=format(x$spectrum$eigenvalue,digits=digits,scientific=TRUE,trim=TRUE),
        `Contribution (%)`=vapply(100*x$spectrum$proportion,fmt,character(1)),
        `Cumulative (%)`=vapply(100*x$spectrum$cumulative,fmt,character(1)),check.names=FALSE)
    print(table,row.names=FALSE,right=TRUE)
    cat("\nNumerical spectral rank: ",x$rank,
        "\nSpectral effective rank: ",fmt(x$spectral.effective.rank),"\n",sep="")
    .genetic_offset_print_axes99(x$axes99)
    cat("\nNumerical diagnostics\n")
    .genetic_offset_print_diagnostics(x$diagnostics,detailed=TRUE)
    invisible(x)
}
