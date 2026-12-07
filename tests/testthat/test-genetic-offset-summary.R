# Autonomous S3 fixtures. Numerical kernels are tested in the closed earlier lots.
gos3_fit <- function(C=diag(c(4,1)),B=NULL) {
    d<-ncol(C);labels<-paste0("env",seq_len(d));dimnames(C)<-list(labels,labels)
    if(!is.null(B))colnames(B)<-labels
    f<-new("lfmm2Class",K=1L,lambda=.1,U=matrix(0,5,1),
        V=matrix(0,if(is.null(B))7 else nrow(B),1),B=if(is.null(B))matrix(NA)else B)
    attr(f,"gea.metric")<-list(version=1L,Cb=C);f
}
gos3_run <- function(C=diag(c(4,1)),H=diag(ncol(C)),B=NULL,loci=NULL) {
    colnames(H)<-paste0("env",seq_len(ncol(H)))
    genetic.offset(gos3_fit(C,B),new.env=H*0,pred.env=H,candidate.loci=loci)
}
gos3_raw <- function() {
    X<-cbind(env1=seq(-1,1,length.out=12),env2=cos(1:12))
    Y<-X%*%rbind(seq(-.5,.5,length.out=8),sin(1:8))+outer(sin(1:12),cos(1:8))
    list(X=X,Y=Y,future=sweep(X,2,c(.2,-.1),"+"))
}

test_that("result is an S3 list and all registered methods dispatch normally", {
    z<-gos3_run()
    expect_identical(class(z),"genetic.offset");expect_true(is.list(z))
    expect_identical(names(z),c("offset","displacement.second.moment","eigenvalues","mean.offset",
        "trace","proportion","cumulative","rank","spectral.effective.rank","diagnostics","projection"))
    expect_identical(names(z$projection),c("factor","rotation","coordinates","map"))
    expect_identical(z[["offset"]],z$offset);expect_identical(z[[1]],z$offset)
    expect_identical(genetic.gap,genetic.offset)
    f<-gos3_fit();H<-diag(2);colnames(H)<-c("env1","env2")
    expect_identical(genetic.gap(f,new.env=H*0,pred.env=H),genetic.offset(f,new.env=H*0,pred.env=H))
    for(g in c("print","summary"))expect_identical(getS3method(g,"genetic.offset"),getFromNamespace(paste0(g,".genetic.offset"),"LEA"))
    expect_identical(getS3method("print","summary.genetic.offset"),getFromNamespace("print.summary.genetic.offset","LEA"))
    expect_s3_class(summary(z),"summary.genetic.offset")
    expect_identical(unserialize(serialize(z,NULL)),z)
})

test_that("print and summary have invisible returns and never change their inputs", {
    z<-gos3_run();before<-serialize(z,NULL)
    text<-capture.output(p<-withVisible(print(z)))
    expect_false(p$visible);expect_identical(p$value,z)
    s<-summary(z);copy<-serialize(s,NULL)
    capture.output(p<-withVisible(print(s)))
    expect_false(p$visible);expect_identical(p$value,s)
    expect_identical(serialize(z,NULL),before);expect_identical(serialize(s,NULL),copy)
    expect_lt(length(text),20)
    expect_match(paste(text,collapse="\n"),"Genomic offset")
    expect_match(paste(text,collapse="\n"),"Spectral coordinates: \\$projection\\$coordinates")
    expect_false(any(grepl("Factor1|\\[,1\\]|coefficient.factor",text)))
})

test_that("metadata records real locus counts and avoids standardization inference", {
    f<-gos3_fit();H<-diag(2);colnames(H)<-c("env1","env2")
    local_mocked_bindings(lfmm2=function(...)stop("unwanted refit"),.package="LEA")
    z<-genetic.offset(f,new.env=H*0,pred.env=H);info<-attr(z,"fit.info")
    expect_identical(info$version,1L);expect_identical(info$displacements,2L)
    expect_identical(info$predictors,2L);expect_identical(info$loci.used,7L)
    expect_identical(info$loci.total,7L);expect_identical(info$locus.selection,"all")
    expect_identical(info$input.mode,"lfmm2_fit");expect_identical(info$predictor.names,c("env1","env2"))
    expect_false(info$standardization$applied.by.call)
    expect_true(is.na(info$standardization$original.fit.preprocessing))
    expect_output(print(summary(z)),"original fit preprocessing unavailable",fixed=TRUE)
    B<-rbind(c(2,1),c(-1,3),c(1,0));C<-crossprod(B)/3
    z<-gos3_run(C,H,B,c(1,3));info<-attr(z,"fit.info")
    expect_identical(info$loci.used,2L);expect_identical(info$loci.total,3L)
    expect_identical(info$locus.selection,"candidate")
})

test_that("raw calls describe only transformations performed by that call", {
    d<-gos3_raw()
    for(scaled in c(FALSE,TRUE)) {
        z<-genetic.offset(d$Y,d$X,pred.env=d$future,K=1,scale=scaled)
        info<-attr(z,"fit.info")
        expect_identical(info$input.mode,"raw_data")
        expect_identical(info$loci.used,8L);expect_identical(info$displacements,12L)
        expect_equal(info$K,1);expect_identical(info$standardization$applied.by.call,scaled)
        expect_identical(info$standardization$coordinates,if(scaled)"training_mean_sample_sd"else"caller_supplied_design")
    }
})

test_that("missing optional result provenance leaves available dimensions usable", {
    z<-gos3_run();attr(z,"fit.info")<-NULL;s<-summary(z)
    expect_null(s$fit.info)
    expect_identical(s$dimensions,c(displacements=2L,predictors=2L))
    expect_output(print(z),"Loci used: unavailable",fixed=TRUE)
    expect_silent(capture.output(print(summary(z))))
    # Old LFMM2 fits can lack optional attributes: dimensions come from valid slots.
    f<-gos3_fit();attr(f,"fit.info")<-NULL
    H<-diag(2);colnames(H)<-c("env1","env2")
    expect_identical(attr(genetic.offset(f,new.env=H*0,pred.env=H),"fit.info")$loci.used,7L)
})

test_that("summary gives conventional type-7 quantiles and the stored mean", {
    z<-gos3_run(matrix(1),matrix(c(1,2,3,4,5),ncol=1))
    s<-summary(z);q<-stats::quantile(z$offset,c(0,.25,.5,.75,1),names=FALSE,type=7)
    expect_identical(unname(s$offset.summary[c(1,2,3,5,6)]),q)
    expect_identical(unname(s$offset.summary[4]),z$mean.offset)
    # Sentinel confirms the summary uses the stored field without averaging again.
    z$mean.offset<-123;s<-summary(z);expect_identical(unname(s$offset.summary[4]),123)
    expect_identical(names(s$offset.summary),c("Minimum","First quartile","Median","Mean","Third quartile","Maximum"))
    expect_false(any(c("sd","variance","RMS","distance","offset","projection","object")%in%names(s)))
    expect_identical(summary(unserialize(serialize(z,NULL))),s)
})

test_that("the full spectral table is stored and 99 percent is descriptive only", {
    z<-gos3_run();before<-serialize(z,NULL);s<-summary(z)
    expect_identical(s$spectrum$eigenvalue,z$eigenvalues)
    expect_identical(s$spectrum$proportion,z$proportion)
    expect_identical(s$spectrum$cumulative,z$cumulative)
    expect_identical(s$rank,z$rank);expect_identical(s$spectral.effective.rank,z$spectral.effective.rank)
    expect_identical(s$axes99,which(z$cumulative>=.99)[1L])
    expect_identical(serialize(z,NULL),before)
    z$cumulative<-c(.99,1);expect_identical(summary(z)$axes99,1L)
    z$cumulative<-c(.99-.Machine$double.eps,1);expect_identical(summary(z)$axes99,2L)
    expect_identical(dim(z$projection$coordinates),c(2L,2L))
    expect_identical(nrow(summary(z)$spectrum),2L)
    expect_output(print(s),"Contribution (%)",fixed=TRUE)
})

test_that("zero, singular and one-axis results have meaningful dimensions", {
    z<-gos3_run(matrix(0,2,2));s<-summary(z)
    expect_identical(s$rank,0L);expect_true(is.na(s$spectral.effective.rank))
    expect_true(is.na(s$axes99));expect_true(all(is.na(s$spectrum$proportion)))
    expect_output(print(z),"All genomic offsets are zero",fixed=TRUE)
    expect_output(print(s),"99% axis count is not applicable",fixed=TRUE)
    z<-gos3_run(diag(c(4,0)));s<-summary(z)
    expect_identical(s$rank,1L);expect_identical(s$axes99,1L)
    expect_identical(nrow(s$spectrum),2L)
    z<-gos3_run(matrix(4),matrix(3));s<-summary(z)
    expect_identical(nrow(s$spectrum),1L)
    text<-paste(capture.output(print(z)),collapse="\n")
    expect_match(text,"Environmental displacement: 1",fixed=TRUE)
    expect_match(text,"Environmental predictor: 1",fixed=TRUE)
    expect_match(text,"1 axis accounts for at least 99%",fixed=TRUE)
})

test_that("tiny positive eigenvalues remain visibly positive and all axes are shown", {
    z<-gos3_run(diag(c(1,1e-100)));s<-summary(z)
    expect_gt(s$spectrum$eigenvalue[2],0)
    text<-paste(capture.output(print(s,digits=4)),collapse="\n")
    expect_match(text,"e-101",fixed=TRUE)
    expect_match(text,"Axis2",fixed=TRUE)
    expect_identical(nrow(s$spectrum),length(z$eigenvalues))
    # Presentation-only expansion of a valid stored table; no numerical algorithms.
    s$spectrum<-s$spectrum[rep(1:2,10),];s$spectrum$axis<-paste0("Axis",1:20)
    expect_output(print(s),"Axis20",fixed=TRUE)
})

test_that("extreme nonnegative offsets have finite conventional quartiles", {
    z<-gos3_run(matrix(1),matrix(1));largest<-.Machine$double.xmax
    for(x in list(rep(largest,4),c(0,largest),c(largest/2,largest),
        c(0,0,largest,largest),c(1e-300,1e-300,1e308,1e308))) {
        # Valid finite summary inputs at the representation boundary; no refit/SVD.
        z$offset<-x;z$mean.offset<-if(all(x==largest))largest else largest/2
        s<-summary(z)
        expect_true(all(is.finite(s$offset.summary)))
        expect_identical(unname(s$offset.summary[4]),z$mean.offset)
        expect_identical(unname(s$offset.summary[c(1,2,3,5,6)]),
            stats::quantile(x,c(0,.25,.5,.75,1),names=FALSE,type=7))
    }
    # Also exercise accepted public objects at large and subnormal scales.
    for(C in c(1e308,.Machine$double.xmin*.Machine$double.eps)) {
        z<-gos3_run(matrix(C),matrix(1));s<-summary(z)
        expect_true(all(is.finite(s$offset.summary)))
        expect_identical(unname(s$offset.summary[4]),z$mean.offset)
    }
})

test_that("diagnostic presentation separates authority, resolution and the explicit map", {
    ordinary<-gos3_run();expect_silent(capture.output(print(ordinary)))
    expect_output(print(summary(ordinary)),"Mandatory construction: passed",fixed=TRUE)
    Q<-matrix(c(1,1,-1,1),2)/sqrt(2)
    limited<-gos3_run(diag(2),diag(c(1,1e-12))%*%t(Q))
    expect_identical(summary(limited)$diagnostics$mandatory,"passed")
    expect_output(print(limited),"Relative spectral resolution is limited",fixed=TRUE)
    expect_silent(capture.output(print(summary(limited))))
    constant<-gos3_run(diag(c(4,1)),matrix(rep(c(1,2),4),4,2,byrow=TRUE))
    if(length(constant$diagnostics$projection$structural.null)) {
        expect_output(print(constant),"despite established structural nullity",fixed=TRUE)
        expect_identical(summary(constant)$diagnostics$mandatory,"passed")
    }
    alpha<-2^50;C<-matrix(c(alpha+1,-alpha,-alpha,alpha+1),2)
    f4<-gos3_run(C,rbind(c(1,1),c(2^-26,0)))
    expect_identical(summary(f4)$diagnostics$authoritative.status,"ok")
    expect_identical(summary(f4)$diagnostics$map$status,"limited")
    expect_output(print(f4),"use the retained factorized representation",fixed=TRUE)
    # Inject only an existing diagnostic outcome for presentation coverage.
    z<-ordinary;z$projection["map"]<-list(NULL)
    z$diagnostics$projection$map<-list(status="unavailable",reason="numerical range")
    expect_output(print(z),"authoritative factorized projection remains available",fixed=TRUE)
    expect_identical(summary(z)$diagnostics$map$status,"unavailable")
})

test_that("presentation never invokes numerical construction or LFMM2", {
    z<-gos3_run();s<-summary(z)
    no<-function(...)stop("unexpected numerical construction")
    local_mocked_bindings(lfmm2=no,.adaptive_factor=no,.genetic_offset_spectrum=no,
        .genetic_offset_projection=no,.package="LEA")
    local_mocked_bindings(svd=no,eigen=no,.package="base")
    expect_silent(capture.output(print(z)))
    expect_s3_class(summary(z),"summary.genetic.offset")
    expect_silent(capture.output(print(s)))
})

test_that("digits handling is explicit without relying on console width", {
    z<-gos3_run();s<-summary(z)
    for(n in c(1L,4L,12L,22L)) {
        expect_silent(capture.output(print(z,digits=n)))
        expect_silent(capture.output(print(s,digits=n)))
    }
    for(n in list(0,23,NA_real_,Inf,1.5,c(2,3),"4")) {
        expect_error(print(z,digits=n),"digits")
        expect_error(print(s,digits=n),"digits")
    }
})
