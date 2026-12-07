#!/usr/bin/env Rscript
# Independent 4B experiments. Run on a disposable source copy, never installed LEA.
# Rscript projection-oracles.R /path/to/source-copy /path/to/results
args<-commandArgs(trailingOnly=TRUE)
if(length(args)!=2L) stop("Need two arguments: package source copy and output directory")
pkg<-normalizePath(args[1],mustWork=TRUE)
if(file.exists(file.path(pkg,".git"))) stop("Use a disposable copy without .git")
if(!file.exists(file.path(pkg,"DESCRIPTION"))) stop("Not a package source copy")
if(!requireNamespace("pkgload",quietly=TRUE)) stop("Development tool pkgload is required; no installation is performed")
out<-args[2];dir.create(out,recursive=TRUE,showWarnings=FALSE)
out<-normalizePath(out,mustWork=TRUE)
if(identical(out,pkg)||startsWith(out,paste0(pkg,.Platform$file.sep))) stop("Results must be outside the package copy")
options(warn=2)
pkgload::load_all(pkg,quiet=TRUE,export_all=FALSE)
ns<-asNamespace("LEA")
if(!identical(normalizePath(getNamespaceInfo(ns,"path")),pkg)) stop("Wrong LEA namespace loaded")
constructor<-getExportedValue("LEA","adaptive.space")
predictor<-get("predict.adaptive.space",ns)
writeLines(c(paste("Source",pkg),paste("R",R.version.string),capture.output(sessionInfo()),
    capture.output(extSoftVersion())),file.path(out,"environment.txt"))
mat<-function(x,d=2L) { x<-matrix(x,ncol=d);colnames(x)<-paste0("x",seq_len(d));x }
make<-function(C,S,n=5L,L=3L) {
    d<-nrow(C); labs<-paste0("x",seq_len(d)); dimnames(C)<-dimnames(S)<-list(labs,labs)
    f<-new("lfmm2Class",K=1L,lambda=.1,B=matrix(NA),U=matrix(0,n,1),V=matrix(0,L,1))
    attr(f,"gea.metric")<-list(version=1L,Cb=C)
    attr(f,"env.moments")<-list(version=1L,n=as.integer(n),d=d,predictors=labs,mean=setNames(rep(0,d),labs),
        covariance=S,denominator="n-1",coordinates="fitted_design",source="lfmm2_fit")
    constructor(f,metric="both")
}
Z<-rbind(c(sqrt(2),0),c(-sqrt(2),0),c(0,sqrt(2)),c(0,-sqrt(2)),c(0,0))
B<-rbind(c(2,1),c(-1,3),c(1,0)); S<-matrix(c(2,.5,.5,1),2)
fixtures<-list(
    list(id="A1_A4",B=B,X=Z%*%S),
    list(id="F2_exact",B=matrix(c(1,-1),1),X=Z%*%matrix(c(1,1,1,1),2)),
    list(id="F2_near",B=matrix(c(1,-1+2^-20),1),X=Z%*%matrix(c(1,1,1,1),2)),
    list(id="S1_S2_S4",B=matrix(c(1,-1),1),X=Z%*%diag(c(1,0)),h=mat(c(1,0,1,1))),
    list(id="F3_units",B=diag(c(1e-6,1e6)),X=Z%*%diag(c(1e6,1e-6))),
    list(id="positive_support_cut",B=diag(c(1,1e8)),X=Z%*%diag(c(1,1e-8))),
    list(id="null_genetic",C=diag(c(1,0)),Sigma=diag(2)),
    list(id="repeated",C=diag(2),Sigma=diag(2)),
    list(id="close",C=diag(c(1,1+1e-15)),Sigma=diag(2)),
    list(id="tiny_positive",C=diag(c(1,1e-240)),Sigma=diag(2)),
    list(id="zero_support",C=diag(2),Sigma=matrix(0,2,2)),
    list(id="one_predictor",C=matrix(4),Sigma=matrix(9)),
    list(id="d_gt_n",C=diag(6),Sigma=diag(c(2,1,0,0,0,0))),
    list(id="F1_crossed",C=diag(c(1e200,0,1e-120)),Sigma=diag(c(0,1e200,1e-120)),metrics="genomic.pca"),
    list(id="reject_weak_deletion",C=diag(c(1,1e-24)),Sigma=diag(2),
        mutation=function(a){a$genomic.pca$eigenvalues[2]<-0;a},metrics="genomic.pca",expected="B1"),
    list(id="reject_range",C=matrix(1e-300),Sigma=matrix(1),h=mat(1e-200,1),
        metrics="genomic.pca",coordinates="genetic",expected="range"))
alpha<-2^50;delta<-2^-52
C<-matrix(c(alpha+1,-alpha,-alpha,alpha+1),2);Sigma<-matrix(c(1+delta,1,1,1),2)
for(ord in list(1:2,2:1)) for(s in list(c(1,1),c(1,-1))) {
    J<-diag(s)
    fixtures[[length(fixtures)+1L]]<-list(id=paste0("F4_",paste(ord,collapse=""),"_",paste(s,collapse="_")),
        C=J%*%C[ord,ord]%*%J,Sigma=J%*%Sigma[ord,ord]%*%J,
        h=mat(as.numeric(c(1e-8,-1e-8)[ord]%*%J)),full.reference=2e-16+alpha*4e-16,
        spectrum.reference=c(2,.25),metrics="genomic.pca")
}
# Untuned holdouts, different dimensions and coefficients from the unit cases.
Z3<-rbind(sqrt(3)*diag(3),-sqrt(3)*diag(3),c(0,0,0))
B3<-rbind(c(2,-1,0),c(1,3,1),c(0,-2,2),c(1,0,-1))
S3<-matrix(c(2,.25,0,.25,1,.125,0,.125,1.5),3)
fixtures[[length(fixtures)+1L]]<-list(id="holdout_3d",partition="holdout_not_for_tuning",B=B3,X=Z3%*%S3)
fixtures[[length(fixtures)+1L]]<-list(id="holdout_3d_singular",partition="holdout_not_for_tuning",
    B=B3,X=Z3%*%diag(c(2,1,0)))
relative<-function(a,b) max(c(0,abs(a-b)))/max(c(1,abs(b)))
rows<-list();mode.rows<-list()
for(f in fixtures) for(metric in if(is.null(f$metrics)) c("gea","genomic.pca") else f$metrics)
for(coordinates in if(is.null(f$coordinates)) c("environmental","genetic") else f$coordinates) {
    row<-list(fixture=f$id,partition=if(is.null(f$partition)) "development" else f$partition,d=NA_integer_,support.rank=NA_integer_,system=NA_character_,
        metric=metric,coordinates=coordinates,target=NA_character_,decision="error",budget.calibrated=FALSE,
        reconstruction=NA_real_,environmental=NA_real_,axes=NA_real_,weak=NA_real_,
        metric.binary.exponent=NA_real_,budget=NA_real_,product.evaluation.bound=NA_real_,inverse.root.norm=NA_real_,
        accumulation.full.error.log2=NA_real_,accumulation.full.relative.bound=NA_real_,
        accumulation.full.relative.log2=NA_real_,support.orthogonality.upper=NA_real_,
        support.projector.distance.upper=NA_real_,environmental.leakage.upper=NA_real_,
        direct.B=NA_real_,quadratic=NA_real_,support.quadratic=NA_real_,selected.quadratic=NA_real_,pca.spectrum=NA_real_,pca.scores=NA_real_,
        analytic.full=NA_real_,analytic.spectrum=NA_real_,oracle.pass=FALSE,expected.error=!is.null(f$expected),
        error="",R=R.version.string,BLAS=as.character(extSoftVersion()["BLAS"]))
    row<-tryCatch({
        C0<-if(is.null(f$C)) crossprod(f$B)/nrow(f$B) else f$C
        E0<-if(is.null(f$Sigma)) cov(f$X) else f$Sigma
        d<-nrow(C0);row$d<-d
        object<-make(C0,E0,if(is.null(f$X)) 5L else nrow(f$X),if(is.null(f$B)) 3L else nrow(f$B))
        if(!is.null(f$mutation)) object<-f$mutation(object)
        h<-if(is.null(f$h)) mat(seq_len(d),d) else f$h
        r<-predictor(object,h,metric=metric,coordinates=coordinates,type="displacement",
            reference=mat(rep(0,d),d),offset="all")
        p<-r$diagnostics$precision
        row$support.rank<-r$diagnostics$support$rank;row$system<-r$axis.system;row$target<-p$target
        row$decision<-p$status;row$budget<-p$allowed.bound$normalized
        row$reconstruction<-p$reconstruction.residual$normalized
        row$environmental<-p$environmental.residual$normalized;row$axes<-p$axis.residual$normalized
        weak<-p$budget.components$reconstruction.and.axes$weak.energy
        row$weak<-weak$normalized
        if(!is.null(weak$per.mode)&&nrow(weak$per.mode)) {
            modes<-weak$per.mode
            modes$fixture<-f$id;modes$metric<-metric;modes$coordinates<-coordinates
            mode.rows[[length(mode.rows)+1L]]<-modes
        }
        accumulation<-p$budget.components$offset.accumulation$full
        if(length(accumulation)) {
            row$accumulation.full.error.log2<-max(vapply(accumulation,function(x)x$error.log2,numeric(1)))
            row$accumulation.full.relative.bound<-max(vapply(accumulation,function(x)if(is.null(x$relative.bound)) NA_real_ else x$relative.bound,numeric(1)))
        }
        if(length(accumulation)) row$accumulation.full.relative.log2<-
            max(vapply(accumulation,function(x)x$relative.log2,numeric(1)))
        sr<-p$budget.components$support.reference
        if(!is.null(sr)) {
            row$support.orthogonality.upper<-sr$delta
            row$support.projector.distance.upper<-sr$projector.distance.upper
        }
        leak<-p$budget.components$reconstruction.and.axes$environmental.outside.support
        if(!is.null(leak)) row$environmental.leakage.upper<-leak$operator.upper.bound
        row$metric.binary.exponent<-p$scale$metric.binary.exponent
        row$product.evaluation.bound<-max(p$budget.components$products$normalized.bound)
        row$inverse.root.norm<-p$scale$inverse.root.norm
        # Independent paths: no private projection/factor intermediates are used.
        row$quadratic<-relative(unname(r$offsets$full),rowSums((h%*%C0)*h))
        env.eigen<-eigen(E0,symmetric=TRUE)
        kept<-env.eigen$values>object$diagnostics$tolerances$support*max(env.eigen$values)
        Pi0<-tcrossprod(env.eigen$vectors[,kept,drop=FALSE])
        u0<-h%*%Pi0
        support0<-rowSums((u0%*%C0)*u0)
        row$support.quadratic<-relative(unname(r$offsets$support),support0)
        row$selected.quadratic<-relative(unname(r$offsets$selected),
            if(r$axis.system=="genomic.pca.supported") support0 else rowSums((h%*%C0)*h))
        if(!is.null(f$B)) row$direct.B<-relative(unname(r$offsets$full),rowSums((h%*%t(f$B))^2)/nrow(f$B))
        if(!is.null(f$X)) {
            X<-scale(f$X,center=TRUE,scale=FALSE);colnames(X)<-paste0("x",seq_len(d))
            H<-X%*%t(f$B)/sqrt(nrow(f$B))
            if(r$axis.system=="genomic.pca.supported") {
                e<-eigen(E0,symmetric=TRUE)
                keep<-e$values>object$diagnostics$tolerances$support*max(e$values)
                Pi<-tcrossprod(e$vectors[,keep,drop=FALSE])
                H<-X%*%Pi%*%t(f$B)/sqrt(nrow(f$B))
            }
            if(metric=="genomic.pca") {
                g<-predictor(object,X,metric=metric,coordinates="genetic")
                eig<-svd(H,nu=0,nv=0)$d^2/(nrow(X)-1)
                k<-length(g$spectrum$eigenvalues.system)
                ref<-head(c(eig,rep(0,k)),k)
                row$pca.spectrum<-relative(g$spectrum$eigenvalues.system,ref)
                row$pca.scores<-relative(tcrossprod(g$scores),tcrossprod(H))
            }
        }
        if(!is.null(f$full.reference)) row$analytic.full<-relative(unname(r$offsets$full),f$full.reference)
        if(!is.null(f$spectrum.reference)) row$analytic.spectrum<-relative(object$genomic.pca$eigenvalues,f$spectrum.reference)
        oracles<-unlist(row[c("direct.B","quadratic","support.quadratic","selected.quadratic","pca.spectrum","pca.scores","analytic.full","analytic.spectrum")])
        row$oracle.pass<-is.null(f$expected)&&all(oracles[!is.na(oracles)]<=1e-10)
        row
    },error=function(e){
        row$error<-conditionMessage(e)
        row$decision<-if(is.null(f$expected)) "unexpected_error" else "expected_rejection"
        row$oracle.pass<-!is.null(f$expected)&&grepl(f$expected,conditionMessage(e))
        row
    })
    rows[[length(rows)+1L]]<-as.data.frame(row,stringsAsFactors=FALSE)
}
results<-do.call(rbind,rows)
write.csv(results,file.path(out,"projection-oracles.csv"),row.names=FALSE,na="")
# Diagnostics explain each normalization; they are not independent oracles.
if(length(mode.rows)) write.csv(do.call(rbind,mode.rows),file.path(out,"weak-mode-diagnostics.csv"),
    row.names=FALSE,na="")
writeLines(c("Budget is proposed; this script does not approve it automatically.",
    "Oracle tolerance 1e-10 is an independent comparison tolerance, not the production budget.",
    "F4 uses exact dyadic analytical matrices; no high precision library used.",
    paste("Trials",nrow(results)),paste("Passed",sum(results$oracle.pass)),
    paste("Unexpected discrepancies",sum(!results$oracle.pass))),file.path(out,"summary.txt"))
if(any(!results$oracle.pass)) quit(status=1)
