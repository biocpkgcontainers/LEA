# Autonomous Lot 3C fixtures; no report/artifact/runtime Python dependency.
gop_internal <- function(n) getFromNamespace(n,"LEA")
gop_fit <- function(C,B=NULL) {
    d<-ncol(C);labels<-paste0("env",seq_len(d));dimnames(C)<-list(labels,labels)
    if(!is.null(B))colnames(B)<-labels
    f<-new("lfmm2Class",K=1L,lambda=.1,U=matrix(0,5,1),
        V=matrix(0,if(is.null(B))d else nrow(B),1),B=if(is.null(B))matrix(NA)else B)
    attr(f,"gea.metric")<-list(version=1L,Cb=C);f
}
gop_run <- function(C,H,B=NULL,loci=NULL) {
    H<-as.matrix(H);colnames(H)<-paste0("env",seq_len(ncol(H)))
    genetic.offset(gop_fit(C,B),new.env=H*0,pred.env=H,candidate.loci=loci)
}
gop_parts <- function(weak=FALSE) {
    F<-if(weak)diag(c(1,1e-12))else diag(c(2,1))
    H<-if(weak)matrix(c(1,1,1,-1),2)/sqrt(2)else diag(2)
    list(H=H,Cb=crossprod(F),F=F,A=H%*%t(F),V=diag(2),T=H%*%t(F),
         values=diag(F)^2/2,offsets=rowSums((H%*%t(F))^2),trace=sum(diag(F)^2)/2,
         tol=gop_internal(".adaptive_tol")(NULL,2),U=H,singular=diag(F))
}

test_that("complete factorized projection has the plain-list schema and identities", {
    B<-rbind(c(2,1),c(-1,3),c(1,0));H<-rbind(c(1,2),c(2,-1),c(-2,3));C<-crossprod(B)/3
    z<-gop_run(C,H,B);p<-z$projection;diag<-z$diagnostics$projection
    expect_identical(class(z),"genetic.offset")
    expect_identical(names(p),c("factor","rotation","coordinates","map"))
    expect_identical(dim(p$factor),c(2L,2L));expect_identical(dim(p$rotation),c(2L,2L))
    expect_identical(dim(p$coordinates),c(3L,2L));expect_identical(dim(p$map),c(2L,2L))
    expect_equal(unname(crossprod(p$factor)),C,tolerance=1e-12)
    expect_equal(unname(tcrossprod(p$rotation)),diag(2),tolerance=1e-12)
    expect_equal(unname(p$coordinates),unname((H%*%t(p$factor))%*%p$rotation),tolerance=1e-12)
    expect_equal(unname(rowSums(p$coordinates^2)),unname(z$offset),tolerance=1e-12)
    expect_equal(unname(crossprod(p$coordinates)/3),diag(z$eigenvalues),tolerance=1e-12)
    G<-H%*%t(B)/sqrt(nrow(B))
    expect_equal(unname(tcrossprod(p$coordinates)),tcrossprod(G),tolerance=1e-12)
    expect_identical(diag$mandatory$status,"passed")
    expect_identical(diag$svd$UD.role,"diagnostic only; no fallback")
    expect_false(any(c("vectors","distance","threshold")%in%names(z)))
})

test_that("zero, singular and unexpressed directions keep complete dimensions", {
    cases<-list(list(C=diag(c(4,1,9)),H=matrix(c(1,0,0),1)),
        list(C=diag(c(4,0,1)),H=diag(3)),list(C=matrix(0,3,3),H=matrix(1,2,3)),
        list(C=diag(c(4,1,9)),H=matrix(0,2,3)))
    for(c in cases){z<-gop_run(c$C,c$H);p<-z$projection;r<-nrow(p$factor)
        expect_identical(dim(p$rotation),c(r,r));expect_identical(dim(p$coordinates),dim(c$H))
        expect_identical(dim(p$map),c(3L,3L))
        expect_equal(unname(crossprod(p$factor)),c$C,tolerance=1e-12)
        expect_equal(unname(tcrossprod(p$map)),c$C,tolerance=1e-12)
        expect_equal(unname(rowSums(p$coordinates^2)),unname(z$offset),tolerance=1e-12)
    }
    z<-gop_run(diag(c(4,1,9)),matrix(c(1,0,0),1))
    expect_identical(dim(z$projection$rotation),c(3L,3L))
    expect_identical(z$eigenvalues[2:3],c(0,0))
    expect_gt(sum(z$projection$map[,2:3]^2),0)
    z<-gop_run(matrix(0,3,3),matrix(1,2,3))
    expect_identical(nrow(z$projection$factor),0L)
    expect_true(all(z$projection$coordinates==0))
})

test_that("one predictor, one displacement, repeated axes and names are stable", {
    z<-gop_run(matrix(4),matrix(3,dimnames=list("row","env1")))
    expect_identical(dim(z$projection$coordinates),c(1L,1L))
    expect_identical(rownames(z$projection$coordinates),"row")
    expect_identical(colnames(z$projection$factor),"env1")
    expect_identical(colnames(z$projection$coordinates),"Axis1")
    expect_identical(colnames(z$projection$map),"Axis1")
    z<-gop_run(diag(3),diag(3))
    expect_equal(unname(tcrossprod(z$projection$coordinates)),diag(3),tolerance=1e-12)
    expect_identical(unserialize(serialize(z,NULL)),z)
})

test_that("generic structural witness qualifies actual null columns without changing spectra", {
    H<-matrix(rep(c(1,2),4),4,2,byrow=TRUE);z<-gop_run(diag(c(4,1)),H)
    expect_equal(z$eigenvalues,c(8,0),tolerance=1e-12)
    if(z$eigenvalues[2]>0 && all(z$projection$coordinates[,2]==0)) {
        expect_identical(z$diagnostics$projection$axis$status[2],"structural.zero")
        expect_identical(z$diagnostics$projection$structural.null[[1]]$rank.bound,1L)
        expect_false(z$diagnostics$projection$structural.null[[1]]$eigenvalue.changed)
    }
    expect_true(all(apply(z$projection$coordinates,2,function(x)all(x==x[1]))))
    q<-1/sqrt(2);V<-matrix(c(q,q,q,-q),2)
    witness<-gop_internal(".genetic_offset_projection_null")(H,diag(c(2,1)),H%*%diag(c(2,1)),V,2)
    expect_true(witness$original.product.null)
    expect_error(gop_internal(".genetic_offset_projection_null")(diag(2),diag(2),diag(2),diag(2),2),"null application")
    # Identified kernel alone cannot qualify position 1 in an ordered spectrum.
    expect_error(gop_internal(".genetic_offset_projection_null")(H,diag(c(2,1)),H%*%diag(c(2,1)),V[,2:1],1),"structural nullity")
})

test_that("relative weak-axis limitations remain visible without removing energy", {
    Q<-matrix(c(1,1,-1,1),2)/sqrt(2)
    cases<-list(diag(c(1,1e-12))%*%t(Q),rbind(c(1,1),c(1,1+2^-40)),
        rbind(c(1,1),c(1,1+2^-52)))
    for(H in cases){z<-gop_run(diag(2),H);p<-z$diagnostics$projection
        expect_identical(p$mandatory$status,"passed")
        expect_true(all(p$axis$energy[z$eigenvalues>0]>0))
        expect_true(all(p$axis$status%in%c("ok","limited")))
        expect_lt(p$offsets$maximum.relative.error,p$mandatory$tolerance)
        expect_lte(p$global.spectrum$normalized.residual,p$mandatory$tolerance)
        expect_true(all(is.finite(p$axis$relative.energy)))
    }
})

test_that("F4 order and sign variants conform independently of the rounded map", {
    alpha<-2^50;C<-matrix(c(alpha+1,-alpha,-alpha,alpha+1),2)
    H<-rbind(c(1,1),c(2^-26,0));K<-matrix(c(2,2^-26,2^-26,1/4+2^-52),2)
    for(order in list(1:2,2:1))for(s in list(c(1,1),c(-1,1),c(1,-1),c(-1,-1))){
        z<-gop_run(C[order,order]*outer(s,s),sweep(H[,order,drop=FALSE],2,s,"*"))
        expect_identical(z$diagnostics$projection$status,"ok")
        expect_equal(z$eigenvalues,c(1,1/8),tolerance=1e-12)
        expect_equal(unname(tcrossprod(z$projection$coordinates)),K,tolerance=1e-12)
        expect_identical(z$diagnostics$projection$map$status,"limited")
        expect_gt(z$diagnostics$projection$map$reapplication.relative,1e-12)
    }
    z<-gop_run(C,-H[2:1,]);expect_equal(unname(tcrossprod(z$projection$coordinates)),K[2:1,2:1],tolerance=1e-12)
})

test_that("aligned weak, crossed and representable extreme scales retain positive coordinates", {
    for(pair in list(c(1,1e-24),c(1,1e-100),c(1e200,1e-120),c(1e-240,4e-240))){
        z<-gop_run(diag(pair),diag(2));p<-z$diagnostics$projection
        expect_true(all(p$axis$energy>0));expect_identical(p$status,"ok")
        expect_equal(p$axis$energy/(sort(pair,decreasing=TRUE)/2),c(1,1),tolerance=1e-12)
    }
    z<-gop_run(matrix(.Machine$double.xmin*.Machine$double.eps),matrix(1))
    expect_identical(z$diagnostics$projection$axis$energy,z$offset)
    z<-gop_run(diag(c(1e308,1)),rbind(c(1,0),c(1,0)))
    expect_equal(z$diagnostics$projection$axis$energy[1]/1e308,1,tolerance=1e-12)
    z<-gop_run(diag(2),rbind(c(0,0),c(1,2)))
    expect_true(all(z$projection$coordinates[1,]==0))
})

test_that("invalid authoritative arrays and incomplete bases are rejected", {
    check<-gop_internal(".genetic_offset_projection_check");x<-gop_parts()
    expect_identical(do.call(check,x)$mandatory$status,"passed")
    for(T in list(x$T*0,x$T%*%(matrix(c(1,1,-1,1),2)/sqrt(2)),rbind(c(sqrt(3),1),c(1,0)))){
        bad<-x;bad$T<-T;expect_error(do.call(check,bad),"projection")
    }
    bad<-x;bad$V<-bad$V[,2:1];expect_error(do.call(check,bad),"evaluation")
    bad<-x;bad$V<-bad$V[,1,drop=FALSE];expect_error(do.call(check,bad),"dimensions")
    bad<-gop_parts(TRUE);bad$T[,2]<-0
    # Both original row energies still agree to ordinary rounding, so that
    # check alone cannot detect this erased genuine positive weak direction.
    expect_equal(rowSums(bad$T^2),bad$offsets,tolerance=1e-15)
    expect_error(do.call(check,bad),"evaluation")
    bad<-x;bad$T[2,]<-0;expect_error(do.call(check,bad),"evaluation")
    bad<-x;bad$T[1,1]<-Inf;expect_error(do.call(check,bad),"invalid")
})

test_that("invalid or unavailable secondary maps do not invalidate authoritative coordinates", {
    x<-gop_parts();map<-gop_internal(".genetic_offset_projection_map")
    z<-map(x$H,x$Cb,x$F,x$V,x$T,x$values,x$trace,x$tol,matrix(0,2,2))
    expect_identical(z$diagnostics$status,"unavailable");expect_null(z$map)
    original<-gop_internal(".adaptive_matmult")
    local_mocked_bindings(.adaptive_matmult=function(A,B,label){
        if(label=="Displacement explicit map")stop("Displacement explicit map: numerical-range error")
        original(A,B,label)},.package="LEA")
    z<-gop_run(diag(c(4,1)),diag(2))
    expect_identical(z$diagnostics$projection$mandatory$status,"passed")
    expect_identical(z$diagnostics$projection$map$status,"unavailable")
    expect_true("map"%in%names(z$projection));expect_null(z$projection$map)
})

test_that("unexpected secondary errors propagate instead of being called range limits", {
    local_mocked_bindings(.adaptive_matmult=function(...)stop("unexpected internal defect"),.package="LEA")
    x<-gop_parts()
    expect_error(gop_internal(".genetic_offset_projection_map")(x$H,x$Cb,x$F,x$V,x$T,x$values,x$trace,x$tol),"unexpected internal defect")
})

test_that("candidate, allele, predictor and displacement invariants preserve geometry", {
    B<-rbind(c(2,1),c(-1,3),c(1,0));C<-crossprod(B)/3;H<-rbind(c(1,2),c(-2,3))
    for(loci in list(NULL,2L,c(3L,1L))){z<-gop_run(C,H,B,loci);bb<-if(is.null(loci))B else B[loci,,drop=FALSE]
        G<-H%*%t(bb)/sqrt(nrow(bb));expect_equal(unname(tcrossprod(z$projection$coordinates)),tcrossprod(G),tolerance=1e-12)
    }
    z<-gop_run(C,H,B);K<-tcrossprod(z$projection$coordinates)
    bb<-B*c(-1,1,-1);expect_equal(tcrossprod(gop_run(crossprod(bb)/3,H,bb)$projection$coordinates),K,tolerance=1e-12)
    for(s in list(c(1,1),c(-1,1),c(1,-1))){q<-sweep(H[,2:1],2,s,"*");cc<-C[2:1,2:1]*outer(s,s)
        expect_equal(tcrossprod(gop_run(cc,q)$projection$coordinates),K,tolerance=1e-12)
    }
    expect_equal(tcrossprod(gop_run(C,-H[2:1,])$projection$coordinates),K[2:1,2:1],tolerance=1e-12)
})

test_that("fitted cache-only inputs are immutable and never implicitly refit", {
    C<-diag(c(4,1));f<-gop_fit(C);H<-diag(2);colnames(H)<-c("env1","env2")
    before<-serialize(f,NULL)
    local_mocked_bindings(lfmm2=function(...)stop("unwanted refit"),.package="LEA")
    z<-genetic.offset(f,new.env=H*0,pred.env=H)
    expect_identical(serialize(f,NULL),before)
    expect_identical(genetic.gap,genetic.offset)
    expect_identical(genetic.gap(f,new.env=H*0,pred.env=H),z)
    expect_identical(names(formals(genetic.offset)),c("input","env","new.env","pred.env","K","scale","candidate.loci"))
})

test_that("tiny nonzero coordinates and missing weak genetic directions cannot pass as zero", {
    check<-gop_internal(".genetic_offset_projection_check")
    tiny<-list(H=matrix(1e-200),Cb=matrix(1),F=matrix(1),A=matrix(1e-200),
        V=matrix(1),T=matrix(1e-200),values=0,offsets=0,trace=0,
        tol=gop_internal(".adaptive_tol")(NULL,1),U=matrix(1),singular=1e-200)
    expect_error(do.call(check,tiny),"range")
    # The observed displacement does not express the lost genetic direction;
    # row energy and the global metric scale alone would not reveal its loss.
    missing<-list(H=matrix(c(1,0),1),Cb=diag(c(1,1e-24)),F=diag(c(1,0)),
        A=matrix(c(1,0),1),V=diag(2),T=matrix(c(1,0),1),values=c(1,0),
        offsets=1,trace=1,tol=gop_internal(".adaptive_tol")(NULL,2),U=matrix(1),singular=1)
    expect_error(do.call(check,missing),"metric")
})
