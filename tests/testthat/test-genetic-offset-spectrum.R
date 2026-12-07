# Autonomous Lot 2 fixtures. Expected spectra never use production factors/maps.
gos_fit <- function(C, B=NULL, cache=TRUE) {
    d<-ncol(C);labels<-paste0("env",seq_len(d));dimnames(C)<-list(labels,labels)
    if(!is.null(B))colnames(B)<-labels
    f<-new("lfmm2Class",K=1L,lambda=.1,U=matrix(0,5,1),
           V=matrix(0,if(is.null(B))d else nrow(B),1),B=if(is.null(B))matrix(NA) else B)
    if(cache)attr(f,"gea.metric")<-list(version=1L,Cb=C)
    f
}
gos_run <- function(C,H,B=NULL,loci=NULL) {
    H<-as.matrix(H);colnames(H)<-paste0("env",seq_len(ncol(H)))
    genetic.offset(gos_fit(C,B),new.env=H*0,pred.env=H,candidate.loci=loci)
}
gos_reference <- function(B,H) {
    m<-nrow(H);d<-ncol(H);L<-nrow(B)
    Mh<-crossprod(H)/m;Cb<-crossprod(B)/L
    eig<-eigen(Mh,symmetric=TRUE)
    S<-eig$vectors%*%diag(sqrt(pmax(eig$values,0)),nrow=d)%*%t(eig$vectors)
    congruence<-eigen(S%*%Cb%*%S,symmetric=TRUE,only.values=TRUE)$values
    genomic<-svd(H%*%t(B)/sqrt(L*m),nu=0,nv=0)$d[seq_len(min(m,d,L))]^2
    list(Mh=Mh,congruence=congruence,genomic=c(genomic,rep(0,d-length(genomic))),
         offsets=rowMeans((H%*%t(B))^2))
}

test_that("displacement second moments are uncentered and use denominator m", {
    H<-matrix(rep(c(1,2),4),ncol=2,byrow=TRUE)
    z<-gos_run(diag(c(4,1)),H)
    expect_equal(unname(z$displacement.second.moment),crossprod(H)/4,tolerance=1e-12)
    expect_equal(unname(z$displacement.second.moment),matrix(c(1,2,2,4),2),tolerance=1e-12)
    expect_equal(unname(z$offset),rep(8,4),tolerance=1e-12)
    expect_equal(z$eigenvalues,c(8,0),tolerance=1e-12)
    expect_equal(z$mean.offset,8,tolerance=1e-12)
    expect_equal(z$trace,8,tolerance=1e-12)
    expect_equal(cov(H),matrix(0,2,2))
    expect_identical(z$rank,1L)
    expect_equal(z$spectral.effective.rank,1,tolerance=1e-12)
    expect_false(any(c("vectors","distance","axes.threshold","threshold","scores")%in%names(z)))
})

test_that("known complete spectra give distinct rank and participation diagnostics", {
    z<-gos_run(diag(c(4,1)),diag(2))
    expect_equal(z$eigenvalues,c(2,.5),tolerance=1e-12)
    expect_equal(z$proportion,c(.8,.2),tolerance=1e-12)
    expect_equal(z$cumulative,c(.8,1),tolerance=1e-12)
    expect_identical(z$rank,2L)
    expect_equal(z$spectral.effective.rank,25/17,tolerance=1e-12)
    expect_equal(z$mean.offset,2.5,tolerance=1e-12)
    expect_equal(z$trace,sum(z$eigenvalues),tolerance=1e-12)
    expect_identical(z$diagnostics$status,"ok")
    expect_lt(z$diagnostics$trace.comparisons$mean.offset$relative.error,1e-12)
})

test_that("two independent constructions agree with full quadratic offsets", {
    B<-rbind(c(2,1),c(-1,3),c(1,0));H<-rbind(c(1,2),c(2,-1),c(-2,3))
    ref<-gos_reference(B,H);z<-gos_run(crossprod(B)/nrow(B),H,B)
    expect_equal(z$eigenvalues,ref$congruence,tolerance=1e-12)
    expect_equal(z$eigenvalues,ref$genomic,tolerance=1e-12)
    expect_equal(unname(z$offset),ref$offsets,tolerance=1e-12)
    expect_equal(z$trace,mean(ref$offsets),tolerance=1e-12)
    expect_equal(z$trace,sum((crossprod(B)/nrow(B))*ref$Mh),tolerance=1e-12)
    expect_equal(unname(z$displacement.second.moment),ref$Mh,tolerance=1e-12)
})

test_that("zero trace and dimension-forced modes preserve the full output length", {
    H<-rbind(c(2,-1,3));z<-gos_run(diag(c(1,4,0)),H)
    expect_length(z$eigenvalues,3)
    expect_equal(z$eigenvalues,c(8,0,0),tolerance=1e-12)
    expect_identical(z$eigenvalues[2:3],c(0,0))
    expect_identical(z$rank,1L)
    expect_equal(z$spectral.effective.rank,1,tolerance=1e-12)
    for(C in list(matrix(0,3,3),diag(3))) {
        z<-gos_run(C,if(any(C!=0))H*0 else H)
        expect_identical(z$eigenvalues,c(0,0,0))
        expect_identical(z$rank,0L)
        expect_identical(z$trace,0)
        expect_identical(z$mean.offset,0)
        expect_true(all(is.na(z$proportion)))
        expect_true(all(is.na(z$cumulative)))
        expect_true(is.na(z$spectral.effective.rank))
        expect_identical(z$diagnostics$status,"zero_trace")
    }
})

test_that("genuine weak positive modes survive descriptive numerical rank", {
    for(weak in c(1e-24,1e-100)) {
        z<-gos_run(diag(c(1,weak)),diag(2))
        expect_length(z$eigenvalues,2)
        expect_equal(z$eigenvalues[2]/(weak/2),1,tolerance=1e-12)
        expect_gt(z$eigenvalues[2],0)
        expect_gt(z$proportion[2],0)
        expect_identical(z$rank,1L)
        expect_equal(z$trace,mean(z$offset),tolerance=1e-12)
    }
    # Weak modes need not align with the predictor coordinates.
    Q<-matrix(c(1,1,-1,1),2)/sqrt(2)
    H<-diag(c(1,1e-12))%*%t(Q)
    z<-gos_run(diag(2),H)
    expect_equal(z$eigenvalues[2]/5e-25,1,tolerance=1e-12)
    expect_identical(z$rank,1L)
})

test_that("range-aware singular-value squaring preserves tiny and large spectra", {
    z<-gos_run(diag(c(1e-240,4e-240)),diag(2))
    expect_equal(z$eigenvalues/1e-240,c(2,.5),tolerance=1e-12)
    expect_equal(z$trace/1e-240,2.5,tolerance=1e-12)
    expect_identical(z$rank,2L)
    expect_equal(z$spectral.effective.rank,25/17,tolerance=1e-12)
    z<-gos_run(diag(c(1e308,1)),rbind(c(1,0),c(1,0)))
    expect_equal(z$eigenvalues/1e308,c(1,0),tolerance=1e-12)
    expect_true(is.finite(z$trace))
    expect_equal(z$trace/1e308,1,tolerance=1e-12)
    # Squaring normalized singular values first badly quantizes this mode.
    z<-gos_run(diag(c(1e200,1e-120)),diag(2))
    expect_equal(z$eigenvalues[1]/5e199,1,tolerance=1e-12)
    expect_equal(z$eigenvalues[2]/5e-121,1,tolerance=1e-12)
    expect_gt(z$proportion[2],0)
    expect_identical(z$rank,1L)
})

test_that("restricted and coefficient-free spectra share the complete metric contract", {
    B<-rbind(c(2,1),c(-1,3),c(1,0));C<-crossprod(B)/3;H<-rbind(c(1,2),c(-2,3))
    for(loci in list(2L,c(1L,3L))) {
        ref<-gos_reference(B[loci,,drop=FALSE],H)
        z<-gos_run(C,H,B,loci)
        expect_equal(z$eigenvalues,ref$genomic,tolerance=1e-12)
        expect_equal(z$trace,mean(ref$offsets),tolerance=1e-12)
        expect_equal(unname(z$offset),ref$offsets,tolerance=1e-12)
    }
    colnames(H)<-c("env1","env2");f<-gos_fit(C,B);before<-serialize(f,NULL)
    z<-genetic.offset(f,new.env=H*0,pred.env=H)
    expect_identical(serialize(f,NULL),before)
    expect_identical(genetic.gap(f,new.env=H*0,pred.env=H),z)
    f@B<-matrix(NA)
    expect_equal(genetic.offset(f,new.env=H*0,pred.env=H),z,tolerance=1e-12)
    expect_identical(unserialize(serialize(z,NULL)),z)
    expect_false("vectors"%in%names(z))
})

test_that("allele reversals and predictor permutations preserve the spectrum", {
    B<-rbind(c(2,1),c(-1,3),c(1,0));H<-rbind(c(1,2),c(-2,3));C<-crossprod(B)/3
    z<-gos_run(C,H,B)
    reversed<-B*c(-1,1,-1)
    other<-gos_run(crossprod(reversed)/3,H,reversed)
    expect_equal(z$eigenvalues,other$eigenvalues,tolerance=1e-12)
    expect_identical(z$offset,other$offset)
    other<-gos_run(C[2:1,2:1],H[,2:1,drop=FALSE],B[,2:1,drop=FALSE])
    expect_equal(z$eigenvalues,other$eigenvalues,tolerance=1e-12)
    expect_equal(z$offset,other$offset,tolerance=1e-12)
})

test_that("m=1, d=1 and d>m retain complete spectra", {
    z<-gos_run(matrix(4),matrix(3))
    expect_equal(z$eigenvalues,36,tolerance=1e-12)
    expect_equal(z$displacement.second.moment,matrix(9,dimnames=list("env1","env1")),tolerance=1e-12)
    expect_equal(z$spectral.effective.rank,1,tolerance=1e-12)
    H<-rbind(c(1,0,2,0),c(0,1,0,2));C<-diag(1:4)
    z<-gos_run(C,H)
    expect_length(z$eigenvalues,4)
    expect_identical(z$eigenvalues[3:4],c(0,0))
    expect_equal(z$eigenvalues,c(9,6.5,0,0),tolerance=1e-12)
    expect_identical(z$rank,2L)
})

test_that("unrepresentable moments and eigenvalues fail explicitly", {
    expect_error(gos_run(matrix(1e-200),matrix(1e200)),"Displacement second moment.*range")
    expect_error(gos_run(matrix(1e200),matrix(1e-200)),"Displacement second moment.*range")
    expect_error(gos_run(matrix(1e308),matrix(2)),"range")
    H<-rbind(c(1,1e-20),c(1,-1e-20))
    expect_error(gos_run(diag(c(1,1e-300)),H),"Displacement eigenvalue squared.*range")
})

test_that("an exactly zero SVD value cannot conceal a positive represented mode", {
    original<-base::svd
    local_mocked_bindings(svd=function(x,...) {
        z<-original(x,...);z$d[2]<-0;z
    },.package="base")
    expect_error(gos_run(diag(c(1,1e-36)),diag(2)),"lost a positive mode")
})

test_that("zero-mode verification uses structural rank without a numerical cutoff", {
    rank<-getFromNamespace(".genetic_offset_exact_rank","LEA")
    expect_identical(rank(matrix(0,3,2)),0L)
    expect_identical(rank(matrix(1,3,2)),1L)
    expect_identical(rank(diag(c(1,2^-100))),2L)
    expect_identical(rank(rbind(c(1,2,0),c(2,4,0))),1L)
})

test_that("genetically amplified weak displacement modes retain the F4 spectrum", {
    alpha<-2^50;C<-matrix(c(alpha+1,-alpha,-alpha,alpha+1),2)
    H<-rbind(c(1,1),c(2^-26,0))
    # Mh=Sigma_F4/2: trace=9/8 and determinant=1/8, up to 2^-53 terms.
    # The two independent dyadic invariants imply eigenvalues 1 and 1/8.
    for(order in list(1:2,2:1))for(signs in list(c(1,1),c(-1,1),c(1,-1),c(-1,-1))) {
        CC<-C[order,order]*outer(signs,signs)
        HH<-sweep(H[,order,drop=FALSE],2,signs,"*")
        z<-gos_run(CC,HH)
        expect_equal(z$eigenvalues,c(1,1/8),tolerance=1e-12)
        expect_equal(z$trace,9/8,tolerance=1e-12)
        expect_equal(z$proportion,c(8/9,1/9),tolerance=1e-12)
        expect_identical(z$rank,2L)
        expect_equal(z$spectral.effective.rank,81/65,tolerance=1e-12)
        expect_equal(z$mean.offset,9/8,tolerance=1e-12)
    }
})

test_that("an exact smallest-subnormal spectrum retains rank and unit contribution", {
    smallest<-.Machine$double.xmin*.Machine$double.eps
    z<-gos_run(matrix(smallest),matrix(1))
    expect_identical(z$offset,smallest)
    expect_identical(z$eigenvalues,smallest)
    expect_identical(z$trace,smallest)
    expect_identical(z$mean.offset,smallest)
    expect_identical(z$proportion,1)
    expect_identical(z$rank,1L)
    expect_identical(z$spectral.effective.rank,1)
    expect_identical(z$diagnostics$svd$below.rank.tolerance,integer())
})
