# Self-contained analytical fixtures; no dependency on another test file.
go_fit <- function(B=rbind(c(2,1),c(-1,3),c(1,0)), cache=TRUE, retained=TRUE,
                   labels=c("x1","x2")) {
    colnames(B)<-labels
    f<-new("lfmm2Class",K=1L,lambda=.1,U=matrix(0,5,1),V=matrix(0,nrow(B),1),
        B=if(retained)B else matrix(NA))
    if(cache)attr(f,"gea.metric")<-list(version=1L,Cb=crossprod(B)/nrow(B))
    f
}
go_env <- function(x) { z<-matrix(x,ncol=2);colnames(z)<-c("x1","x2");z }
go_raw <- function() {
    X<-cbind(x1=seq(-1,1,length.out=12),x2=cos(1:12))
    B<-cbind(seq(-.5,.5,length.out=8),sin(1:8))
    Y<-X%*%t(B)+outer(sin(1:12),cos(1:8))+.1*outer(cos(2*(1:12)),sin(3*(1:8)))
    list(X=X,Y=Y,future=sweep(X,2,c(.2,-.1),"+"))
}

test_that("offset alias is strict and seven argument positions are preserved", {
    expect_identical(genetic.gap,genetic.offset)
    expect_identical(names(formals(genetic.offset)),c("input","env","new.env","pred.env","K","scale","candidate.loci"))
    expect_null(formals(genetic.offset)$env)
    expect_null(formals(genetic.offset)$K)
    a<-go_fit();X<-go_env(c(1,2));Z<-go_env(c(0,0))
    expect_identical(genetic.gap(a,new.env=Z,pred.env=X),genetic.offset(a,new.env=Z,pred.env=X))
    expect_identical(names(genetic.offset(a,new.env=Z,pred.env=X)), c("offset","displacement.second.moment","eigenvalues","mean.offset","trace",
        "proportion","cumulative","rank","spectral.effective.rank","diagnostics","projection"))
})

test_that("fixed-B quadratic oracle, singular metrics and allele reversals are preserved", {
    B<-rbind(c(2,1),c(-1,3),c(1,0));H<-rbind(c(0,0),c(1,2),c(-2,3));colnames(H)<-c("x1","x2")
    Z<-H*0
    for(cache in c(TRUE,FALSE))for(retained in if(cache)c(TRUE,FALSE) else TRUE) {
        f<-go_fit(B,cache,retained);snapshot<-serialize(f,NULL)
        result<-genetic.offset(f,new.env=Z,pred.env=H)
        expect_equal(unname(result$offset),c(0,14,42),tolerance=1e-12)
        expect_equal(unname(result$offset),rowMeans((H%*%t(B))^2),tolerance=1e-12)
        expect_identical(serialize(f,NULL),snapshot)
    }
    reversed<-B*c(-1,1,-1)
    expect_equal(genetic.offset(go_fit(B),new.env=Z,pred.env=H),
                 genetic.offset(go_fit(reversed),new.env=Z,pred.env=H),tolerance=1e-12)
    singular<-rbind(c(1,-1),c(2,-2),c(-1,1))
    ans<-genetic.offset(go_fit(singular),new.env=go_env(c(0,0)),pred.env=go_env(c(1,1)))
    expect_equal(unname(ans$offset),0,tolerance=1e-24)
    expect_equal(genetic.offset(go_fit(B*0),new.env=Z,pred.env=H)$offset,rep(0,3))
})

test_that("explicit locus selection uses only its coefficients and selected denominator", {
    B<-rbind(c(2,1),c(-1,3),c(1,0));H<-rbind(c(1,2),c(-2,3));colnames(H)<-c("x1","x2")
    f<-go_fit(B)
    for(loci in list(2L,c(3L,1L),3:1)) {
        ans<-genetic.offset(f,new.env=H*0,pred.env=H,candidate.loci=loci)
        expect_equal(unname(ans$offset),rowMeans((H%*%t(B[loci,,drop=FALSE]))^2),tolerance=1e-12)
    }
    expect_equal(unname(genetic.offset(f,new.env=H*0,pred.env=H,candidate.loci=2L)$offset),c(25,121),tolerance=1e-12)
    bad<-list(integer(),0L,-1L,4L,1.5,NA_real_,Inf,c(1,1),"1",TRUE,matrix(1))
    for(loci in bad)expect_error(genetic.offset(f,new.env=H*0,pred.env=H,candidate.loci=loci),"candidate.loci")
    expect_error(genetic.offset(go_fit(B,retained=FALSE),new.env=H*0,pred.env=H,candidate.loci=1),"retained.*coefficients")
    # A global cache is not substituted for the restricted metric.
    attr(f,"gea.metric")$Cb<-diag(100,2)
    dimnames(attr(f,"gea.metric")$Cb)<-list(c("x1","x2"),c("x1","x2"))
    expect_equal(unname(genetic.offset(f,new.env=H*0,pred.env=H,candidate.loci=2)$offset),c(25,121),tolerance=1e-12)
})

test_that("fitted calls never estimate LFMM2 and validate K, coordinates and current data", {
    f<-go_fit();X<-go_env(c(1,2));Z<-X*0
    local_mocked_bindings(lfmm2=function(...)stop("unexpected LFMM2 estimation"),.package="LEA")
    expect_equal(genetic.offset(f,new.env=Z,pred.env=X),genetic.offset(f,new.env=Z,pred.env=X,K=1))
    expect_error(genetic.offset(f,new.env=Z,pred.env=X,K=2),"conflicts")
    expect_error(genetic.offset(f,new.env=Z,pred.env=X,K=c(1,2)),"multiple K")
    expect_error(genetic.offset(f,new.env=Z,pred.env=X,scale=TRUE),"fitted predictor coordinates")
    expect_error(genetic.offset(f,pred.env=X),"explicit current")
    expect_error(genetic.offset(f,new.env=Z),"pred.env")
    expect_error(genetic.offset(go_fit(cache=FALSE,retained=FALSE),new.env=Z,pred.env=X),"Neither")
    expect_error(genetic.offset(adaptive.space(f,metric="gea"),new.env=Z,pred.env=X),"adaptive.space")
})

test_that("fitted predictor names, paired rows and finite dimensions are enforced", {
    f<-go_fit();X<-go_env(c(1,2,3,4));Z<-X*0
    a<-genetic.offset(f,new.env=Z,pred.env=X)
    expect_identical(genetic.offset(f,new.env=Z[,2:1,drop=FALSE],pred.env=X[,2:1,drop=FALSE]),a)
    bad<-X;colnames(bad)<-c("x1","other")
    expect_error(genetic.offset(f,new.env=Z,pred.env=bad),"predictor names")
    expect_error(genetic.offset(f,new.env=Z,pred.env=unname(X)),"predictor names")
    expect_error(genetic.offset(f,new.env=Z,pred.env=X[,1,drop=FALSE]),"exactly d")
    expect_error(genetic.offset(f,new.env=Z[1,,drop=FALSE],pred.env=X),"row counts")
    for(value in c(NA,Inf,-Inf)) {bad<-X;bad[1,1]<-value;expect_error(genetic.offset(f,new.env=Z,pred.env=bad),"finite")}
    rownames(X)<-c("a","b");rownames(Z)<-c("b","a")
    expect_error(genetic.offset(f,new.env=Z,pred.env=X),"row names/order")
})

test_that("raw calls preserve single-K estimates, standardization and coefficient retention policy", {
    d<-go_raw();original<-get("lfmm2",asNamespace("LEA"));retained<-logical()
    local_mocked_bindings(lfmm2=function(...) {args<-list(...);retained<<-c(retained,args$effect.sizes);original(...)},.package="LEA")
    for(K in c(1L,2L))for(scaled in c(FALSE,TRUE))for(loci in list(NULL,c(2L,5L,7L))) {
        X<-d$X;future<-d$future
        if(scaled) {mu<-colMeans(X);sd<-apply(X,2,stats::sd);X<-t(t(X)-mu)%*%diag(1/sd);future<-t(t(future)-mu)%*%diag(1/sd)}
        B<-original(d$Y,X,K,effect.sizes=TRUE)@B
        if(!is.null(loci))B<-B[loci,,drop=FALSE]
        expected<-rowMeans(((future-X)%*%t(B))^2)
        ans<-genetic.offset(d$Y,d$X,pred.env=d$future,K=K,scale=scaled,candidate.loci=loci)
        expect_equal(unname(ans$offset),unname(expected),tolerance=1e-12)
        expect_identical(tail(retained,1),!is.null(loci))
    }
    expect_error(genetic.offset(d$Y,d$X,pred.env=d$future),"K is required")
    for(K in list(c(1,2),NA_real_,Inf,0,-1,1.5,"1"))expect_error(genetic.offset(d$Y,d$X,pred.env=d$future,K=K),"K must")
    expect_error(genetic.offset(d$Y,pred.env=d$future,K=1),"env is required")
    expect_error(genetic.offset(d$Y,d$X,pred.env=d$future,K=1,scale=NA),"scale must")
})

test_that("a supplied fitting env is verified, not used for refitting", {
    d<-go_raw();f<-lfmm2(d$Y,d$X,K=1,effect.sizes=FALSE);before<-serialize(f,NULL)
    local_mocked_bindings(lfmm2=function(...)stop("unexpected LFMM2 estimation"),.package="LEA")
    a<-genetic.offset(f,env=d$X,pred.env=d$future)
    expect_identical(a,genetic.offset(f,new.env=d$X,pred.env=d$future))
    expect_identical(a,genetic.offset(f,env=d$X,new.env=d$X,pred.env=d$future))
    wrong<-d$X;wrong[,1]<-wrong[,1]+10
    expect_error(genetic.offset(f,env=wrong,pred.env=d$future),"supplied env")
    expect_identical(serialize(f,NULL),before)
})

test_that("formula endpoints are transformed separately in the frozen design", {
    raw<-data.frame(temp=exp(seq(-1,1,length.out=12)),rain=(1:12)/4)
    X<-cbind(log(raw$temp),raw$rain^2);Y<-X%*%rbind(seq(-.5,.5,length.out=8),sin(1:8))+outer(sin(1:12),cos(1:8))
    f<-lfmm2(Y,raw,1,effect.sizes=TRUE,formula=~log(temp)+I(rain^2))
    future<-raw;future$temp<-future$temp*exp(.2);future$rain<-future$rain+.1
    H<-cbind(log(future$temp)-log(raw$temp),future$rain^2-raw$rain^2)
    expected<-rowMeans((H%*%t(f@B))^2)
    local_mocked_bindings(lfmm2=function(...)stop("unexpected LFMM2 estimation"),.package="LEA")
    expect_equal(unname(genetic.offset(f,new.env=raw,pred.env=future)$offset),unname(expected),tolerance=1e-12)
    expect_equal(unname(genetic.offset(f,env=raw,pred.env=future)$offset),unname(expected),tolerance=1e-12)
    expect_equal(genetic.offset(f,new.env=raw[,2:1],pred.env=future[,2:1]),genetic.offset(f,new.env=raw,pred.env=future))
    future$temp[1]<-0
    expect_error(genetic.offset(f,new.env=raw,pred.env=future),"non-finite")
})

test_that("supported genotype and environment file input remains usable", {
    d<-go_raw();paths<-vapply(c(".lfmm",".env",".env"),function(ext)tempfile(fileext=ext),character(1));on.exit(unlink(paths))
    write.table(d$Y,paths[1],row.names=FALSE,col.names=FALSE)
    write.table(d$X,paths[2],row.names=FALSE,col.names=FALSE)
    write.table(d$future,paths[3],row.names=FALSE,col.names=FALSE)
    expect_warning(ans<-genetic.offset(paths[1],paths[2],pred.env=paths[3],K=1),"Loading large input files")
    expected<-genetic.offset(d$Y,d$X,pred.env=d$future,K=1)
    expect_equal(unname(ans$offset),unname(expected$offset),tolerance=1e-12)
})

test_that("single predictor, single locus, zero displacements and tiny offsets preserve dimensions", {
    B<-matrix(c(2,3,1),ncol=1,dimnames=list(NULL,"x"));f<-go_fit(B,labels="x")
    x<-matrix(2,1,1,dimnames=list(NULL,"x"))
    expect_equal(unname(genetic.offset(f,new.env=x*0,pred.env=x,candidate.loci=2)$offset),36,tolerance=1e-12)
    expect_identical(unname(genetic.offset(f,new.env=x,pred.env=x)$offset),0)
    tiny<-go_fit(diag(c(1e-120,2e-120)));h<-go_env(c(1,2))
    expect_equal(genetic.offset(tiny,new.env=h*0,pred.env=h)$offset/1e-240,8.5,tolerance=1e-12)
    d<-go_raw();raw<-genetic.offset(d$Y,d$X[,1,drop=FALSE],pred.env=d$future[,1,drop=FALSE],K=1,scale=TRUE)
    expect_true(all(is.finite(raw$offset)))
})

test_that("all-locus offsets agree with the full adaptive-space offset without mutation", {
    f<-go_fit();X<-go_env(c(1,2,3,4));Z<-X*0
    a<-adaptive.space(f,metric="gea");before<-serialize(list(f,a),NULL)
    expected<-predict(a,X,metric="gea",coordinates="genetic",reference=Z,type="displacement")$offsets$full
    expect_equal(genetic.offset(f,new.env=Z,pred.env=X)$offset,expected,tolerance=1e-12)
    expect_identical(serialize(list(f,a),NULL),before)
    legacy<-f;attr(legacy,"gea.metric")<-NULL
    expect_equal(genetic.offset(legacy,new.env=Z,pred.env=X)$offset,expected,tolerance=1e-12)
})

test_that("cache validation rejects materially invalid and contradictory metrics", {
    f<-go_fit();X<-go_env(c(1,2));Z<-X*0
    attr(f,"gea.metric")$Cb[1,2]<-100
    expect_error(genetic.offset(f,new.env=Z,pred.env=X),"disagree|asymmetric")
    f<-go_fit(retained=FALSE);attr(f,"gea.metric")$Cb<-diag(c(1,-1));dimnames(attr(f,"gea.metric")$Cb)<-list(c("x1","x2"),c("x1","x2"))
    expect_error(genetic.offset(f,new.env=Z,pred.env=X),"negative")
    attr(f,"gea.metric")$version<-2L
    expect_error(genetic.offset(f,new.env=Z,pred.env=X),"version")
})


test_that("offset_example agrees with direct coefficients and supports a coefficient-free fit", {
    data("offset_example",package="LEA",envir=environment())
    d<-offset_example
    f<-lfmm2(d$geno,d$env,K=2,effect.sizes=TRUE)
    H<-d$env.pred-d$env
    expected<-rowMeans((H%*%t(f@B))^2)
    expect_equal(genetic.offset(d$geno,d$env,pred.env=d$env.pred,K=2)$offset,expected,tolerance=1e-12)
    expect_equal(genetic.offset(f,new.env=d$env,pred.env=d$env.pred)$offset,expected,tolerance=1e-12)
    f@B<-matrix(NA)
    expect_equal(genetic.offset(f,new.env=d$env,pred.env=d$env.pred)$offset,expected,tolerance=1e-12)
    expect_error(genetic.offset(f,new.env=d$env,pred.env=d$env.pred,candidate.loci=1),"retained.*coefficients")
})


test_that("raw-data allele recodings and one-locus fits preserve the quadratic oracle", {
    d<-go_raw();recoded<-d$Y
    recoded[,c(1,3,6)]<-2-recoded[,c(1,3,6)]
    original<-genetic.offset(d$Y,d$X,pred.env=d$future,K=1)
    reversed<-genetic.offset(recoded,d$X,pred.env=d$future,K=1)
    # The old ten fields remain comparable; factor/basis orientation is not
    # an allele-invariant quantity after adding the projection component.
    legacy<-function(z){z$projection<-NULL;z$diagnostics$projection<-NULL;z}
    expect_equal(legacy(reversed),legacy(original),tolerance=1e-12)
    expect_equal(tcrossprod(reversed$projection$coordinates),
                 tcrossprod(original$projection$coordinates),tolerance=1e-12)
    B<-lfmm2(d$Y,d$X,1,effect.sizes=TRUE)@B[2,,drop=FALSE]
    expect_equal(genetic.offset(d$Y,d$X,pred.env=d$future,K=1,candidate.loci=2)$offset,
                 rowMeans(((d$future-d$X)%*%t(B))^2),tolerance=1e-12)
})
