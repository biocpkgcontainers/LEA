# Autonomous B1/4A fixtures; never rely on another test file's helpers.
b1_fixture <- function(Cb=diag(c(4,1)), Sigma=diag(c(1,9)), metric="both", B=NULL,
                       design=NULL, mean=NULL) {
    d<-ncol(Cb); labels<-if(is.null(design)) paste0("x",seq_len(d)) else design$predictors
    dimnames(Cb)<-dimnames(Sigma)<-list(labels,labels)
    f<-new("lfmm2Class",K=1L,lambda=.1,B=matrix(NA),U=matrix(0,5,1),V=matrix(0,3,1))
    attr(f,"gea.metric")<-list(version=1L,Cb=Cb)
    if(is.null(mean)) mean<-rep(0,d)
    attr(f,"env.moments")<-list(version=1L,n=5L,d=d,predictors=labels,
        mean=setNames(mean,labels),covariance=Sigma,denominator="n-1",
        coordinates="fitted_design",source="lfmm2_fit")
    attr(f,"env.spec")<-design
    adaptive.space(f,metric=metric)
}
b1_data <- function(x,d=2L) { X<-matrix(x,ncol=d);colnames(X)<-paste0("x",seq_len(d));X }

test_that("B1/4A reports separate controls and a fixed proposed budget", {
    a<-b1_fixture()
    for(metric in c("gea","genomic.pca")) for(coordinates in c("environmental","genetic")) {
        r<-predict(a,b1_data(c(2,3)),metric=metric,coordinates=coordinates)
        p<-r$diagnostics$precision
        expect_identical(p$status,"passed_proposed_budget")
        expect_false(p$allowed.bound$calibrated)
        expect_match(p$reason,"conditional.*not calibrated for production")
        expect_identical(p$target,"Cb")
        expect_lte(p$reconstruction.residual$normalized,p$allowed.bound$normalized)
        expect_lte(p$environmental.residual$normalized,p$allowed.bound$normalized)
        expect_lte(p$axis.residual$normalized,p$allowed.bound$normalized)
        expect_true(all(c("coefficient.factor","covariance.psd","products","inverse.roots",
            "restitution","reconstruction.and.axes")%in%names(p$budget.components)))
    }
    single<-predict(a,b1_data(c(2,3)),axes=2, coordinates = "environmental")$diagnostics$precision
    expect_identical(single$allowed.bound,p$allowed.bound)
})

test_that("B1 rejects a wrong unweighted null axis despite exact genetic reconstruction", {
    a<-b1_fixture(Cb=diag(c(1,0)),Sigma=diag(2))
    ns<-asNamespace("LEA")
    support<-get(".adaptive_projection_support",ns)(a)
    map<-get(".adaptive_projection_pca",ns)(a,support)
    map$environmental[,2]<-2*map$environmental[,2]
    D<-b1_data(c(1,1))
    result<-get(".adaptive_projection_pca_scores",ns)(map,D,1:2,"environmental")
    error<-tryCatch(get(".adaptive_b1_certificate",ns)(a,map,support,result,1:2,
        "environmental","genomic.pca",D,list(offsets=NULL)),error=identity)
    expect_s3_class(error,"adaptive.b1.error")
    expect_match(conditionMessage(error),"residual=.*scale=.*budget=.*axes=")
    expect_lte(error$checks$reconstruction$normalized,error$budget)
    expect_gt(error$checks$environmental$normalized,error$budget)
})

test_that("B1 A1-A4 comparisons use direct B, quadratic forms and independent SVD", {
    B<-rbind(c(2,1),c(-1,3),c(1,0)); C<-crossprod(B)/3
    S<-matrix(c(2,.5,.5,1),2)
    Z<-rbind(c(sqrt(2),0),c(-sqrt(2),0),c(0,sqrt(2)),c(0,-sqrt(2)),c(0,0))
    X<-Z%*%S; colnames(X)<-c("x1","x2")
    a<-b1_fixture(C,S%*%S)
    g<-predict(a,X,coordinates="genetic")
    H<-X%*%t(B)/sqrt(3); oracle<-svd(H,nu=2,nv=0)
    for(j in 1:2) expect_equal(abs(g$scores[,j]),abs(oracle$u[,j]*oracle$d[j]),tolerance=1e-11)
    for(metric in c("gea","genomic.pca")) {
        r<-predict(a,X,metric=metric,type="displacement",reference=b1_data(c(0,0)),offset="all", coordinates = "environmental")
        expect_equal(unname(r$offsets$full),unname(rowSums((X%*%t(B))^2)/3),tolerance=1e-11)
        expect_equal(unname(r$offsets$full),unname(rowSums((X%*%C)*X)),tolerance=1e-11)
        expect_equal(r$offsets$selected,r$offsets$full,tolerance=1e-11)
    }
    # Analytic operator-norm inequality, independently formed matrices.
    M<-g$loadings; E<-tcrossprod(M)-C
    h<-c(.7,-.4)
    error<-abs(sum((t(M)%*%h)^2)-sum(h*(C%*%h)))
    bound<-max(abs(eigen(E,symmetric=TRUE,only.values=TRUE)$values))*sum(h^2)
    expect_lte(error,bound+1e-14)
})

test_that("B1 F1-F3 preserve representable modes and fail explicit range errors", {
    for(small in c(1e-240,2^-800)) {
        a<-b1_fixture(Cb=diag(c(1,small)),Sigma=diag(2))
        r<-predict(a,b1_data(c(1,1)),coordinates="genetic")
        expect_gt(abs(r$scores[1,2]),0)
        expect_lte(r$diagnostics$precision$budget.components$reconstruction.and.axes$coordinate.energy$normalized,
            r$diagnostics$precision$allowed.bound$normalized)
    }
    # F1: complete positive Cbz remains 1e-240; numerical support differs.
    a<-b1_fixture(Cb=diag(c(1e200,0,1e-120)),Sigma=diag(c(0,1e200,1e-120)))
    expect_equal(a$genomic.pca$eigenvalues[1]/1e-240,1,tolerance=1e-11)
    r<-predict(a,b1_data(c(1,1,1),3),coordinates="genetic")
    expect_identical(r$axis.system,"genomic.pca.supported")
    expect_equal(unname(r$scores),matrix(0,1,1))
    for(delta in c(0,2^-20)) {
        B<-matrix(c(1,-1+delta),1)
        a<-b1_fixture(Cb=crossprod(B),Sigma=matrix(1,2,2))
        r<-predict(a,b1_data(c(1,1)),type="displacement",reference=b1_data(c(0,0)),offset="all", coordinates = "environmental")
        expect_equal(r$offsets$selected,r$offsets$support,tolerance=1e-11)
    }
    # F3: heterogeneous units, huge fixed means, paired differences.
    a<-b1_fixture(Cb=diag(c(1e-12,1e12)),Sigma=diag(c(1e12,1e-12)),mean=c(1e10,1e-4))
    X<-b1_data(c(1e10+1,1e-4+1e-6)); ref<-b1_data(c(1e10,1e-4))
    h<-as.numeric(X-ref)
    r<-predict(a,X,type="displacement",reference=ref,offset="all", coordinates = "environmental")
    expect_equal(r$offsets$full,sum(h^2*c(1e-12,1e12)),tolerance=1e-11)
    tiny<-b1_fixture(Cb=matrix(1e-300),Sigma=matrix(1))
    expect_error(predict(tiny,b1_data(1e-200,1),coordinates="genetic"),"range")
})

test_that("B1 F4 and S1-S4 distinguish complete and supported targets", {
    alpha<-2^50; delta<-2^-52
    C<-matrix(c(alpha+1,-alpha,-alpha,alpha+1),2)
    Sigma<-matrix(c(1+delta,1,1,1),2)
    for(order in list(1:2,2:1)) for(signs in list(c(1,1),c(1,-1))) {
        J<-diag(signs); a<-b1_fixture(J%*%C[order,order]%*%J,J%*%Sigma[order,order]%*%J)
        X<-b1_data(as.numeric(c(1e-8,-1e-8)[order]%*%J))
        before<-serialize(a,NULL)
        r<-predict(a,X,type="displacement",reference=b1_data(c(0,0)),offset="all", coordinates = "environmental")
        expect_identical(r$diagnostics$precision$target,"Pi Cb Pi")
        expect_equal(a$genomic.pca$eigenvalues,c(2,.25),tolerance=1e-12)
        expect_equal(r$offsets$full,2e-16+alpha*4e-16,tolerance=1e-11)
        expect_false(r$diagnostics$outside.support$displacement$outside.support)
        expect_identical(serialize(a,NULL),before)
    }
    a<-b1_fixture(matrix(c(1,-1,-1,1),2),diag(c(1,0)))
    for(h in list(c(1,1),c(0,1))) {
        r<-predict(a,b1_data(h),type="displacement",reference=b1_data(c(0,0)),offset="all", coordinates = "environmental")
        expect_equal(r$offsets$full,r$offsets$support+r$diagnostics$decomposition$perp+
            r$diagnostics$decomposition$cross,tolerance=1e-12)
    }
    s4<-predict(a,b1_data(c(2,10)),type="displacement",reference=b1_data(c(1,10)),offset="all", coordinates = "environmental")
    expect_true(s4$diagnostics$outside.support$newdata$outside.support)
    expect_false(s4$diagnostics$outside.support$displacement$outside.support)
})

test_that("B1 dimensions, repeated axes, formulas and historical objects are covered", {
    for(C in list(matrix(0,2,2),diag(2),diag(c(1,1+1e-15)))) {
        a<-b1_fixture(C,diag(2))
        for(coords in c("environmental","genetic")) {
            r<-predict(a,b1_data(c(1,2)),coordinates=coords,axes=c(2,1))
            expect_identical(dim(r$scores),c(1L,2L))
            expect_identical(r$diagnostics$precision$status,"passed_proposed_budget")
        }
    }
    # An independent rotation in a repeated eigenspace must be accepted.
    a<-b1_fixture(Cb=diag(2),Sigma=diag(2))
    angle<-.37
    a$genomic.pca$vectors[,]<-matrix(c(cos(angle),sin(angle),-sin(angle),cos(angle)),2)
    rotated<-predict(a,b1_data(c(1,2)), coordinates = "environmental")
    expect_identical(rotated$diagnostics$precision$status,"passed_proposed_budget")
    expect_length(rotated$diagnostics$precision$axis.groups,1L)
    for(d in c(1L,6L)) {
        a<-b1_fixture(diag(d),diag(c(1,rep(0,d-1))))
        r<-predict(a,b1_data(seq_len(d),d))
        expect_identical(dim(r$scores),c(1L,1L))
        a<-b1_fixture(diag(d),matrix(0,d,d))
        r<-predict(a,b1_data(seq_len(d),d))
        expect_identical(dim(r$scores),c(1L,0L))
        expect_equal(r$diagnostics$precision$reconstruction.residual$normalized,0)
    }
    design<-list(version=1L,formula="~ log(x) + I(y^2)",mode="formula",
        predictors=c("log(x)","I(y^2)"),n=5L,d=2L)
    a<-b1_fixture(design=design)
    before<-serialize(a,NULL)
    r<-predict(a,data.frame(x=exp(2),y=3),type="displacement",
        reference=data.frame(x=exp(1),y=2),offset="full", coordinates = "environmental")
    expect_equal(unname(r$offsets$full),4+25,tolerance=1e-11)
    expect_identical(serialize(a,NULL),before)
    a<-b1_fixture(metric="gea");a$reference$available<-FALSE
    a$reference["mean"]<-list(NULL);a$reference["covariance"]<-list(NULL)
    r<-predict(a,b1_data(c(1,2)),metric="gea",type="displacement",reference=b1_data(c(0,0)), coordinates = "environmental")
    expect_identical(r, predict(unserialize(serialize(a,NULL)),b1_data(c(1,2)),metric="gea",
        type="displacement",reference=b1_data(c(0,0)), coordinates = "environmental"))
})

test_that("B1 deliberately unresolved weak modes and axes fail without budget tuning", {
    a<-b1_fixture(Cb=diag(c(1,1e-24)),Sigma=diag(2))
    # A global residual could hide this deletion. Coordinate energy must not.
    a$genomic.pca$eigenvalues[2]<-0
    expect_error(predict(a,b1_data(c(1,1)), coordinates = "environmental"),"B1.*coordinate.energy|B1.*weak.energy")
    a<-b1_fixture();a$genomic.pca$vectors[,1]<-2*a$genomic.pca$vectors[,1]
    expect_error(predict(a,b1_data(c(1,1)), coordinates = "environmental"),"B1.*residual=.*scale=.*budget=.*axes=")
})

test_that("F2 correction verifies structural kernels without changing positive spectra", {
    B<-matrix(c(1,-1+2^-20),1);C<-crossprod(B)
    for(order in list(1:2,2:1)) for(signs in list(c(1,1),c(-1,1))) {
        J<-diag(signs);K<-J%*%C[order,order]%*%J
        Sigma<-J%*%matrix(2,2,2)[order,order]%*%J
        a<-b1_fixture(K,Sigma);before<-serialize(a,NULL)
        for(coords in c("environmental","genetic")) {
            r<-predict(a,b1_data(c(1,2)),metric="gea",coordinates=coords,
                type="displacement",reference=b1_data(c(0,0)),offset="all")
            w<-r$diagnostics$precision$budget.components$reconstruction.and.axes$weak.energy
            expect_true(w$structural.witness$exact.gram.identity)
            expect_true(any(grepl("verified_structural_kernel",w$per.mode$normalization)))
            expect_lte(w$normalized,r$diagnostics$precision$allowed.bound$normalized)
            expect_true(all(w$per.mode$denominator>0))
            expect_identical(r$diagnostics$precision$allowed.bound$calibrated,FALSE)
        }
        expect_identical(serialize(a,NULL),before)
    }
    # Probe the exact dyadic kernel, an adjacent floating direction, and a
    # direction outside the rounding neighbourhood, independently of eigen().
    a<-b1_fixture(C,diag(2));ns<-asNamespace("LEA")
    M<-get(".adaptive_projection_gea",ns)(a$gea,b1_data(c(0,0)),1:2,"genetic")$loadings
    el<-get(".adaptive_el",ns);em<-function(A,B)get(".adaptive_em",ns)(A,B,"test")
    h<-c(1-2^-20,1);probes<-cbind(h,h+c(2^-53,0),h+c(2^-10,0))
    w<-get(".adaptive_b1_weak_energy",ns)(em(el(M),el(t(M))),el(C),probes,B,32)
    expect_equal(w$per.mode$target.energy[1],0)
    expect_match(w$per.mode$normalization[1],"structural_kernel")
    expect_match(w$per.mode$normalization[2],"structural_kernel")
    expect_identical(w$per.mode$normalization[3],"relative_positive")
    expect_gt(a$gea$eigenvalues[2],0) # parasite is retained, never truncated
    expect_equal(a$gea$eigenvalues[2],2^-82,tolerance=1e-14)
})

test_that("F2 correction never relaxes genuine weak positive directions", {
    b<-2^-50;small<-2^-80
    for(C in list(diag(c(1,1e-24)),matrix(c(1,b,b,b*b+small),2))) {
        a<-b1_fixture(C,diag(2))
        r<-predict(a,b1_data(c(1,1)),metric="gea", coordinates = "environmental")
        w<-r$diagnostics$precision$budget.components$reconstruction.and.axes$weak.energy
        expect_false(w$structural.witness$exact.gram.identity)
        expect_true(all(w$per.mode$normalization=="relative_positive"))
        a$gea$eigenvalues[2]<-0
        expect_error(predict(a,b1_data(c(1,1)),metric="gea", coordinates = "environmental"),"coordinate.energy|weak.energy")
    }
})

test_that("F1 accumulation correctly rounds exact products and exposes tail bounds", {
    sumprod<-get(".adaptive_projection_sum_products",asNamespace("LEA"))
    samples<-list(
        list(x=c(1,2,3),y=c(1,2,3),answer=14),
        list(x=c(1,2^-27,2^-27),y=c(1,2^-27,2^-27),answer=1),
        list(x=c(1,2^-27,2^-27,2^-500),y=c(1,2^-27,2^-27,2^-500),answer=1+2^-52),
        list(x=c(1+2^-52,2^-27),y=c(1,2^-26),answer=1+2*2^-52),
        list(x=c(1e200,1e200,3e-60),y=c(1e200,-1e200,3e-60),answer=(3e-60)^2),
        list(x=2^-537,y=2^-537,answer=2^-1074),
        list(x=c(2^-536,2^-800),y=c(2^-536,2^-800),answer=2^-1072))
    for(s in samples) {
        r<-sumprod(s$x,s$y,"test")
        expect_identical(r$value,s$answer)
        expect_lte(r$relative.bound,4*.Machine$double.eps)
        expect_match(r$method,"exact base")
    }
    r<-sumprod(c(2^-536,2^-800),c(2^-536,2^-800),"tail")
    expect_null(r$error.bound)
    expect_true(is.finite(r$error.log2))
    expect_lt(r$error.log2,-1074)
    expect_error(sumprod(2^-538,2^-538,"underflow"),"range")
    expect_error(sumprod(2^512,2^512,"overflow"),"range")
    # A finite subnormal rounding can still be too coarse for the announced
    # relative accuracy (min-subnormal plus one quarter of that quantum).
    expect_error(sumprod(c(2^-537,2^-538),c(2^-537,2^-538),"coarse"),"precision")
    expect_identical(sumprod(c(1,-1),c(1,1),"zero")$value,0)
})

test_that("F1 crossed-scale full, support and decomposition survive permutations", {
    C<-diag(c(1e200,0,1e-120));Sigma<-diag(c(0,1e200,1e-120))
    for(order in list(1:3,c(3,1,2))) for(signs in list(c(1,1,1),c(-1,1,-1))) {
        J<-diag(signs);a<-b1_fixture(J%*%C[order,order]%*%J,J%*%Sigma[order,order]%*%J)
        h<-as.numeric(c(1,2,3)[order]%*%J)
        before<-serialize(a,NULL)
        for(coords in c("environmental","genetic")) {
            r<-predict(a,b1_data(h,3),coordinates=coords,type="displacement",
                reference=b1_data(rep(0,3),3),offset="all")
            expect_identical(unname(r$offsets$full),C[1,1])
            expect_equal(r$offsets$support,0)
            expect_equal(r$offsets$selected,0)
            expect_equal(r$diagnostics$decomposition$perp,r$offsets$full)
            expect_equal(r$diagnostics$decomposition$cross,0)
            bounds<-r$diagnostics$precision$budget.components$offset.accumulation$full[[1]]
            expect_true(is.finite(bounds$error.log2))
            expect_lte(bounds$relative.bound,4*.Machine$double.eps)
        }
        expect_identical(serialize(a,NULL),before)
    }
    a<-b1_fixture(C,Sigma)
    for(h in list(c(1,0,0),c(0,0,3))) {
        r<-predict(a,b1_data(h,3),type="displacement",reference=b1_data(rep(0,3),3),offset="all", coordinates = "environmental")
        expected<-if(h[1]!=0) C[1,1] else 9*C[3,3]
        expect_equal(unname(r$offsets$full)/expected,1,tolerance=1e-14)
        expect_gt(r$offsets$full,0)
    }
})

# B1-C: independent counterexamples to the certificate, not new estimators.
test_that("B1-C encloses support Grams and rejects environmental leakage on null axes", {
    ns<-asNamespace("LEA"); ref<-get(".adaptive_b1_support_reference",ns)
    R<-matrix(c(.6,.8),2,1)
    g<-ref(R,diag(2))
    expect_gt(g$delta,0)
    expect_lt(g$delta,1e-14)
    # Independent ordinary projector is only a regression comparison, not a proof.
    P<-R%*%solve(crossprod(R))%*%t(R)
    expect_lte(norm(tcrossprod(R)-P,"2"),g$projector.distance.upper+1e-16)
    expect_error(ref(matrix(c(1,1),2,1),diag(2)),"Gram")
    expect_equal(ref(matrix(numeric(),2,0),diag(2))$delta,0)
    a<-b1_fixture(matrix(0,2,2),diag(c(1,0)))
    support<-get(".adaptive_projection_support",ns)(a)
    map<-get(".adaptive_projection_pca",ns)(a,support)
    map$environmental[,1]<-c(1,1)
    D<-b1_data(c(1,1)); axes<-1L
    result<-get(".adaptive_projection_pca_scores",ns)(map,D,axes,"environmental")
    error<-tryCatch(get(".adaptive_b1_certificate",ns)(a,map,support,result,axes,
        "environmental","genomic.pca",D,list(offsets=NULL)),error=identity)
    expect_s3_class(error,"adaptive.b1.error")
    expect_match(conditionMessage(error),"environmental.outside.support")
    expect_equal(error$checks$reconstruction$absolute,0)
    expect_gt(error$checks$environmental.outside.support$normalized,error$budget)
    # Non-dyadic floating products are valid up to a measured enclosure.
    good<-b1_fixture(matrix(0,2,2),tcrossprod(R))
    out<-predict(good,D, coordinates = "environmental")
    expect_identical(out$diagnostics$precision$status,"passed_proposed_budget")
    expect_false(out$diagnostics$precision$allowed.bound$calibrated)
})

test_that("B1-C bounds evaluation, dimensions and nonrepresentable relative tails", {
    ns<-asNamespace("LEA");acc<-get(".adaptive_projection_sum_products",ns)
    enclosure<-get(".adaptive_b1_enclose",ns)
    tiny<-.Machine$double.xmin*.Machine$double.eps
    z<-acc(c(1,tiny),c(1,tiny),"B1-C tail")
    expect_null(z$relative.bound)
    expect_equal(z$relative.log2,-2147)
    expect_equal(z$value,1)
    expect_equal(enclosure(c(1,2^-53))$upper>1,TRUE)
    expect_gte(enclosure(tiny)$upper,tiny)
    expect_error(enclosure(Inf),"invalid")
    op<-get(".adaptive_b1_norm_bound",ns)(1,46341L,46341L)
    expect_true(is.finite(op))
    expect_gte(op,46341)
    expect_error(get(".adaptive_b1_norm_bound",ns)(1,2^40,2^40),"dimension")
    expect_error(acc(2^-600,2^-600,"true underflow"),"range")
    expect_error(acc(1e300,1e300,"true overflow"),"range")
})

test_that("B1-C offsets certify their own full, orthogonal support and selected targets", {
    ns<-asNamespace("LEA")
    for(S in list(diag(2),diag(c(1,0)),matrix(0,2,2))) {
        a<-b1_fixture(matrix(c(1,-1,-1,1),2),S)
        original<-serialize(a,NULL)
        for(metric in c("gea","genomic.pca")) for(coords in c("environmental","genetic")) {
            r<-predict(a,b1_data(c(1,1)),reference=b1_data(c(0,0)),
                metric=metric,coordinates=coords,type="displacement",offset="all")
            p<-r$diagnostics$precision
            expect_identical(names(p$offset.error.bound$returned.offsets),
                c("offset.full","offset.support","offset.selected"))
            expect_equal(unname(r$offsets$full),0,tolerance=1e-24)
            for(n in c("full","support","selected")) {
                bound<-p$offset.error.bound$returned.offsets[[paste0("offset.",n)]]
                expect_true(is.finite(bound$absolute))
                expect_true(is.character(bound$target))
                expect_lte(bound$normalized,p$allowed.bound$normalized)
            }
            expect_identical(serialize(a,NULL),original)
        }
    }
    # True weak positive modes, with and without alignment: no kernel floor.
    C<-diag(c(1,1e-24)); el<-get(".adaptive_el",ns)
    w<-get(".adaptive_b1_weak_energy",ns)
    bad<-diag(c(1,0))
    check<-w(el(bad),el(C),diag(2),diag(c(1,1e-12)),32)
    expect_gt(check$normalized,64*get(".adaptive_b1_gamma",ns)(32))
    expect_true(all(check$per.mode$normalization=="relative_positive"))
})

test_that("B1-C bound arithmetic never silently rounds a positive upper bound to zero", {
    ns<-asNamespace("LEA");tiny<-.Machine$double.xmin*.Machine$double.eps
    expect_gt(get(".adaptive_b1_div",ns)(tiny,2),0)
    expect_gt(get(".adaptive_b1_mul",ns)(tiny,.5),0)
    expect_error(get(".adaptive_b1_next",ns)(.Machine$double.xmax),"nonrepresentable")
    el<-get(".adaptive_el",ns)
    rr<-get(".adaptive_b1_root_reference",ns)(el(diag(c(1,2))),diag(c(1,4)),c(1,2),0)
    expect_equal(rr$distance.upper,0)
    expect_error(get(".adaptive_b1_root_reference",ns)(el(diag(2)),diag(c(-1,1)),c(1,1),0),
        "not certifiable")
    z<-get(".adaptive_b1_enclose",ns)(c(1,2^-1074))
    expect_gt(z$error,0)
    expect_gt(z$upper,1)
})

# B1-D: inspect the isolated leak control; injected maps need not satisfy the
# other axis controls. These are not claims about maps generated by predict().
b1d_leak_control <- function(R,N) {
    ns<-asNamespace("LEA")
    a<-b1_fixture(matrix(0,2,2),diag(c(1,0)))
    support<-get(".adaptive_projection_support",ns)(a)
    map<-get(".adaptive_projection_pca",ns)(a,support)
    support$R<-support$forward<-support$backward<-matrix(R,2,1)
    map$environmental<-matrix(N,2,1);map$directions<-matrix(R,2,1)
    D<-b1_data(c(1,1))
    result<-get(".adaptive_projection_pca_scores",ns)(map,D,1L,"environmental")
    answer<-tryCatch(get(".adaptive_b1_certificate",ns)(a,map,support,result,1L,
        "environmental","genomic.pca",D,list(offsets=NULL)),error=identity)
    checks<-if(inherits(answer,"adaptive.b1.error")) answer$checks else
        answer$budget.components$reconstruction.and.axes
    list(leak=checks$environmental.outside.support,support=support,
        N=matrix(N,2,1),answer=answer)
}

test_that("B1-D bounds both rational counterexamples using their column scales", {
    ns<-asNamespace("LEA");el<-get(".adaptive_el",ns)
    cmp<-get(".adaptive_b1_compare",ns);add<-get(".adaptive_b1_add",ns)
    mul<-get(".adaptive_b1_mul",ns);div<-get(".adaptive_b1_div",ns)
    norm.bound<-get(".adaptive_b1_norm_bound",ns)
    fixtures<-list(
        list(R=c(-.7256186178287981,-.688097101767065),
            N=c(-.014714678063742251,-.015007281117243134),
            lower=.03696128879394563,upper=.03696128879394565),
        list(R=c(.9498091517355388,-.31282994626396643),
            N=c(.04749045758677101,-.015641497313208356),
            lower=2.2774160118445954e-13,upper=2.2774160118445964e-13))
    # lower/upper enclose exact rational max|(I-Pi)N|/s for the represented
    # binary64 operands, generated independently with Python Fraction.
    for(f in fixtures) {
        out<-b1d_leak_control(f$R,f$N);leak<-out$leak
        ref<-get(".adaptive_b1_support_reference",ns)(out$support$R,matrix(0,2,2))
        AN<-get(".adaptive_em",ns)(ref$A,el(out$N),"B1-D test")
        scale<-matrix(max(max(abs(f$N)),.Machine$double.xmin),2,1)
        raw<-cmp(el(out$N),AN,scale=scale)
        extra<-mul(ref$projector.distance.upper,norm.bound(max(abs(f$N)),2,1))
        old.normalized<-add(raw$normalized,div(extra,max(c(1,abs(f$N)))))
        expect_lt(old.normalized,f$lower)
        expect_gte(leak$normalized,f$upper)
        expect_identical(leak$normalized,add(raw$normalized,
            norm.bound(ref$projector.distance.upper,2,1)))
        expect_identical(leak$absolute,add(raw$absolute,extra))
        expect_identical(leak$operator.upper.bound,add(raw$operator.upper.bound,extra))
        expect_identical(leak$orthogonal.reference.correction,extra)
        expect_identical(leak$scale,raw$scale)
        expect_identical(leak$evaluation.bound,raw$evaluation.bound)
    }
    budget<-64*get(".adaptive_b1_gamma",ns)(32)
    expect_gt(fixtures[[2]]$lower,budget)
    expect_gt(b1d_leak_control(fixtures[[2]]$R,fixtures[[2]]$N)$leak$normalized,budget)
})

test_that("B1-D preserves tiny, null, exact and zero-column leak cases", {
    R<-c(.9498091517355388,-.31282994626396643)
    N<-c(.04749045758677101,-.015641497313208356)
    out<-b1d_leak_control(R,N*2^-400)
    expect_gte(out$leak$normalized,2.2774160118445964e-13)
    expect_true(is.finite(out$leak$normalized))
    zero<-b1d_leak_control(c(1,0),c(1,0))$leak
    expect_identical(zero$normalized,0)
    expect_identical(zero$absolute,0)
    expect_identical(zero$operator.upper.bound,0)
    null<-b1d_leak_control(R,c(0,0))$leak
    expect_true(is.finite(null$normalized))
    expect_identical(null$absolute,0)
    expect_identical(null$operator.upper.bound,0)
    # A subnormal column can be evaluated exactly on an aligned support.
    tiny<-.Machine$double.xmin*.Machine$double.eps
    sub<-b1d_leak_control(c(1,0),c(tiny,0))$leak
    expect_identical(sub$normalized,0)
    expect_identical(sub$absolute,0)
    expect_identical(sub$operator.upper.bound,0)
    # An unrepresentable product still fails explicitly, without a certificate.
    bad<-b1d_leak_control(c(.6,.8),c(tiny,0))$answer
    expect_s3_class(bad,"adaptive.b1.error")
    expect_match(conditionMessage(bad),"numerical|range|precision")
    a<-b1_fixture(diag(2),matrix(0,2,2))
    r<-predict(a,b1_data(c(1,2)))
    expect_identical(dim(r$scores),c(1L,0L))
    leak<-r$diagnostics$precision$budget.components$reconstruction.and.axes$environmental.outside.support
    expect_identical(leak$normalized,0)
    expect_identical(leak$absolute,0)
    expect_identical(leak$operator.upper.bound,0)
})

test_that("B1-D keeps a valid B1-C map and offsets unchanged", {
    a<-b1_fixture(diag(c(4,1)),tcrossprod(c(.6,.8)))
    frozen<-serialize(a,NULL);D<-b1_data(c(2,3));zero<-b1_data(c(0,0))
    r<-predict(a,D,reference=zero,type="displacement",offset="all", coordinates = "environmental")
    precision<-r$diagnostics$precision
    expect_identical(precision$status,"passed_proposed_budget")
    expect_false(precision$allowed.bound$calibrated)
    expect_identical(precision$allowed.bound$normalized,
        64*get(".adaptive_b1_gamma",asNamespace("LEA"))(32))
    # Frozen independent analytical values: direction (.6,.8) and Cb=diag(4,1).
    expect_equal(unname(r$offsets$full),25)
    expect_equal(unname(r$offsets$support),26.9568,tolerance=1e-12)
    expect_equal(unname(r$offsets$selected),26.9568,tolerance=1e-12)
    expect_identical(serialize(a,NULL),frozen)
    expect_equal(r$scores,D%*%r$loadings,tolerance=1e-14,ignore_attr=TRUE)
    genetic<-predict(a,D,reference=zero,type="displacement",offset="all",coordinates="genetic")
    expect_identical(genetic$offsets,r$offsets)
})
