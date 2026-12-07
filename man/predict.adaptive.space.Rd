\name{predict.adaptive.space}
\alias{predict.adaptive.space}
\title{Project Environments and Calculate Quadratic Genomic Offsets}
\description{
Apply the frozen environmental transformations and spectral geometry of an
\code{\link{adaptive.space}} result to environments or paired displacements.
Maps and offsets undergo conditional a posteriori numerical checks. No LFMM2
refitting, new reference covariance or modification of the input object occurs.
}
\usage{
\method{predict}{adaptive.space}(object, newdata,
    metric = c("genomic.pca", "gea"),
    coordinates = c("environmental", "genetic"),
    type = c("scores", "displacement"),
    reference = NULL, axes = NULL,
    offset = c("full", "support", "selected", "all"), ...)
}
\arguments{
\item{object}{A version-1 S3 \code{adaptive.space} result. The requested metric
must have been constructed. There is no automatic fallback to another metric.}
\item{newdata}{A numeric matrix or an ordinary numeric data frame with at least
one row. With a stored formula, supply a numeric data frame of original variables;
only the stored safe transformations are replayed. Otherwise supply exactly the
fitted design columns in their fitted units. Complete, unique predictor names
are required and are aligned to fitted order. A fit with absent or ambiguous
names requires an explicit positional matrix and produces a warning. No file
path input, automatic standardization or new-data centering is supported.}
\item{metric}{One metric: \code{"genomic.pca"} (default) or \code{"gea"}.
The former requires fitting environmental moments and can use a full or reduced
support system. \code{"both"} is a constructor option, not a prediction option.}
\item{coordinates}{\code{"environmental"} (default) for unweighted coordinates;
\code{"genetic"} for genetically weighted coordinates. This choice does not
change offsets or axes. Genetic scores are not observed genotypes or latent
adaptive traits.}
\item{type}{\code{"scores"} (default) centers on the fitting mean, which must
be available, and requires \code{reference=NULL}. \code{"displacement"}
requires a reference and uses new minus reference, after separate transformation
of the endpoints. GEA displacements do not require a fitting mean.}
\item{reference}{For displacements, data prepared by the same rules as
\code{newdata}: either one row explicitly broadcast to all new rows, or m
paired rows in matching order. There is no matching by row name or other recycling.}
\item{axes}{NULL for all axes of the available system: d for GEA/full genomic
PCA, r for supported genomic PCA. Alternatively, a nonempty vector of unique
positive integer indices in range, in the desired order. \code{integer(0)} is
an error. Neither numerical rank nor \code{threshold} removes axes.}
\item{offset}{For displacements, \code{"full"} (default), \code{"support"},
\code{"selected"}, or \code{"all"}; see Details. Only requested quantities
are returned. For scores, only the inactive \code{"full"} default (omitted or
explicit) is accepted; the other choices are errors and \code{offsets=NULL}.}
\item{...}{Must be empty; additional arguments are rejected.}
}
\details{
\strong{Preparation.}
Fitting means, covariance, predictor units and transformations are frozen.
For a stored formula F, displacements are \eqn{h=F(x^*)-F(x)}, not
\eqn{F(x^*-x)}. Supported transformations are variables, \code{I(x^k)} with
positive literal integer k, \code{log(x)} and \code{sqrt(x)}. Invalid domains,
missing/nonfinite values, ambiguous coordinates and inconsistent dimensions
are errors. A single new row and columns constant across new rows are valid.
External preprocessing before fitting must be reproduced by the user.

\strong{Metrics and coordinates.}
Write B as the L-by-d effects matrix, \eqn{C_b=B^T B/L},
\eqn{\Sigma_x=X_c^T X_c/(n-1)}, and \eqn{S=\Sigma_x^{1/2}}.
Cb is an uncentered second moment, not \code{cov(B)}. These matrices describe
all fitted loci and the environmental design actually used for fitting.
The following identities describe exact arithmetic; numerical maps are checked
as explained below. Rows D are centered environments or prepared displacements.

For GEA, \eqn{C_b=P\Lambda P^T}, the environmental scores are DP, genetic
scores are \eqn{DP\Lambda^{1/2}}, and environmental directions are P.
GEA axes describe sensitivity per unit of fitted predictors; their scores are
not generally principal-component scores of the training individuals.

With full environmental support, genomic PCA decomposes
\eqn{C_{b,z}=S C_b S=Q\Lambda_z Q^T}. Environmental scores are
\eqn{D S^{-1}Q}, genetic scores are \eqn{D S^{-1}Q\Lambda_z^{1/2}},
and environmental directions are SQ. Genetically weighted training scores
are PCA scores of \eqn{H=X_c B^T}, divided by \eqn{\sqrt L}, up to signs and
rotations in tied subspaces. This equivalence does not apply to unweighted
scores, GEA scores in general, observed genotypes or latent factors.
Both full genetic embeddings reproduce \eqn{h^T C_bh} as squared displacement
norms; their axes and lower-dimensional approximations generally differ.

\strong{Reduced support.}
The frozen rule retains environmental eigenvalues
\eqn{s_j>\mathrm{tol}_{support}\max(s)}. For an orthonormal retained basis
Rr and \eqn{D_r=\mathrm{diag}(\sqrt{s_r})}, decompose
\eqn{G_r=D_r R_r^T C_b R_r D_r=W\Theta W^T}.
The environmental map is \eqn{R_r D_r^{-1}W}, its genetic version multiplies
columns by \eqn{\sqrt{\theta_j}}, and directions are \eqn{R_r D_r W}.
This system has its own spectrum; the full constructor spectrum is preserved,
including small positive modes below the support or numerical-rank cutoffs.
If positive environmental modes are excluded, the training PCA equivalence
concerns \eqn{X_c\Pi B^T}, not necessarily H. A tiny discarded environmental
variance can still carry a substantial genetic contribution.

The numerical certificate defines Pi as the exact orthogonal projector onto
the columns of the represented retained basis Rr:
\eqn{\Pi=R_r(R_r^T R_r)^{-1}R_r^T}.
The implementation uses the numerical Gram and bounds its discrepancy from Pi;
it does not assume exact orthogonality of floating-point columns. No ridge is
added. If r=0, genomic PCA scores and maps have zero columns, the system spectrum
is empty, \code{support=selected=0}, and \code{full} can remain positive.
Null genetic weights give zero genetic scores while retaining environmental
axes. Signs and individual axes within tied or nearly tied subspaces are not
intrinsically identified. Selecting part of a tied block uses its frozen basis.

\strong{Offsets.}
For a displacement h, \code{full} targets \eqn{h^T C_bh=\Vert Bh\Vert^2/L}{h' Cb h = sum((B h)^2)/L},
evaluated independently of the displayed spectral maps and requested axes.
\code{support} targets \eqn{(\Pi h)^T C_b(\Pi h)} and requires the fitting
covariance even for GEA. \code{selected} is the sum of squared genetic
score displacements over the selected axes, including when displayed scores
are environmental. \code{all} returns exactly these three vectors.
In exact arithmetic, all axes give \code{selected=full} in a complete system
and \code{selected=support} in a supported system. Partial axes give only their
nonnegative contribution; the selected contribution is bounded by the offset
of that same system. There is no general order between support and full.
The choice of offset never changes scores, maps or spectra.

For support/all, the decomposition uses the calculated projected displacement
u and complement v=h-u: \code{perp} is \eqn{v^T C_bv}, and \code{cross} is
\eqn{2u^T C_bv}, which is signed. Algebraically
\code{full=support+perp+cross}; floating-point evaluations have rounding error.
The accumulation bounds for perp/cross concern calculated operands, not separate
certificates against their ideal orthogonal-projector components.

The constructor's \code{threshold}, \code{axes.threshold}, numerical
\code{rank} and participation ratio are descriptive. They do not truncate
projection axes, renormalize selected proportions or bound the relative offset
error of future displacements. GEA proportions describe coefficient inertia;
genomic PCA proportions describe fitted genomic variance in the fitting reference.
None estimates theoretical latent adaptive dimension K_eff.

\strong{Historical fits.}
A valid cached Cb supports projections and quadratic offsets with
\code{effect.sizes=FALSE}. It cannot recover locus-wise predictions or mean
absolute genetic changes. GEA displacements without environmental moments can
return full/selected, but not support/all. Absolute centered scores require the
fitting mean; genomic PCA requires covariance. Recover missing historical
moments by supplying original training environments to \code{adaptive.space}.
Matching moments cannot authenticate training-row identity.
The quadratic full offset corresponds to the historical \code{genetic.offset()}
\code{offset} only for the same B, loci, units and normalization. Its
\code{distance} is a different mean absolute change, not this quadratic offset.
Neither historical function is modified.
}
\section{Conditional a posteriori numerical certificate B1}{
The certificate checks represented numerical maps against frozen numerical
metrics: Cb for complete systems, or Pi Cb Pi for supported genomic PCA.
Unweighted environmental maps, including zero genetic weights, axes, support
orthogonality/leakage, factors and scores have separate checks. In supported
systems, \code{coordinate.energy} and \code{weak.energy} directly check the
Gram target A Cb A, with A=Rr Rr'; the global reconstruction additionally bounds
the correction to Pi Cb Pi. Do not interpret these per-mode checks as corrected
per-mode bounds against Pi. Detailed controls are available in
\code{budget.components$reconstruction.and.axes}; the support reference,
root correction and accumulation records are in
\code{budget.components$support.reference}, \code{budget.components$covariance.root}
and \code{budget.components$offset.accumulation}, when applicable.

A rounded residual observation is distinct from its numerical enclosure.
The public \code{absolute} field already includes evaluation bounds and,
where applied, reference corrections; it is not a raw observed residual.
\code{evaluation.bound} bounds residual-evaluation error;
\code{operator.upper.bound} bounds the operator residual under the stated
arithmetic assumptions. \code{normalized} divides upper bounds by the
control's policy scales; it is not a uniform relative-error guarantee.
The reconstruction's physical bound uses both its coefficient and
\code{scale$metric.binary.exponent}: multiply mathematically by
\eqn{2^{\mathrm{exponent}}}{2^exponent}. Exponent records must not be read as zero when a
scalar physical bound cannot be represented. Accumulation records retain
\code{error.log2}/\code{relative.log2} and can have NULL scalar bounds.

\code{allowed.bound$normalized} is the acceptance tolerance
\eqn{64\gamma_{8d+16}}, with \eqn{\gamma_k=ku/(1-ku)} and
\eqn{u=\epsilon/2}, where \code{epsilon=.Machine$double.eps}. It is a proposed policy, not a
universal a priori forward-error bound or a production-calibrated budget.
A successful call retains \code{status="passed_proposed_budget"} and
\code{allowed.bound$calibrated=FALSE}. Failure of a required numerical check,
majorant or representability condition causes an explicit error; numerical
certificate failures use condition class \code{adaptive.b1.error}.

If \eqn{\Vert MM^T-T\Vert_2\le U_E}{||M M' - T||_2 <= U_E}, then the exact application of the
represented complete map satisfies
\eqn{|\Vert M^T h\Vert^2-h^TTh|\le U_E\Vert h\Vert^2}{|sum((M' h)^2) - h' T h| <= U_E sum(h^2)}.
Computed scores and offsets require their separate evaluation bounds.
\code{offset.error.bound$returned.offsets} contains controls for the requested
full/support/selected outputs. A full-map bound must not be transferred to a
partial selection; the selected target is its represented partial genetic map.

Guarantees start at the represented prepared displacement, not at raw inputs,
nonlinear transformations, estimation uncertainty or an error-free biological
model. They are conditional on binary64/IEEE arithmetic, nearest-even rounding,
gradual underflow, the compensated kernels and conservative bound operations.
They do not guarantee uniformly small relative errors near zero offsets,
fitness loss, local adaptation, causal traits or biological validity. The
geometric outside-support flag is never an offset-error bound. A successful
R/BLAS run is not a multi-BLAS or Bioconductor devel validation.
}
\value{
A plain named list, without a new prediction S3 class, containing:
\item{scores}{An m-by-a numeric matrix, retaining matrix dimensions for one row
or one axis. Only NULL axes with zero support gives a=0.}
\item{metric, axis.system, coordinates, type, axes, offset}{Resolved choices;
\code{axis.system} is \code{"gea"}, \code{"genomic.pca"}, or
\code{"genomic.pca.supported"}. Axis indices retain their requested order.}
\item{loadings}{The d-by-a map applied on the right of prepared rows; genetic
weights are included only for genetic coordinates.}
\item{environmental.directions}{The d-by-a unweighted environmental
reconstruction directions. These are not inverses of genetic loadings.}
\item{spectrum}{\code{eigenvalues.system}, \code{eigenvalues.selected},
\code{proportion.system}, \code{proportion.selected}, \code{cumulative.system},
\code{rank.system}, \code{axes.threshold.system},
\code{spectral.effective.rank.system}. System quantities refer to the available
full or supported spectrum; selected proportions are not renormalized.
\code{rank.system} is its spectral numerical rank, distinct from the
retained environmental dimension r in \code{diagnostics$support$rank}.
A nonempty zero-trace spectrum has NA proportions, cumulative proportions,
threshold count and participation rank, and rank zero.}
\item{reference.info}{The constructor's reference record: availability/reason,
fitted mean, covariance, n, denominator and safe design metadata.}
\item{provenance}{Constructor provenance plus
\code{projection.coordinate.match} for newdata and reference.}
\item{diagnostics}{\code{precision} holds the B1 status, target, scales,
reconstruction/environmental/axis bounds, acceptance tolerance, budget components,
axis groups, offset bounds and reason. \code{support} describes retained and
discarded environmental eigenvalues, rank, threshold, discarded trace and
Cbz residuals. \code{outside.support} contains separate records for newdata,
reference and displacement, with per-row flags, residual/total norms, thresholds,
units and reasons for unavailable records (NULL, never a false flag).
\code{offsets} records availability/reason. \code{decomposition} contains perp
and cross for support/all, or NULL with \code{decomposition.reason}.
The linear-support diagnostic does not describe the observed environmental
range, convex hull, ecological plausibility or statistical confidence.}
\item{offsets}{NULL for scores; otherwise a named list of m-length vectors with
only full, support, selected as requested, in that order for all.}
Maps and the supported spectrum are derived locally. The input object, its
attributes, its full spectra and its legacy \code{projection} record are unchanged.
}
\seealso{\code{\link{adaptive.space}}, \code{\link{lfmm2}},
\code{\link{genetic.offset}}, \code{\link[stats]{predict}}}
\examples{
data("offset_example", package = "LEA")
Y <- offset_example$geno
X <- offset_example$env
X.pred <- offset_example$env.pred
colnames(X) <- colnames(X.pred) <- paste0("env", seq_len(ncol(X)))
# K=2 counts nuisance factors, as in the historical example.
fit <- lfmm2(Y, X, K = 2, effect.sizes = FALSE)
space <- adaptive.space(fit, metric = "both")
# Five environments for coordinates; all 200 pairs for offsets.
gea <- predict(space, X[1:5, , drop = FALSE], metric = "gea")
gpc <- predict(space, X[1:5, , drop = FALSE], coordinates = "genetic")
change <- predict(space, X.pred, reference = X,
                  type = "displacement", axes = 1, offset = "all")
head(change$offsets$full)
change$diagnostics$precision$status
change$diagnostics$precision$allowed.bound$calibrated
}
\keyword{multivariate}
