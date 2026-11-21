\name{adaptive.space}
\alias{adaptive.space}
\alias{print.adaptive.space}
\alias{summary.adaptive.space}
\alias{print.summary.adaptive.space}
\title{Spectral Analysis of Fitted Environmental Genomic Effects}
\description{
Phase 1 analysis of the uncentered second moment of LFMM2 environmental
coefficients and its transformation by the fitting-environment covariance.
The default describes PCA of the fitted environmental genomic component.
No prediction or projection method is implemented.
}
\usage{
adaptive.space(object, env = NULL,
               metric = c("genomic.pca", "gea", "both"),
               threshold = 0.99, tol = NULL)
\method{print}{adaptive.space}(x, ...)
\method{summary}{adaptive.space}(object, ...)
\method{print}{summary.adaptive.space}(x, ...)
}
\arguments{
\item{object}{An \code{lfmm2Class} fit; for \code{summary}, an adaptive-space result.}
\item{env}{Optional original fitting environment, as a numeric matrix or ordinary
numeric data frame. This verifies retained moments or recovers missing historical
moments. It is not a new reference population. Stored safe formula transformations
are replayed; otherwise supply the exact fitted design and units. Named predictors
are aligned to fitted order. Unnamed or ambiguous fitted designs require an
explicit positional matrix and produce a warning. Data identity remains the
user's responsibility.}
\item{metric}{\code{"genomic.pca"} (default) decomposes Cbz;
\code{"gea"} decomposes Cb; \code{"both"} requests both for comparison.}
\item{threshold}{Finite scalar in (0,1], the spectral concentration threshold.}
\item{tol}{NULL, or a list with exactly \code{psd}, \code{rank}, \code{support},
\code{projection}. Entries are finite relative tolerances in (0,1); the first
three must be at least machine epsilon. Defaults for those three are 100 times
machine epsilon times d. The future projection tolerance defaults to the square
root of machine epsilon; Phase 1 does not use it to calculate projections.}
\item{x}{An adaptive-space result or its summary.}
\item{...}{Additional arguments for the display/summary generic, currently unused.}
}
\details{
Write B as the L-by-d matrix of ridge environmental effects, in the exact fitted
predictor coordinates. The coefficient metric is \eqn{C_b=B^T B/L}; it is an
uncentered second moment across loci, never \code{cov(B)}. Use a valid cached
\code{gea.metric} where available, or retained finite B on historical objects.
If both are present they must agree. Missing or invalid requested information
causes an explicit error; invalid present metadata are not silently ignored.
The cache supports \code{effect.sizes=FALSE} without reconstructing B.

For the transformed fitting design X, let \eqn{X_c=X-1\mu^T} and
\eqn{\Sigma_x=X_c^T X_c/(n-1)} with n at least 2. The covariance reference uses
only fitting rows and used predictors, after formula transformations, before
nuisance-factor operations. It is never residualized on U. The genomic PCA
metric is \eqn{C_{b,z}=S C_b S}, with the symmetric positive semidefinite square
root \eqn{S=\Sigma_x^{1/2}}. Singular covariance is valid; metric formation uses
no inverse, ridge, diagonal replacement or alternative reference covariance.
No automatic standardization is performed. External transformations must be
supplied consistently; their raw parameters cannot be inferred from moments.

The nonzero eigenvalues of Cbz equal those of \eqn{\operatorname{cov}(X_c B^T)/L}.
This concerns the fitted environmental genomic component, not the full genotype
matrix. In a later projection phase, genetically weighted genomic PCA scores
would equal PCA scores of that component divided by \eqn{\sqrt L}, up to signs
and tied-subspace rotations. Unweighted environmental scores do not have that
interpretation. This function does not calculate scores or genomic offsets.
The two spectra generally have different axes and truncated approximations.

Proportions and participation ranks use all nonnegative corrected eigenvalues,
not only values exceeding a numerical-rank threshold. The participation ratio
\eqn{(\sum_j\lambda_j)^2/\sum_j\lambda_j^2} is calculated from normalized
proportions. It describes spectral concentration and does not estimate a number
of latent adaptive traits. Neither spectra nor associations establish local
adaptation or provide automatic significance, uncertainty or fitness loss.
LFMM2 K is a nuisance-factor parameter, separate from these summaries.

Symmetry and positivity are checked at normalized matrix scales. Only negative
roundoff eigenvalues are clipped; material indefiniteness is an error.
Numerical rank and covariance support use separate relative cutoffs. All
nonnegative covariance roots enter Cbz, independent of support cutoff.
The threshold boundary allows 100 times machine epsilon times d; at threshold
one this defines numerical full concentration. Zero trace gives NA proportions,
cumulative proportions, threshold count and participation rank, and rank zero.
Overflow or material underflow of required public numerical results is an error.
Eigenvector signs are fixed for display; tied axes remain rotationally nonunique.
}
\value{
A version-1 S3 list of class \code{adaptive.space}, containing:
\item{version, requested, threshold}{Schema version, resolved metric and threshold.}
\item{dimensions, predictors, display.labels}{Fitted n, L and d, original ordered
labels (possibly NULL), and separate display labels.}
\item{fit, provenance}{K and lambda, metric/moments sources, all-locus denominator,
coordinate assertion and identity-verification status. No fit or input matrices
are copied into the result.}
\item{reference}{Availability/reason, fitted means, covariance, n, denominator
\code{"n-1"}, and safe design metadata. Historical recovery does not modify the fit.}
\item{coefficient.metric}{Cb, its source and denominator L, even when its spectrum
is not requested.}
\item{genomic.pca, gea}{Requested components contain \code{status}, \code{matrix},
\code{eigenvalues} in descending order, \code{vectors} as columns,
\code{trace}, \code{proportion}, \code{cumulative}, \code{axes.threshold},
\code{spectral.effective.rank}, numerical \code{rank}, \code{tolerances} and
\code{diagnostics}. Unrequested components have \code{status="not_requested"}
and NULL numerical payloads. Axis labels distinguish GPC from GEA.}
\item{projection}{\code{status="not_implemented_phase_1"}, NULL score maps and
supported spectrum, and a reference-availability flag.}
\item{diagnostics}{Resolved tolerances, consistency comparisons, coefficient
and covariance corrections/scales, covariance support rank and conditioning.}
\code{print} returns its argument invisibly. \code{summary} returns the same
information with classes \code{summary.adaptive.space} and \code{adaptive.space}.
Existing LFMM2 show, print, summary and association outputs are unchanged.
}
\seealso{\code{\link{lfmm2}}, \code{\link{lfmm2.test}}}
\examples{
# Small deterministic example; no projections or future environments.
X <- cbind(temperature = seq(-1, 1, length.out = 20),
           rainfall = cos(seq_len(20)))
Y <- outer(X[, 1], seq(-0.5, 0.5, length.out = 12)) +
     outer(sin(seq_len(20)), cos(seq_len(12)))
fit <- lfmm2(Y, X, K = 1, effect.sizes = FALSE)
a <- adaptive.space(fit)
a$genomic.pca$spectral.effective.rank
comparison <- adaptive.space(fit, metric = "both")
summary(comparison)
# Recover original training moments on an object predating env.moments.
old <- fit
attr(old, "env.moments") <- NULL
adaptive.space(old, env = X)
}
\keyword{multivariate}
