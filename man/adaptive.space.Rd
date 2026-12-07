\name{adaptive.space}
\alias{adaptive.space}
\alias{print.adaptive.space}
\alias{summary.adaptive.space}
\alias{print.summary.adaptive.space}
\title{Characterizing Adaptive Spaces from Genotype-Environment Associations}
\description{
Characterizes the main directions of environmentally associated genetic
variation using a latent factor mixed model fitted by \code{\link{lfmm2}}.
Two complementary spectral analyses are available: one based on the
estimated genotype-environment association (GEA) coefficients and another
accounting for the covariance of environmental predictors. These analyses
help investigate effective dimensionality and provide a reference for
projecting new environments and computing genomic offsets.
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
  \item{object}{An object of class \code{lfmm2Class} returned by
  \code{lfmm2()}; for \code{summary}, an adaptive-space object.}
  \item{env}{Optional original fitting environment, supplied as a numeric
  matrix or a numeric data frame. Usually unnecessary for new LFMM2 fits.
  Used to recover or verify fitting environmental moments, not to define
  a new reference environment.}
  \item{metric}{The spectral analysis to perform: \code{"genomic.pca"}
  (default), \code{"gea"}, or \code{"both"}.}
  \item{threshold}{A cumulative spectral contribution in (0, 1], used
  only to report the number of leading axes. The default is 0.99.}
  \item{tol}{Optional numerical tolerances for advanced use. The default
  settings are recommended. If supplied, a list with exactly four named
  entries: \code{psd}, \code{rank}, \code{support} and \code{projection}.
  All entries must be finite and strictly between zero and one; the first
  three must be at least machine epsilon. Their defaults are 100 times
  machine epsilon times the number of fitted predictors. The default for
  \code{projection} is the square root of machine epsilon. These settings
  concern matrix validity, numerical rank, environmental support and
  the outside-support diagnostic in \code{predict()}, respectively.}
  \item{x}{An adaptive-space object or its summary.}
  \item{...}{Additional arguments, currently unused.}
}
\details{
\subsection{The GEA metric}{
Let B denote the matrix of estimated environmental regression coefficients,
with L rows (loci) and d columns (fitted environmental predictors).
The GEA metric is defined as
\deqn{C_b = B^T B/L.}{Cb = crossprod(B)/L.}
For a displacement h in environmental space, the quadratic form
\eqn{h^T C_b h}{h' Cb h} measures the mean squared predicted genetic
change across loci. The leading eigenvectors identify directions of
large predicted genetic change per unit environmental displacement.
The GEA metric is an uncentered second moment of the regression
coefficients, rather than their covariance matrix. It is invariant to
reversal of the reference allele at individual loci.

The metric describes all loci used to fit \code{lfmm2()}, and is available
even when individual regression coefficients are not retained
(\code{effect.sizes = FALSE}).
}
\subsection{Genomic principal component analysis}{
Let X denote the environmental predictor matrix used for fitting,
including any formula transformations, and let \eqn{\Sigma_x}{Sigma_x}
be its sample covariance matrix. Genomic PCA combines this covariance
with the GEA metric:
\deqn{C_{b,x} = \Sigma_x^{1/2} C_b \Sigma_x^{1/2}.}{Cb,x = S Cb S, where S is the symmetric square root of Sigma_x.}
The covariance is calculated before adjustment for latent factors.

The nonzero eigenvalues of \eqn{C_{b,x}}{Cb,x} are those of
\eqn{\mathrm{cov}(XB^T)/L}{cov(tcrossprod(X, B))/L}.
Thus genomic PCA is spectrally equivalent to a PCA of the allele
frequencies fitted by the environmental component of the LFMM,
with eigenvalues divided by L. The fitted environmental component
is \eqn{XB^T}{tcrossprod(X, B)} (up to locus-specific intercepts, which do
not affect the covariance). When the genotype data are allele counts,
the corresponding fitted values are expressed on the allele-count scale.
Unlike conventional PCA of the genotype matrix, this analysis focuses on
environmentally associated genetic variation, excluding the fitted latent
factor component and residual variation.
}
\subsection{Choosing between the two metrics}{
The GEA metric describes the geometry of the estimated environmental
effects without additional weighting by the environmental covariance.
Genomic PCA incorporates the magnitude and correlation structure of
observed environmental variation. These complementary analyses generally
produce different axes and spectral contributions. GEA axes are expressed
in fitted predictor coordinates; genomic PCA axes are expressed in
symmetrically whitened environmental coordinates (on the positive
covariance subspace for nonzero axes if the covariance is singular). Use \code{metric = "both"}
to compare their ordered spectra, not to compare common directions.
}
\subsection{Effective dimensionality}{
Three spectral summaries describe complementary properties of the spectrum:
\describe{
  \item{\code{rank}}{Numerical rank: the number of eigenvalues above
  \code{tol$rank} times the largest eigenvalue.}
  \item{\code{axes.threshold}}{Number of leading axes required to reach
  the specified cumulative contribution (up to numerical rounding).}
  \item{\code{spectral.effective.rank}}{Effective spectral dimension,
  or participation ratio. If \eqn{p_j} is the relative contribution
  of eigenvalue j (its value divided by the sum of eigenvalues), this dimension is
  \eqn{r_{\mathrm{eff}} = 1/\sum_j p_j^2}{r_eff = 1/sum(p^2)}.}
}
The participation ratio equals one for a spectrum concentrated on a
single axis and d for d identical positive eigenvalues. All nonnegative
corrected eigenvalues contribute, including positive values below the
numerical-rank cutoff. A metric can have full numerical rank while most
of its spectral contribution is concentrated on a few axes.
The \code{threshold} argument is descriptive only: it does not truncate
the spectrum, select projection axes or bound errors in future genomic
offsets. For a zero spectrum, relative and cumulative contributions,
threshold count and participation ratio are undefined (\code{NA}).
}
\subsection{Scaling and environmental transformations}{
No automatic standardization is performed. When predictors have different
units, standardizing the fitted predictors before fitting \code{lfmm2()}
is recommended for interpreting the GEA spectrum. If a regression formula
was used, the analysis concerns the transformed predictors in that
formula. External transformations must be applied consistently to new
observations. The reference covariance is not residualized on the latent
factors.
}
\subsection{Biological interpretation and further analysis}{
Adaptive spaces characterize genotype-environment associations after
accounting for estimated latent factors. Spectral concentration does not
establish local adaptation, identify causal adaptive traits or directly
estimate fitness. The number of LFMM2 latent factors K is distinct from
the effective dimensionality of the adaptive space.

Use \code{\link{predict.adaptive.space}} to project environmental
observations or compute genomic offsets. Genetically weighted genomic PCA
scores correspond to PCA scores of the fitted environmental genomic
component divided by \eqn{\sqrt{L}}{sqrt(L)}, up to signs and rotations
within tied eigenspaces, when the full positive environmental support is
retained. When support is restricted, the equivalence concerns the
component projected onto that support. This interpretation does not apply
to unweighted environmental scores. The constructor itself computes
neither scores nor offsets.
}
}
\section{Reference data and numerical considerations}{
Older LFMM2 objects without a stored GEA metric require retained
coefficients. Genomic PCA and reference-based projections also require
fitting environmental moments. Supply the original environment in
\code{env} if these moments are missing. GEA spectral analysis alone can
be performed without them. If moments are already stored, supplying
\code{env} checks their consistency without replacing the reference.
The original numeric data frame is required for formula fits; otherwise
supply the fitted predictors in their original units. Named predictors
are aligned to fitted order; unnamed or ambiguous fitted coordinates
require a positional matrix and produce a warning. The user remains
responsible for data identity.

Singular environmental covariance matrices are supported. Numerical rank
and environmental support use separate relative cutoffs; the full genomic
PCA spectrum does not discard positive covariance modes at the support
cutoff. Eigenvectors associated with equal eigenvalues are not unique.
Small negative eigenvalues attributable to rounding may be corrected.
Inconsistent inputs or insufficient numerical precision produce explicit
errors. Numerical diagnostics are available in the returned object.
}
\value{
An S3 list of class \code{adaptive.space}. The main components are:
\describe{
  \item{\code{dimensions}}{Number of fitted individuals, loci and predictors
  (n, L and d).}
  \item{\code{predictors}}{Names of fitted predictors, when available.}
  \item{\code{reference}}{Fitting environmental means and covariance
  (\code{mean} and \code{covariance}), with an availability flag
  (\code{available}) and reference information.}
  \item{\code{coefficient.metric}}{The GEA metric (\code{matrix}),
  its source and locus denominator. Available for either metric.}
  \item{\code{gea}, \code{genomic.pca}}{Spectral results for the two
  metrics, described below.}
  \item{\code{fit}}{Number of latent factors and regularization parameter.}
  \item{\code{requested}, \code{threshold}}{Requested metric and
  cumulative contribution threshold.}
  \item{\code{provenance}}{Sources of the coefficient metric and
  environmental moments, locus denominator and coordinate matching.}
  \item{\code{diagnostics}}{Numerical tolerances and consistency diagnostics,
  including covariance support and conditioning when available.}
}
Each requested spectral component contains:
\describe{
  \item{\code{matrix}}{The metric matrix.}
  \item{\code{eigenvalues}}{Eigenvalues in decreasing order.}
  \item{\code{vectors}}{Corresponding eigenvectors, stored as columns.}
  \item{\code{trace}}{Sum of eigenvalues.}
  \item{\code{proportion}}{Relative spectral contributions.}
  \item{\code{cumulative}}{Cumulative spectral contributions.}
  \item{\code{axes.threshold}}{Number of leading axes reaching the threshold.}
  \item{\code{spectral.effective.rank}}{Participation ratio.}
  \item{\code{rank}}{Numerical rank.}
  \item{\code{status}}{\code{"ok"} or \code{"zero_trace"}. An unrequested
  component has status \code{"not_requested"} and NULL matrix, eigenvalues
  and vectors.}
  \item{\code{tolerances}, \code{diagnostics}}{Numerical settings and
  diagnostics for the spectrum.}
}
The object also contains a version identifier, display labels and a legacy
\code{projection} record retained for compatibility. Projection maps and
scores are computed on demand by \code{predict()}, not stored by the
constructor. No genotype matrix or original environmental data matrix is
copied into the object.

The \code{print()} method displays a concise spectral summary and returns
its argument invisibly. The \code{summary()} method returns the same
information with classes \code{summary.adaptive.space} and
\code{adaptive.space}, without recomputing the spectra.
}
\seealso{
\code{\link{lfmm2}}, \code{\link{lfmm2.test}},
\code{\link{predict.adaptive.space}}, \code{\link{genetic.offset}}.
}
\references{
Caye K, Jumentier B, Lepeule J, Francois O. (2019).
LFMM 2: Fast and accurate inference of gene-environment associations in
genome-wide studies. Molecular Biology and Evolution, 36(4), 852--860.

Gain C, Francois O. (2021). LEA 3: Factor models in population genetics
and ecological genomics with R. Molecular Ecology Resources, 21, 2738--2748.
\doi{10.1111/1755-0998.13366}.

Gain C, Rhone B, Cubry P, Salazar I, Forbes F, Vigouroux Y, Jay F,
Francois O. (2023). A quantitative theory for genomic offset statistics.
Molecular Biology and Evolution, 40(6), msad140.
\doi{10.1093/molbev/msad140}.
}
\examples{
data("offset_example", package = "LEA")
Y <- offset_example$geno
X <- offset_example$env
colnames(X) <- paste0("env", seq_len(ncol(X)))

# Estimate GEA effects without retaining per-locus coefficients
fit <- lfmm2(Y, X, K = 2, effect.sizes = FALSE)

# Characterize the adaptive space
space <- adaptive.space(fit, metric = "both")
summary(space)

# Compare ordered spectral contributions (not common directions)
p.gea <- space$gea$proportion
p.gpc <- space$genomic.pca$proportion
round(100 * cbind(GEA = p.gea, Genomic.PCA = p.gpc), 2)

barplot(100 * rbind(p.gea, p.gpc),
        beside = TRUE, names.arg = seq_along(p.gea),
        col = c("steelblue", "darkorange"),
        xlab = "Spectral axis", ylab = "Contribution (\%)",
        legend.text = c("GEA", "Genomic PCA"))

# Compare numerical ranks, threshold counts and participation ratios
space$gea[c("rank", "axes.threshold", "spectral.effective.rank")]
space$genomic.pca[c("rank", "axes.threshold", "spectral.effective.rank")]

# Project the reference environments into both spaces.
# Genetic coordinates incorporate the magnitude of the GEA effects.
G.gea <- predict(space, X, metric = "gea",
                 coordinates = "genetic")$scores
G.gpc <- predict(space, X, metric = "genomic.pca",
                 coordinates = "genetic")$scores

# Display the first two axes, with common limits and equal scaling.
lim <- range(G.gea[, 1:2], G.gpc[, 1:2])
old.par <- par(mfrow = c(1, 2))
plot(G.gea[, 1:2], asp = 1, pch = 19, cex = 0.7,
     xlim = lim, ylim = lim, col = "steelblue",
     xlab = "GEA1", ylab = "GEA2", main = "GEA space")
plot(G.gpc[, 1:2], asp = 1, pch = 19, cex = 0.7,
     xlim = lim, ylim = lim, col = "seagreen",
     xlab = "GPC1", ylab = "GPC2", main = "Genomic PCA")
par(old.par)
}
\keyword{multivariate}
