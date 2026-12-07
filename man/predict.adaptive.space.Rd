\name{predict.adaptive.space}
\alias{predict.adaptive.space}
\title{Projecting Environments into Adaptive Spaces and Computing Genomic Offsets}
\description{
Projects environmental observations into the GEA or genomic PCA space
constructed by \code{\link{adaptive.space}}. The function can be used to
visualize environmentally associated genetic variation, compare current and
future environmental conditions, and compute genomic offsets associated
with environmental changes. Projections use the fitted reference and
estimated genotype-environment associations without refitting the model.
}
\usage{
\method{predict}{adaptive.space}(object, newdata,
    metric = c("genomic.pca", "gea"),
    coordinates = c("genetic", "environmental"),
    type = c("scores", "displacement"),
    reference = NULL, axes = NULL,
    offset = c("full", "support", "selected", "all"), ...)
}
\arguments{
  \item{object}{An object returned by \code{adaptive.space()}.
  The requested metric must have been constructed.}
  \item{newdata}{A numeric matrix or numeric data frame of environmental
  observations, with at least one row. Use the same predictors, units
  and preprocessing as for model fitting. For a fit using a formula,
  supply a numeric data frame containing the original variables.
  See Details for predictor matching.}
  \item{metric}{The projection metric: \code{"genomic.pca"} (default)
  or \code{"gea"}. Only one metric can be used per call.}
  \item{coordinates}{\code{"genetic"} (default) for genetically weighted
  coordinates or \code{"environmental"} for environmental coordinates.}
  \item{type}{\code{"scores"} (default) to project observations relative
  to the fitting mean, or \code{"displacement"} to project environmental
  changes and compute genomic offsets.}
  \item{reference}{For displacements, a numeric matrix or numeric data
  frame prepared in the same way as \code{newdata}. Supply one row for
  a common reference or one row per new observation, in matching order.
  Must be \code{NULL} for scores.}
  \item{axes}{Indices of the axes to return. The default, \code{NULL},
  returns all available axes. Otherwise supply a nonempty vector of
  distinct positive integer indices in the desired order.}
  \item{offset}{For displacements, \code{"full"} (default) computes the
  complete genomic offset. Advanced options are \code{"selected"},
  \code{"support"} and \code{"all"}; see Details. For scores, leave
  this argument at its default (no offset is computed).}
  \item{...}{Must be empty. Additional arguments are not supported.}
}
\details{
\subsection{Projecting environmental observations and changes}{
With \code{type = "scores"}, observations are centered using the
means of the environmental predictors used to fit the LFMM. Current
and future environments can therefore be visualized in the same
adaptive space. New observations are not centered on their own mean.

With \code{type = "displacement"}, the quantity projected is the
change from \code{reference} to \code{newdata}. A single reference
row is used for every new row; otherwise rows are paired in their
supplied order, not by row name. These projections are useful for
studying environmental changes and computing genomic offsets.
}
\subsection{Environmental and genetic coordinates}{
Let B be the L-by-d matrix of GEA coefficients for the fitted loci,
\eqn{C_b=B^T B/L}{Cb = crossprod(B)/L} the GEA metric, and
\eqn{\Sigma_x}{Sigma_x} the sample covariance of the fitted environmental
predictors. Write h as a column vector representing either a centered
environment or a displacement in the fitted predictor coordinates.

For the GEA metric, let \eqn{C_b=P\Lambda P^T}{Cb = P Lambda P'}
be its spectral decomposition. Environmental and genetic coordinates
are respectively
\deqn{z_{\mathrm{env}}=P^T h,\qquad z_{\mathrm{gen}}=\Lambda^{1/2}P^T h.}{z_env = P' h and z_gen = sqrt(Lambda) P' h.}
Genetic coordinates weight the environmental coordinates by the square
roots of the corresponding eigenvalues. They emphasize directions of
large predicted genetic change per unit environmental displacement.

For genomic PCA with full environmental support, let
\eqn{S=\Sigma_x^{1/2}}{S = sqrt(Sigma_x)} denote the symmetric matrix
square root and write
\eqn{C_{b,x}=S C_b S=Q\Lambda_x Q^T}{Cb,x = S Cb S = Q Lambda_x Q'}.
Environmental and genetic coordinates are respectively
\deqn{z_{\mathrm{env}}=Q^T S^{-1}h,\qquad z_{\mathrm{gen}}=\Lambda_x^{1/2}Q^T S^{-1}h.}{z_env = Q' S^(-1) h and z_gen = sqrt(Lambda_x) Q' S^(-1) h.}
For the fitting data, the genetic coordinates correspond to the PCA
scores of allele frequencies fitted by the environmental component
of the LFMM, divided by the square root of L, up to signs and rotations
within tied eigenspaces. For genotypes coded as allele counts, the
fitted values are on the allele-count scale. This PCA excludes the
latent factor component and residual variation. Environmental
coordinates and GEA coordinates are not generally these PCA scores.

With all axes of a complete system, the squared norm of the genetic
coordinates of a displacement is \eqn{h^T C_b h}{h' Cb h} for either
metric. Their axes and lower-dimensional representations generally
differ. Genetic coordinates represent predicted genetic variation,
not observed genotypes or latent adaptive traits.
}
\subsection{Selecting projection axes}{
By default all axes of the available spectral system are returned.
Use \code{axes = 1:2}, for example, to obtain a two-dimensional
representation when at least two axes are available. The threshold,
numerical rank and participation ratio reported by
\code{adaptive.space()} are descriptive and do not automatically
select axes or truncate the spectrum. Axes within tied eigenspaces
are not uniquely identified; a partial selection uses the stored
basis of the corresponding system.
}
\subsection{Computing genomic offsets}{
For environmental displacements, the default option
\code{offset = "full"} computes the complete genomic offset:
\deqn{\mathrm{GO}(h)=h^T C_b h=\Vert Bh\Vert^2/L.}{GO(h) = h' Cb h = sum((B h)^2)/L.}
This quantity measures the mean squared predicted genetic change
across all fitted loci. It includes all environmental directions,
regardless of the axes selected for display, the projection metric
or the choice of environmental or genetic coordinates. The full
offset is recommended for most genomic offset analyses. No square
root is taken. For scores, no offset is returned.

The full offset agrees with \code{\link{genetic.offset}} when the
same estimated effects, loci, predictor units and normalization
are used. That function also provides a spectrum specific to the
environmental displacements, rather than the fitting reference.
Genomic offsets are model-based measures of predicted genetic change,
not direct measurements of fitness loss or realized evolutionary change.
}
\subsection{Environmental transformations and extrapolation}{
Supply finite numeric data in the fitted predictor units. Without a
formula, provide exactly the fitted predictor columns; complete,
unique fitted names are matched to the supplied column names. If the
fitted names are absent or ambiguous, supply an explicit matrix in
fitted order; a warning records this positional assumption. When a
formula was used, supply a numeric data frame of original variables.
The stored formula is applied automatically (see \code{\link{lfmm2}}
for supported transformations). A single new row and predictors
constant across new rows are allowed. Missing or nonfinite values
and invalid transformation domains are not allowed. File paths are
not accepted.

External preprocessing must be reproduced by the user, including
any standardization using fitting means and standard deviations.
For nonlinear transformations, each endpoint is transformed before
computing a displacement. For example, a quadratic predictor gives
\eqn{(x^*)^2-x^2}, not \eqn{(x^*-x)^2}.

Interpret projections beyond the observed environmental range with
caution. The outside-support diagnostic detects departures from a
retained linear environmental subspace. It does not assess the observed
range, ecological plausibility or statistical uncertainty.
}
}
\section{Reduced-dimensional offsets and environmental support (advanced use)}{
When environmental associations are concentrated along a few major
gradients, users may wish to assess how much of the predicted genetic
change is associated with these directions. The option
\code{offset = "selected"} computes the sum of squared genetic
coordinates along the selected axes, even when environmental coordinates
are requested for display. Comparing selected and full offsets helps
assess whether a lower-dimensional representation captures the genetic
changes associated with particular displacements. A high cumulative
spectral contribution in the fitting reference does not guarantee a
good approximation for every new displacement.

When the environmental covariance is singular or numerically of reduced
rank, genomic PCA uses the environmental subspace retained according to
\code{tol$support} in \code{adaptive.space()}. It retains environmental
covariance eigenvalues strictly greater than this relative tolerance
multiplied by the largest eigenvalue. No ridge is added. The supported
system has its own spectrum; the full constructor spectrum remains
unchanged. If positive environmental modes are omitted, the PCA
interpretation concerns the environmental genomic component projected
onto that support. Small discarded environmental variances can still
carry substantial genetic contributions. GEA uses all d axes, and
full genomic PCA uses d axes; supported genomic PCA uses the retained
environmental dimension r. With zero support, genomic PCA scores have
zero columns and support and selected offsets are zero, although the
full offset can be positive. Zero genetic weights give zero genetic
scores without removing the environmental axes.

Let Pi denote the orthogonal projector onto the retained environmental
support. The option \code{offset = "support"} computes
\eqn{(\Pi h)^T C_b(\Pi h)}. It requires the fitting covariance even
for GEA. The option \code{offset = "all"} returns full, support and
selected offsets together. Only requested offsets are returned.
All axes give selected = full for a complete system, or selected =
support for a supported genomic PCA system, in exact arithmetic.
A partial selection gives a nonnegative contribution bounded by the
offset of its own system. There is no general ordering between support
and full offsets.

For support or all, write \eqn{u=\Pi h} and \eqn{v=h-u}. Then
\deqn{h^T C_b h=u^T C_b u+v^T C_b v+2u^T C_b v.}{full = support + perp + cross.}
The last term can be negative. The terms \code{perp} and \code{cross}
are available in \code{diagnostics$decomposition}. Their numerical
accumulation bounds refer to the calculated operands, not separately
certified ideal projector components.

For historical LFMM2 fits, missing fitting moments can be recovered
by supplying the original training environment to \code{adaptive.space()}.
Matching moments cannot verify the identity of training rows. A valid
GEA metric suffices for GEA displacements with full or selected offsets
without fitting moments; centered scores require the fitting mean, and
genomic PCA requires the covariance. The cached GEA metric supports
quadratic offsets without retained locus-specific coefficients, but
cannot recover locus-wise predictions or mean absolute genetic changes.
}
\section{Numerical accuracy (advanced use)}{
Projection maps, scores and offsets undergo conditional a posteriori
numerical checks against the represented fitted quantities. The
results are available in \code{diagnostics$precision}. The full genetic
map targets Cb for complete systems and Pi Cb Pi for supported genomic
PCA, where Pi is the orthogonal projector onto the represented retained
basis. In a supported system the per-mode \code{coordinate.energy}
and \code{weak.energy} checks use A Cb A, with A the numerical retained
basis times its transpose; the global reconstruction also bounds the
correction to Pi Cb Pi. They are not corrected per-mode bounds against Pi.

The \code{absolute} and \code{operator.upper.bound} records describe
numerical enclosures, not raw observed residuals;
\code{evaluation.bound} accounts for residual-evaluation error.
\code{normalized} expresses bounds relative to policy scales and is
not a uniform relative-error guarantee. Interpret scaled reconstruction
bounds together with \code{scale$metric.binary.exponent} (multiply by
2 to that exponent). Accumulation records can contain logarithmic
bounds (\code{error.log2}, \code{relative.log2}) when a scalar bound
is not representable. Detailed controls are in \code{budget.components}.

The acceptance tolerance \code{allowed.bound$normalized} is a proposed
numerical policy, not a universal a priori error bound or a
production-calibrated budget. Successful calls report
\code{status = "passed_proposed_budget"} and
\code{allowed.bound$calibrated = FALSE}. Failure of a required
numerical check causes an explicit error (certificate failures use
condition class \code{adaptive.b1.error}). The controls for returned
full, support and selected offsets are in
\code{offset.error.bound$returned.offsets}; a complete-map bound must
not be transferred to a partial selection.

These checks are conditional on binary64/IEEE arithmetic, nearest-even
rounding, gradual underflow and the compensated and conservative
bound calculations. They start from the represented prepared input,
not from raw data or an exact biological model. They do not quantify
uncertainty in the estimated GEA coefficients, ensure uniformly small
relative errors near zero offsets, or guarantee biological validity.
The outside-support flag is not an offset-error bound. Successful
execution on one R/BLAS installation does not certify other platforms.
}
\value{
A named list containing:
\describe{
  \item{\code{scores}}{An m-by-a matrix of projected coordinates, where
  m is the number of new observations and a the number of returned axes.
  Matrix dimensions are retained for single rows or axes.}
  \item{\code{metric}, \code{axis.system}, \code{coordinates},
  \code{type}, \code{axes}, \code{offset}}{The resolved choices.
  The axis system is \code{"gea"}, \code{"genomic.pca"} or
  \code{"genomic.pca.supported"}. Axis order is preserved.}
  \item{\code{loadings}}{The d-by-a projection map applied on the right
  of prepared rows, including genetic weights for genetic coordinates.}
  \item{\code{environmental.directions}}{The d-by-a unweighted
  environmental reconstruction directions, not inverses of genetic
  loadings.}
  \item{\code{spectrum}}{Spectral information for the projection system
  and selected axes (see below).}
  \item{\code{reference.info}}{Fitting reference information, including
  availability, environmental mean, covariance and design information.}
  \item{\code{offsets}}{For displacements, a list of m-length vectors
  named \code{full}, \code{support} or \code{selected}, as requested
  (in this order for all). For scores, \code{NULL}.}
  \item{\code{provenance}}{Origin of the metrics and reference data,
  including predictor matching for the projection.}
  \item{\code{diagnostics}}{Numerical checks (\code{precision}),
  environmental support (\code{support}), departures from that support
  (\code{outside.support}), offset availability (\code{offsets}), and
  the offset decomposition (\code{decomposition}) when requested.
  Unavailable diagnostic records are not negative flags; see their
  reason fields.}
}
The spectral information contains:
\describe{
  \item{\code{eigenvalues.system}, \code{eigenvalues.selected}}{Eigenvalues
  of the available system and selected axes, respectively.}
  \item{\code{proportion.system}, \code{proportion.selected}}{Relative
  spectral contributions of the system and selected axes, respectively.
  Selected proportions are not renormalized.}
  \item{\code{cumulative.system}}{Cumulative spectral contributions.}
  \item{\code{rank.system}}{Numerical rank of the spectrum, distinct
  from the retained environmental dimension in \code{diagnostics$support$rank}.}
  \item{\code{axes.threshold.system}}{Number of axes reaching the
  cumulative contribution threshold.}
  \item{\code{spectral.effective.rank.system}}{Participation ratio.}
}
A nonempty zero-trace spectrum has rank zero and undefined (NA)
relative and cumulative contributions, threshold count and participation
ratio. Projection does not modify the adaptive-space object or its spectra.
}
\seealso{
\code{\link{adaptive.space}}, \code{\link{lfmm2}},
\code{\link{genetic.offset}}, \code{\link[stats]{predict}}.
}
\examples{
data("offset_example", package = "LEA")
Y <- offset_example$geno
X <- offset_example$env
X.pred <- offset_example$env.pred
colnames(X) <- colnames(X.pred) <- paste0("env", seq_len(ncol(X)))

# Construct both adaptive spaces
fit <- lfmm2(Y, X, K = 2, effect.sizes = FALSE)
space <- adaptive.space(fit, metric = "both")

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

# Compare environmental and genetic coordinates in genomic PCA
E.gpc <- predict(space, X, metric = "genomic.pca",
                 coordinates = "environmental")$scores
old.par <- par(mfrow = c(1, 2), cex.main = 0.8)
plot(E.gpc[, 1:2], asp = 1, pch = 19, cex = 0.7,
     xlab = "Axis 1", ylab = "Axis 2",
     main = "Environmental coordinates")
plot(G.gpc[, 1:2], asp = 1, pch = 19, cex = 0.7,
     xlab = "Axis 1", ylab = "Axis 2",
     main = "Genetic coordinates")
par(old.par)

# Project future environments into the same adaptive genomic space
G.future <- predict(space, X.pred, metric = "genomic.pca",
                    coordinates = "genetic")$scores
lim <- range(G.gpc[, 1:2], G.future[, 1:2])
plot(G.gpc[, 1:2], asp = 1, pch = 19, cex = 0.7,
     xlim = lim, ylim = lim, col = "steelblue",
     xlab = "GPC1", ylab = "GPC2")
points(G.future[, 1:2], col = "darkorange", pch = 19, cex = 0.7)
# Arrows show paired environmental changes, not evolutionary trajectories
idx <- seq(1, nrow(X), by = 10)
arrows(G.gpc[idx, 1], G.gpc[idx, 2],
       G.future[idx, 1], G.future[idx, 2],
       length = 0.06, col = "grey40")
legend("topright", c("Current", "Future"),
       col = c("steelblue", "darkorange"), pch = 19, bty = "n")

# Compute full genomic offsets (default)
change <- predict(space, X.pred, reference = X,
                  type = "displacement")
GO <- change$offsets$full
summary(GO)
hist(GO, breaks = 20, col = "lightblue",
     xlab = "Genomic offset", main = "")

# Advanced: assess the contribution of the first two genomic PCA axes
change.2d <- predict(space, X.pred, reference = X,
                     metric = "genomic.pca", type = "displacement",
                     axes = 1:2, offset = "all")
GO.full <- change.2d$offsets$full
GO.selected <- change.2d$offsets$selected
lim <- range(c(0, GO.full, GO.selected))
plot(GO.full, GO.selected, asp = 1, pch = 19, col = "grey",
     xlim = lim, ylim = lim,
     xlab = "Full genomic offset", ylab = "Two-axis genomic offset")
abline(0, 1, lty = 2, col = "red")

# Advanced: inspect numerical certification status
change$diagnostics$precision$status
change$diagnostics$precision$allowed.bound$calibrated
}
\keyword{multivariate}
