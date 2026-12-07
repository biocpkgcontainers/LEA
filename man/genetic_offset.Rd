\name{genetic.offset}
\alias{genetic.offset}
\alias{print.genetic.offset}
\alias{summary.genetic.offset}
\alias{print.summary.genetic.offset}
\title{Genomic Offsets and the Spectrum of Environmental Displacements}
\description{
Computes genomic offsets associated with environmental changes using
genotype--environment associations (GEA) estimated by latent factor mixed
models (LFMM2). Genomic offsets quantify the magnitude of predicted genetic
changes between current and altered environmental conditions and can be used
to investigate potential maladaptation. The function also provides a spectral
analysis of the main dimensions of predicted genetic change across the
environmental scenarios considered. Users can supply genotype and
environmental data or reuse a previously fitted LFMM2 model.
}
\usage{
genetic.offset(input, env = NULL, new.env = NULL, pred.env,
               K = NULL, scale = FALSE, candidate.loci = NULL)
\method{print}{genetic.offset}(x, digits = max(3L, getOption("digits") - 3L), ...)
\method{summary}{genetic.offset}(object, ...)
\method{print}{summary.genetic.offset}(x,
    digits = max(3L, getOption("digits") - 3L), ...)
}
\arguments{
  \item{input}{A finite numeric genotype matrix, a genotype file readable
  by \code{\link{read.lfmm}}, or a fitted \code{lfmm2Class} object returned
  by \code{\link{lfmm2}}. Raw genotype data must not contain missing
  values or missing codes 9 and -9. An \code{adaptive.space} object is
  not a supported input.}
  \item{env}{Fitting environments: a numeric matrix, numeric data frame,
  or file readable by \code{\link{read.env}}. Required for raw genotype
  input, with at least two rows and matching genotype rows. For an existing
  fit, the original training environments may be supplied for consistency
  checks, or omitted if \code{new.env} is supplied.}
  \item{new.env}{Current environments (the starting conditions for the
  offsets), in the same supported numeric forms as \code{env}. Defaults
  to the supplied \code{env}. An existing fit does not store individual
  training environments; supply \code{new.env} or the original \code{env}.}
  \item{pred.env}{New or future environments, in the same supported numeric
  forms. Required. Rows must be paired with those of \code{new.env}; the
  two sets must have the same number of rows. A single row is not recycled.
  If both sets have row names, these must agree in order.}
  \item{K}{Number of latent factors, a single positive integer required
  for raw-data fitting. For an existing fit, \code{NULL} uses its K;
  an explicitly supplied value must agree with the fit. K adjusts for latent
  confounding, not the number of adaptive traits or spectral axes.}
  \item{scale}{A single logical value. With raw data, \code{TRUE} standardizes
  fitting, current and future environments using the means and sample
  standard deviations of the fitting data. Constant fitting columns are
  not allowed in this case. With an existing fit, use \code{FALSE} and
  supply environments consistent with the fitted model.}
  \item{candidate.loci}{By default, \code{NULL} uses all fitted loci.
  Alternatively, supply a nonempty vector of distinct positive integer
  locus indices in the fitted range. With an existing fit, this requires
  individual GEA coefficients retained by \code{effect.sizes = TRUE}.}
  \item{x, object}{An object of class \code{genetic.offset}, or for the
  summary print method, an object of class \code{summary.genetic.offset}.}
  \item{digits}{Number of significant digits for printing, an integer
  between 1 and 22.}
  \item{...}{Additional generic arguments, currently unused.}
}
\details{
\subsection{Definition and biological interpretation}{
Let B be the L-by-d matrix of GEA coefficients for L fitted loci and
d environmental predictors, and let
\eqn{C_b=B^T B/L}{Cb = crossprod(B)/L} be the GEA metric.
For a current environment x and a new environment x*, write
\eqn{h=x^*-x}{h = x* - x} for their difference in the fitted predictor
coordinates. The geometric genomic offset is
\deqn{\mathrm{GO}(h)=h^T C_b h=\frac{1}{L}\sum_{\ell=1}^{L}(b_\ell^T h)^2.}{GO(h) = h' Cb h = sum((B h)^2)/L.}
It measures the mean squared predicted genetic change across loci, in the
scale of the genotype data (for example, allele counts or allele
frequencies). The function returns this complete quadratic quantity, not
its square root. Environmental changes of similar magnitude can lead to
different offsets because their directions have different GEA effects.
Consistent allele recoding leaves the metric unchanged.

Under appropriate models of local adaptation and stabilizing selection,
genomic offset can be related to expected loss of log-relative fitness
(Gain et al., 2023). It is not by itself a quantitative estimate of
fitness or realized population vulnerability. Its biological relevance
depends on genetic architecture, environmental predictors and selection.
Departures from adaptive equilibrium, phenotypic plasticity, genotype-by-
environment interactions and spatial variation in selection can affect
predictions. Whenever possible, evaluate offsets using independent
biological data, such as fitness measurements in common-garden or
reciprocal transplant experiments.
}
\subsection{Computing genomic offsets}{
The function can fit an LFMM directly from genotype data and fitting
environments, or reuse an object returned by \code{\link{lfmm2}}.
The latter avoids refitting the model. The fitting environments need
not be the same as the starting environments for prediction. For example,
a model fitted to genotyped samples can be used to calculate offsets
between paired environmental conditions at other locations.

Current and future rows must correspond to the same individuals or
locations in matching order. Row pairing without identifiers remains
the caller's responsibility. If original fitting data are supplied with
an existing fit, available design and moment information is checked;
matching moments do not establish the identity of the training rows.

With all loci, the GEA metric stored in an LFMM2 object suffices, even
when \code{effect.sizes = FALSE}. Older fits without the stored metric
can be used if their individual coefficients are retained. For locus
subsets, retain coefficients explicitly with \code{effect.sizes = TRUE}.
A supplied model is never automatically refitted, and an error is
reported if the required information is absent or contradictory.
It is not necessary to construct an adaptive space before computing
genomic offsets.
}
\subsection{Standardization and environmental transformations}{
With raw data and \code{scale = TRUE}, the same fitting means and sample
standard deviations are used to transform all three environmental data
sets. Standardization may slightly change offsets because LFMM2 uses
ridge regularization. Without regularization, and under appropriate
identifiability conditions, a consistent invertible rescaling of the
predictors and their effects leaves the quadratic offset unchanged.
Rescaling prediction data alone does not have this property.

For an existing fit, \code{scale = TRUE} is not allowed. Use the same
units and external preprocessing as for fitting. The function does not
infer how the original data were standardized; \code{scale = FALSE}
means no standardization by this call, not that the data have never
been standardized.

For named fits, predictor names must match and are aligned to the
fitted order. Unnamed or ambiguous fitted designs require explicit
positional matrices; raw-data calls also accept unnamed endpoint
matrices in fitting column order. For formula-based fits, supply
ordinary numeric data frames of the original variables. Stored supported
formula transformations are applied separately to each endpoint before
subtraction, for example \code{log(future) - log(current)}, not
\code{log(future - current)}. See \code{\link{lfmm2}} for supported terms.
Inputs, transformed predictors and displacements must be finite.
}
\subsection{Selecting loci for prediction}{
Selecting loci for genomic offset prediction is not necessarily the same
as identifying candidate loci in genome scans for natural selection.
Under polygenic adaptation, many loci with individually weak environmental
effects may collectively provide substantial information about local
adaptation. Selecting loci with stronger evidence of association may
improve predictions (Gain et al., 2023), but overly stringent significance
thresholds may exclude relevant genetic variation. Locus selection for
prediction involves a bias--variance trade-off, ideally evaluated using
independent fitness or performance data.

Use all fitted loci as a reference analysis and compare relevant subsets
when appropriate. With \code{candidate.loci}, the metric is computed
from the selected rows of B and divided by the number of selected loci
(including the case of one locus), not by the total number fitted.
Consequently, offset magnitudes from different sets need not be directly
comparable as measures of predictive performance. The same fitted model
can be reused for several subsets if individual coefficients are available.
}
\subsection{Spectral analysis of genomic offsets}{
Let H be the m-by-d matrix of environmental displacements, with one
row per paired observation. The displacement spectrum is defined by
\deqn{M_h=\frac{H^T H}{m},\qquad C_{b,h}=M_h^{1/2} C_b M_h^{1/2}.}{Mh = crossprod(H)/m; Cb,h = sqrt(Mh) Cb sqrt(Mh).}
Here the square root is the symmetric positive semidefinite matrix
square root. The uncentered second moment retains systematic changes
shared by populations. For example, if all populations experience the
same increase in temperature and no other change, the covariance of
the displacements is zero, although their offsets may be substantial.
The second moment is defined even for a single displacement.

The eigenvalues of \eqn{C_{b,h}}{Cb,h} decompose the mean genomic offset:
\deqn{\overline{\mathrm{GO}}=\frac{1}{m}\sum_{i=1}^{m}\mathrm{GO}_i=\mathrm{tr}(C_b M_h)=\sum_j\lambda_j.}{mean(GO) = trace(Cb Mh) = sum(lambda).}
The contributions \eqn{p_j=\lambda_j/\sum_k\lambda_k}{p_j = lambda_j/sum(lambda)}
are proportions of mean offset associated with the spectral axes.
The participation ratio
\deqn{r_{\mathrm{eff}}=1/\sum_j p_j^2}{r_eff = 1/sum(p^2)}
measures their effective dimensionality. These quantities depend on the
environmental scenarios and the set of loci considered. If the total
offset is zero, contributions and effective rank are undefined and
returned as \code{NA}. Numerical rank, participation ratio and the
99\% axis count in summaries are descriptive; they do not truncate
offsets or identify a number of causal traits.
}
\subsection{Comparing GEA, genomic PCA and offset spectra}{
The three analyses describe complementary aspects of GEA effects:
\itemize{
  \item GEA: \eqn{C_b}, genetic sensitivity to unit environmental
  displacements in the fitted predictor coordinates.
  \item Genomic PCA: \eqn{\Sigma_x^{1/2}C_b\Sigma_x^{1/2}}{sqrt(Sigma_x) Cb sqrt(Sigma_x)},
  environmentally associated genetic variation across the reference
  environments, where \eqn{\Sigma_x}{Sigma_x} is their sample covariance.
  Its nonzero eigenvalues are those of a PCA of the genetic values fitted
  by the environmental component of the LFMM, with eigenvalues divided by L.
  \item Genomic offset: \eqn{M_h^{1/2}C_bM_h^{1/2}}{sqrt(Mh) Cb sqrt(Mh)},
  contributions to mean genomic offset for the specified displacements.
}
See \code{\link{adaptive.space}} for the first two analyses. Their
ordered spectral contributions and effective ranks can be compared,
but the axes with the same index do not generally represent the same
directions. In particular, concentration of the reference spectrum does
not imply that the same axes capture all future offsets.
}
\subsection{Visualizing genetic displacements (advanced use)}{
The matrix \code{projection$coordinates} contains genetic coordinates
T for the supplied displacements, ordered by the displacement spectrum.
For a coefficient factor F satisfying \eqn{F^T F=C_b}{crossprod(F) = Cb}
and a complete orthogonal right singular basis V of \eqn{HF^T}{H F'},
the coordinates are
\deqn{T=(HF^T)V}{T = (H F') V}
with zero columns appended when needed. In exact arithmetic,
\deqn{\mathrm{GO}_i=\sum_j T_{ij}^2,\qquad \lambda_j=\frac{1}{m}\sum_i T_{ij}^2.}{GO_i = sum(T[i, ]^2); lambda_j = mean(T[, j]^2).}
In the complete coordinate system, the origin corresponds to no predicted
genetic change. Plotting the first
two coordinates (with equal axis scaling) shows the directions and
magnitudes of predicted genetic changes captured by the two predominant
axes. The squared distance to the origin in this plane is only the
contribution of these two axes, not generally the full offset.
The second moment of T is diagonal in exact arithmetic; this is an
uncentered analysis, and the coordinate means need not be zero.
Signs and bases within repeated eigenspaces are nonunique.

The axes are specific to the displacements supplied in this call. They
do not generally coincide with the GEA or genomic PCA axes. They describe
changes, not the positions of current or future environments, and should
not be interpreted as causal traits or individual environmental loadings.
For projections of environmental observations in a fixed reference space,
use \code{\link{predict.adaptive.space}}. Use the complete \code{offset}
vector for ordinary genomic offset analyses.
}
\subsection{Numerical information (advanced use)}{
All d numerical eigenvalues and coordinate columns are returned, including
weak positive and dimension-forced zero modes. No whitening or inverse
of Mh is needed. The stored factor and rotation are the primary
representation; coordinates are evaluated from the factorized product.
The optional explicit map is a secondary rounded representation.

The diagnostics report measured consistency checks on the metric,
spectral reconstruction, offset reconstruction and coordinate second
moments. They are not a new a posteriori B1 certificate or a uniform
relative-error guarantee. Mandatory failures raise errors. The statuses
\code{ok}, \code{limited} and \code{structural.zero} of
\code{diagnostics$projection$status} all pass mandatory checks. A limited
axis may have poor relative energy or separation resolution despite
accurate global reconstruction. A structural-zero witness establishes a
null application while retaining a positive numerical spectral value;
it is not threshold-based truncation.

The secondary map has independent status \code{ok}, \code{limited} or
\code{unavailable}; it is \code{NULL} if unavailable. Its checks concern
only the supplied displacements and do not certify its use for new
scenarios. Consult \code{diagnostics$projection$axis} for per-axis
checks and \code{diagnostics$projection$map} for map information.
Numerical-range or precision failures are explicit. Numerical checks do
not measure uncertainty in GEA estimates or biological predictions.
}
\subsection{Display and compatibility}{
\code{print} reports the mean offset, spectral ranks and the number of
axes accounting for at least 99\% of mean offset. \code{summary} also
reports descriptive statistics, the complete spectrum and calculation
information. Neither method refits or recomputes spectral geometry.
Print methods return their input invisibly.

For compatibility, the former function name \code{genetic.gap} remains
an alias. Historical fields \code{distance} and \code{vectors} are no
longer returned, and the former centered-coefficient eigenvalues are
replaced by the displacement spectrum. A mean absolute predicted change
(RONA-like statistic) can be calculated separately from retained effects;
see the vignette. Older saved plain lists are not automatically converted
to the new S3 class.
}
}
\value{
An S3 list of class \code{genetic.offset} with the following components:
\describe{
  \item{\code{offset}}{Vector of m complete nonnegative quadratic offsets,
  retaining displacement row names when available.}
  \item{\code{mean.offset}}{Mean of the individual offsets.}
  \item{\code{displacement.second.moment}}{d-by-d uncentered second moment
  of displacements, with predictor names when available.}
  \item{\code{eigenvalues}}{All d eigenvalues of the displacement spectrum,
  in decreasing order.}
  \item{\code{trace}}{Sum of the eigenvalues, numerically checked against
  the mean offset.}
  \item{\code{proportion}, \code{cumulative}}{Relative spectral contributions
  and cumulative contributions. Both are length-d NA vectors when the
  trace is zero.}
  \item{\code{rank}}{Numerical spectral rank (zero for zero trace).}
  \item{\code{spectral.effective.rank}}{Participation ratio (NA for zero trace).}
  \item{\code{projection}}{A list with \code{coordinates} (m-by-d matrix T),
  \code{factor} (r-by-d matrix F), \code{rotation} (r-by-r matrix V), and
  \code{map} (d-by-d secondary map or NULL). Here r is the number of rows
  of F. Spectral columns use Axis identifiers; predictor and displacement
  names are preserved where available.}
  \item{\code{diagnostics}}{Spectral and projection consistency checks,
  including trace comparisons, tolerances and \code{projection} diagnostics.}
}
Calculation information is stored in \code{attr(result, "fit.info")}:
version, numbers of displacements and predictors, loci used and total loci,
locus selection, K, input mode, predictor names and standardization
information. Original preprocessing is not inferred for an existing fit.

\code{summary} returns a list of class \code{summary.genetic.offset}, with
\code{fit.info}, \code{dimensions}, \code{offset.summary} (minimum,
first quartile, median, mean, third quartile, maximum), \code{spectrum}
(a data frame with axis, eigenvalue, proportion and cumulative columns),
\code{trace}, \code{rank}, \code{spectral.effective.rank}, \code{axes99}
and concise \code{diagnostics}. Quartiles use the usual type-7 quantile;
\code{axes99} is NA if the trace is zero. Individual offsets and
coordinates remain in the original result, not in the summary.
}
\seealso{\code{\link{lfmm2}}, \code{\link{lfmm2.test}},
\code{\link{adaptive.space}}, \code{\link{predict.adaptive.space}},
\code{\link{offset_example}}; \code{vignette("LEA", package="LEA")}.}
\references{
Caye K, Jumentier B, Lepeule J, Francois O (2019).
LFMM 2: Fast and accurate inference of gene-environment associations in genome-wide studies.
Molecular Biology and Evolution 36(4), 852--860.

Gain C, Francois O (2021). LEA 3: Factor models in population genetics and ecological genomics with R.
Molecular Ecology Resources 21(8), 2738--2748.

Gain C, Rhone B, Cubry P, Salazar I, Forbes F, Vigouroux Y, Jay F,
Francois O (2023). A Quantitative Theory for Genomic Offset Statistics.
Molecular Biology and Evolution 40(6), msad140.
\doi{10.1093/molbev/msad140}.
}
\examples{
data("offset_example", package = "LEA")
Y <- offset_example$geno
X <- offset_example$env
future <- offset_example$env.pred
colnames(X) <- colnames(future) <- paste0("env", seq_len(ncol(X)))

# Compute genomic offsets for all fitted loci.
# Retain individual GEA effects for later locus selection.
fit <- lfmm2(Y, X, K = 2, effect.sizes = TRUE)
go <- genetic.offset(fit, new.env = X, pred.env = future)
GO <- go$offset
print(go)
summary(go)
head(GO)
hist(GO, breaks = 20, col = "lightblue", main = "",
     xlab = "Genomic offset")

# Alternatively, fit the model and calculate offsets in one call.
go.raw <- genetic.offset(Y, env = X, pred.env = future, K = 2)
head(go.raw$offset)

# Compare offsets with squared environmental distances.
# In this simulated data set, env1 and env2 are especially relevant
# to adaptation. Their distance is a proxy, not measured fitness.
H <- future - X
D.all <- rowSums(H^2)
D.12 <- rowSums(H[, 1:2]^2)
round(c(All = cor(D.all, GO), Env12 = cor(D.12, GO)), 3)
old.par <- par(mfrow = c(1, 2))
plot(D.all, GO, pch = 19, cex = .7, col = "steelblue",
     xlab = "Squared distance (all predictors)", ylab = "Genomic offset")
plot(D.12, GO, pch = 19, cex = .7, col = "steelblue",
     xlab = "Squared distance (env1 and env2)", ylab = "Genomic offset")
par(old.par)

# Compare offsets for different sets of loci from the same fit.
pv <- lfmm2.test(fit, Y, X, full = TRUE,
                 linear = TRUE, genomic.control = TRUE)
ranking <- order(pv$pvalues)
set.seed(123)
loci <- list(Top10 = ranking[1:10], Top100 = ranking[1:100],
             Random100 = sample(ncol(Y), 100))
go.subsets <- lapply(loci, function(idx) {
  genetic.offset(fit, new.env = X, pred.env = future,
                 candidate.loci = idx)$offset
})
go.subsets$All <- GO
round(sapply(go.subsets, cor, y = D.12), 3)
old.par <- par(mfrow = c(2, 2))
for (nm in names(go.subsets)) {
  g <- go.subsets[[nm]]
  plot(D.12, g, pch = 19, cex = .7, col = "steelblue",
       xlab = "Squared distance (env1 and env2)",
       ylab = "Genomic offset", main = nm)
  legend("topleft", sprintf("r = \%.3f", cor(D.12, g)), bty = "n")
}
par(old.par)

# Compare the three ordered spectra for the same fitted loci.
space <- adaptive.space(fit, metric = "both")
spectra <- rbind(GEA = space$gea$proportion,
                 Genomic.PCA = space$genomic.pca$proportion,
                 Offset = go$proportion)
round(100 * spectra, 2)
barplot(100 * spectra, beside = TRUE,
        names.arg = seq_len(ncol(spectra)),
        col = c("steelblue", "seagreen", "darkorange"),
        xlab = "Spectral axis", ylab = "Contribution (\%)",
        legend.text = rownames(spectra),
        args.legend = list(bty = "n"))
round(c(GEA = space$gea$spectral.effective.rank,
        Genomic.PCA = space$genomic.pca$spectral.effective.rank,
        Offset = go$spectral.effective.rank), 2)

# Advanced: visualize the genetic displacements in their own spectrum.
# Each point represents a displacement, not an environmental position.
T <- go$projection$coordinates
GO.2d <- rowSums(T[, 1:2, drop = FALSE]^2)
lim <- range(0, T[, 1:2])
old.par <- par(mfrow = c(1, 2))
plot(T[, 1:2], asp = 1, pch = 19, cex = .7, col = "steelblue",
     xlim = lim, ylim = lim,
     xlab = "Offset axis 1", ylab = "Offset axis 2")
abline(h = 0, v = 0, lty = 3, col = "grey50")
points(0, 0, pch = 3, cex = 1.3)
# Does this plane capture the full offsets for the supplied changes?
lim.go <- range(0, GO, GO.2d)
plot(GO, GO.2d, asp = 1, pch = 19, cex = .7, col = "steelblue",
     xlim = lim.go, ylim = lim.go,
     xlab = "Full genomic offset", ylab = "Two-axis contribution")
abline(0, 1, lty = 2, col = "red")
par(old.par)
round(sum(GO.2d) / sum(GO), 3)

# Compact fits also support all-locus offsets without retaining B.
compact <- lfmm2(Y, X, K = 2, effect.sizes = FALSE)
all.loci <- genetic.offset(compact, new.env = X, pred.env = future)
head(all.loci$offset)
}
\keyword{multivariate}
