\name{lfmm2}
\alias{lfmm2}
\alias{show,lfmm2Class-method}
\alias{print,lfmm2Class-method}
\alias{summary,lfmm2Class-method}
\alias{print.summary.lfmm2}
\alias{lfmm2.test,lfmm2Class-method}

\title{Fitting Latent Factor Mixed Models}

\description{
Latent factor mixed models (LFMMs) describe associations between genetic
variation and environmental variables or phenotypic traits while accounting
for unobserved confounding factors.
The \code{lfmm2()} function estimates latent factors and environmental
regression coefficients using an efficient regularized least-squares
algorithm. The fitted model can be used to perform association tests with
\code{\link{lfmm2.test}}, characterize environmentally associated genomic
variation with \code{\link{adaptive.space}}, and predict genomic offsets
with \code{\link{genetic.offset}}.
Compared with the MCMC algorithm implemented in \code{\link{lfmm}},
\code{lfmm2()} is particularly suitable for large genomic data sets.
}

\usage{
lfmm2(input, env, K, lambda = 1e-5,
      effect.sizes = FALSE, formula = NULL)
}

\arguments{
  \item{input}{A numeric genotype matrix (individuals or populations by loci)
  or a path to a genotype file in LFMM format. Missing genotypes must be
  imputed before analysis (see \code{\link{impute}}).}
  \item{env}{A numeric matrix, a data frame containing only numeric columns,
  or a path to an environmental file in \code{\link{env}} format. Rows must
  correspond to the same individuals or populations, in the same order as
  in \code{input}. Missing values are not allowed.}
  \item{K}{An integer specifying the number of latent factors. A preliminary
  PCA or admixture analysis of the genotype data can help choose this number.}
  \item{lambda}{A positive ridge regularization parameter.}
  \item{effect.sizes}{A logical value indicating whether individual GEA
  coefficients are retained in the fitted object. The GEA metric is computed
  in both cases.}
  \item{formula}{An optional one-sided formula specifying environmental
  predictors and their transformations. Requires a numeric data frame in
  \code{env}. By default, all columns are used in their original order.}
}

\details{
\subsection{Model estimation}{
LFMMs account for confounding effects by jointly estimating environmental
regression coefficients and latent factors. A preliminary analysis of
population structure using \code{\link{pca}} or \code{\link{snmf}} can help
choose \code{K}. Environmental predictors are centered internally, but
are not automatically standardized.
}

\subsection{Regression formulas}{
For example, \code{~ x1 + I(x1^2) + x2} includes a quadratic term for
\code{x1}. Supported terms are numeric variables, positive integer powers
(\code{I(x^k)} with a literal positive integer exponent), logarithms
(\code{log(x)}) and square roots (\code{sqrt(x)}), joined by \code{+}.
Interactions, categorical predictors, arbitrary function calls and
\code{.} are not supported. All columns of the data frame must be numeric.
The resulting predictors must be finite, nonconstant and linearly
independent after centering. No intercept column is added to the fitted
predictor matrix.

The stored formula is automatically reused by \code{\link{lfmm2.test}}.
Supply the original environmental data frame with the same predictor values
and individual order. Consistent preprocessing is required for subsequent
projections and genomic offset calculations.
}

\subsection{GEA metric and spectral analysis}{
Let B be the matrix of estimated genotype--environment association (GEA)
coefficients, with L rows corresponding to loci. The GEA metric is
\eqn{C_b = B^\top B/L}{Cb = crossprod(B)/L}, an uncentered second moment
across loci. It describes the sensitivity of the predicted genetic
component associated with the environment to environmental changes.
The metric is available even when \code{effect.sizes = FALSE}. Retain
individual coefficients to compute genomic offsets using subsets of the
fitted loci.

The \code{summary()} method decomposes the GEA metric into eigenvalues
and eigenvectors. Spectral contributions are the eigenvalues divided by
their sum. The participation ratio, defined as
\eqn{1/\sum_j p_j^2}{1/sum(p^2)}, where \eqn{p_j} is the relative spectral
contribution of axis j, measures the effective dimensionality of the
GEA metric. It is defined for nonzero spectra and requires no spectral
threshold. Spectral contributions do not describe the total variance of the
genotype matrix, and the participation ratio does not count adaptive traits.

Standardizing predictors to unit standard deviation before fitting is
recommended when comparing spectral contributions in different predictor
units. For formula fits, this recommendation concerns the transformed
predictors. See the LEA vignette for biological interpretation and examples.
}
}

\value{
An object of class \code{lfmm2Class} with the following S4 slots:
\describe{
  \item{\code{K}}{Number of latent factors.}
  \item{\code{lambda}}{Ridge regularization parameter.}
  \item{\code{B}}{Matrix of estimated environmental regression coefficients
  (loci by fitted predictors) if \code{effect.sizes = TRUE}; otherwise a
  1-by-1 matrix containing \code{NA}.}
  \item{\code{U}}{Matrix of estimated latent factors
  (individuals or populations by K).}
  \item{\code{V}}{Matrix of corresponding factor loadings (loci by K).}
}

The fitted object also stores information in attributes:
\describe{
  \item{\code{env.spec}}{Specification of the environmental predictors
  and their transformations.}
  \item{\code{fit.info}}{Descriptive information about the fitted model.}
  \item{\code{gea.metric}}{A list containing the GEA metric matrix,
  accessible as \code{attr(fit, "gea.metric")$Cb}.}
  \item{\code{env.moments}}{Means and sample covariance of
  the fitted environmental predictors, used by \code{\link{adaptive.space}}.}
}

The \code{print()} and \code{show()} methods display concise information
about the fitted model and return it invisibly. The \code{summary()} method
returns a list of class \code{summary.lfmm2}, containing model information
and a component \code{gea.spectrum} with the following spectral results:
\describe{
  \item{\code{available}}{Whether the spectrum is available.}
  \item{\code{eigenvalues}}{Eigenvalues in decreasing order.}
  \item{\code{vectors}}{Corresponding eigenvectors in columns.}
  \item{\code{proportion}}{Relative spectral contributions.}
  \item{\code{cumulative}}{Cumulative spectral contributions.}
  \item{\code{axes99}}{Smallest number of leading axes accounting for at
  least 99 percent of the spectrum. This is a descriptive quantity.}
  \item{\code{variables}}{Names of fitted predictors.}
}
Additional diagnostic information is also returned. If the spectrum is
unavailable, \code{available} is \code{FALSE} and \code{reason} explains
why. Spectral proportions and \code{axes99} are undefined for a zero
spectrum. The full spectrum can be accessed even if the printed summary
shows only the leading axes.
}

\author{Olivier Francois}

\seealso{
\code{\link{lfmm2.test}},
\code{\link{adaptive.space}},
\code{\link{genetic.offset}},
\code{\link{lfmm}},
\code{\link{pca}},
\code{\link{snmf}},
\code{\link{impute}},
\code{\link{lfmm.data}},
\link{tutorial}.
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

# Fit an LFMM and retain GEA coefficients
fit <- lfmm2(Y, X, K = 2, effect.sizes = TRUE)

# Display model information and the GEA spectrum
s <- summary(fit)
s

# Extract latent factors, GEA coefficients and the GEA metric
U <- fit@U
B <- fit@B
Cb <- attr(fit, "gea.metric")$Cb

# Display spectral contributions
p <- s$gea.spectrum$proportion
barplot(100 * p, names.arg = seq_along(p),
        xlab = "Spectral axis",
        ylab = "Contribution (\%)")

# Participation ratio (effective spectral dimension)
1 / sum(p^2)

# Fit a model with a quadratic environmental term
X.df <- as.data.frame(X)
names(X.df) <- paste0("env", seq_len(ncol(X.df)))
fit.quad <- lfmm2(Y, X.df, K = 2,
                 formula = ~ env1 + I(env1^2) + env2)
}

\keyword{lfmm2}
\keyword{tutorial}
