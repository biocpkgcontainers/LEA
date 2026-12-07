\name{lfmm2.test}
\alias{lfmm2.test}

\title{Genotype--Environment Association Tests Using Latent Factor Mixed Models}

\description{
Performs genotype--environment association tests using latent factors
estimated by \code{\link{lfmm2}}. Associations between genetic variation
and environmental variables or phenotypic traits are tested using linear
or generalized linear models, accounting for confounding effects such as
population genetic structure. Tests can be performed for each fitted
predictor conditional on the others, or jointly for all predictors in
linear models.
}

\usage{
lfmm2.test(object, input, env, full = FALSE,
           genomic.control = TRUE, linear = TRUE,
           family = binomial(link = "logit"))
}

\arguments{
  \item{object}{An object of class \code{lfmm2Class} returned by
  \code{\link{lfmm2}}.}
  \item{input}{A numeric genotype matrix (individuals or populations by
  loci) or a path to a genotype file in LFMM format. Missing genotypes
  must be imputed before analysis (see \code{\link{impute}}).}
  \item{env}{A numeric matrix, a data frame containing only numeric
  columns, or a path to an environmental file in \code{\link{env}}
  format. Missing values are not allowed. Supply the same environmental
  predictor values and individual order as at model fitting.}
  \item{full}{A logical value. If \code{FALSE} (default), test each fitted
  environmental predictor conditional on the others. If \code{TRUE},
  test the joint contribution of all fitted predictors, with one p-value
  per locus. Joint tests require \code{linear = TRUE}.}
  \item{genomic.control}{A logical value indicating whether p-values
  should be calibrated using genomic control (default: \code{TRUE}).}
  \item{linear}{A logical value. Use linear models if \code{TRUE}
  (default), or generalized linear models if \code{FALSE}.}
  \item{family}{The error distribution and link function for generalized
  linear models. The default is \code{binomial(link = "logit")}, which,
  for the numeric responses used here, requires values between 0 and 1.
  Choose a family appropriate for the response. Ignored when
  \code{linear = TRUE}.}
}

\details{
\subsection{Model fitting and association testing}{
Latent factor estimation and association testing are separate steps.
Latent factors can be estimated from a subset of loci, for example after
linkage disequilibrium (LD) pruning, and subsequently used to test a
larger set of quality-filtered loci. Retaining individual GEA coefficients
in the fitted object is not required for association testing.

The genotype matrices must contain the same individuals or populations
in the same order. Supply the same environmental predictor values as at
fitting. Users are responsible for ensuring this consistency.
}

\subsection{Individual and joint association tests}{
Individual tests (\code{full = FALSE}) assess whether the regression
coefficient of each fitted predictor is zero, conditional on the other
predictors and the estimated latent factors. Joint tests
(\code{full = TRUE}) assess whether all environmental regression
coefficients at a locus are zero. Joint tests use F-statistics obtained
from regression after removing the effects of latent factors from both
genotypes and predictors.

Joint tests are particularly useful for identifying loci associated with
environmental variation as a whole, including when predictors are
correlated. They do not identify which predictor is associated with a
locus. Individual tests are more appropriate for investigating specific
predictors.

Adjusted partial R-squared values provide a complementary measure of
model fit for joint tests. The adjustment penalizes additional
environmental predictors that do not sufficiently improve model fit,
which is useful in studies involving numerous bioclimatic variables.
It does not resolve multicollinearity or measure predictive performance
on independent data.
}

\subsection{Genomic control}{
Genomic control calibrates p-values for residual inflation or deflation
of test statistics after accounting for latent factors. For individual
tests, a genomic inflation factor (GIF) is estimated separately for each
predictor by comparing the median of squared test statistics across loci
with the median of a chi-squared distribution with one degree of freedom.
For joint tests, a single GIF is estimated by comparing the median of the
F-statistics with the median of the reference F-distribution.

GIF values above one indicate inflation, whereas values below one
indicate deflation. The test statistics and adjusted R-squared values
returned by the function are not modified by genomic control. The GIF
and the distribution of calibrated p-values are useful diagnostic tools,
but do not guarantee that all confounding effects have been removed or
that false discovery rates are controlled. When the choice of K is
uncertain, compare results for several numbers of latent factors rather
than using the GIF as the sole criterion.
}

\subsection{Regression formulas}{
When the model is fitted using a formula in \code{\link{lfmm2}}, supply
the original numeric environmental data frame in \code{env}. The stored
formula is automatically reused to select and transform the predictors
in the fitted order. Individual tests concern the fitted terms, which
may include transformed predictors. For example, with
\code{~ x1 + I(x1^2) + x2}, the quadratic term is tested conditional on
the linear terms and the latent factors. For formula-based fits,
non-estimable environmental coefficients produce an error.
}

\subsection{Multiple testing}{
P-values can be adjusted for multiple testing using
\code{\link[stats]{p.adjust}}, for example with the Benjamini--Hochberg
procedure. For individual tests, the family of hypotheses to be corrected
depends on the scientific question. Correction within each predictor is
not equivalent to correction across all predictor--locus associations.
Selection of candidate loci for investigating signatures of natural
selection should be distinguished from selection of loci for predictive
analyses such as \code{\link{genetic.offset}}.
}
}

\value{
A list containing the following components. Let d be the number of fitted
environmental predictors and L the number of loci tested (which need not
be the number used to estimate the latent factors).

\item{pvalues}{For joint tests, a vector of L p-values. For individual
  tests with several predictors and loci, a matrix with d rows and L
  columns for linear models, or L rows and d columns for generalized
  linear models. For linear models with one predictor, the result is
  generally an L by 1 matrix with genomic control or a vector without
  genomic control. Singleton dimensions may be simplified.}
\item{zscores}{Uncalibrated individual test statistics, returned when
  \code{full = FALSE}. These are t-statistics for linear models, and
  z- or t-statistics depending on the generalized linear model. The
  matrix follows the same orientation as the multiple-predictor
  p-values; with a single predictor it has one column and one row per
  locus. Otherwise \code{NULL} for joint tests.}
\item{fscores}{A vector of uncalibrated F-statistics, one per locus,
  returned for joint tests. Otherwise \code{NULL}.}
\item{adj.r.squared}{A vector of adjusted partial R-squared values,
  one per locus, returned for joint association tests. These values
  measure the contribution of environmental predictors to residual
  genetic variation after accounting for latent factors, with a penalty
  for the number of environmental predictors. They are not modified by
  genomic control and may be negative. Otherwise \code{NULL}.}
\item{gif}{A genomic inflation factor for each fitted predictor in
  individual tests, or a single factor for joint tests. \code{NULL}
  when \code{genomic.control = FALSE}.}
}

\author{
Olivier Francois
}

\seealso{
\code{\link{lfmm2}}, \code{\link{lfmm.data}}, \code{\link{impute}},
\code{\link{adaptive.space}}, \code{\link{genetic.offset}},
\code{\link[stats]{p.adjust}}.
}

\references{
Caye K, Jumentier B, Lepeule J, Francois O. (2019).
LFMM 2: Fast and accurate inference of gene-environment associations in
genome-wide studies. Molecular Biology and Evolution, 36(4), 852--860.

Gain C, Francois O. (2021). LEA 3: Factor models in population genetics
and ecological genomics with R. Molecular Ecology Resources, 21, 2738--2748.
\doi{10.1111/1755-0998.13366}.
}

\examples{
data("offset_example", package = "LEA")
Y <- offset_example$geno
X <- offset_example$env
colnames(X) <- paste0("env", seq_len(ncol(X)))

# Estimate latent factors
fit <- lfmm2(Y, X, K = 2)

# Individual association tests
pv.ind <- lfmm2.test(fit, Y, X, full = FALSE,
                     linear = TRUE, genomic.control = TRUE)
dim(pv.ind$pvalues)
pv.ind$gif

# Joint association tests
pv <- lfmm2.test(fit, Y, X, full = TRUE,
                 linear = TRUE, genomic.control = TRUE)
pv$gif

# Distribution of calibrated p-values
hist(pv$pvalues, breaks = 20, col = "lightblue",
     xlab = "p-values", main = "")

# Adjust for multiple testing (nominal FDR of 10 percent)
p.adj <- p.adjust(pv$pvalues, method = "BH")
candidates <- which(p.adj <= 0.10)

# Display association tests and candidate loci
plot(-log10(pv$pvalues), col = "grey", pch = 19, cex = 0.6,
     xlab = "Locus", ylab = "-log10(p-value)")
points(candidates, -log10(pv$pvalues[candidates]),
       col = "red", pch = 19)

# Examine adjusted partial R-squared values
summary(pv$adj.r.squared)
plot(pv$adj.r.squared, -log10(pv$pvalues),
     col = "grey", pch = 19, cex = 0.6,
     xlab = "Adjusted partial R-squared",
     ylab = "-log10(p-value)")

# Fit a model with a quadratic term
X.df <- as.data.frame(X)
fit.quad <- lfmm2(Y, X.df, K = 2,
                 formula = ~ env1 + I(env1^2) + env2)

# Test the joint contribution of the fitted terms
pv.quad <- lfmm2.test(fit.quad, Y, X.df,
                      full = TRUE, linear = TRUE)
}

\keyword{lfmm2}
