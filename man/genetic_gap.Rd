\name{genetic.gap}
\alias{genetic.gap}
\title{Historical Alias for Genomic Offset}
\description{
\code{genetic.gap} is the strict exported alias of \code{\link{genetic.offset}},
with the same seven arguments, S3 result and computation. It has no separate
implementation, methods or deprecation message. See the canonical topic for
the current interface, examples and compatibility changes.
}
\usage{
genetic.gap(input, env = NULL, new.env = NULL, pred.env,
            K = NULL, scale = FALSE, candidate.loci = NULL)
}
\arguments{
  \item{input, env, new.env, pred.env, K, scale, candidate.loci}{
    Arguments of the strict historical alias. See
    \code{\link{genetic.offset}} for their definitions and current usage.}
}
\value{
The same \code{genetic.offset} result object returned by
\code{\link{genetic.offset}}. See that topic for its components and
interpretation.
}
\seealso{\code{\link{genetic.offset}}}
\keyword{multivariate}
