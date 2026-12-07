\name{offset_example}
\docType{data}
\alias{offset_example}
\title{Example data for genetic offset analysis}
\description{
The data set is composed of a genotypic matrix stored in a lfmm format (geno) containing 200 
individuals genotyped at 510 SNPs, a matrix with 4 correlated environmental variables measured for each individual in the env format, and a matrix with the same 4 variables after environmental change (env.pred). 
}
\format{
A list named \code{offset_example} with three matrix components:
\describe{
\item{geno}{
An integer matrix with 200 rows (individuals) and 510 columns (SNPs),
in lfmm format.
Diploid genotypes coded as 0, 1, or 2 copies of the reference allele.
}
\item{env}{
A numeric matrix with 200 rows and 4 columns: correlated environmental
variables measured for the genotyped individuals.
}
\item{env.pred}{
A numeric matrix with 200 rows and 4 columns: the same variables
predicted for the same individuals after environmental change.
}
}
}
%\usage{offset_example}
\keyword{offset_example}
