\name{tutorial}
\docType{data}
\alias{tutorial}
\alias{tutorial.C}
\alias{tutorial.R}
\title{Example tutorial data sets}
\description{
This data set is composed of a genotypic matrix stored in tutorial.R with 50 
individuals genotyped at 400 SNPs. The last 50 SNPs are correlated with an 
environmental variable recorded in tutorial.C. The data are a subset of the 
data shown in the computer note associated with the package (Frichot and Francois 2015).
}
\format{
Two objects are loaded by \code{data("tutorial")}:
\describe{
\item{tutorial.R}{
A numeric matrix with 50 rows (individuals) and 400 columns (SNPs). The last 50 SNPs are correlated with an environmental variable stored in tutorial.C.
}
\item{tutorial.C}{
A numeric vector of length 50: an environmental variable measured for
the same individuals.
}
}
}
\usage{data("tutorial")}
\keyword{tutorial}
