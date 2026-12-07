\name{read.geno}
\alias{read.geno}

\title{read a file in the \code{\link{geno}} format}
\description{
Read a file in the \code{\link{geno}} format.
}
\usage{
read.geno(input.file)
}

\arguments{
\item{input.file}{
A character string containing a path to the input file,
a genotypic matrix in the \code{geno} format.
}
}
\value{
\item{R}{
A matrix containing the genotypes with one line for each individual and one 
column for each SNP.
}
}
\author{
    Eric Frichot
}
\seealso{
\code{\link{write.geno}}
\code{\link{geno}}
\code{\link{snmf}}
\code{\link{geno2lfmm}}
\code{\link{lfmm2geno}}
\code{\link{ancestrymap2geno}}
\code{\link{ped2geno}}
\code{\link{vcf2geno}}
}
\examples{
(function() {
    # All generated files belong to this example's newly created directory.
    example.dir <- tempfile("LEA-readGeno-")
    if (!dir.create(example.dir)) stop("Cannot create example directory")
    old.wd <- getwd()
    on.exit({
        setwd(old.wd)
        unlink(example.dir, recursive = TRUE)
    }, add = TRUE)
    setwd(example.dir)

    # tutorial contains 400 SNPs for 50 individuals.
    # One environmental predictor for 50 individuals.
    data("tutorial", envir = environment())

    # Write R in a file called "genotypes.geno".
    # Create file:    "genotypes.geno".
    write.geno(tutorial.R,"genotypes.geno")

    # Read the file "genotypes.geno".
    R = read.geno("genotypes.geno")
    invisible(NULL)
})()
}


\keyword{read/write}
