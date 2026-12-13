\name{kern.compreg}
\alias{kern.compreg}

\title{
The kernel regression with compositional predictors
}

\description{
The kernel regression with compositional predictors.
}

\usage{
kern.compreg(xnew, y, x, trans = "alfa", a = seq(0.1, 1, by = 0.1),
h = seq(0.1, 1, length = 10), type = "gauss", ncores = 1)
}

\arguments{
\item{xnew}{
A matrix with the new compositional predictor variables whose response is to
be predicted. Zeros are allowed.
}
\item{y}{
A numerical vector or a matrix with the responses.
}
\item{x}{
A matrix with the available compositional predictor variables whose response is to
be predicted. Zeros are allowed.
}
\item{trans}{
The transformation to apply, "alfa" (Tsagris et al., 2011), "bc" (Greenacre, 2009),
"ait" (Clarotto et al., 2022), or "chi" (Greenacre, 2024).
}
\item{a}{
The value(s) of \eqn{\alpha}. Either a single value or a vector of values.
As zero values in the compositional data are allowed, you must be careful
to choose strictly positive vcalues of \eqn{\alpha}. However, if negative
values are passed, the positive ones are used only.
}
\item{h}{
The bandwidth value(s) to consider.
}
\item{type}{
The type of kernel to use, "gauss" or "laplace".
}
\item{ncores}{
The number of cores to use.
}
}

\details{
The kernel regression for compositional predictor variables is performed.
}

\value{
A list with the estimated compositional response data for each value of
\eqn{\alpha} and h.
}

\references{
Wand M. P. and Jones M. C. (1994). Kernel smoothing. CRC press.

Greenacre M. (2024). The chiPower transformation: a valid alternative to logratio transformations
in compositional data analysis: Advances in Data Analysis and Classification, 18(3): 769--796.

Clarotto L., Allard D. and Menafoglio A. (2022). A new class of
\eqn{\alpha}-transformations for the spatial analysis of Compositional
Data. Spatial Statistics, 47.

Tsagris M.T., Preston S. and Wood A.T.A. (2011). A data-based power transformation for
compositional data.
In Proceedings of the 4th Compositional Data Analysis Workshop, Girona, Spain.
https://arxiv.org/pdf/1106.1451.pdf

Greenacre M. (2009). Power transformations in correspondence analysis.
Computational Statistics & Data Analysis, 53(8): 3107-3116.
}

\author{
Michail Tsagris.

R implementation and documentation: Michail Tsagris \email{mtsagris@uoc.gr}.
}

%\note{
  %%  ~~further notes~~
    %}

\seealso{
\code{\link{akern.reg}
}
}

\examples{
y <- as.matrix( iris[, 1] )
x <- as.matrix( iris[, 2:4] )
x <- x / rowSums(x)
xnew <- x[1:20, ]
mod <- kern.compreg( xnew, y, x, a = c(0.4, 0.5), h = c(0.1, 0.2) )
}


