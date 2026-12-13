\name{cv.kern.compreg}
\alias{cv.kern.compreg}
\title{
Cross-validation for the kernel regression with Euclidean response data
}

\description{
Cross-validation for the kernel regression with Euclidean response data.
}

\usage{
cv.kern.compreg(y, x, trans = "alfa", a = seq(0.1, by = 0.1),
h = seq(0.1, 1, length = 10), type = "gauss", nfolds = 10,
folds = NULL, graph = FALSE, ncores = 1)
}

\arguments{
\item{y}{
A matrix or a vector with the Euclidean response.
}
\item{x}{
A matrix with the available predictor variables.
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
A vector with the bandwidth value(s) \eqn{h} to consider.
}
\item{type}{
The type of kernel to use, "gauss" or "laplace".
}
\item{nfolds}{
The number of folds. Set to 10 by default.
}
\item{folds}{
If you have the list with the folds supply it here. You can also leave it NULL
and it will create folds. If you want to use the same folds over and over again,
use the function \code{\link{makefolds}} to create them.
}
\item{graph}{
If graph is TRUE (default value) a plot will appear.
}
\item{ncores}{
The number of cores to use. Default value is 1.
}
}

\details{
A k-fold cross-validation for the kernel regression with a euclidean response
is performed.
}

\value{
A list including:
\item{mspe}{
The mean squared prediction error (MSPE) for each fold and value of \eqn{h}.
}
\item{h}{
The optimal \eqn{h} that leads to the minimum MSPE.
}
\item{performance}{
The minimum MSPE.
}
\item{runtime}{
The runtime of the cross-validation procedure.
}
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
\code{ \link{kern.compreg}, \link{cv.akern.reg}}
}

\examples{
y <- iris[, 1]
x <- iris[, 2:4]
mod <- cv.kern.compreg(y, x, a = c(0.1,0.2,0.3), h = c(0.1, 0.2, 0.3), graph = TRUE )
}

