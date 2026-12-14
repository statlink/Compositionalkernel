\name{dirikern}
\alias{dirikern}
\alias{dirikern.lcv}
\title{
Dirichlet kernel density estimation for compositional data
}

\description{
Dirichlet kernel density estimation on the simplex and bandwidth selection by
maximum likelihood leave-one-out cross-validation.
}

\usage{
dirikern(x, h, s = x, ncores = 1)
dirikern.lcv(x, h = NULL, graph = FALSE, ncores = 1)
}

\arguments{
\item{x}{
A matrix with the compositional data. The rows must sum to 1 and zero values
are allowed.
}
\item{h}{
For \code{dirikern()}, the bandwidth, a single positive number. For
\code{dirikern.lcv()}, either NULL, in which case the optimal bandwidth is
searched in \eqn{[10^{-4}, 2]} with \code{\link{optimize}} on the log scale, or
a vector of bandwidth values to compare.
}
\item{s}{
A matrix with the compositions (rows summing to 1) at which the density is
evaluated. By default the density is evaluated at the observations \code{x}.
}
\item{graph}{
If \code{h} is a vector and graph is TRUE, the leave-one-out log-likelihood is
plotted against the bandwidth values.
}
\item{ncores}{
The number of cores to use. If greater than 1, the density at each evaluation
point is computed in parallel (OpenMP).
}
}

\details{
The Dirichlet kernel density estimate at a composition \eqn{\bm{s}}{s} is
\deqn{\hat{f}(\bm{s}) = \frac{1}{n}\sum_{i=1}^n \text{Dir}\left(\bm{x}_i ;
\bm{s}/h + \bm{1}\right),}{f_hat(s) = (1/n) sum_i Dir(x_i ; s/h + 1),}
that is, the average of the Dirichlet densities with parameters \eqn{\bm{s}/h + \bm{1}}{s/h + 1}
evaluated at the observations (Aitchison and Lauder, 1985; Ouimet and
Tolosana-Delgado, 2022). The kernel adapts its shape to the location in the
simplex, so there is no boundary bias and no transformation of the data is needed.

Zero values are allowed: a zero component of an observation contributes
\eqn{0^0 = 1} when the corresponding component of \eqn{\bm{s}}{s} is zero, and the
kernel is 0 otherwise.

The computations are carried out in C++, one evaluation point at a time, with a
log-sum-exp accumulation for numerical stability. The \eqn{m \times n} kernel
matrix is never formed, so the memory requirements are of order
\eqn{(n + m)D}.

\code{dirikern.lcv()} selects the bandwidth by maximising the leave-one-out
log-likelihood \eqn{\sum_{i=1}^n \log \hat{f}_{-i}(\bm{x}_i)}{sum_i log f_hat_{-i}(x_i)}.
}

\value{
For \code{dirikern()}, a vector with the density estimates at the rows of
\code{s}.

For \code{dirikern.lcv()}, a list including:
\item{h}{
The optimal bandwidth.
}
\item{lcv}{
If \code{h} was NULL, the maximised leave-one-out log-likelihood. Otherwise, the
leave-one-out log-likelihood for each value of \code{h}.
}
}

\references{
Aitchison J. and Lauder I. J. (1985). Kernel density estimation for compositional
data. Journal of the Royal Statistical Society: Series C (Applied Statistics),
34(2): 129--137.

Ouimet F. and Tolosana-Delgado R. (2022). Asymptotic properties of Dirichlet kernel
density estimators. Journal of Multivariate Analysis, 187: 104832.
}

\author{
Michail Tsagris.

R implementation and documentation: Michail Tsagris \email{mtsagris@uoc.gr}.
}

\seealso{
\code{\link{comp.kern}, \link{mkde}
}
}

\examples{
x <- as.matrix(iris[, 1:3])
x <- x / rowSums(x)
mod <- dirikern.lcv(x)
f <- dirikern(x, mod$h)
s <- rbind( c(0.5, 0.3, 0.2), c(0.6, 0.3, 0.1) )
dirikern(x, mod$h, s)
}
