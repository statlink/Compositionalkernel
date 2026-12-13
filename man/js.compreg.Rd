\name{js.compreg}
\alias{js.compreg}
\title{
Jensen-Shannon kernel regression with compositional predictors
}

\description{
Nadaraya-Watson kernel regression with compositional predictor variables, using
a kernel based on the Jensen-Shannon divergence.
}

\usage{
js.compreg(xnew, y, x, gamma = c(1, 5, 10, 20, 50, 100), ncores = 1)
}

\arguments{
\item{xnew}{
A matrix with the new compositional predictor variables whose response is to
be predicted. The rows must sum to 1 and zeros are allowed.
}
\item{y}{
A numerical vector or a matrix with the responses.
}
\item{x}{
A matrix with the available compositional predictor variables. The rows must
sum to 1 and zeros are allowed.
}
\item{gamma}{
The value(s) of the tuning parameter \eqn{\gamma > 0}.
}
\item{ncores}{
The number of cores to use. If greater than 1, the predictions are computed in
parallel (OpenMP).
}
}

\details{
The Jensen-Shannon divergence between two compositions \eqn{\bm{p}}{p} and
\eqn{\bm{q}}{q} is
\deqn{JS(\bm{p}, \bm{q}) = H\left(\frac{\bm{p} + \bm{q}}{2}\right) -
\frac{H(\bm{p}) + H(\bm{q})}{2},}{JS(p, q) = H((p + q)/2) - (H(p) + H(q))/2,}
where \eqn{H(\bm{p}) = -\sum_j p_j \log p_j}{H(p) = -sum_j p_j log p_j} is the entropy, with \eqn{0 \log 0 = 0}{0 log 0 = 0},
so zero values are allowed. The prediction at a composition \eqn{\bm{s}}{s} is
\deqn{\hat{y}(\bm{s}) = \frac{\sum_{i=1}^n w_i(\bm{s}) y_i}{\sum_{i=1}^n w_i(\bm{s})},
\quad w_i(\bm{s}) = \exp\left\{-\gamma JS(\bm{x}_i, \bm{s})\right\}.}{y_hat(s) = sum_i w_i(s) y_i / sum_i w_i(s),   w_i(s) = exp{ -gamma JS(x_i, s) }.}
For numerical stability the divergences are shifted by their minimum, which does
not change the predictions. Large values of \eqn{\gamma} give more local fits.

The computations are carried out in C++. For each new composition, the
divergences to all observations are computed on the fly and the predictions for
all values of \eqn{\gamma} are obtained in the same pass, so no \eqn{m \times n}
divergence matrix is formed.
}

\value{
If \code{y} is a vector, a matrix with the predicted values, one column for each
value of \eqn{\gamma}. If \code{y} is a matrix, a list with one matrix of
predicted values for each value of \eqn{\gamma}.
}

\references{
Martins A. F., Smith N. A., Xing E. P., Aguiar P. M. and Figueiredo M. A. (2009).
Nonextensive Information Theoretic Kernels on Measures.
Journal of Machine Learning Research, 10(4).

Wand M. P. and Jones M. C. (1994). Kernel smoothing. CRC press.
}

\author{
Michail Tsagris.

R implementation and documentation: Michail Tsagris \email{mtsagris@uoc.gr}.
}

\seealso{
\code{\link{cv.js.compreg}, \link{kern.compreg}, \link{akern.reg}
}
}

\examples{
y <- iris[, 1]
x <- as.matrix( iris[, 2:4] )
x <- x / rowSums(x)
est <- js.compreg(x[1:10, ], y, x, gamma = c(10, 100, 1000))
}
