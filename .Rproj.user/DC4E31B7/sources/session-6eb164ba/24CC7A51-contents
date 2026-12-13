\name{cv.js.compreg}
\alias{cv.js.compreg}
\title{
Cross-validation for the Jensen-Shannon kernel regression with compositional predictors
}

\description{
Selection of the tuning parameter \eqn{\gamma} of the Jensen-Shannon kernel
regression with compositional predictors by K-fold cross-validation.
}

\usage{
cv.js.compreg(y, x, gamma = NULL, nfolds = 10, folds = NULL, graph = FALSE,
ncores = 1)
}

\arguments{
\item{y}{
A numerical vector or a matrix with the responses.
}
\item{x}{
A matrix with the compositional predictor variables. The rows must sum to 1 and
zeros are allowed.
}
\item{gamma}{
The values of the tuning parameter \eqn{\gamma > 0}. If NULL, the grid
\eqn{2^{0}, 2^1, \ldots, 2^{16}} divided by the median pairwise Jensen-Shannon
divergence is used. For large samples, this median is computed from 2000 evenly
spaced observations.
}
\item{nfolds}{
The number of folds for K-fold cross-validation. It is ignored if \code{folds}
is given. For leave-one-out cross-validation set it equal to the sample size.
}
\item{folds}{
A list with the indices of the observations in each fold. If supplied,
\code{nfolds} is ignored. If NULL, the folds are created with
\code{\link{makefolds}} (without stratification).
}
\item{graph}{
If TRUE, the MSPE is plotted against \eqn{\gamma}.
}
\item{ncores}{
The number of cores to use. If greater than 1, the predictions are computed in
parallel (OpenMP).
}
}

\details{
The predictions are those of \code{\link{js.compreg}}.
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

The computations are carried out in C++. For each observation, the divergences
to the other observations are computed on the fly and the predictions for all
values of \eqn{\gamma} are obtained in the same pass, so no \eqn{n \times n}
divergence matrix is formed.
}

\value{
A list including:
\item{mspe}{
The mean squared prediction error for each value of \eqn{\gamma}. For a matrix
\code{y}, the squared errors are summed over the columns.
}
\item{performance}{
The minimum MSPE.
}
\item{opt.gamma}{
The value of \eqn{\gamma} with the minimum MSPE.
}
\item{runtime}{
The runtime of the cross-validation procedure.
}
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
\code{\link{js.compreg}, \link{makefolds}, \link{cv.kern.compreg}, \link{cv.akern.reg}
}
}

\examples{
y <- iris[, 1]
x <- as.matrix( iris[, 2:4] )
x <- x / rowSums(x)
mod <- cv.js.compreg(y, x, nfolds = 10, graph = TRUE)
}
