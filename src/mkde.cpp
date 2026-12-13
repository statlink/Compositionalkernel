// Multivariate Gaussian kernel density estimation with a common bandwidth
// on standardized data. Memory O(n p): no n x n distance matrix is formed.
// Each point's (leave-one-out) kernel sum is computed independently, so the
// loop over points is parallelized with OpenMP when ncores > 1.

#include <Rcpp.h>
#include <vector>
#include <cmath>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

// [[Rcpp::export(.mkde_cpp)]]
NumericVector mkde_cpp(NumericMatrix z, double h, int ncores = 1) {
  const int n = z.nrow(), p = z.ncol();
  if ( ncores < 1 )  ncores = 1;

  // row-major copy, so each observation is contiguous in memory
  std::vector<double> zr( (size_t) n * p );
  for ( int j = 0; j < p; ++j ) {
    const double *col = &z(0, j);
    for ( int i = 0; i < n; ++i )  zr[ (size_t) i * p + j ] = col[i];
  }

  const double a = 1.0 / ( 2.0 * h * h );
  const double *Z = zr.data();
  NumericVector f(n);
  double *fp = f.begin();

  #pragma omp parallel for num_threads(ncores) schedule(static) if(ncores > 1)
  for ( int i = 0; i < n; ++i ) {
    const double *zi = Z + (size_t) i * p;
    double s = 0.0;
    for ( int k = 0; k < n; ++k ) {
      if ( k == i )  continue;          // leave-one-out
      const double *zk = Z + (size_t) k * p;
      double d = 0.0;
      for ( int j = 0; j < p; ++j ) {
        const double t = zi[j] - zk[j];
        d += t * t;
      }
      s += std::exp( -a * d );
    }
    fp[i] = s;
  }
  return f;
}
