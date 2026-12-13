// Nadaraya-Watson regression with compositional predictors and the
// Jensen-Shannon divergence kernel: w_i(s) = exp( -gamma * JS(x_i, s) ).
// For each new point the JS divergences to the n observations are computed on
// the fly (memory O(n) per thread, never an m x n or n x n matrix) and the
// predictions for all values of gamma are obtained in the same pass. The
// divergences are shifted by their minimum, so the largest weight is 1.
// Zeros are allowed (0 log 0 = 0). The loop over new points is parallelized.

#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

static inline double xlogx(double a) { return ( a > 0.0 ) ? a * std::log(a) : 0.0; }

// row-major copy of a matrix
static std::vector<double> rowmajor(const NumericMatrix &a) {
  const int n = a.nrow(), D = a.ncol();
  std::vector<double> r( (size_t) n * D );
  for ( int j = 0; j < D; ++j ) {
    const double *c = &a(0, j);
    for ( int i = 0; i < n; ++i )  r[ (size_t) i * D + j ] = c[i];
  }
  return r;
}

// sum_d a_d log a_d of each row (minus the entropy)
static std::vector<double> negent(const std::vector<double> &r, int n, int D) {
  std::vector<double> h(n);
  for ( int i = 0; i < n; ++i ) {
    double s = 0.0;
    for ( int j = 0; j < D; ++j )  s += xlogx( r[ (size_t) i * D + j ] );
    h[i] = s;
  }
  return h;
}

// JS(p, q) = H((p + q)/2) - (H(p) + H(q))/2, with nhp = -H(p), nhq = -H(q)
static inline double jsdiv(const double *p, const double *q, int D, double nhp, double nhq) {
  double s = 0.0;
  for ( int j = 0; j < D; ++j )  s += xlogx( 0.5 * ( p[j] + q[j] ) );
  const double v = -s + 0.5 * ( nhp + nhq );
  return ( v > 0.0 ) ? v : 0.0;   // guard against tiny negative rounding errors
}

// Predictions: an m x (q * G) matrix, the columns of each gamma in a block of q.
// With loo = TRUE (xnew = x), each point gets zero weight in its own prediction.
// [[Rcpp::export(.jsnw_cpp)]]
NumericMatrix jsnw_cpp(NumericMatrix x, NumericMatrix y, NumericMatrix xnew,
                       NumericVector gamma, int ncores = 1, bool loo = false) {
  const int n = x.nrow(), D = x.ncol(), m = xnew.nrow(), q = y.ncol(), G = gamma.size();
  if ( xnew.ncol() != D )  stop("x and xnew must have the same number of columns");
  if ( y.nrow() != n )  stop("y and x must have the same number of rows");
  if ( loo && m != n )  stop("leave-one-out requires xnew = x");
  if ( loo && n < 2 )  stop("leave-one-out requires at least 2 observations");
  if ( ncores < 1 )  ncores = 1;

  const std::vector<double> xr = rowmajor(x), nr = rowmajor(xnew), yr = rowmajor(y);
  const std::vector<double> hx = negent(xr, n, D), hn = negent(nr, m, D);
  const std::vector<double> g( gamma.begin(), gamma.end() );
  NumericMatrix est(m, q * G);
  double *E = est.begin();
  const double INF = std::numeric_limits<double>::infinity();

  #pragma omp parallel num_threads(ncores) if(ncores > 1)
  {
    std::vector<double> js(n), num( (size_t) q * G ), den(G);
    #pragma omp for schedule(static)
    for ( int k = 0; k < m; ++k ) {
      const double *s = &nr[ (size_t) k * D ];
      double mn = INF;
      for ( int i = 0; i < n; ++i ) {
        if ( loo && i == k ) { js[i] = INF;  continue; }
        js[i] = jsdiv( &xr[ (size_t) i * D ], s, D, hx[i], hn[k] );
        if ( js[i] < mn )  mn = js[i];
      }
      std::fill( num.begin(), num.end(), 0.0 );
      std::fill( den.begin(), den.end(), 0.0 );
      for ( int i = 0; i < n; ++i ) {
        if ( loo && i == k )  continue;
        const double d = js[i] - mn;
        const double *yi = &yr[ (size_t) i * q ];
        for ( int t = 0; t < G; ++t ) {
          const double w = std::exp( -g[t] * d );
          den[t] += w;
          for ( int l = 0; l < q; ++l )  num[ (size_t) t * q + l ] += w * yi[l];
        }
      }
      for ( int t = 0; t < G; ++t )
        for ( int l = 0; l < q; ++l )
          E[ (size_t) ( t * q + l ) * m + k ] = num[ (size_t) t * q + l ] / den[t];
    }
  }
  return est;
}

// JS divergences between all pairs of rows of x (upper triangle, as a vector);
// used only on a subset of rows, to set the default grid of gamma values.
// [[Rcpp::export(.jspairs_cpp)]]
NumericVector jspairs_cpp(NumericMatrix x) {
  const int n = x.nrow(), D = x.ncol();
  const std::vector<double> xr = rowmajor(x);
  const std::vector<double> hx = negent(xr, n, D);
  NumericVector out( (R_xlen_t) n * (n - 1) / 2 );
  R_xlen_t c = 0;
  for ( int i = 0; i < n - 1; ++i )
    for ( int j = i + 1; j < n; ++j )
      out[c++] = jsdiv( &xr[ (size_t) i * D ], &xr[ (size_t) j * D ], D, hx[i], hx[j] );
  return out;
}
