// Dirichlet kernel density estimation on the simplex
// (Aitchison and Lauder, 1985; Ouimet and Tolosana-Delgado, 2022):
//   f_hat(s) = (1/n) sum_i Dir( x_i ; alpha = s / h + 1 ).
// For each evaluation point s_k, log( sum_i Dir(x_i ; s_k / h + 1) ) is computed
// with a running log-sum-exp, one point at a time: memory O((n + m) D), no
// m x n kernel matrix. Zeros are allowed: a zero coordinate of x_i with a zero
// coordinate of s_k contributes 0^0 = 1; with a non-zero coordinate of s_k the
// kernel is 0. The loop over evaluation points is parallelized with OpenMP.

#include <Rcpp.h>
#include <vector>
#include <cmath>
#include <limits>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

// [[Rcpp::export(.dirikern_cpp)]]
NumericVector dirikern_cpp(NumericMatrix x, NumericMatrix s, double h,
                           int ncores = 1, bool loo = false) {
  const int n = x.nrow(), D = x.ncol(), m = s.nrow();
  if ( s.ncol() != D )  stop("x and s must have the same number of columns");
  if ( loo && m != n )  stop("leave-one-out requires s = x");
  if ( ncores < 1 )  ncores = 1;
  const double NEGINF = -std::numeric_limits<double>::infinity();

  // row-major copies: log(x) (with zeros flagged) and a - 1 = s / h
  std::vector<double> lx( (size_t) n * D ), b( (size_t) m * D );
  std::vector<char> xz( (size_t) n * D );
  for ( int j = 0; j < D; ++j ) {
    for ( int i = 0; i < n; ++i ) {
      const double v = x(i, j);
      xz[ (size_t) i * D + j ] = ( v == 0.0 );
      lx[ (size_t) i * D + j ] = ( v > 0.0 ) ? std::log(v) : 0.0;
    }
    for ( int k = 0; k < m; ++k )  b[ (size_t) k * D + j ] = s(k, j) / h;
  }

  // log normalizing constant of each kernel, computed serially (lgamma is
  // not guaranteed to be thread safe)
  std::vector<double> lc(m);
  for ( int k = 0; k < m; ++k ) {
    double sa = 0.0, slg = 0.0;
    for ( int j = 0; j < D; ++j ) {
      const double a = b[ (size_t) k * D + j ] + 1.0;
      sa += a;
      slg += R::lgammafn(a);
    }
    lc[k] = R::lgammafn(sa) - slg;
  }

  const double *LX = lx.data(), *B = b.data();
  const char *XZ = xz.data();
  NumericVector f(m);
  double *fp = f.begin();

  #pragma omp parallel for num_threads(ncores) schedule(static) if(ncores > 1)
  for ( int k = 0; k < m; ++k ) {
    const double *bk = B + (size_t) k * D;
    double mx = NEGINF, acc = 0.0;         // running log-sum-exp
    for ( int i = 0; i < n; ++i ) {
      if ( loo && i == k )  continue;      // leave-one-out
      const double *li = LX + (size_t) i * D;
      const char *zi = XZ + (size_t) i * D;
      double v = lc[k];
      bool zero = false;
      for ( int j = 0; j < D; ++j ) {
        if ( zi[j] ) {
          if ( bk[j] != 0.0 ) { zero = true;  break; }   // 0^(a - 1) = 0
        } else v += bk[j] * li[j];
      }
      if ( zero )  continue;
      if ( v > mx ) {
        acc = ( mx == NEGINF ) ? 1.0 : acc * std::exp(mx - v) + 1.0;
        mx = v;
      } else acc += std::exp(v - mx);
    }
    fp[k] = ( mx == NEGINF ) ? NEGINF : mx + std::log(acc);
  }
  return f;   // log of the kernel sums
}
