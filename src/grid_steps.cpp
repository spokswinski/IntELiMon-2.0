// Grid versions of two production steps that give the same result as the neighbour-search and voxel-thinning code they replace.
// IntELiMon's own code, not from TreeLS.

// [[Rcpp::depends(BH)]]
#include <Rcpp.h>
#include <boost/functional/hash.hpp>
#include <algorithm>
#include <array>
#include <cmath>
#include <unordered_set>
#include <vector>
#ifdef _OPENMP
#include <omp.h>
#endif

using namespace Rcpp;

// Noise filter test with one threshold for every point: keep a point when its n nearest other points are all closer than the
// threshold. That holds exactly when at least n + 1 points, itself included, lie closer than the threshold, so no neighbour
// search is needed: points are put in square columns a threshold wide and ordered by height, and each point counts the points
// within the threshold in its own and the 8 surrounding columns, stopping at n + 1. Distances are computed as libnabo does
// (dx^2, then + dy^2, then + dz^2, then the square root), so the result is the one .nn_within_keep gives.
// Returns an empty vector when the grid would be too large for this method, and the caller then uses the neighbour search.
// [[Rcpp::export(.nn_grid_keep)]]
LogicalVector nn_grid_keep(NumericVector X, NumericVector Y, NumericVector Z, int n, double threshold, int threads = 1){
  const R_xlen_t np = X.size();
  if(np == 0 || !(threshold > 0) || !std::isfinite(threshold)) return LogicalVector(0);
  const double* x = X.begin(); const double* y = Y.begin(); const double* z = Z.begin();
  double xmin = x[0], xmax = x[0], ymin = y[0], ymax = y[0];
  for(R_xlen_t i = 0; i < np; ++i){
    if(!std::isfinite(x[i]) || !std::isfinite(y[i]) || !std::isfinite(z[i])) return LogicalVector(0);
    if(x[i] < xmin) xmin = x[i]; else if(x[i] > xmax) xmax = x[i];
    if(y[i] < ymin) ymin = y[i]; else if(y[i] > ymax) ymax = y[i];
  }
  // Slightly wider than the threshold, so two points closer than the threshold are never more than one column apart
  const double cell = threshold * (1 + 1e-6);
  const double nxd = std::floor((xmax - xmin) / cell) + 1, nyd = std::floor((ymax - ymin) / cell) + 1;
  if(nxd * nyd > 5e7 || np > 2000000000) return LogicalVector(0);
  const int nx = (int)nxd, ny = (int)nyd;
  const size_t ncol = (size_t)nx * ny;

  // Counting sort of the points into columns, then by height within each column
  std::vector<int> start(ncol + 1, 0);
  std::vector<int> column(np);
  for(R_xlen_t i = 0; i < np; ++i){
    int cx = (int)std::floor((x[i] - xmin) / cell), cy = (int)std::floor((y[i] - ymin) / cell);
    column[i] = cx * ny + cy;
    start[column[i] + 1]++;
  }
  for(size_t c = 0; c < ncol; ++c) start[c + 1] += start[c];
  std::vector<int> order(np);
  {
    std::vector<int> fill(start.begin(), start.end() - 1);
    for(R_xlen_t i = 0; i < np; ++i) order[fill[column[i]]++] = (int)i;
  }
  std::vector<int>().swap(column);
  #ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic, 4096) num_threads(threads)
  #endif
  for(long long c = 0; c < (long long)ncol; ++c){
    if(start[c + 1] - start[c] > 1)
      std::sort(order.begin() + start[c], order.begin() + start[c + 1], [z](int a, int b){ return z[a] < z[b]; });
  }
  std::vector<double> sx(np), sy(np), sz(np);
  #ifdef _OPENMP
  #pragma omp parallel for schedule(static) num_threads(threads)
  #endif
  for(long long i = 0; i < (long long)np; ++i){ sx[i] = x[order[i]]; sy[i] = y[order[i]]; sz[i] = z[order[i]]; }

  LogicalVector keep(np);
  int* out = LOGICAL(keep);
  const int need = n + 1;
  #ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic, 256) num_threads(threads)
  #endif
  for(long long c = 0; c < (long long)ncol; ++c){
    if(start[c + 1] == start[c]) continue;
    const int cx = (int)(c / ny), cy = (int)(c % ny);
    for(int i = start[c]; i < start[c + 1]; ++i){
      const double px = sx[i], py = sy[i], pz = sz[i];
      int found = 0;
      for(int ax = std::max(cx - 1, 0); ax <= std::min(cx + 1, nx - 1) && found < need; ++ax){
        for(int ay = std::max(cy - 1, 0); ay <= std::min(cy + 1, ny - 1) && found < need; ++ay){
          const size_t a = (size_t)ax * ny + ay;
          const double* zb = sz.data() + start[a]; const double* ze = sz.data() + start[a + 1];
          // every point closer than the threshold has a height within one cell width (a little over the threshold) of this one
          int j = (int)(std::lower_bound(zb, ze, pz - cell) - sz.data());
          for(; j < start[a + 1] && sz[j] <= pz + cell; ++j){
            const double dx = px - sx[j], dy = py - sy[j], dz = pz - sz[j];
            double d = dx * dx; d += dy * dy; d += dz * dz;
            if(std::sqrt(d) < threshold && ++found >= need) break;
          }
        }
      }
      out[order[i]] = found >= need;
    }
  }
  return keep;
}

// Occupied voxels at each voxel size, as sum(.tls_thin_xyz(X, Y, Z, size)) for each size: the same voxel rule (TreeLS's, with
// the grid starting at the first point), counting voxels instead of flagging points, with the sizes run in parallel.
// [[Rcpp::export(.tls_voxel_counts)]]
IntegerVector tls_voxel_counts(NumericVector X, NumericVector Y, NumericVector Z, NumericVector sizes, int threads = 1){
  typedef std::unordered_set<std::array<int, 3>, boost::hash<std::array<int, 3> > > VoxelSet;
  const R_xlen_t n = X.size();
  const int ns = sizes.size();
  IntegerVector counts(ns);
  if(n == 0) return counts;
  const double* x = X.begin(); const double* y = Y.begin(); const double* z = Z.begin(); const double* s = sizes.begin();
  int* out = INTEGER(counts);
  const double xoffset = x[0], yoffset = y[0], zoffset = z[0];
  #ifdef _OPENMP
  #pragma omp parallel for schedule(dynamic, 1) num_threads(threads)
  #endif
  for(int k = 0; k < ns; ++k){
    VoxelSet ledger;
    ledger.reserve(n / 4);
    for(R_xlen_t i = 0; i < n; ++i){
      int vx = floor((x[i] - xoffset) / s[k]);
      int vy = floor((y[i] - yoffset) / s[k]);
      int vz = floor((z[i] - zoffset) / s[k]);
      std::array<int, 3> voxel = {vx, vy, vz};
      ledger.insert(voxel);
    }
    out[k] = (int)ledger.size();
  }
  return counts;
}
