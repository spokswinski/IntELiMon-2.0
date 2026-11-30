// Traces beams from the scanner (the origin) to their returns through the cells and height layers of the shrub grid.
// For each voxel it counts the beams that entered it (those that stopped in it included) and the beam length inside it.
// Heights are above the terrain model, taken from the model's own cell under each step of the beam, as lidR's
// normalize_height takes a raster's value. A beam is followed in fixed steps, so lengths are to within one step per voxel.
#include <Rcpp.h>
#include <algorithm>
#include <cmath>
using namespace Rcpp;

// ground: terrain heights by row from the north edge, nrow * ncol values, NA where unknown
// Result arrays are indexed [k * side * side + iy * side + ix], with ix and iy from the south-west corner of the grid
// [[Rcpp::export]]
List trace_beams_cpp(NumericVector x, NumericVector y, NumericVector z, NumericVector ground, int ground_nrow, int ground_ncol,
                     double ground_xmin, double ground_ymax, double ground_res, double res, int half_cells, double layer,
                     int nlayers, double radius, double step) {
  const int side = 2 * half_cells;
  IntegerVector entered(static_cast<R_xlen_t>(side) * side * nlayers);
  NumericVector path(entered.size());

  double gmin = R_PosInf, gmax = R_NegInf;
  for (double g : ground) {
    if (!ISNAN(g)) {
      gmin = std::min(gmin, g);
      gmax = std::max(gmax, g);
    }
  }
  const double top = layer * nlayers;
  const double zlow = gmin, zhigh = gmax + top;
  // a beam is not followed past the far corner of any cell that reaches into the plot
  const double reach = radius + res * std::sqrt(2.0);

  for (R_xlen_t i = 0; i < x.size(); i++) {
    if (i % 1000000 == 0) checkUserInterrupt();
    const double len = std::sqrt(x[i] * x[i] + y[i] * y[i] + z[i] * z[i]);
    if (!(len > 0)) continue;
    const double ux = x[i] / len, uy = y[i] / len, uz = z[i] / len;
    const double flat = std::sqrt(ux * ux + uy * uy);
    double t0 = 0, t1 = len;
    if (flat > 0) t1 = std::min(t1, reach / flat);
    // only the stretch where the beam's height can fall within the layers above some terrain height
    if (uz < 0) {
      t0 = std::max(t0, zhigh / uz);
      t1 = std::min(t1, zlow / uz);
    } else if (uz > 0) {
      t0 = std::max(t0, zlow / uz);
      t1 = std::min(t1, zhigh / uz);
    }
    if (t1 <= t0) continue;

    R_xlen_t last = -1;
    // each step stands for the length from its start to its end, and is placed at its middle
    for (double s = t0; s < t1; s += step) {
      const double d = std::min(step, t1 - s);
      const double t = s + 0.5 * d;
      const double px = ux * t, py = uy * t;
      const int col = static_cast<int>(std::floor((px - ground_xmin) / ground_res));
      const int row = static_cast<int>(std::floor((ground_ymax - py) / ground_res));
      if (col < 0 || col >= ground_ncol || row < 0 || row >= ground_nrow) continue;
      const double g = ground[static_cast<R_xlen_t>(row) * ground_ncol + col];
      if (ISNAN(g)) continue;
      const double h = uz * t - g;
      if (h < 0 || h >= top) continue;
      const int ix = static_cast<int>(std::floor(px / res)) + half_cells;
      const int iy = static_cast<int>(std::floor(py / res)) + half_cells;
      if (ix < 0 || ix >= side || iy < 0 || iy >= side) continue;
      const int k = std::min(nlayers - 1, static_cast<int>(h / layer));
      const R_xlen_t v = (static_cast<R_xlen_t>(k) * side + iy) * side + ix;
      path[v] += d;
      // a beam crosses a voxel in one stretch, except over a terrain step, so a repeat visit is the same one
      if (v != last) {
        entered[v]++;
        last = v;
      }
    }
  }
  return List::create(_["entered"] = entered, _["path"] = path);
}
