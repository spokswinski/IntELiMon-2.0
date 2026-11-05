#include <Rcpp.h>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <memory>
#include <string>
#include <vector>

namespace {

constexpr int kHeaderLines = 10;
// Ray lengths are kept by whole degree of elevation, with a histogram for the mode
constexpr int kElevationBins = 180;
constexpr double kLengthRes = 0.1;
constexpr double kDegrees = 57.29577951308232;
constexpr int kLengthBins = 10000;

bool next_double(const char*& p, const char* end, double& value) {
  while (p < end && (*p == ' ' || *p == '\t' || *p == ',' || *p == '\r')) ++p;
  if (p < end && *p == '+') ++p;
  auto parsed = std::from_chars(p, end, value);
  if (parsed.ec != std::errc()) return false;
  p = parsed.ptr;
  return true;
}

bool is_blank(const char* p, const char* end) {
  for (; p < end; ++p) {
    if (*p != ' ' && *p != '\t' && *p != '\r') return false;
  }
  return true;
}

struct FileCloser {
  void operator()(std::FILE* f) const { if (f) std::fclose(f); }
};

// One pass over the pulses of a PTX file, holding only per-cell counts in memory.
class PtxAccumulator {
 public:
  PtxAccumulator(int agg, double bin_res, int n_bins) : agg_(agg), bin_res_(bin_res), n_bins_(n_bins) {}

  void line(const char* p, const char* end) {
    if (is_blank(p, end)) return;
    if (header_seen_ < kHeaderLines) {
      header_line(p, end);
      return;
    }
    pulse(p, end);
  }

  long long pulses_seen() const { return seen_; }
  long long pulses_expected() const { return static_cast<long long>(n_col_) * n_row_; }

  Rcpp::List result() const {
    Rcpp::IntegerVector pulses(cell_pulses_.begin(), cell_pulses_.end());
    pulses.attr("dim") = Rcpp::Dimension(n_row_cell_, n_col_cell_);
    Rcpp::IntegerVector returns(cell_returns_.begin(), cell_returns_.end());
    returns.attr("dim") = Rcpp::Dimension(n_row_cell_, n_col_cell_);
    Rcpp::IntegerVector hits(hits_.begin(), hits_.end());
    hits.attr("dim") = Rcpp::Dimension(n_row_cell_, n_col_cell_, n_bins_);
    Rcpp::NumericVector unit(cell_unit_.begin(), cell_unit_.end());
    unit.attr("dim") = Rcpp::Dimension(n_row_cell_ * n_col_cell_, 3);
    Rcpp::IntegerVector hist(length_hist_.begin(), length_hist_.end());
    hist.attr("dim") = Rcpp::Dimension(kLengthBins, kElevationBins);
    Rcpp::NumericMatrix header_matrix(4, 4);
    for (int i = 0; i < 4; ++i) {
      for (int j = 0; j < 4; ++j) header_matrix(i, j) = transform_[4 * i + j];
    }
    return Rcpp::List::create(
        Rcpp::Named("n_col") = n_col_, Rcpp::Named("n_row") = n_row_,
        Rcpp::Named("transform") = header_matrix,
        Rcpp::Named("pulses") = pulses, Rcpp::Named("returns") = returns, Rcpp::Named("hits") = hits,
        Rcpp::Named("cell_unit") = unit,
        Rcpp::Named("col_returns") = col_returns_, Rcpp::Named("col_ux") = col_ux_, Rcpp::Named("col_uy") = col_uy_,
        Rcpp::Named("row_returns") = row_returns_, Rcpp::Named("row_elevation") = row_elevation_,
        Rcpp::Named("length_res") = kLengthRes, Rcpp::Named("max_distance") = max_distance_,
        Rcpp::Named("el_returns") = el_returns_, Rcpp::Named("el_sum") = el_sum_, Rcpp::Named("el_sum2") = el_sum2_,
        Rcpp::Named("el_min") = el_min_, Rcpp::Named("el_max") = el_max_, Rcpp::Named("length_hist") = hist);
  }

 private:
  void header_line(const char* p, const char* end) {
    std::vector<double> values;
    double v;
    while (!is_blank(p, end)) {
      if (!next_double(p, end, v)) Rcpp::stop("PTX header line %d is not numeric", header_seen_ + 1);
      values.push_back(v);
    }
    if (header_seen_ == 0) n_col_ = static_cast<int>(values.at(0));
    if (header_seen_ == 1) n_row_ = static_cast<int>(values.at(0));
    if (header_seen_ >= 6) {
      if (values.size() != 4) Rcpp::stop("PTX header line %d should have 4 values", header_seen_ + 1);
      std::copy(values.begin(), values.end(), transform_ + 4 * (header_seen_ - 6));
    }
    ++header_seen_;
    if (header_seen_ == kHeaderLines) allocate();
  }

  void allocate() {
    if (n_col_ <= 0 || n_row_ <= 0) Rcpp::stop("PTX header gives an empty grid");
    n_col_cell_ = (n_col_ + agg_ - 1) / agg_;
    n_row_cell_ = (n_row_ + agg_ - 1) / agg_;
    const std::size_t cells = static_cast<std::size_t>(n_row_cell_) * n_col_cell_;
    cell_pulses_.assign(cells, 0);
    cell_returns_.assign(cells, 0);
    hits_.assign(cells * n_bins_, 0);
    cell_unit_.assign(cells * 3, 0.0);
    col_returns_ = Rcpp::NumericVector(n_col_);
    col_ux_ = Rcpp::NumericVector(n_col_);
    col_uy_ = Rcpp::NumericVector(n_col_);
    row_returns_ = Rcpp::NumericVector(n_row_);
    row_elevation_ = Rcpp::NumericVector(n_row_);
    el_returns_ = Rcpp::NumericVector(kElevationBins);
    el_sum_ = Rcpp::NumericVector(kElevationBins);
    el_sum2_ = Rcpp::NumericVector(kElevationBins);
    el_min_ = Rcpp::NumericVector(kElevationBins, R_PosInf);
    el_max_ = Rcpp::NumericVector(kElevationBins, 0.0);
    length_hist_.assign(static_cast<std::size_t>(kLengthBins) * kElevationBins, 0);
  }

  void pulse(const char* p, const char* end) {
    double x, y, z;
    if (!next_double(p, end, x) || !next_double(p, end, y) || !next_double(p, end, z)) {
      Rcpp::stop("PTX pulse %lld is not numeric", seen_ + 1);
    }
    if (seen_ >= pulses_expected()) Rcpp::stop("PTX has more pulses than its header gives");
    const int col = static_cast<int>(seen_ / n_row_);
    const int row = static_cast<int>(seen_ - static_cast<long long>(col) * n_row_);
    ++seen_;
    const std::size_t cell = static_cast<std::size_t>(col / agg_) * n_row_cell_ + row / agg_;
    ++cell_pulses_[cell];
    if (x == 0 && y == 0 && z == 0) return;

    ++cell_returns_[cell];
    const double dist = std::sqrt(x * x + y * y + z * z);
    const double ux = x / dist, uy = y / dist, uz = z / dist;
    cell_unit_[cell] += ux;
    cell_unit_[cell + cell_unit_.size() / 3] += uy;
    cell_unit_[cell + 2 * cell_unit_.size() / 3] += uz;
    col_returns_[col] += 1;
    col_ux_[col] += ux;
    col_uy_[col] += uy;
    row_returns_[row] += 1;
    row_elevation_[row] += std::asin(uz);
    max_distance_ = std::max(max_distance_, dist);
    const int el_bin = std::min(std::max(static_cast<int>(std::floor(std::asin(uz) * kDegrees + 90.0)), 0),
                                kElevationBins - 1);
    el_returns_[el_bin] += 1;
    el_sum_[el_bin] += dist;
    el_sum2_[el_bin] += dist * dist;
    el_min_[el_bin] = std::min(el_min_[el_bin], dist);
    el_max_[el_bin] = std::max(el_max_[el_bin], dist);
    const int length_bin = std::min(static_cast<int>(dist / kLengthRes), kLengthBins - 1);
    ++length_hist_[static_cast<std::size_t>(el_bin) * kLengthBins + length_bin];

    const double bin = std::floor(dist / bin_res_);
    if (bin < n_bins_) hits_[cell + cell_pulses_.size() * static_cast<std::size_t>(bin)] += 1;
  }

  int agg_;
  double bin_res_;
  int n_bins_;
  int header_seen_ = 0;
  int n_col_ = 0, n_row_ = 0, n_col_cell_ = 0, n_row_cell_ = 0;
  long long seen_ = 0;
  double transform_[16] = {};
  std::vector<int> cell_pulses_, cell_returns_, hits_;
  std::vector<double> cell_unit_;
  Rcpp::NumericVector col_returns_, col_ux_, col_uy_, row_returns_, row_elevation_;
  Rcpp::NumericVector el_returns_, el_sum_, el_sum2_, el_min_, el_max_;
  std::vector<int> length_hist_;
  double max_distance_ = 0.0;
};

}  // namespace

// [[Rcpp::export]]
Rcpp::List ptx_counts_cpp(std::string path, int agg_factor, double bin_res, int n_bins) {
  std::unique_ptr<std::FILE, FileCloser> file(std::fopen(path.c_str(), "rb"));
  if (!file) Rcpp::stop("Cannot open %s", path);

  PtxAccumulator acc(agg_factor, bin_res, n_bins);
  std::vector<char> buffer(1 << 22);
  std::size_t have = 0;
  int chunks = 0;
  while (true) {
    const std::size_t got = std::fread(buffer.data() + have, 1, buffer.size() - have, file.get());
    have += got;
    std::size_t start = 0;
    while (start < have) {
      const char* begin = buffer.data() + start;
      const void* newline = std::memchr(begin, '\n', have - start);
      if (!newline) break;
      acc.line(begin, static_cast<const char*>(newline));
      start = static_cast<const char*>(newline) - buffer.data() + 1;
    }
    if (got == 0) {
      if (start < have) acc.line(buffer.data() + start, buffer.data() + have);
      break;
    }
    if (start == 0 && have == buffer.size()) Rcpp::stop("PTX line longer than the read buffer");
    std::memmove(buffer.data(), buffer.data() + start, have - start);
    have -= start;
    if (++chunks % 16 == 0) Rcpp::checkUserInterrupt();
  }
  if (acc.pulses_seen() != acc.pulses_expected()) {
    Rcpp::stop("PTX has %lld pulses but its header gives %lld", acc.pulses_seen(), acc.pulses_expected());
  }
  return acc.result();
}
