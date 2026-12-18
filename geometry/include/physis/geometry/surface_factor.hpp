// Shared assembly for local symmetric bilinear forms on a surface.
#pragma once

#include <calx/linalg/cholesky.hpp>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <numeric>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::geometry::surface_detail {

// Enter each local symmetric pair once. Diagonal and repeated contributions add.
struct Entry {
  std::size_t i, j;
  double value;
};

class Factor {
  std::vector<std::size_t> index_;
  calx::linalg::BandCholesky factor_;

public:
  Factor() = default;
  Factor(std::size_t n, std::span<const Entry> entries, std::size_t max_band_entries) {
    if (n > max_band_entries) throw std::length_error("surface factor: band budget");
    std::vector<std::vector<std::size_t>> neighbors(n);
    for (const auto& [i, j, a] : entries) {
      if (i >= n || j >= n || !std::isfinite(a)) throw std::invalid_argument("surface factor: invalid entry");
      if (i != j && a != 0) {
        neighbors[i].push_back(j);
        neighbors[j].push_back(i);
      }
    }
    for (auto& list : neighbors) {
      std::sort(list.begin(), list.end());
      list.erase(std::unique(list.begin(), list.end()), list.end());
    }
    // Reverse Cuthill-McKee, keeping all external labels unchanged.
    auto less = [&](auto i, auto j) {
      const auto ni = neighbors[i].size(), nj = neighbors[j].size();
      return ni == nj ? i < j : ni < nj;
    };
    std::vector<std::size_t> seeds(n), queue;
    std::iota(seeds.begin(), seeds.end(), std::size_t{0});
    std::sort(seeds.begin(), seeds.end(), less);
    index_.assign(n, n);
    auto push = [&](auto i) {
      index_[i] = n - 1 - queue.size();
      queue.push_back(i);
    };
    for (auto i : seeds)
      if (index_[i] == n) {
        const auto begin = queue.size();
        push(i);
        for (auto t = begin; t < queue.size(); ++t) {
          auto& list = neighbors[queue[t]];
          std::sort(list.begin(), list.end(), less);
          for (auto j : list)
            if (index_[j] == n) push(j);
        }
      }
    std::size_t width = 0;
    for (const auto& [i, j, a] : entries)
      if (a) {
        auto [lo, hi] = std::minmax(index_[i], index_[j]);
        width = std::max(width, hi - lo);
      }
    if (n && width + 1 > max_band_entries / n) throw std::length_error("surface factor: band budget");
    calx::linalg::SymmetricBand matrix(n, width);
    for (const auto& [i, j, a] : entries)
      if (a) {
        auto [lo, hi] = std::minmax(index_[i], index_[j]);
        matrix(hi, lo) += a;
      }
    factor_ = calx::linalg::band_cholesky(matrix);
    if (!factor_.positive_definite) throw std::domain_error("surface factor: unresolved positive definiteness");
    for (double value : factor_.l.a)
      if (!std::isfinite(value)) throw std::overflow_error("surface factor: nonfinite factor");
  }

  std::vector<double> solve(std::span<const double> rhs) const {
    if (rhs.size() != index_.size()) throw std::invalid_argument("surface factor: wrong right-hand side size");
    std::vector<double> data(rhs.size());
    for (std::size_t i = 0; i < data.size(); ++i)
      data[index_[i]] = rhs[i];
    const auto x = calx::linalg::band_cholesky_solve(factor_, data);
    for (std::size_t i = 0; i < data.size(); ++i) {
      data[i] = x[index_[i]];
      if (!std::isfinite(data[i])) throw std::overflow_error("surface factor: nonfinite solve");
    }
    return data;
  }
};
} // namespace physis::geometry::surface_detail
