#pragma once

#include <calx/verification/check.hpp>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <limits>
#include <stdexcept>

namespace cartan_cases {
using Suite=calx::verification::Suite;

template <class T>
double error(const T& a, const T& b=T{}, double scale=1.) {
  if constexpr (requires { a.size(); }) {
    double e=0;
    for (std::size_t i=0; i<a.size(); ++i) e=std::max(e,error(a[i],b[i],scale));
    return e;
  } else {
    const double e=std::abs(a-scale*b);
    return std::isfinite(e) ? e : std::numeric_limits<double>::infinity();
  }
}

template <class F>
bool rejects(F f) {
  try { f(); }
  catch (const std::domain_error&) { return true; }
  catch (const std::invalid_argument&) { return true; }
  catch (const std::overflow_error&) { return true; }
  return false;
}

template <class T>
auto unit() {
  T r{};
  for (std::size_t i=0; i<r.size(); ++i) r[i][i]=1.;
  return r;
}
} // namespace cartan_cases
