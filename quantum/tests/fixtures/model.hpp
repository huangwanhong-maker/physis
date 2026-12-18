#pragma once

#include "open_reference.hpp"
#include <physis/quantum/open_algebra.hpp>

namespace open_reference {
using namespace physis::quantum;

inline Lindbladian model() {
  Operator h(3);
  h.a = {0.2, {0.4,-0.1}, {0,0.15}, {0.4,0.1}, -0.3, -0.23, {0,-0.15}, -0.23, 0.1};
  Operator a(3), b(3), c(3);
  a(1,0) = std::sqrt(0.7);
  b(2,1) = std::sqrt(0.3);
  c(0,2) = std::sqrt(0.2);
  return lindbladian(h,{a,b,c,std::sqrt(0.08)*(basis_state(3,0)-basis_state(3,1))});
}

inline Operator initial() { return pure_state({1.,Complex(0,0.5),-0.3}); }

template<std::size_t N>
inline Operator as_matrix(const std::array<Complex,N>& a) {
  Operator out(static_cast<std::size_t>(std::sqrt(N)));
  out.a.assign(a.begin(),a.end());
  return out;
}

template<class F> bool rejects(F f) {
  try { f(); } catch (const std::exception&) { return true; }
  return false;
}
} // namespace open_reference
