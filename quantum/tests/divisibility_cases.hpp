#pragma once
#include "../examples/divisibility_model.hpp"
#include <physis/quantum/divisibility_prediction.hpp>
#include <calx/verification/check.hpp>
#include <string_view>

using namespace divisibility_example;
using calx::verification::Suite;

template <class Error = std::invalid_argument> void rejects(Suite& s, std::string_view label, auto f) {
  try {
    f();
  } catch (const Error&) {
    s.require(label, true);
    return;
  }
  s.require(label, false);
}
inline double residual(const Operator& a, const Operator& b) { return open::detail::norm(a - b); }
inline Channel damping(double p) {
  auto a = Operator::identity(2), b = Operator(2);
  a(1, 1) = std::sqrt(1 - p);
  b(0, 1) = std::sqrt(p);
  return Channel::from_choi(2, kraus_to_choi({a, b}));
}
inline void contains(Suite& s, std::string_view what, dv::Interval t, double x, double slack = 2.e-9) {
  s.require(what, t.lower <= x + slack && t.upper >= x - slack);
}
