#pragma once
#include "../examples/relaxation_models.hpp"
#include <calx/verification/check.hpp>
#include <string_view>

using namespace relaxation_examples;
using calx::verification::Suite;
template<class Error = std::invalid_argument>
void rejects(Suite& s, std::string_view label, auto f) {
  try {
    f();
  } catch (const Error&) {
    s.require(label, true);
    return;
  }
  s.require(label, false);
}

inline double error(const Operator& a, const Operator& b) {
  return open::detail::norm(a-b);
}

inline double distance(const Operator& a, const Operator& b) {
  double result = 0;
  for (double v : open::detail::eigen(a-b).values) result += .5 * std::abs(v);
  return result;
}

inline r::Dynamics damped(double rate, double frequency = 0) {
  return r::Dynamics(lindbladian((frequency/2)*pauli_z(), {std::sqrt(rate)*lowering()}));
}
