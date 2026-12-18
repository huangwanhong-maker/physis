#pragma once
#include <physis/quantum/thermal_equilibrium.hpp>
#include <calx/verification/check.hpp>

using namespace physis::quantum;
using calx::verification::Suite;
namespace t = physis::quantum::thermal;

inline double error(const Operator& a, const Operator& b) { return open::detail::norm(a - b); }

template <class Error = std::invalid_argument> void rejects(Suite& s, std::string_view what, auto f) {
  try {
    f();
  } catch (const Error&) {
    s.require(what, true);
    return;
  }
  s.require(what, false);
}
