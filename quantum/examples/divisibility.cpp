#include "divisibility_model.hpp"
#include <physis/quantum/divisibility_prediction.hpp>
#include <iomanip>
#include <iostream>
#include <string_view>

using namespace divisibility_example;

static void emit(const Operator& x) {
  for (auto& v : x.a)
    std::cout << ' ' << v.real() << ' ' << v.imag();
}

int main(int argc, char** argv) {
  bool all = argc == 2 && std::string_view(argv[1]) == "--all";
  if (argc != 1 && !all) return 2;
  std::cout << std::setprecision(16);
  std::vector<dv::Snapshot> stages;
  for (auto t : times) {
    stages.push_back({observed(t)});
    if (all) {
      std::cout << "state " << t;
      emit(stages.back().point.state());
      std::cout << '\n';
    }
  }
  auto scan = dv::profile(stages, {2.e-7});
  for (auto& w : scan.windows)
    std::cout << "window " << w.begin << ' ' << w.end << ' ' << w.model.lower << ' ' << w.model.upper << ' ' << w.converged
              << '\n';
  std::cout << "sum " << scan.accumulated.lower << ' ' << scan.accumulated.upper << ' ' << scan.unresolved << '\n';
  auto zero = basis_state(2, 0);
  auto anchor = dv::compare(stages[2].point, stages[4].point);
  auto prediction = dv::predict(stages[2].point, stages[4].point, anchor.certificate, .57, zero, zero, {2.e-6});
  std::cout << "range " << prediction.outer().lower << ' ' << prediction.inner().lower << ' ' << prediction.inner().upper
            << ' ' << prediction.outer().upper << '\n';

  auto a = pauli(.12, .12, 0), b = pauli(.20, .20, 0);
  auto contraction = dv::qubit_growth(a, b);
  auto cp = dv::compare(a, b, {1.e-8});
  std::cout << "pauli " << contraction.squared_increase << ' ' << cp.certificate.distance.lower << ' '
            << cp.certificate.distance.upper << '\n';

  // Two independent tomography experiments, then one binary holdout.
  std::mt19937_64 random(930753);
  constexpr std::uint64_t shots = 20000;
  auto real_late = stages[4].point;
  for (int k : {2, 4}) {
    auto data = sample(stages[k].point, shots, random);
    auto fit = dv::reconstruct(data, .025, 2);
    stages[k] = fit.estimate;
    std::cout << "estimate " << k << ' ' << fit.estimate.radius << ' ' << fit.frobenius_radius << ' '
              << fit.projection_error << '\n';
    if (all) {
      std::cout << "hits " << k;
      for (auto& setting : data.settings())
        std::cout << ' ' << setting.counts.front();
      std::cout << "\nraw " << k;
      emit(fit.raw);
      std::cout << "\nfit " << k;
      emit(fit.estimate.point.state());
      std::cout << '\n';
    }
  }
  auto& early = stages[2];
  auto& late = stages[4];
  auto result = dv::compare(early.point, late.point, {1.e-7});
  auto d = result.certificate.distance;
  auto interval = dv::propagate(d, early.radius, late.radius);
  std::cout << "fitted " << d.lower << ' ' << d.upper << ' ' << interval.lower << ' ' << interval.upper << '\n';
  auto test = dv::probe(early.point, late.point, result.certificate);
  auto p = test.probability(real_late);
  auto k = trials(p, shots, random);
  auto check = dv::validate_probe(early, test, k, shots, .025);
  std::cout << "heldout " << k << ' ' << shots << ' ' << p << ' ' << check.probability_lower << ' '
            << check.postprocessing_cap << ' ' << check.distance_lower << '\n';
  if (all) {
    std::cout << "relay";
    emit(result.certificate.primal.relay);
    std::cout << "\npreparation";
    emit(test.preparation);
    std::cout << "\nreadout";
    emit(test.readout);
    std::cout << "\nmajorant";
    emit(test.majorant);
    std::cout << '\n';
  }
  return scan.unresolved || !prediction.minimum.converged || !prediction.maximum.converged || !result.converged ||
                 !cp.converged
             ? 1
             : 0;
}
