// Two intervals of qubit evolution. See tomography_reference.py for
// provenance, labels and independent validation of the adaptive design.
#include <physis/quantum/tomography_fit.hpp>

#include <array>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace {
using namespace physis::quantum;
using namespace physis::quantum::tomography;

Effects basis(std::size_t index) {
  const auto a = std::array{pauli_x(), pauli_y(), pauli_z()}.at(index);
  return {.5 * (Operator::identity(2) + a), .5 * (Operator::identity(2) - a)};
}

Operator prepare(std::size_t index) { return basis(index / 2)[index % 2]; }

// Linear Pauli reconstruction used for the historical projection check.
// Identity moments use the two Z outcomes, as in the experimental archive.
Operator moment(std::size_t i) {
  const auto a = std::array{pauli_x(), pauli_y(), pauli_z()}.at(i / 2);
  return (i % 2 ? -1. : 1.) * a + (i < 4 ? Operator(2) : Operator::identity(2));
}

Operator linear_term(std::size_t i, std::size_t j, std::size_t k, std::size_t l, const Counts& fixed) {
  const double total = std::accumulate(fixed.begin(), fixed.end(), 0.);
  if (!(total > 0)) throw std::invalid_argument("missing reconstructed setting");
  Operator raw(16);
  for (std::size_t a = 0; a < 2; ++a)
    for (std::size_t b = 0; b < 2; ++b) {
      auto left = kron(transpose(moment(i)), moment(2 * j + a));
      auto right = kron(transpose(moment(k)), moment(2 * l + b));
      raw = raw + (fixed[2 * a + b] / (64 * total)) * kron(left, right);
    }
  return raw;
}

using Marginals = std::array<std::array<Counts, 3>, 6>;

Operator channel_fit(const Marginals& table) {
  std::vector<Setting> rows;
  for (std::size_t i = 0; i < 6; i++)
    for (std::size_t j = 0; j < 3; j++)
      rows.push_back({channel_tester(prepare(i), basis(j)), table[i][j]});
  auto result = fit(Experiment(Space::channel(2), std::move(rows)));
  if (!result.converged()) throw std::runtime_error("marginal fit failed");
  return result.estimate;
}

struct ProductData {
  Marginals first{}, second{};
  ProductData() {
    for (auto* m : {&first, &second})
      for (auto& row : *m)
        row.fill(Counts(2));
  }
  void record(std::size_t i, std::size_t j, std::size_t k, std::size_t l, std::size_t a, std::size_t b, std::uint64_t n) {
    first[i][j][a] += n;
    second[k][l][b] += n;
  }
  Operator estimate() const { return kron(channel_fit(first), channel_fit(second)); }
};

void matrix(const char* label, const Operator& x) {
  for (auto z : x.a)
    std::cout << label << ' ' << z.real() << ' ' << z.imag() << '\n';
}

Counts read_row() {
  Counts counts;
  std::int64_t n;
  for (int k = 0; k < 4; k++) {
    if (!(std::cin >> n) || n < 0 || n > 1000000000) throw std::invalid_argument("expected four nonnegative counts");
    counts.push_back(n);
  }
  return counts;
}
} // namespace

int main() try {
  // Input order: sign on the second preparation is specified for outcome
  // 0. The physical pulse prepares the antipode after outcome 1.
  ProductData full, partial;
  std::vector<Setting> settings, train, test;
  double max_lower = 0;
  Operator raw(16);
  for (std::size_t i = 0; i < 6; ++i)
    for (std::size_t j = 0; j < 3; ++j)
      for (std::size_t k = 0; k < 6; k += 2)
        for (std::size_t l = 0; l < 3; ++l) {
          // Hold out both pulse signs together. No archived row is split.
          const bool held = (settings.size() / 2) % 5 == 0;
          std::array<Counts, 2> by_sign{read_row(), read_row()};
          for (std::size_t sign = 0; sign < 2; ++sign) {
            auto& row = by_sign[sign];
            auto control = measure_prepare(basis(j), Effects{prepare(k + sign), prepare(k + 1 - sign)});
            settings.push_back({channel_tester(prepare(i), basis(l), std::array{control}), row});
            (held ? test : train).push_back(settings.back());
            Counts fixed;
            for (std::size_t a = 0; a < 2; a++)
              for (std::size_t b = 0; b < 2; b++) {
                const auto count = row[2 * a + b];
                full.record(i, j, k + (sign ^ a), l, a, b, count);
                if (!held) partial.record(i, j, k + (sign ^ a), l, a, b, count);
                // Compare histories with fixed post-measurement input k+sign.
                fixed.push_back(by_sign[sign ^ a][2 * a + b]);
              }
            raw = raw + linear_term(i, j, k + sign, l, fixed);
            max_lower = std::max(max_lower, break_contrast(fixed, .05, 324).absolute_lower);
          }
        }
  if (std::cin >> std::ws && !std::cin.eof()) throw std::invalid_argument("unexpected extra input");
  Experiment data(Space::comb(2, 2), std::move(settings));
  const auto projection = physical_projection(data.space(), raw);
  if (!projection.converged) throw std::runtime_error("projection failed");
  const auto product = full.estimate();
  const Experiment training(data.space(), std::move(train)), held_out(data.space(), std::move(test));
  if (!Information(training).complete()) throw std::runtime_error("incomplete training design");
  const auto trained = fit(training);
  if (!trained.converged()) throw std::runtime_error("training fit failed");
  const auto independent = partial.estimate();
  const auto result = fit(data);
  if (!result.converged()) throw std::runtime_error("comb fit failed");
  const auto& x = result.estimate;
  const Information info(data);
  // Forced re-preparation after either outcome. Compare final Z+ for
  // initial Z+ versus Z-, discarding the intermediate record.
  const auto reset = measure_prepare(basis(2), Effects{prepare(4), prepare(4)});
  const auto plus = channel_tester(prepare(4), basis(2), std::array{reset});
  const auto minus = channel_tester(prepare(5), basis(2), std::array{reset});
  const auto z_memory = info.contrast(plus[0] + plus[2] - minus[0] - minus[2]);
  if (!z_memory.interval) throw std::runtime_error("unidentified Z contrast");
  std::cout << std::setprecision(16) << "shots " << data.shots() << "\nrank " << info.rank() << "\nparameters "
            << info.parameters() << "\nsteps " << result.steps << "\nprojection_iterations "
            << result.projection_iterations << "\ngap " << result.gap << "\ndeviance " << result.deviance
            << "\nproduct_deviance " << deviance(data, product) << "\nmutual_information_nats "
            << quantum_mutual_information(x, 4, 4) << "\nnegativity " << negativity(x, 4, 4) << "\nmax_break_lower "
            << max_lower << "\nz_memory " << z_memory.interval->estimate << "\nz_radius " << z_memory.interval->radius
            << '\n';
  const auto& p = projection.estimate;
  std::cout << "projected_information " << quantum_mutual_information(p, 4, 4) << "\nprojected_negativity "
            << negativity(p, 4, 4) << "\nprojected_deviance " << deviance(data, p) << '\n';
  std::cout << "test_deviance " << deviance(held_out, trained.estimate) << "\ntest_product_deviance "
            << deviance(held_out, independent) << '\n';
  matrix("matrix", x);
  matrix("projection", p);
  matrix("trained", trained.estimate);
  matrix("trained_product", independent);
} catch (const std::exception& e) {
  std::cerr << e.what() << '\n';
  return 1;
}
