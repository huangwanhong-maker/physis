// Run without arguments for analytical controls. With --nv, see examples/noise_reference.py.
#include <physis/quantum/noise_fit.hpp>

#include <array>
#include <iomanip>
#include <iostream>
#include <string_view>

namespace {
using namespace physis::quantum::noise;
using Vector = std::vector<double>;

void synthetic() {
  const Sequence ramsey(1.5);
  const double a = 2.5, gamma = .3;
  std::cout << "Equal covariance, signed coherence for Gaussian / telegraph fields\n";
  for (std::size_t n : {0, 1, 4, 12}) {
    const auto seq = cpmg(ramsey.duration(), n);
    std::cout << "pulses " << n << "  " << std::exp(-ornstein_uhlenbeck(seq, a, .5 / gamma)) << "  "
              << telegraph(seq, a, gamma) << '\n';
  }
  const Vector actual{.14, .7};
  std::vector<Datum> observations;
  for (double t : {.5, 1., 1.5, 2., 3.}) {
    const auto seq = cpmg(t, 1);
    Datum row{{white(seq), line(seq, 0)}, 0, .02};
    row.measured = predict(row, actual);
    observations.push_back(row);
  }
  const Information echo(observations, actual);
  Datum proposal{{white(ramsey), line(ramsey, 0)}, 0, .02};
  std::cout << "Echo-only rank " << echo.rank() << ". Ramsey adds direction " << std::boolalpha
            << echo.forecast(proposal).adds_direction << '\n';
  proposal.measured = predict(proposal, actual);
  observations.push_back(proposal);
  const auto fit = reconstruct(observations);
  if (!fit.converged()) throw std::runtime_error("fit did not converge");
  const Information design(observations, fit.power);
  std::cout << "White density " << fit.power[0] << "  static variance " << fit.power[1] << "  rank " << design.rank()
            << '\n';
}

struct Point {
  int n;
  double t1;
  Datum row;
};

std::vector<Point> read_nv() {
  std::array<double, 9> edges{};
  for (std::size_t j = 0; j < edges.size(); ++j)
    edges[j] = 2 * std::numbers::pi * (.412 + .005 * j);
  std::vector<Point> data;
  for (int n : {1, 8, 16, 24, 32, 40, 48}) {
    for (int k = 0; k < 50; ++k) {
      int pulses;
      double t1, y, s;
      if (!(std::cin >> pulses >> t1 >> y >> s) || pulses != n || !(t1 > 0 && t1 < 4) || !std::isfinite(y) ||
          !(s > 0 && std::isfinite(s)))
        throw std::invalid_argument("expected the 350 rows in experiment order (see noise_reference.py)");
      const Repeated seq(cpmg(2 * t1, 1), n);
      Vector row = bands(seq, edges);
      row.insert(row.begin(), white(seq));
      data.push_back({n, t1, {row, y, s}});
    }
  }
  std::cin >> std::ws;
  if (!std::cin.eof()) throw std::invalid_argument("surplus rows");
  return data;
}

void analyze(std::vector<Point> data, std::string_view model, bool white_only, double smoothing) {
  std::vector<Datum> train;
  for (auto& p : data) {
    if (white_only) p.row.response.resize(1);
    if (p.n <= 32) train.push_back(p.row);
  }
  const auto width = train.front().response.size();
  FitOptions opts;
  for (std::size_t j = 2; j < width && smoothing != 0; ++j) {
    Vector d(width);
    d[j - 1] = -smoothing;
    d[j] = smoothing;
    opts.penalty.push_back(d);
  }
  const auto fit = reconstruct(train, opts);
  if (!fit.converged())
    throw std::runtime_error("reconstruction did not converge, scaled gradient " + std::to_string(fit.projected_gradient));
  const Information info(train, fit.power);
  if (model == "bands") {
    // 427-437 kHz excess variance = 2*delta_f times the sum of two heights.
    Vector target(width);
    target[4] = target[5] = .01;
    const auto c = info.contrast(target);
    if (!c) throw std::runtime_error("central band target unidentifiable");
    std::cout << "resolution " << model << ' ' << std::inner_product(target.begin(), target.end(), fit.power.begin(), 0.)
              << ' ' << c->standard_error;
    for (double f : {.432, .144, .0864}) {
      Vector lines;
      for (const auto& p : data)
        if (p.n <= 32) lines.push_back(line(Repeated(cpmg(2 * p.t1, 1), p.n), 2 * std::numbers::pi * f));
      std::cout << ' ' << leakage(*c, train, fit.power, lines);
    }
    std::cout << '\n';
  }
  double held = 0, mae = 0;
  for (const auto& p : data) {
    const double y = predict(p.row, fit.power);
    if (p.n > 32) {
      const double residual = y - p.row.measured;
      held += std::pow(residual / p.row.uncertainty, 2);
      mae += std::abs(residual);
    }
    std::cout << "prediction " << model << ' ' << p.n << ' ' << p.t1 << ' ' << y;
    for (double entry : p.row.response)
      std::cout << ' ' << entry;
    std::cout << '\n';
  }
  const auto count = data.size() - train.size();
  std::cout << "summary " << model << ' ' << fit.chi_square / train.size() << ' ' << held / count << ' ' << mae / count
            << ' ' << info.rank() << ' ' << fit.iterations << ' ' << fit.projected_gradient;
  for (double x : fit.power)
    std::cout << ' ' << x;
  std::cout << '\n';
}
} // namespace

int main(int argc, char** argv) try {
  std::cout << std::setprecision(17);
  if (argc == 1)
    synthetic();
  else if (argc == 2 && std::string_view(argv[1]) == "--nv") {
    const auto data = read_nv();
    analyze(data, "floor", true, 0);
    analyze(data, "bands", false, 0);
    analyze(data, "smooth", false, 2);
  } else
    return 2;
  return 0;
} catch (const std::exception& e) {
  std::cerr << e.what() << '\n';
  return 1;
}
