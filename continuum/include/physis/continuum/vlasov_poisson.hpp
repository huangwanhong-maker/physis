// Collisionless 1D1V Vlasov-Poisson evolution and Maxwellian dispersion.
// See vlasov_poisson.md for normalisations, boundary effects and checks.
#pragma once

#include <calx/transforms/fft.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <numbers>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::continuum::kinetic {

struct Maxwellian {
  double density;
  double drift;
  double sigma;            // velocity standard deviation
};

struct DielectricResponse {
  std::complex<double> value,derivative;  // epsilon and d epsilon/d omega
};

struct KineticMode {
  std::complex<double> omega; // exp(i k x - i omega t), positive imaginary part grows
  double residual;
  std::size_t iterations;
};

namespace detail {
using C=std::complex<double>;
constexpr double pi=std::numbers::pi;

inline double finite(long double x) {
  if (!std::isfinite(x) || std::abs(x)>std::numeric_limits<double>::max())
    throw std::overflow_error("Vlasov: quantity out of range");
  return static_cast<double>(x);
}

inline void validate(std::span<const Maxwellian> populations) {
  if (populations.empty()) throw std::invalid_argument("Vlasov: empty velocity distribution");
  for (const auto& p : populations)
    if (!(std::isfinite(p.density) && p.density>0 && std::isfinite(p.drift) &&
          std::isfinite(p.sigma) && p.sigma>0))
      throw std::invalid_argument("Vlasov: invalid Maxwellian");
}

// Integrate Z'=-2(1+zZ) horizontally from i*|Im z|. In this
// direction the homogeneous error multiplier has modulus exp(-x²).
// Used only for |z| < 8. Fixed steps at most 1/4 keep the Taylor
// recurrence short even close to the inverse-power switch.
using Extended=std::complex<long double>;
inline Extended plasma_function(Extended z) {
  const bool reflect=z.imag()<0;
  if (reflect) z=-z;
  const auto y=z.imag();
  const auto root=std::sqrt(std::numbers::pi_v<long double>);
  Extended value{0,root*std::exp(y*y)*std::erfc(y)};
  const int n=std::max(1,static_cast<int>(std::ceil(4*std::abs(z.real()))));
  const long double h=z.real()/n;
  for (int j=0; j<n; ++j) {
    const Extended center{j*h,y};
    Extended last=value, term=-2*h*(1.L+center*last);
    value+=term;
    for (int k=1; k<42; ++k) {
      const auto next=(-2*h/(k+1))*(center*term+h*last);
      value+=next;
      last=term;
      term=next;
    }
  }
  if (y==0) value.imag(root*std::exp(-z.real()*z.real()));
  return reflect ? Extended{0,2*root}*std::exp(-z*z)-value : value;
}

// 1+z Z(z) and its derivative. Avoid cancellation of the leading
// inverse powers at large phase speeds by expanding the whole bracket.
inline DielectricResponse bracket(C z) {
  const C factor{0.,std::sqrt(pi)};
  if (!std::isfinite(std::abs(z)) || std::abs(z)>1e100)
    throw std::overflow_error("Vlasov: unrepresentable phase speed");
  if (std::abs(z)<8) {
    const Extended w{z};
    const auto Z=plasma_function(w);
    const auto f=1.L+w*Z;
    return {C(f),C(Z-2.L*w*f)};
  }
  C f{},df{},term=-.5/(z*z);
  for (int n=1; n<=48; ++n) {
    f+=term;
    df-=2.*n*term/z;
    if (std::abs(term)<std::numeric_limits<double>::epsilon()*std::abs(f)) break;
    term*=(n+.5)/(z*z);
  }
  if (z.imag()<=0) {
    // Continuation below the real axis via Z(z)+Z(-z).
    const auto residue=(z.imag()==0 ? 1. : 2.)*factor*std::exp(-z*z);
    f+=z*residue;
    df+=(1.-2.*z*z)*residue;
  }
  return {f,df};
}

}  // namespace detail

// Signed coupling g in partial_x a = g (density - mean density).
// Positive for a repulsive plasma, negative for plane-symmetric gravity.
inline DielectricResponse response(double k,std::complex<double> omega,double g,
                                   std::span<const Maxwellian> populations) {
  detail::validate(populations);
  if (!(k>0 && std::isfinite(k) && std::isfinite(std::abs(omega)) && std::isfinite(g)))
    throw std::invalid_argument("Vlasov: invalid dispersion parameters");
  DielectricResponse out{1.,0.};
  if (g==0) return out;
  for (const auto& p : populations) {
    const double width=k*p.sigma;
    if (!(std::isfinite(width) && width>0)) throw std::overflow_error("Vlasov: invalid Doppler width");
    const auto z=((omega-k*p.drift)/width)/std::numbers::sqrt2;
    const auto h=detail::bracket(z);
    const double scale=detail::finite(static_cast<long double>(g)*p.density/width/width);
    out.value+=scale*h.value;
    out.derivative+=scale*h.derivative/width/std::numbers::sqrt2;
  }
  detail::finite(std::abs(out.value));
  detail::finite(std::abs(out.derivative));
  return out;
}

// Local complex Newton search with backtracking. The starting point
// selects a branch. This does not enumerate all roots.
inline KineticMode dispersion_mode(double k,double g,std::span<const Maxwellian> populations,
                                   std::complex<double> start,double tolerance=1e-12,
                                   std::size_t max_steps=64) {
  if (!(tolerance>0 && tolerance<1) || !max_steps || g==0)
    throw std::invalid_argument("Vlasov: invalid root search");
  auto omega=start;
  auto e=response(k,omega,g,populations);
  for (std::size_t j=0; j<max_steps; ++j) {
    if (std::abs(e.value)<=tolerance) return {omega,std::abs(e.value),j};
    if (std::abs(e.derivative)==0) break;
    auto step=e.value/e.derivative;
    bool improved=false;
    for (int i=0; i<32; ++i,step*=.5) {
      const auto candidate=omega-step;
      if (!std::isfinite(std::abs(candidate))) continue;
      try {
        const auto trial=response(k,candidate,g,populations);
        if (std::abs(trial.value)<std::abs(e.value)) {
          improved=true;
          e=trial;
          omega=candidate;
          break;
        }
      } catch (const std::overflow_error&) { /* Move back toward the current iterate. */ }
    }
    if (!improved) break;
  }
  if (std::abs(e.value)<=tolerance) return {omega,std::abs(e.value),max_steps};
  throw std::runtime_error("Vlasov: dispersion search did not converge");
}

struct PoissonField {
  std::vector<double> density,potential,acceleration;
  std::vector<std::complex<double>> modes;  // Fourier coefficients of density, divided by nx
  double mean_density;
  double discarded_nyquist;  // density amplitude omitted for even spatial grids
};

struct VlasovBudget {
  double mass,momentum,kinetic,potential,l2_squared,minimum,tail_fraction;
  double total_energy() const { return kinetic+potential; }
};

class VlasovPoisson {
  using C=std::complex<double>;
  using Distribution=std::vector<double>;
  std::size_t nx_,nv_;
  double length_,limit_,g_,dx_,dv_;

  void validate(std::span<const double> f) const {
    if (f.size()!=nx_*nv_ || !std::all_of(f.begin(),f.end(),[](double x){return std::isfinite(x);}))
      throw std::invalid_argument("Vlasov: invalid phase-space array");
  }

  // Evaluate the periodic trigonometric interpolant at displaced nodes.
  // An unpaired Nyquist coefficient represents a real cosine.
  static void shift(std::vector<C>& line,long double periods) {
    if (!std::isfinite(periods)) throw std::overflow_error("Vlasov: invalid displacement");
    const double theta=-2*detail::pi*static_cast<double>(std::remainder(periods,1.L));
    if (theta==0) return;
    calx::transforms::fft(line);
    const auto n=line.size();
    for (std::size_t j=1; j<=(n-1)/2; ++j) {
      const auto phase=std::polar(1.,j*theta);
      line[j]*=phase;
      line[n-j]*=std::conj(phase);
    }
    if (n%2==0) line[n/2]*=std::cos((n/2)*theta);
    calx::transforms::fft(line,true);
  }

  void stream(Distribution& f,double dt) const {
    std::vector<C> line(nx_);
    for (std::size_t j=0; j<nv_; ++j) {
      for (std::size_t i=0; i<nx_; ++i) line[i]=f[i*nv_+j];
      shift(line,static_cast<long double>(dt)*velocity(j)/length_);
      for (std::size_t i=0; i<nx_; ++i) f[i*nv_+j]=detail::finite(line[i].real());
    }
  }

  void accelerate(Distribution& f,double dt) const {
    const auto force=field(f);
    std::vector<C> line(nv_);
    for (std::size_t i=0; i<nx_; ++i) {
      for (std::size_t j=0; j<nv_; ++j) line[j]=f[i*nv_+j];
      shift(line,static_cast<long double>(dt)*force.acceleration[i]/(2*limit_));
      for (std::size_t j=0; j<nv_; ++j) f[i*nv_+j]=detail::finite(line[j].real());
    }
  }

public:
  // Samples at x_i=i dx and velocity midpoints in [-vmax,vmax].
  // Phase-space layout is f[i*nv+j].
  VlasovPoisson(std::size_t nx,std::size_t nv,double length,double vmax,double coupling)
    : nx_(nx),nv_(nv),length_(length),limit_(vmax),g_(coupling) {
    if (nx_<3 || nv_<5 || nx_>Distribution{}.max_size()/nv_ ||
        nx_>std::vector<C>{}.max_size()/4 || nv_>std::vector<C>{}.max_size()/4 ||
        !(length_>0 && std::isfinite(length_) && limit_>0 && std::isfinite(2*limit_) && std::isfinite(g_)))
      throw std::invalid_argument("Vlasov: invalid grid");
    dx_=length_/nx_;
    dv_=2*limit_/nv_;
    if (!(dx_>0 && dv_>0 && std::isfinite(2*detail::pi/dx_)))
      throw std::invalid_argument("Vlasov: spacing out of range");
  }

  std::size_t nx() const { return nx_; }
  std::size_t nv() const { return nv_; }
  double dx() const { return dx_; }
  double dv() const { return dv_; }
  double position(std::size_t i) const {
    if (i>=nx_) throw std::out_of_range("Vlasov: spatial index");
    return i*dx_;
  }
  double velocity(std::size_t j) const {
    if (j>=nv_) throw std::out_of_range("Vlasov: velocity index");
    return (j+.5-.5*nv_)*dv_;
  }

  template<class F>
  Distribution sample(F distribution) const {
    Distribution values(nx_*nv_);
    for (std::size_t i=0; i<nx_; ++i) for (std::size_t j=0; j<nv_; ++j)
      values[i*nv_+j]=detail::finite(distribution(position(i),velocity(j)));
    return values;
  }

  Distribution perturbed(std::span<const Maxwellian> populations,std::size_t mode,double amplitude) const {
    detail::validate(populations);
    if (!mode || mode>(nx_-1)/2 || !(std::abs(amplitude)<=1))
      throw std::invalid_argument("Vlasov: invalid cosine perturbation");
    return sample([&](double x,double v) {
      double sum=0;
      for (const auto& p : populations) {
        const double w=(v-p.drift)/p.sigma;
        sum+=p.density*std::exp(-.5*w*w)/p.sigma/std::sqrt(2*detail::pi);
      }
      return sum*(1.+amplitude*std::cos(2*detail::pi*mode*(x/length_)));
    });
  }

  PoissonField field(std::span<const double> f) const {
    validate(f);
    PoissonField result;
    result.density.resize(nx_);
    result.acceleration.resize(nx_);
    result.potential.resize(nx_);
    for (std::size_t i=0; i<nx_; ++i) {
      long double sum=0;
      for (std::size_t j=0; j<nv_; ++j) sum+=f[i*nv_+j];
      result.density[i]=detail::finite(sum*dv_);
    }
    auto modes=calx::transforms::fft(result.density);
    result.mean_density=detail::finite(modes[0].real()/nx_);
    result.discarded_nyquist=nx_%2 ? 0 : detail::finite(std::abs(modes[nx_/2])/nx_);
    std::vector<C> potential(nx_),accel(nx_);
    for (std::size_t j=1; j<=(nx_-1)/2; ++j) {
      const double k=2*detail::pi*j/length_;
      accel[j]=C(0,-g_)*(modes[j]/k);
      potential[j]=C(0,1)*accel[j]/k;
      accel[nx_-j]=std::conj(accel[j]);
      potential[nx_-j]=std::conj(potential[j]);
    }
    for (auto& z : modes) z/=static_cast<double>(nx_);
    result.modes=std::move(modes);
    calx::transforms::fft(accel,true);
    calx::transforms::fft(potential,true);
    for (std::size_t i=0; i<nx_; ++i) {
      result.acceleration[i]=detail::finite(accel[i].real());
      result.potential[i]=detail::finite(potential[i].real());
    }
    return result;
  }

  // Fraction of |f| in the outermost two velocity bins at either end.
  VlasovBudget budget(std::span<const double> f) const {
    const auto source=field(f);
    long double mass=0,momentum=0,kinetic=0,potential=0,l2=0,abs_mass=0,tail=0;
    for (std::size_t i=0; i<nx_; ++i) {
      potential+=.5L*(source.density[i]-source.mean_density)*source.potential[i];
      for (std::size_t j=0; j<nv_; ++j) {
        const long double value=f[i*nv_+j],v=velocity(j);
        mass+=value;
        momentum+=v*value;
        kinetic+=.5L*v*v*value;
        l2+=value*value;
        abs_mass+=std::abs(value);
        if (j<2 || j>=nv_-2) tail+=std::abs(value);
      }
    }
    const long double weight=static_cast<long double>(dx_)*dv_;
    using detail::finite;
    return {finite(mass*weight),finite(momentum*weight),finite(kinetic*weight),finite(potential*dx_),
            finite(l2*weight),*std::min_element(f.begin(),f.end()),abs_mass ? finite(tail/abs_mass) : 0.};
  }

  // Symmetric half stream, full self-consistent kick, half stream.
  // The integrated density stays constant during a velocity translation.
  void advance(Distribution& f,double dt,std::size_t steps=1) const {
    validate(f);
    if (!std::isfinite(dt) || dt/2==0 || !steps) throw std::invalid_argument("Vlasov: invalid time step");
    auto work=f;
    for (std::size_t step=0; step<steps; ++step) {
      stream(work,.5*dt);
      if (g_!=0) accelerate(work,dt);
      stream(work,.5*dt);
    }
    f.swap(work);
  }
};

}  // namespace physis::continuum::kinetic
