// Mixed-canonical matrix-product states of open qubit chains. See
// matrix_product.md and Vidal (2004), Eqs. (5)-(8), (12)-(20).
// Qubit 0 is leftmost. hbar = 1. Hamiltonian in rad/s, times in seconds.
#pragma once

#include <physis/quantum/spin_models.hpp>

#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <numeric>
#include <span>
#include <stdexcept>
#include <string>
#include <string_view>
#include <utility>
#include <vector>

namespace physis::quantum {

struct BondLimit {
  std::size_t maximum = 0;    // 0 leaves the rank uncapped
  double discard = 0;        // allowed probability loss on this split, before any hard cap
};

struct BondUpdate {
  std::size_t rank;
  double discarded;           // relative squared Schmidt norm, including any forced cutoff
  double gate_norm;           // norm of the gate output before truncation and normalization
};

namespace mps_detail {

inline void validate(BondLimit limit) {
  if (!(limit.discard >= 0 && limit.discard < 1))
    throw std::invalid_argument("MPS: discarded probability must be in [0,1)");
}

inline std::size_t count(std::size_t m,std::size_t n) {
  if (!n || !m || m > std::vector<Complex>().max_size()/n)
    throw std::length_error("MPS: invalid tensor dimensions");
  return m*n;
}

struct Matrix {
  std::size_t rows, cols;
  std::vector<Complex> a;
  Matrix(std::size_t m,std::size_t n) : rows(m),cols(n),a(count(m,n)) {}
  Complex& operator()(std::size_t i,std::size_t j) { return a[i*cols+j]; }
  Complex operator()(std::size_t i,std::size_t j) const { return a[i*cols+j]; }

  void reshape(std::size_t m,std::size_t n) {
    if (a.size()!=count(m,n)) throw std::logic_error("MPS: inconsistent tensor shape");
    rows=m; cols=n;
  }
  Matrix adjoint() const {
    Matrix result(cols,rows);
    for (std::size_t i=0; i<rows; ++i) for (std::size_t j=0; j<cols; ++j)
      result(j,i)=std::conj((*this)(i,j));
    return result;
  }
};

inline Matrix operator*(const Matrix& x,const Matrix& y) {
  if (x.cols!=y.rows) throw std::logic_error("MPS: mismatched bonds");
  Matrix out(x.rows,y.cols);
  for (std::size_t i=0; i<x.rows; ++i) for (std::size_t k=0; k<x.cols; ++k) {
    const auto v=x(i,k);
    for (std::size_t j=0; j<y.cols; ++j) out(i,j)+=v*y(k,j);
  }
  return out;
}

inline double norm(std::span<const Complex> x) {
  double r=0;
  for (auto v : x) r=std::hypot(r,std::abs(v));
  if (!(r>0 && std::isfinite(r))) throw std::domain_error("MPS: zero or nonfinite state");
  return r;
}

struct Factors {
  Matrix left, right; // U, V dagger
  std::vector<double> singular; // normalized after truncation
  BondUpdate report;
  void absorb_left() {
    for (std::size_t i=0; i<left.rows; ++i) for (std::size_t j=0; j<left.cols; ++j)
      left(i,j)*=singular[j];
  }
  void absorb_right() {
    for (std::size_t i=0; i<right.rows; ++i) for (std::size_t j=0; j<right.cols; ++j)
      right(i,j)*=singular[i];
  }
};

// One-sided complex Jacobi rotations of a two-site wave function. Direct
// singular values resolve weak Schmidt amplitudes without squaring their
// condition number in a reduced density matrix.
inline Factors split(Matrix x,BondLimit limit={}) {
  validate(limit);
  const bool wide=x.rows<x.cols;
  if (wide) x=x.adjoint();
  const auto n=x.cols, m=x.rows;
  const double scale=norm(x.a);
  for (auto& z : x.a) z/=scale;
  Matrix v(n,n);
  for (std::size_t i=0; i<n; ++i) v(i,i)=1;
  constexpr double eps=std::numeric_limits<double>::epsilon();
  constexpr double floor=8*eps;
  for (unsigned sweep=0; ; ++sweep) {
    bool done=true;
    for (std::size_t i=0; i<n; ++i) for (std::size_t j=i+1; j<n; ++j) {
      double a=0,b=0;
      Complex cross{};
      for (std::size_t k=0; k<m; ++k) {
        const auto p=x(k,i), q=x(k,j);
        a+=std::norm(p);
        b+=std::norm(q);
        cross+=std::conj(p)*q;
      }
      const double r=std::abs(cross);
      if (std::min(a,b)<=floor*floor || r<=8*eps*std::sqrt(a*b)) continue;
      done=false;
      const double delta=b-a;
      const double t=std::copysign(2*r/(std::abs(delta)+std::hypot(delta,2*r)),delta);
      const double c=1/std::hypot(1.,t);
      const Complex s=(c*t/r)*cross;
      for (auto* y : {&x,&v}) for (std::size_t k=0; k<y->rows; ++k) {
        const Complex p=(*y)(k,i), q=(*y)(k,j);
        (*y)(k,i)=c*p-std::conj(s)*q;
        (*y)(k,j)=s*p+c*q;
      }
    }
    if (done) break;
    if (sweep>=99) throw std::runtime_error("MPS: unresolved Schmidt decomposition");
  }

  std::vector<std::size_t> order(n);
  std::iota(order.begin(),order.end(),0);
  std::vector<double> weight(n);
  for (std::size_t i=0; i<m; ++i) for (std::size_t j=0; j<n; ++j) weight[j]+=std::norm(x(i,j));
  std::stable_sort(order.begin(),order.end(),[&](auto i,auto j){return weight[i]>weight[j];});
  const double total=std::accumulate(weight.begin(),weight.end(),0.);
  double lost=0;
  std::size_t rank=n;
  while (rank>1) {
    const double w=weight[order[rank-1]];
    if (w>floor*floor && (!limit.maximum || rank<=limit.maximum) && lost+w>limit.discard*total) break;
    lost+=w;
    --rank;
  }
  double kept=0;
  for (std::size_t k=0; k<rank; ++k) kept+=weight[order[k]];
  Matrix left(m,rank),right(rank,n);
  std::vector<double> singular(rank);
  for (std::size_t k=0; k<rank; ++k) {
    const auto j=order[k];
    const double sigma=std::sqrt(weight[j]);
    singular[k]=sigma/std::sqrt(kept);
    for (std::size_t i=0; i<m; ++i) left(i,k)=x(i,j)/sigma;
    for (std::size_t i=0; i<n; ++i) right(k,i)=std::conj(v(i,j));
  }
  if (wide) {
    auto temp=right.adjoint();
    right=left.adjoint();
    left=std::move(temp);
  }
  return {std::move(left),std::move(right),std::move(singular),{rank,lost/total,scale}};
}

inline Gate1 pauli(char s) {
  switch (s) {
    case 'I': return gates::identity();
    case 'X': return gates::x();
    case 'Y': return gates::y();
    case 'Z': return gates::z();
    default: throw std::invalid_argument("MPS: invalid Pauli letter");
  }
}

}  // namespace mps_detail

class MatrixProductState {
  using Matrix=mps_detail::Matrix;
  // Each site stores A[left,physical,right] as a (2*left) by right
  // matrix. Tensors left/right of centre are left/right isometries.
  std::vector<Matrix> sites_;
  std::size_t centre_=0;

  void move_to(std::size_t q) {
    if (q>=size()) throw std::out_of_range("MPS: missing site");
    while (centre_<q) {
      auto f=mps_detail::split(sites_[centre_]);
      f.absorb_right();
      auto next=sites_[centre_+1];
      next.reshape(next.rows/2,2*next.cols);
      auto x=f.right*next;
      x.reshape(2*x.rows,x.cols/2);
      sites_[centre_]=std::move(f.left);
      sites_[++centre_]=std::move(x);
    }
    while (centre_>q) {
      auto x=sites_[centre_];
      x.reshape(x.rows/2,2*x.cols);
      auto f=mps_detail::split(std::move(x));
      f.absorb_left();
      auto prev=sites_[centre_-1]*f.left;
      f.right.reshape(2*f.right.rows,f.right.cols/2);
      sites_[centre_]=std::move(f.right);
      sites_[--centre_]=std::move(prev);
    }
  }

  Complex contract(const MatrixProductState& ket,std::string_view letters) const {
    if (size()!=ket.size() || (!letters.empty() && letters.size()!=size()))
      throw std::invalid_argument("MPS: incompatible chain lengths");
    Matrix env(1,1);
    env(0,0)=1;
    for (std::size_t i=0; i<size(); ++i) {
      const auto op=mps_detail::pauli(letters.empty() ? 'I' : letters[i]);
      const auto& a=sites_[i];
      const auto& b=ket.sites_[i];
      Matrix right(a.cols,b.cols);
      for (int s=0; s<2; ++s) {
        Matrix temp(env.rows,b.cols);
        for (std::size_t u=0; u<env.rows; ++u) for (std::size_t v=0; v<env.cols; ++v)
          for (std::size_t k=0; k<b.cols; ++k)
            temp(u,k)+=env(u,v)*(op(s,0)*b(2*v,k)+op(s,1)*b(2*v+1,k));
        for (std::size_t u=0; u<env.rows; ++u) for (std::size_t j=0; j<a.cols; ++j)
          for (std::size_t k=0; k<b.cols; ++k) right(j,k)+=std::conj(a(2*u+s,j))*temp(u,k);
      }
      env=std::move(right);
    }
    return env(0,0);
  }

 public:
  explicit MatrixProductState(std::string_view bits) {
    if (bits.empty()) throw std::invalid_argument("MPS: empty chain");
    sites_.reserve(bits.size());
    for (auto bit : bits) {
      if (bit!='0' && bit!='1') throw std::invalid_argument("MPS: expected a computational basis string");
      sites_.emplace_back(2,1);
      sites_.back()(bit-'0',0)=1;
    }
  }

  // Import an existing small state by successive Schmidt decompositions.
  static MatrixProductState from(const StateRegister& input,BondLimit limit={}) {
    mps_detail::validate(limit);
    if (!input.qubits() || !std::has_single_bit(input.dimension()) ||
        input.dimension()!=std::size_t{1}<<input.qubits())
      throw std::invalid_argument("MPS: malformed source register");
    MatrixProductState state(std::string(input.qubits(),'0'));
    Matrix rest(2,input.dimension()/2);
    rest.a=input.amplitudes();
    const auto norm=mps_detail::norm(rest.a);
    for (auto& z : rest.a) z/=norm;
    for (std::size_t i=0; i+1<state.size(); ++i) {
      auto f=mps_detail::split(std::move(rest),limit);
      f.absorb_right();
      state.sites_[i]=std::move(f.left);
      rest=std::move(f.right);
      rest.reshape(2*rest.rows,rest.cols/2);
    }
    state.sites_.back()=std::move(rest);
    state.centre_=state.size()-1;
    return state;
  }

  std::size_t size() const { return sites_.size(); }
  std::size_t bond(std::size_t cut) const {
    if (!cut || cut>=size()) throw std::out_of_range("MPS: invalid cut");
    return sites_[cut-1].cols;
  }
  std::size_t max_bond() const {
    std::size_t result=1;
    for (const auto& site : sites_) result=std::max(result,site.cols);
    return result;
  }

  // Apply a single-site gate or a filter. Always renormalize and return
  // the original output norm, whose square is a Kraus outcome probability.
  double apply(const Gate1& gate,std::size_t site) {
    move_to(site);
    auto a=sites_[site];
    for (std::size_t i=0; i<a.rows; i+=2) for (std::size_t j=0; j<a.cols; ++j) {
      const auto u=a(i,j),v=a(i+1,j);
      a(i,j)=gate(0,0)*u+gate(0,1)*v;
      a(i+1,j)=gate(1,0)*u+gate(1,1)*v;
    }
    const auto norm=mps_detail::norm(a.a);
    for (auto& z : a.a) z/=norm;
    sites_[site]=std::move(a);
    return norm;
  }

  BondUpdate apply(const Gate2& gate,std::size_t left,BondLimit limit={},bool centre_right=true) {
    mps_detail::validate(limit);
    if (size()<2 || left>=size()-1) throw std::out_of_range("MPS: two adjacent sites required");
    if (centre_!=left && centre_!=left+1) move_to(centre_<left ? left : left+1);
    const auto& a=sites_[left];
    auto b=sites_[left+1];
    b.reshape(b.rows/2,2*b.cols);
    auto wave=a*b;
    for (std::size_t i=0; i<wave.rows; i+=2) for (std::size_t j=0; j<wave.cols/2; ++j) {
      std::array<Complex,4> input{};
      for (std::size_t k=0; k<4; ++k) input[k]=wave(i+k/2,j+(k%2)*(wave.cols/2));
      for (std::size_t k=0; k<4; ++k) {
        Complex output{};
        for (std::size_t u=0; u<4; ++u) output+=gate(k,u)*input[u];
        wave(i+k/2,j+(k%2)*(wave.cols/2))=output;
      }
    }
    auto f=mps_detail::split(std::move(wave),limit);
    if (centre_right) f.absorb_right();
    else f.absorb_left();
    f.right.reshape(2*f.right.rows,f.right.cols/2);
    sites_[left]=std::move(f.left);
    sites_[left+1]=std::move(f.right);
    centre_=left+std::size_t(centre_right);
    return f.report;
  }

  // Nonzero Schmidt probabilities at the cut after the first cut sites.
  std::vector<double> schmidt(std::size_t cut) const {
    (void)bond(cut);
    auto copy=*this;
    copy.move_to(cut-1);
    auto values=mps_detail::split(copy.sites_[cut-1]).singular;
    for (auto& x : values) x*=x;
    return values;
  }
  double entropy(std::size_t cut) const {
    double value=0;
    for (auto p : schmidt(cut)) if (p>0) value-=p*std::log(p);
    return value; // nats
  }
  Complex overlap_amplitude(const MatrixProductState& ket) const { return contract(ket,{}); }
  double expectation(std::string_view letters) const {
    if (letters.size()!=size()) throw std::invalid_argument("MPS: one Pauli letter per site");
    return contract(*this,letters).real();
  }
  double energy(const PauliSum& h) const {
    if (h.n!=size()) throw std::invalid_argument("MPS: wrong chain size");
    double e=0;
    for (const auto& term : h.terms) e+=term.coefficient*expectation(term.letters);
    if (!std::isfinite(e)) throw std::overflow_error("MPS: nonfinite energy");
    return e;
  }

  Complex amplitude(std::string_view bits) const {
    if (bits.size()!=size()) throw std::invalid_argument("MPS: wrong bit count");
    std::vector<Complex> env{1.};
    for (std::size_t i=0; i<size(); ++i) {
      if (bits[i]!='0' && bits[i]!='1') throw std::invalid_argument("MPS: invalid bit");
      const auto& a=sites_[i];
      std::vector<Complex> next(a.cols);
      for (std::size_t j=0; j<env.size(); ++j) for (std::size_t k=0; k<a.cols; ++k)
        next[k]+=env[j]*a(2*j+(bits[i]-'0'),k);
      env=std::move(next);
    }
    return env[0];
  }

  // Explicit dense export is only for small validation problems.
  StateRegister dense_register(std::size_t max_qubits=20) const {
    if (size()>max_qubits || size()>=std::numeric_limits<std::size_t>::digits)
      throw std::length_error("MPS: dense export limit exceeded");
    Matrix wave(1,1);
    wave(0,0)=1;
    for (auto a : sites_) {
      a.reshape(a.rows/2,2*a.cols);
      wave=wave*a;
      wave.reshape(2*wave.rows,wave.cols/2);
    }
    return StateRegister::from(std::move(wave.a));
  }
};

// Convert an existing Pauli sum to open-chain bond Hamiltonians. An
// interior on-site term is shared equally between adjacent bonds.
inline std::vector<Operator> bond_hamiltonians(const PauliSum& h) {
  if (h.n<2) throw std::invalid_argument("TEBD: need at least two qubits");
  std::vector<Operator> bonds(h.n-1,Operator(4));
  for (const auto& term : h.terms) {
    if (term.letters.size()!=h.n || !std::isfinite(term.coefficient))
      throw std::invalid_argument("TEBD: invalid Pauli term");
    const auto i=term.letters.find_first_not_of('I'), j=term.letters.find_last_not_of('I');
    if (i==std::string::npos) {
      bonds.front()=bonds.front()+term.coefficient*Operator::identity(4);
      continue;
    }
    if (j-i>1) throw std::invalid_argument("TEBD: expected open-chain nearest-neighbor couplings");
    const auto add=[&](std::size_t k,double weight) {
      bonds[k]=bonds[k]+(weight*term.coefficient)*pauli_operator(term.letters.substr(k,2));
    };
    if (i!=j || i==0) add(i,1);
    else if (i==h.n-1) add(i-1,1);
    else { add(i-1,.5); add(i,.5); }
  }
  return bonds;
}

enum class ChainTime { real, imaginary };

struct ChainEvolution {
  double largest_discard=0;
  double summed_discard=0;  // diagnostic, not the global state infidelity
  double log_norm=0;        // norm of the unnormalized, successively truncated product
  std::size_t peak_bond=1;
};

// Symmetric second-order product over bonds. Forward and reverse
// half steps move the orthogonality centre with the active bond.
inline ChainEvolution tebd(MatrixProductState& state,std::span<const Operator> bonds,double time,
                            std::size_t steps,BondLimit limit={},ChainTime kind=ChainTime::real) {
  mps_detail::validate(limit);
  if (!steps || !std::isfinite(time) || bonds.empty() || bonds.size()!=state.size()-1 ||
      (kind!=ChainTime::real && kind!=ChainTime::imaginary) || (kind==ChainTime::imaginary && time<0))
    throw std::invalid_argument("TEBD: invalid schedule or Hamiltonian count");
  const double delta=.5*time/static_cast<double>(steps);
  if (time!=0 && delta==0) throw std::underflow_error("TEBD: half-step underflow");
  std::vector<Gate2> gates(bonds.size());
  std::vector<double> log_scale(bonds.size());
  for (std::size_t k=0; k<bonds.size(); ++k) {
    auto h=bonds[k];
    if (h.n!=4 || h.a.size()!=16) throw std::invalid_argument("TEBD: expected 4 by 4 bonds");
    for (auto z : h.a)
      if (!std::isfinite(std::abs(z))) throw std::invalid_argument("TEBD: nonfinite Hamiltonian");
    // Resolve dynamics independently of the arbitrary scalar energy
    // origin. A large offset can hide both coupling and non-Hermiticity.
    double low=h(0,0).real(),high=low;
    for (std::size_t i=1; i<4; ++i) {
      low=std::min(low,h(i,i).real());
      high=std::max(high,h(i,i).real());
    }
    const double origin=std::midpoint(low,high);
    for (std::size_t i=0; i<4; ++i) h(i,i)-=origin;
    double scale=0;
    for (auto z : h.a) scale=std::max(scale,std::abs(z));
    if (!std::isfinite(scale)) throw std::overflow_error("TEBD: energy spread overflow");
    if (scale==0) scale=1;
    for (auto& z : h.a) z/=scale;
    for (auto z : (h-dagger(h)).a)
      if (std::abs(z)>1e-12) throw std::invalid_argument("TEBD: non-Hermitian Hamiltonian");
    const auto spec=hermitian_eigen(h);
    if (spec.values.size()!=4) throw std::runtime_error("TEBD: incomplete bond spectrum");
    const bool imaginary=kind==ChainTime::imaginary;
    const double shift=imaginary ? spec.values.front() : 0.;
    if (imaginary) log_scale[k]=-delta*std::fma(scale,shift,origin);
    const double offset=imaginary ? 0. : -delta*origin;
    if (!std::isfinite(offset)) throw std::overflow_error("TEBD: invalid energy offset");
    const Complex global=std::polar(1.,offset);
    for (std::size_t a=0; a<4; ++a) {
      const double phase=-delta*scale*(spec.values[a]-shift);
      if (!std::isfinite(phase) || !std::isfinite(log_scale[k])) throw std::overflow_error("TEBD: invalid time scale");
      const auto f=imaginary ? Complex(std::exp(phase)) : global*std::polar(1.,phase);
      for (std::size_t i=0; i<4; ++i) for (std::size_t j=0; j<4; ++j)
        gates[k].m[4*i+j]+=f*spec.vectors[a][i]*std::conj(spec.vectors[a][j]);
    }
  }
  ChainEvolution report;
  report.peak_bond=state.max_bond();
  if (time==0) return report;
  auto update=[&](std::size_t k,bool forward) {
    const auto r=state.apply(gates[k],k,limit,forward);
    report.largest_discard=std::max(report.largest_discard,r.discarded);
    report.summed_discard+=r.discarded;
    report.log_norm+=log_scale[k]+std::log(r.gate_norm)+.5*std::log1p(-r.discarded);
    report.peak_bond=std::max(report.peak_bond,r.rank);
    if (!std::isfinite(report.log_norm)) throw std::overflow_error("TEBD: log norm overflow");
  };
  for (std::size_t step=0; step<steps; ++step) {
    for (std::size_t i=0; i<bonds.size(); ++i) update(i,true);
    for (std::size_t i=bonds.size(); i-- > 0;) update(i,false);
  }
  return report;
}

}  // namespace physis::quantum
