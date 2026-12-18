// Finite quantum memory. Chronological, input-first, unnormalised Choi
// convention. See process_tensor.md for intervention and probe ordering.
#pragma once

#include <physis/quantum/information.hpp>
#include <physis/quantum/open_algebra.hpp>

#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <optional>
#include <span>
#include <stdexcept>
#include <utility>
#include <vector>

namespace physis::quantum::open {

using Intervention=std::vector<Operator>;  // Kraus operators of one selected CP branch

namespace memory_detail {

constexpr double tol=1e-10;
constexpr std::size_t default_limit=1024;

inline std::size_t joint_order(std::size_t d,std::size_t m) {
  if (d<2 || !m || d>std::vector<Complex>().max_size()/m)
    throw std::invalid_argument("memory: invalid system or memory dimension");
  const auto n=d*m;
  if (n>std::vector<Complex>().max_size()/n || n>std::vector<double>().max_size()/4/n)
    throw std::length_error("memory: unrepresentable operator");
  return n;
}

// Include the memory leg while bounding the largest explicit tensor.
inline std::size_t order(std::size_t d,std::size_t slots,std::size_t m,std::size_t limit) {
  auto n=joint_order(d,m);
  if (n>limit) throw std::length_error("memory: process tensor exceeds order limit");
  for (std::size_t k=0; k<slots; ++k) {
    if (n>limit/d/d) throw std::length_error("memory: process tensor exceeds order limit");
    n*=d*d;
  }
  return joint_order(n,1);
}

inline void state(const Operator& x,std::size_t d,bool branch=false) {
  detail::check(x,d);
  const auto p=trace(x);
  if (detail::norm(x-dagger(x))>tol || !std::isfinite(std::abs(p)) ||
      (branch ? (p.real() < -tol || p.real()>1+tol) : std::abs(p-1.)>tol) ||
      detail::eigen(x).values.front() < -tol)
    throw std::invalid_argument("memory: invalid density operator or branch");
}

inline void check_kraus(const Intervention& k,std::size_t d,bool preserving) {
  if (k.empty()) throw std::invalid_argument("memory: empty operation");
  for (const auto& a : k) detail::check(a,d);
  Operator sum(d);
  for (const auto& a : k) sum=sum+dagger(a)*a;
  const auto deficit=Operator::identity(d)-sum;
  detail::check(deficit,d);
  if (preserving ? detail::norm(deficit)>tol : detail::eigen(deficit).values.front() < -tol)
    throw std::invalid_argument("memory: operation violates trace condition");
}

// |i>, then for each i<j the two kets (|i>+|j>)/sqrt(2)
// and (|i>+i|j>)/sqrt(2).
inline std::vector<std::vector<Complex>> kets(std::size_t d) {
  std::vector<std::vector<Complex>> v(d*d,std::vector<Complex>(d));
  for (std::size_t i=0; i<d; ++i) v[i][i]=1;
  std::size_t k=d;
  const double r=std::sqrt(.5);
  for (std::size_t i=0; i<d; ++i) for (std::size_t j=i+1; j<d; ++j) {
    v[k][i]=v[k][j]=v[k+1][i]=r;
    v[k+1][j]=Complex(0,r);
    k+=2;
  }
  return v;
}

inline Operator outer(const std::vector<Complex>& a,const std::vector<Complex>& b) {
  Operator x(a.size());
  for (std::size_t i=0; i<x.n; ++i) for (std::size_t j=0; j<x.n; ++j) x(i,j)=a[i]*std::conj(b[j]);
  return x;
}

// Invert the rank-one probe basis one axis at a time. For a measure-
// prepare branch J=effect^T (x) preparation, the effect axis transposes.
inline Operator invert(std::size_t d,std::size_t n,std::span<const Operator> outputs,bool process) {
  const auto blocks=n/d;
  if (outputs.size()!=blocks*blocks) throw std::invalid_argument("memory: incomplete probe table");
  for (const auto& x : outputs) state(x,d,process);
  std::vector<Operator> table(outputs.begin(),outputs.end());
  const auto q=d*d;
  bool effect=process;
  for (std::size_t stride=table.size()/q; stride; stride/=q) {
    for (std::size_t base=0; base<table.size(); base+=q*stride)
      for (std::size_t a=0; a<stride; ++a) {
        const auto at=[&](std::size_t k)->Operator& {return table[base+k*stride+a];};
        std::vector<Operator> units(q);
        for (std::size_t i=0; i<d; ++i) units[i*d+i]=at(i);
        std::size_t k=d;
        for (std::size_t i=0; i<d; ++i) for (std::size_t j=i+1; j<d; ++j) {
          const auto avg=.5*(at(i)+at(j));
          const auto x=at(k)-avg;
          const auto y=Complex(0,1)*(at(k+1)-avg);
          units[effect ? j*d+i : i*d+j]=x+y;
          units[effect ? i*d+j : j*d+i]=x-y;
          k+=2;
        }
        for (std::size_t i=0; i<q; ++i) at(i)=std::move(units[i]);
      }
    effect=!effect;
  }
  Operator j(n);
  for (std::size_t a=0; a<blocks; ++a) for (std::size_t b=0; b<blocks; ++b) {
    std::size_t idx=0;
    for (std::size_t weight=blocks/d; weight; weight/=d)
      idx=idx*q+((a/weight)%d)*d+(b/weight)%d;
    const auto& block=table[idx];
    for (std::size_t i=0; i<d; ++i) for (std::size_t k=0; k<d; ++k)
      j(a*d+i,b*d+k)=block(i,k);
  }
  detail::check(j,n);
  return j;
}

// J_{ia,jb} <-> L_{ab,ij} for row-major vectorisation.
inline Operator reshape(const Operator& x,std::size_t d,bool to_liouville) {
  Operator out(x.n);
  for (std::size_t i=0; i<d; ++i) for (std::size_t j=0; j<d; ++j)
    for (std::size_t a=0; a<d; ++a) for (std::size_t b=0; b<d; ++b)
      if (to_liouville) out(a*d+b,i*d+j)=x(i*d+a,j*d+b);
      else out(i*d+a,j*d+b)=x(a*d+b,i*d+j);
  return out;
}

}  // namespace memory_detail

inline std::vector<Operator> tomography_preparations(std::size_t d) {
  memory_detail::joint_order(d,1);
  detail::liouville_order(d);
  std::vector<Operator> states;
  for (const auto& v : memory_detail::kets(d)) states.push_back(memory_detail::outer(v,v));
  return states;
}

// One Kraus operator per probe branch. In every slot select a single
// branch, retaining its joint probability in the final output.
inline std::vector<Operator> tomography_branches(std::size_t d,std::size_t limit=memory_detail::default_limit) {
  memory_detail::order(d,1,1,limit);
  const auto v=memory_detail::kets(d);
  std::vector<Operator> ops;
  for (const auto& measure : v) for (const auto& prepare : v)
    ops.push_back(memory_detail::outer(prepare,measure));
  return ops;
}

inline Operator reconstruct_map(std::size_t d,std::span<const Operator> outputs) {
  memory_detail::joint_order(d,1);
  const auto n=detail::liouville_order(d);
  return memory_detail::invert(d,n,outputs,false);
}

struct ProcessAudit {
  double trace_error;
  double hermiticity_error;
  double causality_error;
  double product_defect;
  std::optional<double> minimum_eigenvalue;
};

class ProcessTensor {
  std::size_t d_,slots_;
  Operator choi_;
public:
  // Raw estimates are accepted so that errors are measurable.
  ProcessTensor(std::size_t d,std::size_t slots,Operator choi)
    : d_(d),slots_(slots),choi_(std::move(choi)) {
    const auto n=memory_detail::order(d,slots,1,std::numeric_limits<std::size_t>::max());
    detail::check(choi_,n);
  }

  static ProcessTensor reconstruct(std::size_t d,std::size_t slots,std::span<const Operator> outputs,
                                   std::size_t limit=memory_detail::default_limit) {
    const auto n=memory_detail::order(d,slots,1,limit);
    return {d,slots,memory_detail::invert(d,n,outputs,true)};
  }

  std::size_t dimension() const { return d_; }
  std::size_t slots() const { return slots_; }
  const Operator& choi() const { return choi_; }

  // Contract slot inputs and outputs with transposed Choi matrices.
  // The trace of the result is the joint branch probability.
  Operator response(std::span<const Intervention> controls) const {
    if (controls.size()!=slots_) throw std::invalid_argument("memory: need one intervention per slot");
    auto value=choi_;
    for (const auto& op : controls) {
      memory_detail::check_kraus(op,d_,false);
      const auto j=kraus_to_choi(op);
      const auto r=value.n/j.n;
      Operator out(r);
      for (std::size_t a=0; a<j.n; ++a) for (std::size_t b=0; b<j.n; ++b) {
        const auto weight=j(a,b);
        if (weight==Complex{}) continue;
        for (std::size_t i=0; i<r; ++i) for (std::size_t k=0; k<r; ++k)
          out(i,k)+=weight*value(a*r+i,b*r+k);
      }
      value=std::move(out);
    }
    detail::check(value,d_);
    return value;
  }

  // All diagnostics refer to the trace-one convention Upsilon / d^slots.
  // The Markov reference is the product of its initial state and channel
  // marginals. The eigentest is optional for large dense tensors.
  ProcessAudit audit(bool eigenvalues=true) const {
    double scale=1;
    for (std::size_t i=0; i<slots_; ++i) scale/=d_;
    const auto x=scale*choi_;
    ProcessAudit report{std::abs(trace(x)-1.),detail::norm(x-dagger(x)),0.,0.,{}};
    if (eigenvalues) report.minimum_eigenvalue=detail::eigen(x).values.front();
    auto prefix=x;
    const auto id=(1./d_)*Operator::identity(d_);
    std::vector<Operator> factors;
    for (std::size_t k=0; k<slots_; ++k) {
      const auto head=prefix.n/d_/d_;
      factors.push_back(partial_trace_a(prefix,head,d_*d_));
      auto reduced=partial_trace_b(prefix,prefix.n/d_,d_);
      prefix=partial_trace_b(reduced,head,d_);
      report.causality_error=std::max(report.causality_error,detail::norm(reduced-kron(prefix,id)));
    }
    for (auto it=factors.rbegin(); it!=factors.rend(); ++it) prefix=kron(prefix,*it);
    report.product_defect=detail::norm(x-prefix);
    return report;
  }
};

// One stationary CPTP update on system (slow) and memory (fast). A
// one-dimensional memory is an ordinary repeated system channel.
class MemoryChannel {
  std::size_t d_,m_,n_;
  Intervention kraus_;
public:
  MemoryChannel(std::size_t system,std::size_t memory,Intervention kraus)
    : d_(system),m_(memory),n_(memory_detail::joint_order(system,memory)),kraus_(std::move(kraus)) {
    memory_detail::check_kraus(kraus_,n_,true);
  }

  // Direct evolution costs linear time in the number of interventions.
  Operator response(Operator joint,std::span<const Intervention> controls) const {
    memory_detail::state(joint,n_);
    const auto id=Operator::identity(m_);
    for (const auto& op : controls) {
      memory_detail::check_kraus(op,d_,false);
      Intervention lifted;
      for (const auto& a : op) lifted.push_back(kron(a,id));
      joint=kraus_apply(kraus_,kraus_apply(lifted,joint));
    }
    auto out=partial_trace_b(joint,d_,m_);
    detail::check(out,d_);
    return out;
  }

  // Append one maximally entangled input pair at each cut. Only one
  // half of that pair interacts with the current memory. The old system
  // is retained as an intervention input leg.
  ProcessTensor process(Operator joint,std::size_t slots,std::size_t limit=memory_detail::default_limit) const {
    memory_detail::order(d_,slots,m_,limit);
    memory_detail::state(joint,n_);
    std::size_t h=d_;
    for (std::size_t step=0; step<slots; ++step) {
      Operator next(h*d_*n_);
      for (std::size_t a=0; a<h; ++a) for (std::size_t b=0; b<h; ++b) {
        Operator block(m_);
        for (std::size_t i=0; i<m_; ++i) for (std::size_t j=0; j<m_; ++j)
          block(i,j)=joint(a*m_+i,b*m_+j);
        for (std::size_t s=0; s<d_; ++s) for (std::size_t t=0; t<d_; ++t) {
          Operator e(d_);
          e(s,t)=1;
          const auto out=kraus_apply(kraus_,kron(e,block));
          for (std::size_t i=0; i<n_; ++i) for (std::size_t j=0; j<n_; ++j)
            next((a*d_+s)*n_+i,(b*d_+t)*n_+j)=out(i,j);
        }
      }
      joint=std::move(next);
      h*=d_*d_;
    }
    return {d_,slots,partial_trace_b(joint,h,m_)};
  }

  // Product initialisation rho_S (x) memory. Maps from time zero to
  // steps 1 through count, with no intervening operations.
  std::vector<Operator> maps(const Operator& memory,std::size_t count) const {
    memory_detail::state(memory,m_);
    const auto q=detail::liouville_order(d_);
    std::vector<Operator> result(count,Operator(q));
    for (std::size_t i=0; i<d_; ++i) for (std::size_t j=0; j<d_; ++j) {
      Operator e(d_);
      e(i,j)=1;
      auto x=kron(e,memory);
      for (auto& map : result) {
        x=kraus_apply(kraus_,x);
        const auto out=partial_trace_b(x,d_,m_);
        for (std::size_t s=0; s<d_; ++s) for (std::size_t t=0; t<d_; ++t)
          map(i*d_+s,j*d_+t)=out(s,t);
      }
    }
    for (const auto& j : result) detail::check(j,q);
    return result;
  }
};

class TransferTensors {
  std::size_t d_;
  std::vector<Operator> tensors_;  // row-major Liouville representation
public:
  // Time-zero identity is implicit. The input consists of cumulative
  // CPTP maps E_1 ... E_L, spaced at uniform intervals.
  TransferTensors(std::size_t d,std::span<const Operator> maps,double tolerance=1e-9) : d_(d) {
    memory_detail::joint_order(d,1);
    detail::liouville_order(d);
    if (maps.empty()) throw std::invalid_argument("memory: empty training sequence");
    std::vector<Operator> cumulative;
    for (const auto& j : maps) {
      detail::channel(j,d,tolerance);
      cumulative.push_back(memory_detail::reshape(j,d,true));
      auto t=cumulative.back();
      for (std::size_t i=0; i<tensors_.size(); ++i) t=t-tensors_[i]*cumulative[tensors_.size()-i-1];
      detail::check(t,d*d);
      tensors_.push_back(std::move(t));
    }
  }

  std::size_t size() const { return tensors_.size(); }

  Operator kernel(std::size_t lag) const {
    if (!lag || lag>size()) throw std::out_of_range("memory: invalid kernel lag");
    return memory_detail::reshape(tensors_[lag-1],d_,false);
  }

  // Raw Choi forecasts at steps 1 ... count. A modified memory depth can
  // break complete positivity. Inspect these maps before using them.
  std::vector<Operator> maps(std::size_t count,std::size_t depth=0) const {
    if (depth>size()) throw std::invalid_argument("memory: insufficient training depth");
    if (!depth) depth=size();
    std::vector<Operator> result;
    result.reserve(count);
    for (std::size_t t=0; t<count; ++t) {
      Operator x(d_*d_);
      if (t<depth) x=tensors_[t];
      for (std::size_t i=0; i<std::min(t,depth); ++i) x=x+tensors_[i]*result[t-i-1];
      detail::check(x,d_*d_);
      result.push_back(std::move(x));
    }
    for (auto& map : result) map=memory_detail::reshape(map,d_,false);
    return result;
  }
};

}  // namespace physis::quantum::open
