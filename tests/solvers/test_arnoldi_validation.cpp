#include "solvers/iterative/krylov/detail/arnoldi.hpp"
#include <iostream>
#include <cmath>
#include <limits>
#include <stdexcept>
using namespace minicae;
template<class E,class F> void rejects(F f){try{f();}catch(const E &e){if(!*e.what())throw;return;}throw std::runtime_error("missing exception");}
int main(){ try {
 const CompressedSparseRow I(1,1,{0,1},{0},{1});
 rejects<std::invalid_argument>([]{(void)arnoldi_step({},{});});
 rejects<std::invalid_argument>([]{(void)arnoldi_step(CompressedSparseRow(1,2),{Vector{1}});});
 rejects<std::invalid_argument>([&]{(void)arnoldi_step(I,{});});
 rejects<std::invalid_argument>([&]{(void)arnoldi_step(I,{Vector{1},Vector{1}});});
 rejects<std::invalid_argument>([&]{(void)arnoldi_step(I,{Vector{1,2}});});
 for(double bad:{std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()}){
  rejects<std::invalid_argument>([&]{(void)arnoldi_step(I,{Vector{bad}});});
  rejects<std::invalid_argument>([&]{(void)arnoldi_step(CompressedSparseRow(1,1,{0,1},{0},{bad}),{Vector{1}});});
 }
 // Unit basis, finite inputs, overflowing SpMV accumulation.
 const double m=std::numeric_limits<double>::max();
 rejects<std::overflow_error>([&]{(void)arnoldi_step(CompressedSparseRow(2,2,{0,2,2},{0,1},{m,m}),{Vector{0.8,0.6}});});
 rejects<std::overflow_error>([&]{(void)arnoldi_step(CompressedSparseRow(3,3,{0,0,1,2},{0,0},{m,m}),{Vector{1,0,0}});});

 const auto require=[](bool ok){if(!ok)throw std::runtime_error("Arnoldi result check failed");};
 const auto result=arnoldi_step(I,{Vector{1}});
 require(result.h.size()==2 && result.h[0]==1 && result.h[1]==0 && !result.next_basis);
 const auto zero=arnoldi_step(CompressedSparseRow(1,1),{Vector{1}});
 require(zero.h[0]==0 && zero.h[1]==0 && !zero.next_basis);
 // Nonsymmetric upper Hessenberg: known exact basis and coefficients over several steps.
 const CompressedSparseRow A(4,4,{0,2,5,8,10},{0,1,0,1,2,1,2,3,2,3},{2,3,1,4,5,1,6,7,1,8});
 std::vector<Vector> basis{Vector{1,0,0,0}};
 for(std::size_t j=0;j<4;++j){
  const auto before=basis;
  const auto step=arnoldi_step(A,basis);
  require(step.h.size()==j+2 && step.h[j+1]==(j<3?1.:0.));
  require(step.next_basis.has_value()==(j<3));
  Vector reconstructed(4);
  for(std::size_t i=0;i<basis.size();++i) axpy(step.h[i],basis[i],reconstructed);
  if(step.next_basis){
   axpy(step.h[j+1],*step.next_basis,reconstructed);
   require(std::abs(norm2(*step.next_basis)-1)<1e-14);
   for(const auto &v:basis) require(std::abs(dot(v,*step.next_basis))<1e-14);
  }
  require(norm2(A*basis.back()-reconstructed)<1e-13);
  for(std::size_t i=0;i<basis.size();++i) require(norm2(basis[i]-before[i])==0);
  if(step.next_basis) basis.push_back(*step.next_basis);
 }
 std::cout<<"Arnoldi validation: PASS\n";
 } catch(const std::exception &e){std::cerr<<e.what()<<"\n";return 1;}
}
