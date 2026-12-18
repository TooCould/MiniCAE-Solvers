#include "solvers/iterative/krylov/cg.hpp"
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
using namespace minicae;
namespace {
void require(bool ok) { if (!ok) throw std::runtime_error("CG validation failed"); }
template<class E, class F> void rejects(F action) {
    try { action(); } catch (const E &e) { require(std::string(e.what()).size() > 0); return; }
    throw std::runtime_error("expected exception missing");
}
void state(const SolverResult &s, bool converged, ConvergenceReason reason, std::size_t k) {
    require(s.converged == converged && s.convergence_reason == reason && s.iter_nums == k);
    require(s.residual_history.size() == k + 1);
    for (const auto &m : s.residual_history) require(!m.solution_error);
}
}
int main() {
 try {
    const CompressedSparseRow I(1,1,{0,1},{0},{1});
    SolverOptions o; o.max_iterations=0;
    Vector x{0};
    state(cg(I,{1e155},x,o),false,ConvergenceReason::max_iterations,0); require(x[0]==0);
    o.atol=1e156;
    state(cg(I,{1e155},x,o),true,ConvergenceReason::initial_residual,0);
    o.atol=0; o.rtol=1;
    state(cg(I,{2},x,o),true,ConvergenceReason::initial_residual,0);
    o.rtol=1e-8;
    Vector empty;
    state(cg({},Vector{},empty,o),true,ConvergenceReason::initial_residual,0);
    Vector exact{2}; state(cg(I,{2},exact,o),true,ConvergenceReason::initial_residual,0);
    const auto invalid = [&](const CompressedSparseRow &A, const Vector &b, Vector v, SolverOptions opts) {
        Vector before=v;
        rejects<std::invalid_argument>([&]{ (void)cg(A,b,v,opts); });
        for(std::size_t i=0;i<v.size();++i) require(v[i]==before[i] || (std::isnan(v[i])&&std::isnan(before[i])));
    };
    invalid(CompressedSparseRow(1,2),{1},{0,0},o);
    invalid(I,{},x,o); invalid(I,{1},{},o);
    invalid(CompressedSparseRow(2,2,{0,2,3},{0,1,1},{2,1,2}),{1,1},{0,0},o);
    for(double bad : {-1.,std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()}) {
        auto opts=o; opts.atol=bad; invalid(I,{1},x,opts);
        opts=o; opts.rtol=bad; invalid(I,{1},x,opts);
        if(bad!=-1.) {
            invalid(I,{bad},x,o); invalid(I,{1},{bad},o);
            invalid(CompressedSparseRow(1,1,{0,1},{0},{bad}),{1},x,o);
        }
    }
    rejects<std::invalid_argument>([&]{(void)cg(I,x,x,o);}); require(x[0]==0);
    rejects<std::invalid_argument>([&]{(void)cg({},empty,empty,o);});
    o.max_iterations=1;
    state(cg(I,{2},x,o),true,ConvergenceReason::absolute_tolerance,1); require(x[0]==2);
    x[0]=0;
    state(cg(I,{1e-200},x,o),false,ConvergenceReason::numerical_breakdown,0); require(x[0]==0);
    for(double diagonal : {-2.,0.}) {
        state(cg(diagonal == 0. ? CompressedSparseRow(1,1) : CompressedSparseRow(1,1,{0,1},{0},{diagonal}),{2},x,o),false,ConvergenceReason::non_positive_curvature,0);
        require(x[0]==0);
    }
    rejects<std::overflow_error>([&]{(void)cg(I,{1e155},x,o);});
    rejects<std::overflow_error>([&]{(void)cg(CompressedSparseRow(1,1,{0,1},{0},{1e308}),{2},x,o);});
    // A later curvature failure must retain the first completed iterate and its history.
    const CompressedSparseRow indefinite(2,2,{0,1,2},{0,1},{1,-1});
    Vector y{0,0}; o.max_iterations=10;
    auto result=cg(indefinite,{2,1},y,o);
    state(result,false,ConvergenceReason::non_positive_curvature,1);
    require(std::abs(y[0]-10./3)<1e-14 && std::abs(y[1]-5./3)<1e-14);
    const auto metrics=evaluate_solution(indefinite,{2,1},y);
    require(metrics.absolute_residual==result.residual_history.back().absolute_residual);
    std::cout<<"CG validation: PASS\n";
 } catch(const std::exception &e) { std::cerr<<e.what()<<'\n'; return 1; }
}
