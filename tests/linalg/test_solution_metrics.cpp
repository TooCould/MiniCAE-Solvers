#include "linalg/solution_metrics.hpp"
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
using namespace minicae;
namespace {
void require(bool ok,const char* message){if(!ok)throw std::runtime_error(message);}
void close(double actual,double expected){require(std::abs(actual-expected)<=1e-12*std::max(1.,std::abs(expected)),"Metric mismatch");}
template<class E,class F>void throws(F f,const char* reason){
    try{f();}catch(const E& e){require(std::string(e.what()).find(reason)!=std::string::npos,"Missing diagnostic stage");return;}
    throw std::runtime_error("Expected exception missing");
}
void normal(){
    const CompressedSparseRow a(2,3,{0,2,3},{0,2,1},{2,-1,3});
    const Vector b{1,5},x{1,2,3},exact{1,1,1};
    const auto m=evaluate_solution(a,b,x,&exact);
    close(m.absolute_residual,std::sqrt(5.));
    close(m.relative_residual,std::sqrt(5./26));
    close(m.backward_error,2./14);
    require(m.solution_error.has_value(),"Missing solution error");
    close(m.solution_error->absolute_error,std::sqrt(5.));
    close(m.solution_error->relative_error,std::sqrt(5./3));
    require(!evaluate_solution(a,b,x).solution_error,"Unexpected solution error");
}
void zeros(){
    const Vector empty;
    const auto m=evaluate_solution(CompressedSparseRow{},empty,empty,&empty);
    require(m.absolute_residual==0 && m.relative_residual==0 && m.backward_error==0,"Empty metrics");
    require(m.solution_error && m.solution_error->relative_error==0,"Empty exact solution");
    const CompressedSparseRow identity(1,1,{0,1},{0},{1});
    const Vector exact{0};
    const auto p=evaluate_solution(identity,Vector{0},Vector{1},&exact);
    require(std::isinf(p.relative_residual) && p.relative_residual>0,"Positive/zero residual");
    require(std::isinf(p.solution_error->relative_error),"Positive/zero error");
    close(p.backward_error,1);
    require(evaluate_solution(CompressedSparseRow(0,2),Vector{},Vector{1,2}).absolute_residual==0,"Zero rows");
    const auto r=evaluate_solution(CompressedSparseRow(2,0),Vector{3,4},Vector{});
    close(r.absolute_residual,5);close(r.relative_residual,1);close(r.backward_error,1);
}
void invalid_inputs(){
    const CompressedSparseRow a(1,1);
    throws<std::invalid_argument>([&]{evaluate_solution(a,Vector{},Vector{0});},"dimensions");
    const Vector bad_exact(2);
    throws<std::invalid_argument>([&]{evaluate_solution(a,Vector{0},Vector{0},&bad_exact);},"exact solution length");
    for(double bad:{std::numeric_limits<double>::quiet_NaN(),std::numeric_limits<double>::infinity(),-std::numeric_limits<double>::infinity()}){
        throws<std::invalid_argument>([&]{evaluate_solution(CompressedSparseRow(1,1,{0,1},{0},{bad}),Vector{0},Vector{0});},"matrix entries");
        throws<std::invalid_argument>([&]{evaluate_solution(a,Vector{bad},Vector{0});},"RHS entries");
        throws<std::invalid_argument>([&]{evaluate_solution(a,Vector{0},Vector{bad});},"candidate solution");
        const Vector e{bad};
        throws<std::invalid_argument>([&]{evaluate_solution(a,Vector{0},Vector{0},&e);},"exact solution entries");
    }
}
void overflows(){
    const double max=std::numeric_limits<double>::max();
    const CompressedSparseRow identity(1,1,{0,1},{0},{1});
    const Vector exact{-max};
    throws<std::overflow_error>([&]{evaluate_solution(identity,Vector{0},Vector{max},&exact);},"x - x_exact");
    const Vector exact2{0,0};
    throws<std::overflow_error>([&]{evaluate_solution(CompressedSparseRow(2,2),Vector{0,0},Vector{max,max},&exact2);},"solution error L2");
    const Vector big_exact{max,max};
    throws<std::overflow_error>([&]{evaluate_solution(CompressedSparseRow(2,2),Vector{0,0},big_exact,&big_exact);},"exact solution L2");
    throws<std::overflow_error>([&]{evaluate_solution(CompressedSparseRow(2,0),Vector{max,max},Vector{});},"RHS L2");
    throws<std::overflow_error>([&]{evaluate_solution(CompressedSparseRow(1,1,{0,1},{0},{max}),Vector{0},Vector{2});},"A * x");
    // Inf - Inf during a row sum is diagnosed at the multiplication/accumulation stage.
    throws<std::overflow_error>([&]{evaluate_solution(CompressedSparseRow(1,2,{0,2},{0,1},{max,-max}),Vector{0},Vector{2,2});},"A * x");
    throws<std::overflow_error>([&]{evaluate_solution(identity,Vector{max},Vector{-max});},"b - A * x");
    throws<std::overflow_error>([&]{evaluate_solution(CompressedSparseRow(2,2,{0,1,2},{0,1},{1,1}),Vector{0,0},Vector{max,max});},"residual L2");
    throws<std::overflow_error>([&]{evaluate_solution(CompressedSparseRow(1,2,{0,2},{0,1},{max,max}),Vector{0},Vector{0,0});},"row-sum");
    throws<std::overflow_error>([&]{evaluate_solution(CompressedSparseRow(1,2,{0,1},{0},{max}),Vector{0},Vector{0,2});},"denominator multiplication");
    throws<std::overflow_error>([&]{evaluate_solution(CompressedSparseRow(1,1,{0,1},{0},{max}),Vector{max/2},Vector{1});},"denominator addition");
    const Vector tiny_exact{std::numeric_limits<double>::min()};
    throws<std::overflow_error>([&]{evaluate_solution(identity,Vector{0},Vector{max},&tiny_exact);},"relative solution error division");
    throws<std::overflow_error>([&]{evaluate_solution(identity,Vector{std::numeric_limits<double>::min()},Vector{max});},"relative residual division");
}
}
int main(int argc,char** argv){
    try{
        const std::string name=argc==2?argv[1]:"";
        if(name=="normal")normal();else if(name=="zeros")zeros();
        else if(name=="invalid_inputs")invalid_inputs();else if(name=="overflows")overflows();
        else throw std::runtime_error("Unknown test case");
        std::cout<<name<<": PASS\n";return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
