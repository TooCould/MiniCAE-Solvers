#include "applications/poisson/poisson_rhs.hpp"
#include "applications/poisson/poisson_matrix.hpp"
#include <tuple>
#include <vector>
#include <cmath>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace minicae::applications;
template<class E,class F>void expect(F f){try{f();}catch(const E&){return;}throw std::runtime_error("Expected exception missing");}
int run_checks(){
    const ScalarField2D zero=[](double,double){return 0.;};
    for(auto n:{0,1}) {
        expect<std::invalid_argument>([&]{make_poisson_2d_rhs(n,1,{},zero);});
        expect<std::invalid_argument>([&]{make_poisson_2d_rhs(1,n,zero,{});});
    }
    int calls=0;
    const ScalarField2D counted=[&](double,double){++calls;return 0.;};
    if(make_poisson_2d_rhs(0,2,counted,counted).size()!=0 || calls)throw std::runtime_error("Empty grid called callback");
    for(double bad:{std::numeric_limits<double>::quiet_NaN(),std::numeric_limits<double>::infinity(),-std::numeric_limits<double>::infinity()}){
        const ScalarField2D invalid=[&](double,double){return bad;};
        expect<std::invalid_argument>([&]{make_poisson_2d_rhs(1,1,invalid,zero);});
        expect<std::invalid_argument>([&]{make_poisson_2d_rhs(1,1,zero,invalid);});
    }
    const double max=std::numeric_limits<double>::max();
    expect<std::overflow_error>([&]{make_poisson_2d_rhs(1,1,zero,[&](double,double){return max;});});
    expect<std::overflow_error>([&]{make_poisson_2d_rhs(1,1,[&](double,double){return max;},[&](double,double){return max/8;});});
    struct CallbackError{};
    expect<CallbackError>([&]{make_poisson_2d_rhs(1,1,[](double,double)->double{throw CallbackError{};},zero);});
    expect<CallbackError>([&]{make_poisson_2d_rhs(1,1,zero,[](double,double)->double{throw CallbackError{};});});
    for(std::size_t nx:{1,2,5})for(std::size_t ny:{1,3,7}){
        const auto b=make_poisson_2d_rhs(nx,ny,zero,[](double x,double y){return x+y;});
        const double cx=double(nx+1)*double(nx+1),cy=double(ny+1)*double(ny+1);
        for(std::size_t iy=0;iy<ny;++iy)for(std::size_t ix=0;ix<nx;++ix){
            const double x=double(ix+1)/double(nx+1),y=double(iy+1)/double(ny+1);
            double expected=0;
            if(ix==0)expected+=y*cx;
            if(ix==nx-1)expected+=(1+y)*cx;
            if(iy==0)expected+=x*cy;
            if(iy==ny-1)expected+=(x+1)*cy;
            if(std::abs(b[iy*nx+ix]-expected)>1e-10)throw std::runtime_error("RHS mismatch");
        }
    }
    const auto max_size=std::numeric_limits<std::size_t>::max();
    expect<std::length_error>([&]{make_poisson_2d_rhs(max_size,2,zero,zero);});
    expect<std::length_error>([&]{make_poisson_2d_rhs(max_size,1,zero,zero);});
    using Call=std::tuple<char,double,double>;
    std::vector<Call> actual,expected;
    make_poisson_2d_rhs(2,3,[&](double x,double y){actual.emplace_back('s',x,y);return 0.;},
        [&](double x,double y){actual.emplace_back('b',x,y);return 0.;});
    for(std::size_t iy=0;iy<3;++iy)for(std::size_t ix=0;ix<2;++ix){
        double x=double(ix+1)*(1.0/3),y=double(iy+1)*0.25;
        expected.emplace_back('s',x,y);
        if(ix==0)expected.emplace_back('b',0,y);
        if(ix==1)expected.emplace_back('b',1,y);
        if(iy==0)expected.emplace_back('b',x,0);
        if(iy==2)expected.emplace_back('b',x,1);
    }
    if(actual!=expected)throw std::runtime_error("Callback coordinates/order");
    for(auto quadratic:{false,true})for(std::size_t nx:{1,3,8})for(std::size_t ny:{1,2,7}){
        const ScalarField2D exact=[=](double x,double y){return quadratic?x*x+y*y:x+y;};
        const auto b=make_poisson_2d_rhs(nx,ny,[=](double,double){return quadratic?-4.:0.;},exact);
        const auto a=make_poisson_2d_matrix(nx,ny);
        minicae::Vector u(nx*ny);
        for(std::size_t iy=0;iy<ny;++iy)for(std::size_t ix=0;ix<nx;++ix)
            u[iy*nx+ix]=exact(double(ix+1)/double(nx+1),double(iy+1)/double(ny+1));
        const auto product=a*u;
        for(std::size_t i=0;i<b.size();++i)
            if(std::abs(product[i]-b[i])>1e-10)throw std::runtime_error("Known solution residual");
    }
    std::cout<<"Callback validity, NaN/Inf, weighting/accumulation overflow, exception propagation and normal RHS: PASS\n";
    return 0;
}
int main(){
    try{return run_checks();}
    catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
