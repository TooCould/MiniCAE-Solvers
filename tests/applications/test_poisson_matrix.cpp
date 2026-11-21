#include "applications/poisson/poisson_matrix.hpp"
#include "applications/assembly/stencil_assembly.hpp"
#include <cmath>
#include <limits>
#include <utility>
#include <climits>
#include <iostream>
#include <stdexcept>
using namespace minicae::applications;
template<class Exception, class F> void expect_exception(F f) {
    try { f(); } catch(const Exception&) { return; }
    throw std::runtime_error("Expected exception not thrown");
}
void require(bool ok,const char* message) { if(!ok) throw std::runtime_error(message); }
int run_checks() {
    for(std::size_t nx=0;nx<6;++nx) for(std::size_t ny=0;ny<5;++ny) {
        const auto a=make_poisson_2d_matrix(nx,ny); a.validate();
        const auto n=nx*ny;
        if(a.rows()!=n || a.cols()!=n) throw std::runtime_error("shape");
        const double cx=double(nx+1)*double(nx+1),cy=double(ny+1)*double(ny+1);
        for(std::size_t row=0;row<n;++row) for(std::size_t col=0;col<n;++col) {
            double value=0;
            for(auto k=a.row_ptr()[row];k<a.row_ptr()[row+1];++k)
                if(a.col_indices()[k]==col) value=a.values()[k];
            double expected=0;
            const auto rx=row%nx,ry=row/nx,sx=col%nx,sy=col/nx;
            if(row==col) expected=2*(cx+cy);
            else if(ry==sy && (rx+1==sx || sx+1==rx)) expected=-cx;
            else if(rx==sx && (ry+1==sy || sy+1==ry)) expected=-cy;
            if(std::abs(value-expected)>1e-10) throw std::runtime_error("matrix mismatch");
        }
    }
    std::size_t calls=0;
    const auto a=assemble_stencil_2d(2,3,[&](auto x,auto y,auto& out){
        if(y*2+x!=calls++) throw std::runtime_error("callback order");
        if(!out.empty()) throw std::runtime_error("out not empty");
        out.push_back({INT_MIN,0,1});out.push_back({INT_MAX,0,1});
        out.push_back({0,INT_MIN,1});out.push_back({0,INT_MAX,1});
        out.push_back({0,0,2});out.push_back({0,0,-1});
    });
    a.validate();
    if(calls!=6 || a.nnz()!=6) throw std::runtime_error("assembly mismatch");
    const auto merged=assemble_stencil_2d(1,1,[](auto,auto,auto& out){
        out={{0,0,1},{0,0,2},{0,0,-3},{0,0,4},{0,0,0}};
    });
    require(merged.nnz()==1 && merged.values()[0]==4,"Merge mismatch");
    const auto canceled=assemble_stencil_2d(1,1,[](auto,auto,auto& out){
        out={{0,0,2},{0,0,-2}};
    });
    require(canceled.nnz()==0,"Cancellation mismatch");
    const auto custom=assemble_stencil_2d(3,2,[](auto,auto,auto& out){
        out={{1,0,3},{0,0,2},{-1,0,-1},{0,0,-1},{0,1,4}};
    });
    custom.validate();
    for(std::size_t row=0;row<6;++row) {
        for(std::size_t col=0;col<6;++col) {
            double expected=0,actual=0;
            if(row==col) expected=1;
            else if(row/3==col/3 && col==row+1) expected=3;
            else if(row/3==col/3 && row==col+1) expected=-1;
            else if(col==row+3) expected=4;
            for(auto j=custom.row_ptr()[row];j<custom.row_ptr()[row+1];++j)
                if(custom.col_indices()[j]==col) actual=custom.values()[j];
            require(actual==expected,"Custom asymmetric stencil mismatch");
        }
    }
    int empty_calls=0;
    const StencilGenerator noop=[&](auto,auto,auto&){++empty_calls;};
    assemble_stencil_2d(0,3,noop); assemble_stencil_2d(3,0,noop);
    require(empty_calls==0,"Empty grid called generator");
    expect_exception<std::invalid_argument>([]{assemble_stencil_2d(0,0,{});});
    expect_exception<std::invalid_argument>([]{assemble_stencil_2d(1,1,{});});
    const auto max=std::numeric_limits<std::size_t>::max();
    for(auto shape : {std::pair<std::size_t,std::size_t>{max,2},{max,1}}) {
        expect_exception<std::length_error>([&]{assemble_stencil_2d(shape.first,shape.second,noop);});
        expect_exception<std::length_error>([&]{make_poisson_2d_matrix(shape.first,shape.second);});
    }
    for(double value : {std::numeric_limits<double>::infinity(),
                       -std::numeric_limits<double>::infinity(),
                       std::numeric_limits<double>::quiet_NaN()}) {
        for(int dx : {0,100}) expect_exception<std::invalid_argument>([&]{
            assemble_stencil_2d(1,1,[&](auto,auto,auto& out){out.push_back({dx,0,value});});
        });
    }
    for(double sign : {1.,-1.}) expect_exception<std::overflow_error>([&]{
        assemble_stencil_2d(1,1,[&](auto,auto,auto& out){
            const auto m=sign*std::numeric_limits<double>::max();
            out={{0,0,m},{0,0,m}};
        });
    });
    struct CallbackError {};
    expect_exception<CallbackError>([]{assemble_stencil_2d(1,1,[](auto,auto,auto&){throw CallbackError{};});});
    std::cout<<"30 Poisson grid shapes, callback order and extreme offsets, merging and exceptions: PASS\n";
    return 0;
}
int main() {
    try { return run_checks(); }
    catch (const std::exception& error) { std::cerr<<error.what()<<'\n'; return 1; }
}
