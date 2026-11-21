#include "applications/poisson/poisson_matrix.hpp"
#include "applications/poisson/poisson_rhs.hpp"
#include <cmath>
#include <string>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <stdexcept>
int main() {
    try {
        std::cin.imbue(std::locale::classic());
        std::cout.imbue(std::locale::classic());
        std::size_t nx=0,ny=0;
        std::string kind;
        if(!(std::cin>>nx>>ny>>kind) || nx>1000000 || ny>1000000 || (ny && nx>1000000/ny))
            throw std::runtime_error("Expected grid with at most 1000000 interior nodes");
        std::cin>>std::ws;
        if(!std::cin.eof()) throw std::runtime_error("Unexpected trailing input");
        const double pi=std::acos(-1.0);
        minicae::applications::ScalarField2D source,boundary;
        if(kind=="linear") {
            source=[](double,double){return 0.;}; boundary=[](double x,double y){return x+y;};
        } else if(kind=="quadratic") {
            source=[](double,double){return -4.;}; boundary=[](double x,double y){return x*x+y*y;};
        } else if(kind=="sine") {
            source=[=](double x,double y){return 2*pi*pi*std::sin(pi*x)*std::sin(pi*y);};
            boundary=[](double,double){return 0.;};
        } else throw std::runtime_error("Unknown problem kind");
        const auto b=minicae::applications::make_poisson_2d_rhs(nx,ny,source,boundary);
        const auto a=minicae::applications::make_poisson_2d_matrix(nx,ny);
        a.validate();
        std::cout<<std::setprecision(std::numeric_limits<double>::max_digits10);
        std::cout<<"type,index,value\nrows,0,"<<a.rows()<<"\ncols,0,"<<a.cols()<<"\nnnz,0,"<<a.nnz()<<'\n';
        for(std::size_t i=0;i<a.row_ptr().size();++i)
            std::cout<<"row_ptr,"<<i<<','<<a.row_ptr()[i]<<'\n';
        for(std::size_t i=0;i<a.nnz();++i) {
            std::cout<<"col_indices,"<<i<<','<<a.col_indices()[i]<<'\n';
            std::cout<<"values,"<<i<<','<<a.values()[i]<<'\n';
        }
        for(std::size_t i=0;i<b.size();++i)
            std::cout<<"rhs,"<<i<<','<<b[i]<<'\n';
        return 0;
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
