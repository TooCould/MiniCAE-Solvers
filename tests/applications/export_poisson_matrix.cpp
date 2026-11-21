#include "applications/poisson/poisson_matrix.hpp"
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
        if(!(std::cin>>nx>>ny) || nx>1000000 || ny>1000000 || (ny && nx>1000000/ny))
            throw std::runtime_error("Expected grid with at most 1000000 interior nodes");
        std::cin>>std::ws;
        if(!std::cin.eof()) throw std::runtime_error("Unexpected trailing input");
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
        return 0;
    } catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
