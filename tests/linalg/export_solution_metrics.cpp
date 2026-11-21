#include "linalg/solution_metrics.hpp"
#include "linalg/coordinate_matrix.hpp"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <stdexcept>

int main() {
    try {
        std::cin.imbue(std::locale::classic());
        std::cout.imbue(std::locale::classic());
        std::size_t rows=0,cols=0,count=0;
        int has_exact=0;
        if(!(std::cin>>rows>>cols>>count>>has_exact) || rows>1000000 || cols>1000000 ||
           count>1000000 || (has_exact!=0 && has_exact!=1))
            throw std::runtime_error("Expected bounded shape/count and exact-solution flag 0/1");
        minicae::CoordinateMatrix coo(rows,cols);
        for(std::size_t i=0;i<count;++i) {
            std::size_t row=0,col=0;double value=0;
            if(!(std::cin>>row>>col>>value) || !std::isfinite(value))
                throw std::runtime_error("Expected finite COO entry");
            coo.insert(row,col,value);
        }
        const auto read=[](minicae::Vector& vector) {
            for(std::size_t i=0;i<vector.size();++i)
                if(!(std::cin>>vector[i]) || !std::isfinite(vector[i]))
                    throw std::runtime_error("Expected finite vector element");
        };
        minicae::Vector b(rows),x(cols),exact(has_exact?cols:0);
        read(b);read(x);if(has_exact)read(exact);
        std::cin>>std::ws;
        if(!std::cin.eof())throw std::runtime_error("Unexpected trailing input");
        const minicae::CompressedSparseRow a(coo);
        const auto result=minicae::evaluate_solution(a,b,x,has_exact?&exact:nullptr);
        std::cout<<std::setprecision(std::numeric_limits<double>::max_digits10);
        std::cout<<"metric,value\nabsolute_residual,"<<result.absolute_residual
                 <<"\nrelative_residual,"<<result.relative_residual
                 <<"\nbackward_error,"<<result.backward_error
                 <<"\nhas_solution_error,"<<result.solution_error.has_value()<<'\n';
        if(result.solution_error)
            std::cout<<"absolute_error,"<<result.solution_error->absolute_error
                     <<"\nrelative_error,"<<result.solution_error->relative_error<<'\n';
        return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
