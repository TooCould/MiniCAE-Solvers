#include "applications/assembly/detail/csr_assembly.hpp"
#include <iostream>
#include <limits>
#include <stdexcept>
using minicae::applications::detail::CsrAssembly;
void require(bool ok){if(!ok)throw std::runtime_error("CSR assembly mismatch");}
template<class E,class F>void throws(F f){try{f();}catch(const E&){return;}throw std::runtime_error("Expected exception missing");}
int main(){
    try{
        CsrAssembly wide(2,4);
        wide.append_entry(0,0,2);wide.append_entry(0,3,5);wide.append_entry(1,1,-3);
        auto a=wide.finish_csr();a.validate();
        require(a.rows()==2 && a.cols()==4 && a.row_ptr()==std::vector<std::size_t>{0,2,3});
        require(a.col_indices()==std::vector<std::size_t>{0,3,1});
        require(a.values()==std::vector<double>{2,5,-3});
        CsrAssembly tall(4,2);
        tall.append_entry(1,1,7);tall.append_entry(3,0,4);
        const auto b=tall.finish_csr();b.validate();
        require(b.rows()==4 && b.cols()==2 && b.row_ptr()==std::vector<std::size_t>{0,0,1,1,2});
        require(b.values()==std::vector<double>{7,4});
        CsrAssembly square(2);
        square.append_entry(0,0,1);square.append_entry(1,1,2);
        auto c=square.finish_csr();c.validate();
        require(c.rows()==2 && c.cols()==2 && c.nnz()==2);
        for(auto shape:{std::pair<std::size_t,std::size_t>{0,4},{4,0},{0,0}}){
            CsrAssembly empty(shape.first,shape.second);
            auto m=empty.finish_csr();m.validate();
            require(m.rows()==shape.first && m.cols()==shape.second && m.nnz()==0);
        }
        CsrAssembly bounds(2,4);
        throws<std::out_of_range>([&]{bounds.append_entry(2,0,1);});
        throws<std::out_of_range>([&]{bounds.append_entry(0,4,1);});
        throws<std::out_of_range>([&]{bounds.append_entry(0,4,0);});
        bounds.append_entry(0,3,0);
        require(bounds.finish_csr().nnz()==0);
        const auto max=std::numeric_limits<std::size_t>::max();
        throws<std::length_error>([&]{CsrAssembly too_tall(max,0);});
        CsrAssembly sparse_wide(1,max);
        sparse_wide.append_entry(0,max-1,1);
        auto large=sparse_wide.finish_csr();large.validate();
        require(large.rows()==1 && large.cols()==max && large.col_indices()[0]==max-1);
        std::cout<<"Rectangular and legacy square CSR assembly: PASS\n";return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
