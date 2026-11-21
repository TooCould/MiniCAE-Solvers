#include "applications/matrices/standard_matrices.hpp"
#include "common/validation.hpp"
#include <iostream>
#include <limits>
#include <stdexcept>
#include <utility>
using namespace minicae;
using minicae::applications::make_block_diagonal_matrix;
namespace {
void require(bool ok){if(!ok)throw std::runtime_error("Block diagonal mismatch");}
template<class E,class F>void throws(F f){try{f();}catch(const E&){return;}throw std::runtime_error("Expected exception missing");}
}
int main(){
    try{
        const CompressedSparseRow a(1,1,{0,1},{0},{2});
        const CompressedSparseRow b(1,2,{0,2},{0,1},{3,4});
        const std::vector<CompressedSparseRow> blocks{a,b,a};
        const auto m=make_block_diagonal_matrix(blocks);m.validate();
        require(m.rows()==3 && m.cols()==4);
        require(m.row_ptr()==std::vector<std::size_t>{0,1,3,4});
        require(m.col_indices()==std::vector<std::size_t>{0,1,2,3});
        require(m.values()==std::vector<double>{2,3,4,2});
        require(blocks[0].values()==a.values() && blocks[1].row_ptr()==b.row_ptr());
        const auto padded=make_block_diagonal_matrix({CompressedSparseRow(2,0),a,CompressedSparseRow(0,2),b});
        require(padded.rows()==4 && padded.cols()==5);
        require(padded.row_ptr()==std::vector<std::size_t>{0,0,0,1,3});
        require(padded.col_indices()==std::vector<std::size_t>{0,3,4});
        const auto empty=make_block_diagonal_matrix({});empty.validate();
        require(empty.rows()==0 && empty.cols()==0);
        const auto max=std::numeric_limits<std::size_t>::max();
        throws<std::length_error>([&]{make_block_diagonal_matrix({CompressedSparseRow(0,max),CompressedSparseRow(0,1)});});
        require(make_block_diagonal_matrix({CompressedSparseRow(0,max)}).cols()==max);
        for(double bad:{std::numeric_limits<double>::infinity(),-std::numeric_limits<double>::infinity(),std::numeric_limits<double>::quiet_NaN()}){
            throws<std::invalid_argument>([&]{make_block_diagonal_matrix({CompressedSparseRow(1,1,{0,1},{0},{bad})});});
        }
        // Moved-from CSR objects need not retain a valid structure; reject before reading entries.
        CompressedSparseRow moved(1,1);
        auto destination=std::move(moved);
        if(moved.row_ptr().size()!=moved.rows()+1)
            throws<std::invalid_argument>([&]{make_block_diagonal_matrix({moved});});
        destination.validate();
        require(detail::checked_sum(0,max,"sum")==max);
        require(detail::checked_sum(max-1,1,"sum")==max);
        throws<std::length_error>([&]{detail::checked_sum(max,1,"sum");});
        std::cout<<"Block assembly validation, offsets, finite values and checked sums: PASS\n";
        return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 1;}
}
