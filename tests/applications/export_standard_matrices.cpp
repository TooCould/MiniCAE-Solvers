#include "applications/matrices/standard_matrices.hpp"
#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <locale>
#include <stdexcept>
#include <string>

int main() {
    try {
        std::cin.imbue(std::locale::classic());
        std::cout.imbue(std::locale::classic());
        std::string kind;
        std::size_t n=0;
        if (!(std::cin>>kind>>n) || n>1000000 || (kind!="diagonal" && kind!="tridiagonal" && kind!="nonsymmetric" && kind!="ill_conditioned" && kind!="block"))
            throw std::runtime_error("Expected supported matrix kind and bounded dimension");
        const auto read=[](minicae::Vector& v) {
            for (std::size_t i=0;i<v.size();++i)
                if (!(std::cin>>v[i]) || !std::isfinite(v[i]))
                    throw std::runtime_error("Expected finite vector value");
        };
        std::vector<minicae::CompressedSparseRow> blocks;
        if (kind == "block") {
            for (std::size_t k = 0; k < n; ++k) {
                std::size_t rows, cols, nnz;
                if (!(std::cin >> rows >> cols >> nnz) || rows > 1000000 || cols > 1000000 || nnz > 1000000)
                    throw std::runtime_error("Expected bounded block dimensions and nnz");
                std::vector<std::size_t> pointers(rows + 1), indices(nnz);
                std::vector<double> values(nnz);
                for (auto &v : pointers)
                    if (!(std::cin >> v)) throw std::runtime_error("Expected row pointer");
                for (auto &v : indices)
                    if (!(std::cin >> v)) throw std::runtime_error("Expected column index");
                for (auto &v : values)
                    if (!(std::cin >> v) || !std::isfinite(v)) throw std::runtime_error("Expected finite value");
                blocks.emplace_back(rows, cols, pointers, indices, values);
            }
        }
        double min_diagonal=1e-8;
        if(kind=="ill_conditioned" && !(std::cin>>min_diagonal))
            throw std::runtime_error("Expected min_diagonal");
        minicae::Vector d(n),lo(kind=="tridiagonal" && n ? n-1:0),up(lo.size());
        if(kind=="diagonal" || kind=="tridiagonal") { read(d); read(lo); read(up); }
        std::cin>>std::ws;
        if (!std::cin.eof()) throw std::runtime_error("Trailing input");
        const auto a=kind=="block" ? minicae::applications::make_block_diagonal_matrix(blocks)
            : kind=="ill_conditioned" ? minicae::applications::make_ill_conditioned_diagonal_matrix(n,min_diagonal)
            : kind=="nonsymmetric" ? minicae::applications::make_nonsymmetric_tridiagonal_matrix(n)
            : kind=="diagonal" ? minicae::applications::make_diagonal_matrix(d)
            : minicae::applications::make_tridiagonal_matrix(lo,d,up);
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
    } catch(const std::exception& error) {
        std::cerr<<error.what()<<'\n'; return 1;
    }
}
