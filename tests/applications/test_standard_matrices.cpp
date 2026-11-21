#include "applications/matrices/standard_matrices.hpp"
#include <cmath>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <vector>
using namespace minicae;
using namespace minicae::applications;
void require(bool ok) { if(!ok) throw std::runtime_error("Reference mismatch"); }
template<class F> void invalid(F f) {
    try { f(); } catch(const std::invalid_argument&) { return; }
    throw std::runtime_error("Expected invalid_argument");
}
void unchanged(const Vector& a,const Vector& b) {
    require(a.size()==b.size());
    for(std::size_t i=0;i<a.size();++i) require(a[i]==b[i]);
}
void check(const CompressedSparseRow& a,const Vector& lo,const Vector& d,const Vector& up) {
    a.validate();
    const auto n=d.size();
    require(a.rows()==n && a.cols()==n);
    std::vector<std::size_t> ptr{0},cols;
    std::vector<double> vals;
    for(std::size_t i=0;i<n;++i) {
        for(std::size_t j=0;j<n;++j) {
            double v=0;
            if(i==j) v=d[i];
            else if(i>0 && j==i-1) v=lo[j];
            else if(j==i+1) v=up[i];
            if(v!=0) { cols.push_back(j); vals.push_back(v); }
        }
        ptr.push_back(vals.size());
    }
    require(a.row_ptr()==ptr && a.col_indices()==cols && a.values()==vals);
    Vector x(n,1);
    auto y=a*x;
    for(std::size_t i=0;i<n;++i) {
        double expected=d[i];
        if(i>0) expected+=lo[i-1];
        if(i+1<n) expected+=up[i];
        require(y[i]==expected);
    }
}
int run_checks() {
    check(make_diagonal_matrix(Vector{2,0,-3}),Vector(2),Vector{2,0,-3},Vector(2));
    check(make_tridiagonal_matrix(Vector{-1,-2},Vector{4,5,6},Vector{7,8}),
          Vector{-1,-2},Vector{4,5,6},Vector{7,8});
    std::mt19937 gen(20261111);
    for(std::size_t trial=0;trial<300;++trial) {
        const std::size_t n=trial%41;
        Vector d(n),lo(n ? n-1:0),up(n ? n-1:0);
        for(std::size_t i=0;i<n;++i) d[i]=(static_cast<int>(gen()%9)-4)*0.25;
        for(std::size_t i=0;i<lo.size();++i) {
            lo[i]=(static_cast<int>(gen()%9)-4)*0.25;
            up[i]=(static_cast<int>(gen()%9)-4)*0.25;
        }
        auto old_d=d,old_lo=lo,old_up=up;
        check(make_tridiagonal_matrix(lo,d,up),lo,d,up);
        check(make_diagonal_matrix(d),Vector(lo.size()),d,Vector(up.size()));
        unchanged(d,old_d); unchanged(lo,old_lo); unchanged(up,old_up);
    }
    for(std::size_t n : {0,1,2,5}) {
        auto m=n ? n-1:0;
        invalid([&]{make_tridiagonal_matrix(Vector(m+1),Vector(n),Vector(m));});
        invalid([&]{make_tridiagonal_matrix(Vector(m),Vector(n),Vector(m+1));});
        if(m) {
            invalid([&]{make_tridiagonal_matrix(Vector(m-1),Vector(n),Vector(m));});
            invalid([&]{make_tridiagonal_matrix(Vector(m),Vector(n),Vector(m-1));});
        }
        check(make_diagonal_matrix(Vector(n)),Vector(m),Vector(n),Vector(m));
        check(make_tridiagonal_matrix(Vector(m),Vector(n),Vector(m)),Vector(m),Vector(n),Vector(m));
    }
    for(double bad : {std::numeric_limits<double>::quiet_NaN(),std::numeric_limits<double>::infinity(),-std::numeric_limits<double>::infinity()}) {
        invalid([&]{make_diagonal_matrix(Vector{bad});});
        invalid([&]{make_tridiagonal_matrix(Vector{},Vector{bad},Vector{});});
        invalid([&]{make_tridiagonal_matrix(Vector{bad},Vector{0,0},Vector{0});});
        invalid([&]{make_tridiagonal_matrix(Vector{0},Vector{0,0},Vector{bad});});
        invalid([&]{make_tridiagonal_matrix(Vector{0},Vector{0,bad},Vector{0});});
    }
    for(std::size_t n : {0,1,2,3,7,1000}) {
        const auto a=make_nonsymmetric_tridiagonal_matrix(n);
        const Vector d(n,4),lo(n ? n-1:0,-1),up(n ? n-1:0,-2);
        check(a,lo,d,up);
        require(a.nnz()==(n ? 3*n-2:0));
        require(is_symmetric(a)==(n<2));
    }
    bool oversized_rejected=false;
    try { make_nonsymmetric_tridiagonal_matrix(std::numeric_limits<std::size_t>::max()); }
    catch(const std::length_error&) { oversized_rejected=true; }
    require(oversized_rejected);
    for(std::size_t n : {0,1,2,3,17,1000}) {
        for(double eps : {1.,1e-8,1e-100,std::numeric_limits<double>::min()}) {
            const auto a=make_ill_conditioned_diagonal_matrix(n,eps);
            a.validate();
            require(a.rows()==n && a.cols()==n && a.nnz()==n && is_symmetric(a));
            for(std::size_t i=0;i<n;++i) {
                require(a.row_ptr()[i]==i && a.col_indices()[i]==i);
                const double value=a.values()[i];
                require(std::isfinite(value) && value>0);
                if(i) require(value<=a.values()[i-1]);
                const double expected_log=n>1 ? std::log(eps)*double(i)/double(n-1):0;
                require(std::abs(std::log(value)-expected_log)<1e-10);
            }
            if(n) require(a.values().front()==1);
            if(n>1) require(a.values().back()==eps);
        }
    }
    for(std::size_t n : {0,1,3}) {
        for(double bad : {0.,-1.,2.,std::numeric_limits<double>::denorm_min(),
                          std::numeric_limits<double>::infinity(),
                          -std::numeric_limits<double>::infinity(),
                          std::numeric_limits<double>::quiet_NaN()}) {
            invalid([&]{make_ill_conditioned_diagonal_matrix(n,bad);});
        }
    }
    bool ill_oversized_rejected=false;
    try { make_ill_conditioned_diagonal_matrix(std::numeric_limits<std::size_t>::max()); }
    catch(const std::length_error&) { ill_oversized_rejected=true; }
    require(ill_oversized_rejected);
    std::cout << "Nonsymmetric standard cases and 300 random diagonal/tridiagonal pairs, empty/zero shapes, length errors, NaN/Inf and input preservation: PASS\n";
    return 0;
}

int main() {
    try { return run_checks(); }
    catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
