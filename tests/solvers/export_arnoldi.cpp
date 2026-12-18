#include "solvers/iterative/krylov/detail/arnoldi.hpp"
#include <iomanip>
#include <cstdlib>
#include <string>
#include <iostream>
#include <stdexcept>
namespace {
double read_value() {
 std::string token;
 if(!(std::cin>>token))throw std::invalid_argument("missing numeric input");
 char *end=nullptr;
 // strtod accepts representable subnormals even when errno reports underflow.
 const double v=std::strtod(token.c_str(),&end);
 if(end==token.c_str() || *end!='\0')throw std::invalid_argument("invalid numeric input");
 return v;
}
}
int main(){
 try {
  std::size_t n,k; if(!(std::cin>>n>>k))throw std::invalid_argument("invalid header");
  std::vector<std::size_t> rows{0},columns;
  std::vector<double> values;
  for(std::size_t i=0;i<n;++i){
   for(std::size_t j=0;j<n;++j){double v=read_value();if(v!=0){columns.push_back(j);values.push_back(v);}}
   rows.push_back(values.size());
  }
  std::vector<minicae::Vector> basis(k,minicae::Vector(n));
  for(auto &v:basis)for(std::size_t i=0;i<n;++i)v[i]=read_value();
  auto s=minicae::arnoldi_step(minicae::CompressedSparseRow(n,n,rows,columns,values),basis);
  std::cout<<std::setprecision(17);
  for(std::size_t i=0;i<s.h.size();++i)std::cout<<s.h[i]<<' ';
  std::cout<<'\n'<<s.next_basis.has_value()<<'\n';
  if(s.next_basis)for(std::size_t i=0;i<n;++i)std::cout<<(*s.next_basis)[i]<<' ';
  std::cout<<'\n';
 }catch(const std::exception &e){std::cerr<<e.what()<<'\n';return 1;}
}
