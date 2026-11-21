#pragma once

#include "linalg/vector.hpp"

#include <cstddef>
#include <functional>

namespace minicae::applications {

    using ScalarField2D = std::function<double(double x, double y)>;

    // 返回单位正方形上 -Δu=f、u=g 的内部 RHS，长度 N=nx*ny，与 Poisson 矩阵配套。
    // hx=1/(nx+1)、hy=1/(ny+1)；k=iy*nx+ix，x=(ix+1)*hx、y=(iy+1)*hy。
    // b[k]=source(x,y)；左/右邻点在边界时分别加 boundary(0,y)/hx²、boundary(1,y)/hx²；
    // 下/上邻点在边界时分别加 boundary(x,0)/hy²、boundary(x,1)/hy²。四侧独立判断。
    // iy 外层、ix 内层；每点调用一次 source，再按左、右、下、上采样相邻边界（不采样角点）。
    // 先拒绝空回调；任一维为零则返回空向量、不调用回调。
    // 空回调或非有限返回值：invalid_argument；加权/累加溢出：overflow_error；
    // N、N+1 或容器长度溢出：length_error；回调异常原样传播。
    Vector make_poisson_2d_rhs(std::size_t nx, std::size_t ny,
                               const ScalarField2D &source,
                               const ScalarField2D &boundary);

} // namespace minicae::applications
