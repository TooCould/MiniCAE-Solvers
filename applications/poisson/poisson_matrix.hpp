#pragma once

#include "linalg/compressed_sparse_row.hpp"

#include <cstddef>

namespace minicae::applications {

    // 单位正方形 (0,1)×(0,1) 上 -Δu 的五点差分矩阵，返回 CSR。
    // 由 lambda 提供中心、左、右、下、上五项，交给 assemble_stencil_2d 装配。
    // nx、ny 分别为 x、y 方向的内部节点数，不包含边界；N = nx*ny。
    // hx = 1/(nx+1)，hy = 1/(ny+1)，结果尺寸为 N×N。
    // 内部节点使用 0-based 编号：k = iy*nx + ix（x 方向变化最快）。
    // A(k,k) = 2/hx² + 2/hy²；左右内部邻点系数为 -1/hx²，
    // 上下内部邻点系数为 -1/hy²；不得连接相邻网格行的首尾节点。
    // 采用齐次 Dirichlet 边界：不存储边界自由度，主对角系数不因缺少邻点而减少。
    // 本接口仅返回矩阵；非零边界值的 RHS 修正和函数 f 的采样留到后续接口。
    // nx 或 ny 为 0 时返回 0×0；否则 N 或 N+1 溢出时抛出 std::length_error。
    CompressedSparseRow make_poisson_2d_matrix(std::size_t nx, std::size_t ny);

} // namespace minicae::applications
