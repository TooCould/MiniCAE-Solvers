#pragma once

#include "linalg/compressed_sparse_row.hpp"

#include <cstddef>
#include <functional>
#include <vector>

namespace minicae::applications {

    // 相对于当前节点的偏移，以及该邻点在当前方程中的系数。
    struct StencilCoefficient {
        int dx;
        int dy;
        double value;
    };

    // 接收 0-based 内部节点坐标；允许返回指向域外的偏移。
    // 框架每次调用前清空 out；回调向 out 追加当前节点的模板项。
    using StencilGenerator = std::function<void(std::size_t ix, std::size_t iy,
                                         std::vector<StencilCoefficient> &out)>;

    // 将 nx×ny 个内部节点上的局部模板装配为 N×N CSR，N=nx*ny。
    // 编号 k=iy*nx+ix；按 iy 外层、ix 内层的顺序，每个节点调用 generate_stencil 一次。
    // 邻点为 (ix+dx, iy+dy)，须安全处理负偏移，不能直接进行无符号加法。
    // 域外邻点视为齐次 Dirichlet 零值，丢弃对应项，不自动修改中心系数。
    // 行内列号排序；重复邻点系数累加；清理显式零及抵消产生的零。
    // 先检查回调非空；nx 或 ny 为 0 时返回 0×0，且不调用回调。
    // 空回调或非有限输入系数：std::invalid_argument（域外项也检查系数）。
    // N、N+1、累计 nnz 溢出或超出容器长度限制：std::length_error。
    // 合并系数产生非有限结果：std::overflow_error；回调异常原样传播。
    // 这里只装配矩阵；物理尺寸、步长和 PDE 系数由回调捕获并计算。
    CompressedSparseRow assemble_stencil_2d(std::size_t nx, std::size_t ny,
                                           const StencilGenerator &generate_stencil);

} // namespace minicae::applications
