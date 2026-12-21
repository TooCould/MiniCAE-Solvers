#pragma once

#include "linalg/compressed_sparse_row.hpp"
#include <optional>
#include <vector>

namespace minicae {

    struct ArnoldiStepResult {
        // basis 有 k 个向量时，h 长度 k+1；最后一项为正交化余量的 L2 范数。
        // h[k] > 0 时保存归一化的新向量；h[k] == 0 时为空，禁止除以零。
        Vector h;
        // 无新方向不等于线性系统已经收敛，由 GMRES 检查真实残差。
        std::optional<Vector> next_basis;
    };

    // 执行一次 Arnoldi 正交化。
    // 输入：
    //   A     - 系数矩阵
    //   basis - 已有的正交归一基向量 v1, ..., vk
    //   k     - 当前基向量数量
    // 输出：
    //   h          - Hessenberg 矩阵第 k 列的 k+1 个系数
    //   next_basis - 新生成的正交归一基向量 v(k+1)，
    //                若发生 breakdown，则不生成新基向量
    ArnoldiStepResult arnoldi_step(const CompressedSparseRow &A, const std::vector<Vector> &basis);

    namespace detail {
        // 前置条件：A 为元素有限的非空 n 阶方阵，basis 含 1 至 n 个有限的 n 维基向量。
        // 跳过输入扫描，仍检查投影系数和余量范数的溢出。
        ArnoldiStepResult arnoldi_step_validated(const CompressedSparseRow &A,
                                                 const std::vector<Vector> &basis);
    } // namespace detail

} // namespace minicae
