#pragma once

#include "solvers/solver_types.hpp"
#include "linalg/compressed_sparse_row.hpp"
#include "linalg/vector.hpp"

namespace minicae {
    // 用 Jacobi 法求解 Ax = b，一轮内所有分量都使用上一轮的解。
    // 输入：
    //   A       - n×n 有限实矩阵，对角元均非零
    //   b       - 长度为 n 的有限右端向量
    //   x       - 长度为 n 的有限初始解，不能与 b 引用同一对象
    //   options - 有限非负的绝对、相对容差及最大迭代次数，次数为 0 时只评估初值
    // 输出：
    //   x            - 最后一次完整迭代的近似解，未迭代时保留初值
    //   SolverResult - 收敛状态、停止原因、完整迭代次数及包含初值的真实残差历史
    // 异常：
    //   invalid_argument - 输入不符合要求，x 保持原值
    //   overflow_error   - 行更新或指标计算产生非有限结果
    SolverResult jacobi(const CompressedSparseRow &A, const Vector &b, Vector &x,
                        const SolverOptions &options = {});

    // 用前向 Gauss-Seidel 法求解 Ax = b，按行更新并立即使用本轮已更新的分量。
    // 输入：
    //   A       - n×n 有限实矩阵，对角元均非零
    //   b       - 长度为 n 的有限右端向量
    //   x       - 长度为 n 的有限初始解，不能与 b 引用同一对象
    //   options - 有限非负的绝对、相对容差及最大迭代次数，次数为 0 时只评估初值
    // 输出：
    //   x            - 最后一次完整迭代的近似解，未迭代时保留初值
    //   SolverResult - 收敛状态、停止原因、完整迭代次数及包含初值的真实残差历史
    // 异常：
    //   invalid_argument - 输入不符合要求，x 保持原值
    //   overflow_error   - 行更新或指标计算产生非有限结果
    SolverResult gauss_seidel(const CompressedSparseRow &A, const Vector &b, Vector &x,
                              const SolverOptions &options = {});

} // namespace minicae
