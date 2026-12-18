#pragma once

#include "solvers/solver_types.hpp"
#include "linalg/compressed_sparse_row.hpp"

namespace minicae {
    // 用无预条件共轭梯度法求解 Ax = b，以真实残差判断收敛。
    // 输入：
    //   A       - n×n 有限实对称正定矩阵，入口检查对称性，正定性由调用者保证
    //   b       - 长度为 n 的有限右端向量
    //   x       - 长度为 n 的有限初始解，不能与 b 引用同一对象
    //   options - 有限非负的绝对、相对容差及最大迭代次数，次数为 0 时只评估初值
    // 输出：
    //   x            - 最后一次完整更新的近似解，未迭代时保留初值
    //   SolverResult - 收敛状态、停止原因、完整迭代次数及包含初值的真实残差历史
    //                  仍需迭代时，pᵀAp <= 0 返回 non_positive_curvature，
    //                  递推残差满足 rᵀr == 0 时返回 numerical_breakdown
    // 异常：
    //   invalid_argument - 维度、有限性、别名、容差或对称性检查失败，x 保持原值
    //   overflow_error   - 内积、迭代系数、向量更新或指标计算产生非有限结果
    SolverResult cg(const CompressedSparseRow &A, const Vector &b, Vector &x,
                    const SolverOptions &options = {});

} // namespace minicae
