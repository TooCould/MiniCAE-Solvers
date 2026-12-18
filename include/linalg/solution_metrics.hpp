#pragma once

#include "linalg/compressed_sparse_row.hpp"
#include "linalg/vector.hpp"

#include <optional>

namespace minicae {

    struct SolutionError {
        double absolute_error = 0.0; // ||x - x_exact||₂
        double relative_error = 0.0; // ||x - x_exact||₂ / ||x_exact||₂
    };

    struct SolutionMetrics {
        double absolute_residual = 0.0; // ||b - A*x||₂
        double relative_residual = 0.0; // ||b - A*x||₂ / ||b||₂
        double backward_error = 0.0;    // ||b - A*x||∞ / (||A||∞*||x||∞ + ||b||∞)
        std::optional<SolutionError> solution_error; // 未提供已知解时为 nullopt。
    };

    // 重新计算残差 b - A*x，评估候选解的精度。
    // 输入：
    //   A       - m×n 系数矩阵
    //   b       - 长度为 m 的右端向量
    //   x       - 长度为 n 的候选解
    //   x_exact - 可选的已知解，长度为 n
    // 输出：
    //   SolutionMetrics - 绝对残差、相对残差和后向误差，提供已知解时另含绝对与相对解误差
    //                     比值按 0/0 = 0、正数/0 = +∞ 处理
    // 异常：
    //   invalid_argument - 尺寸不匹配或输入含 NaN 或 Inf
    //   overflow_error   - 范数、分母或非零分母的除法结果非有限
    SolutionMetrics evaluate_solution(const CompressedSparseRow &A, const Vector &b,
                                      const Vector &x, const Vector *x_exact = nullptr);

    namespace detail {
        // 仅在同一次求解中复用，A 和 b 在此期间保持不变。
        struct FixedNorms {
            double b_l2;
            double b_inf;
            double A_inf;
        };

        // 计算一次求解中保持不变的范数。
        // 输入：
        //   A, b - 已校验的系数矩阵与右端向量
        // 输出：
        //   FixedNorms - b 的二范数、无穷范数及 A 的无穷范数
        FixedNorms fixed_norms(const CompressedSparseRow &A, const Vector &b);

        // 复用固定范数评估候选解，调用者已校验输入尺寸和有限性。
        // 输入：
        //   A, b    - 求解期间保持不变的系数矩阵与右端向量
        //   x       - 当前候选解
        //   norms   - 由同一组 A、b 计算的固定范数
        //   x_exact - 可选的已知解
        // 输出：
        //   SolutionMetrics - 与 evaluate_solution 相同的评估指标
        //   residual        - 可选的独立输出，评估成功后接收真实残差 b - A*x
        SolutionMetrics evaluate_solution_validated(const CompressedSparseRow &A, const Vector &b,
                                                    const Vector &x, const FixedNorms &norms,
                                                    const Vector *x_exact = nullptr,
                                                    Vector *residual = nullptr);
    }

} // namespace minicae
