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

    // 独立评估候选解，不求解方程，不设置收敛状态，不修改任何输入。
    // 尺寸不匹配或原始输入含 NaN/Inf：std::invalid_argument。
    // 残差 r=b-A*x 必须重新计算，不能使用求解器内部报告的残差。
    // 三个比值共用零分母规则：0/0 返回 0；正数/0 返回正无穷。
    // 除上述有意返回的正无穷外，计算中间值或最终结果非有限：std::overflow_error，信息指出出错阶段。
    SolutionMetrics evaluate_solution(const CompressedSparseRow &A, const Vector &b,
                                      const Vector &x, const Vector *x_exact = nullptr);

} // namespace minicae
