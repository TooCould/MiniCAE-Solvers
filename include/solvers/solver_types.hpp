#pragma once
#include "linalg/solution_metrics.hpp"

#include <cstddef>
#include <vector>

namespace minicae {

    struct SolverOptions {
        double atol = 0.0;
        double rtol = 1e-8;
        std::size_t max_iterations = 1000;
    };

    enum class ConvergenceReason {
        initial_residual,   // 初值已满足停止条件，iter_nums == 0。
        absolute_tolerance, // 完整迭代后满足 atol；同时满足两种容差时优先此项。
        relative_tolerance, // 完整迭代后满足 rtol * ||b||₂。
        max_iterations,       // 达到上限，仍不满足停止条件。
        non_positive_curvature, // CG 中有限的 pᵀAp <= 0，无法继续标准 CG。
        numerical_breakdown   // 未满足真实残差容差，但递推内积退化为 0。
    };

    struct SolverResult {
        bool converged = false;
        ConvergenceReason convergence_reason = ConvergenceReason::initial_residual;
        std::size_t iter_nums = 0;
        // 始终记录初始及每次完整迭代后的 SolutionMetrics（绝对/相对残差、后向误差）。
        // 不提供已知解，solution_error 为 nullopt；指标均由当前近似解重新计算。
        // 正常返回时长度为 iter_nums + 1；front()/back() 为初始/最终评估指标。
        std::vector<SolutionMetrics> residual_history;
    };

} // namespace minicae
