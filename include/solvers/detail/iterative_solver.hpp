#pragma once

#include "solvers/solver_types.hpp"
#include "linalg/compressed_sparse_row.hpp"
#include "linalg/solution_metrics.hpp"

namespace minicae::detail {
    // 在初值和每轮完整更新后评估真实残差，先判断收敛，再检查迭代上限。
    // 输入：
    //   A, b    - 已校验的系数矩阵和右端向量，求解期间保持不变
    //   x       - 已校验的初始解
    //   options - 绝对容差、相对容差及最大迭代次数
    //   step    - 完成一轮更新后返回 nullopt，中断时返回停止原因并保留上次完整解
    // 输出：
    //   x                - 最后一次完整更新的近似解
    //   initial_residual - 可选的独立输出，仅在初值评估时接收 b - A*x₀
    //   SolverResult     - 收敛状态、停止原因、完整迭代次数及 iter_nums + 1 条指标记录
    template<class Step>
    SolverResult iterative_solve(const CompressedSparseRow &A, const Vector &b, Vector &x,
                                 const SolverOptions &options, Step step,
                                 Vector *initial_residual = nullptr) {
        SolverResult result;
        const auto norms = fixed_norms(A, b);
        while (true) {
            // 只移交初值残差，后续真实残差评估不能覆盖算法的递推残差。
            SolutionMetrics solution = evaluate_solution_validated(
                A, b, x, norms, nullptr, result.iter_nums == 0 ? initial_residual : nullptr);
            result.residual_history.push_back(solution);
            if (solution.absolute_residual <= options.atol) {
                result.converged = true;
                result.convergence_reason = ConvergenceReason::absolute_tolerance;
                break;
            }
            if (solution.relative_residual <= options.rtol) {
                result.converged = true;
                result.convergence_reason = ConvergenceReason::relative_tolerance;
                break;
            }
            if (result.iter_nums >= options.max_iterations) {
                result.convergence_reason = ConvergenceReason::max_iterations;
                break;
            }
            // 中断时设置 converged=false 和相应原因，直接返回当前 result；
            const auto interruption = step();
            if (interruption.has_value()) {
                result.converged = false;
                result.convergence_reason = *interruption;
                return result;
            }
            ++result.iter_nums;
        }
        if (result.iter_nums == 0 && result.converged) {
            result.convergence_reason = ConvergenceReason::initial_residual;
        }
        return result;
    }

} // namespace minicae::detail
