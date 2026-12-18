#pragma once

#include "linalg/compressed_sparse_row.hpp"
#include "solvers/solver_types.hpp"

namespace minicae {
    struct GMRESOptions {
        SolverOptions solver;
        std::size_t restart = 30; // 必须 > 0；每个周期最多 min(restart, n) 个方向。
    };

    // 无预条件 GMRES(m)，允许一般非对称方阵；不做对称/正定性检查。
    // 输入、别名、容差、异常与 cg 相同，复用 validate_solver_inputs。
    // restart==0 抛 invalid_argument，即使初值已收敛或预算为零也检查。
    // 空系统合法；零预算只评估初值，不分配 Krylov 工作空间。
    // iter_nums 为累计 Arnoldi 步数，跨重启累计，受 solver.max_iterations 限制。
    // 每步恢复候选 x，公共驱动记录真实 SolutionMetrics、检查收敛及预算；
    // Givens 得到的残差估计只作内部信息，不能代替真实残差判停。
    // 每周期以当前 x 为基准，保存 r、正交基、Hessenberg/Givens 和小型 RHS；
    // 完成一个方向后用本周期基准解恢复 x，不能在上个候选解上重复叠加。
    // 无新 Arnoldi 方向时仍先求可用候选解并检查真实残差；未收敛则
    // numerical_breakdown。回代零主元导致无法得到候选解时也返回该原因。
    // 不将有限退化当作 overflow_error；不为未完成的候选解增加计数/历史。
    // 工作空间尺寸用 checked_sum/product；不引入近零阈值和完整秩检查。
    // 验收：非对称系统、restart=1/小于n/大于n、跨周期预算、提前终止、
    // 奇异系统成功/失败、输入异常；NumPy 最小二乘与 SciPy GMRES 独立对照。
    SolverResult gmres(const CompressedSparseRow &A, const Vector &b, Vector &x,
                       const GMRESOptions &options = {});
} // namespace minicae
