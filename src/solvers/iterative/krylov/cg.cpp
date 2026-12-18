#include "solvers/iterative/krylov/cg.hpp"

#include "solvers/detail/iterative_solver.hpp"
#include "solvers/detail/solver_validation.hpp"
#include "common/validation.hpp"

#include <optional>
#include <stdexcept>

namespace minicae {
    std::optional<ConvergenceReason> cg_step(const CompressedSparseRow &A, Vector &p, Vector &x,
                                             Vector &r, double &rr_n, double &rr) {
        using detail::checked_result;
        rr = rr_n;
        rr_n = checked_result(dot(r, r), "cg: residual inner product overflow");
        // rr_n == 0：真实残差尚未收敛，返回 numerical_breakdown
        if (rr_n == 0.0) {
            return ConvergenceReason::numerical_breakdown;
        }
        const double beta = checked_result(rr_n / rr, "cg: beta division produced NaN/Inf");
        for (std::size_t i = 0; i < p.size(); ++i) {
            p[i] = r[i] + beta * p[i];
        }
        detail::ensure_finite<std::overflow_error>(p, "cg: direction update produced NaN/Inf");

        const Vector q = checked_result(A * p, "cg: A * p produced NaN/Inf");
        const double pAp = checked_result(dot(p, q), "cg: curvature inner product overflow");
        // pAp <= 0：返回 non_positive_curvature
        if (pAp <= 0.0) {
            return ConvergenceReason::non_positive_curvature;
        }

        const double alpha = checked_result(rr_n / pAp, "cg: alpha division produced NaN/Inf");
        axpy(alpha, p, x);
        detail::ensure_finite<std::overflow_error>(x, "cg: solution update produced NaN/Inf");
        axpy(-alpha, q, r);
        detail::ensure_finite<std::overflow_error>(r, "cg: residual update produced NaN/Inf");

        return std::nullopt;
    }

    SolverResult cg(const CompressedSparseRow &A, const Vector &b, Vector &x,
                    const SolverOptions &options) {
        detail::validate_solver_inputs(A, b, x, options, "cg");
        if (!is_symmetric(A)) {
            throw std::invalid_argument("cg: matrix must be symmetric");
        }
        Vector r; // 由公共驱动在初值评估时填入 b - A*x。
        Vector p(b.size());
        double rr_n = 1;
        double rr;
        // 公共驱动已负责初值/每轮评估、历史、正常收敛和预算判断。
        return detail::iterative_solve(A, b, x, options,
                                       [&] { return cg_step(A, p, x, r, rr_n, rr); }, &r);
    }

} // namespace minicae
