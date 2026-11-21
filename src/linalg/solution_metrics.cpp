#include "linalg/solution_metrics.hpp"
#include "common/numeric.hpp"

#include <stdexcept>

namespace minicae {
    namespace {
        double metric_ratio(double numerator, double denominator, const char *message) {
            try {
                return detail::nonnegative_ratio(numerator, denominator);
            } catch (const std::overflow_error &) {
                throw std::overflow_error(message);
            }
        }
    } // namespace

    SolutionMetrics evaluate_solution(const CompressedSparseRow &A, const Vector &b,
                                      const Vector &x, const Vector *x_exact) {
        using detail::checked_result;
        // 支持非方阵；b.size()==A.rows()，x.size()==A.cols()。
        // 尺寸不匹配，或 A.values()/b/x/已知解含 NaN/Inf：std::invalid_argument。
        if (A.cols() != x.size() || A.rows() != b.size()) {
            throw std::invalid_argument("evaluate_solution: matrix and vector dimensions mismatch");
        }
        if (x_exact && x_exact->size() != x.size()) {
            throw std::invalid_argument("evaluate_solution: exact solution length mismatch");
        }
        for (double value : A.values()) {
            detail::ensure_finite(value, "evaluate_solution: matrix entries must be finite");
        }
        detail::ensure_finite(b, "evaluate_solution: RHS entries must be finite");
        detail::ensure_finite(x, "evaluate_solution: candidate solution entries must be finite");
        if (x_exact) {
            detail::ensure_finite(*x_exact, "evaluate_solution: exact solution entries must be finite");
        }
        SolutionMetrics metrics;
        // x_exact 非空时须指向有效向量，且其长度等于 x.size()。
        if (x_exact) {
            metrics.solution_error.emplace();
            const auto difference = checked_result(
                x - *x_exact, "evaluate_solution: x - x_exact produced NaN/Inf");
            const double abs_err = checked_result(
                norm2(difference), "evaluate_solution: solution error L2 norm overflow");
            const double l2_exact = checked_result(
                norm2(*x_exact), "evaluate_solution: exact solution L2 norm overflow");
            metrics.solution_error->absolute_error = abs_err;
            metrics.solution_error->relative_error = metric_ratio(
                abs_err, l2_exact, "evaluate_solution: relative solution error division overflow");
        }
        const double norm2_b = checked_result(norm2(b), "evaluate_solution: RHS L2 norm overflow");
        const auto product = checked_result(
            A * x, "evaluate_solution: A * x produced NaN/Inf during multiplication or accumulation");
        const auto vec_res = checked_result(b - product, "evaluate_solution: b - A * x produced NaN/Inf");
        metrics.absolute_residual = checked_result(
            norm2(vec_res), "evaluate_solution: residual L2 norm overflow");
        metrics.relative_residual = metric_ratio(
            metrics.absolute_residual, norm2_b, "evaluate_solution: relative residual division overflow");

        const double inf_res = norm_inf(vec_res);
        const double inf_A = checked_result(
            norm_inf(A), "evaluate_solution: matrix infinity norm row-sum overflow");
        const double inf_x = norm_inf(x);
        const double inf_b = norm_inf(b);
        const double denominator_product = checked_result(
            inf_A * inf_x, "evaluate_solution: backward error denominator multiplication overflow");
        const double inf_denom = checked_result(
            denominator_product + inf_b, "evaluate_solution: backward error denominator addition overflow");
        metrics.backward_error = metric_ratio(
            inf_res, inf_denom, "evaluate_solution: backward error division overflow");
        return metrics;
    }

} // namespace minicae
