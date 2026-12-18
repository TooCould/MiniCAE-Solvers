#include "solvers/iterative/stationary.hpp"
#include "solvers/solver_types.hpp"
#include "solvers/detail/solver_validation.hpp"
#include "solvers/detail/iterative_solver.hpp"
#include "common/validation.hpp"
#include "linalg/compressed_sparse_row.hpp"
#include "linalg/solution_metrics.hpp"

#include <stdexcept>
#include <string>
#include <utility>

namespace minicae {
    namespace {

        // 前置条件：CSR 结构有效，i < A.rows()，x.size() == A.cols()，输入均有限。
        // 仅计算 sum(j != i, A(i,j)*x[j])；空和返回 0，不修改输入。
        // 有限性由调用方在该行更新完成后检查。
        double off_diagonal_dot(const CompressedSparseRow &A, std::size_t i, const Vector &x) {
            const auto &row_ptr = A.row_ptr();
            const auto &columns = A.col_indices();
            const auto &values = A.values();
            double sum = 0.0;
            for (std::size_t k = row_ptr[i]; k < row_ptr[i + 1]; ++k) {
                if (columns[k] == i) {
                    continue;
                }
                sum += values[k] * x[columns[k]];
            }
            return sum;
        }

        // 本轮始终读取 x，全部行更新成功后交换两个缓冲区。
        std::optional<ConvergenceReason> jacobi_step(const CompressedSparseRow &A, const Vector &b, Vector &x,
                          const Vector &diag_A, Vector &x_n) {
            for (std::size_t i = 0; i < A.rows(); ++i) {
                double sum = off_diagonal_dot(A, i, x);
                const double numerator = b[i] - sum;
                x_n[i] = detail::checked_result(
                    numerator / diag_A[i], "jacobi: row update produced NaN/Inf");
            }
            std::swap(x, x_n);
            return std::nullopt;
        }

        // 前置条件由公共驱动保证；只负责一轮前向 GS，不能记录历史或增加计数。
        std::optional<ConvergenceReason> gauss_seidel_step(const CompressedSparseRow &A, const Vector &b, Vector &x,
                               const Vector &diag_A) {
            for (std::size_t i = 0; i < A.rows(); ++i) {
                double sum = off_diagonal_dot(A, i, x);
                const double numerator = b[i] - sum;
                x[i] = detail::checked_result(
                    numerator / diag_A[i], "gauss_seidel: row update produced NaN/Inf");
            }
            return std::nullopt;
        }

        // 定常迭代专属准备：校验和提取非零对角线，再委托公共迭代驱动。
        template<class Step>
        SolverResult stationary_solve(const CompressedSparseRow &A, const Vector &b, Vector &x,
                                      const SolverOptions &options, Step step, const char *name) {
            detail::validate_solver_inputs(A, b, x, options, name);
            Vector diag_A = diagonal(A);
            for (std::size_t i = 0; i < diag_A.size(); ++i) {
                if (diag_A[i] == 0) {
                    throw std::invalid_argument(
                        std::string(name) + ": diagonal entry is missing or zero");
                }
            }
            return detail::iterative_solve(A, b, x, options, [&] {
                return step(A, b, x, diag_A);
            });
        }

    } // namespace

    SolverResult jacobi(const CompressedSparseRow &A, const Vector &b, Vector &x,
                        const SolverOptions &options) {
        Vector next;
        return stationary_solve(A, b, x, options, [&](const auto &matrix, const auto &rhs,
                                                       Vector &current, const Vector &diag) {
            if (next.size() == 0) {
                next = Vector(current.size());
            }
            return jacobi_step(matrix, rhs, current, diag, next);
        }, "jacobi");
    }

    SolverResult gauss_seidel(const CompressedSparseRow &A, const Vector &b, Vector &x,
                              const SolverOptions &options) {
        return stationary_solve(A, b, x, options, gauss_seidel_step, "gauss_seidel");
    }

} // namespace minicae
