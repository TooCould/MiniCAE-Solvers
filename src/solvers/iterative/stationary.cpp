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

        enum class StationaryMethod { Jacobi, GaussSeidel };

        SolverResult stationary_solve(const CompressedSparseRow &A, const Vector &b, Vector &x,
                                      const SolverOptions &options, StationaryMethod method) {
            const bool jacobi = method == StationaryMethod::Jacobi;
            const char *name = jacobi ? "jacobi" : "gauss_seidel";
            detail::validate_solver_inputs(A, b, x, options, name);
            Vector diag_A = diagonal(A);
            for (std::size_t i = 0; i < diag_A.size(); ++i) {
                if (diag_A[i] == 0) {
                    throw std::invalid_argument(
                        std::string(name) + ": diagonal entry is missing or zero");
                }
            }
            Vector next;
            const char *message = jacobi ? "jacobi: row update produced NaN/Inf"
                                         : "gauss_seidel: row update produced NaN/Inf";
            return detail::iterative_solve(A, b, x, options, [&]() -> std::optional<ConvergenceReason> {
                // Jacobi 首次迭代时分配缓冲区，GS 原地更新以读取本轮已更新的分量。
                if (jacobi && next.size() == 0) {
                    next = Vector(x.size());
                }
                Vector &target = jacobi ? next : x;
                for (std::size_t i = 0; i < A.rows(); ++i) {
                    const double sum = off_diagonal_dot(A, i, x);
                    target[i] = detail::checked_result((b[i] - sum) / diag_A[i], message);
                }
                if (jacobi) {
                    std::swap(x, next);
                }
                return std::nullopt;
            });
        }
    } // namespace

    SolverResult jacobi(const CompressedSparseRow &A, const Vector &b, Vector &x,
                        const SolverOptions &options) {
        return stationary_solve(A, b, x, options, StationaryMethod::Jacobi);
    }

    SolverResult gauss_seidel(const CompressedSparseRow &A, const Vector &b, Vector &x,
                              const SolverOptions &options) {
        return stationary_solve(A, b, x, options, StationaryMethod::GaussSeidel);
    }
} // namespace minicae
