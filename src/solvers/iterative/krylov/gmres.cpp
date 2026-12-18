#include "solvers/iterative/krylov/gmres.hpp"

#include "common/validation.hpp"
#include "solvers/detail/iterative_solver.hpp"
#include "solvers/detail/solver_validation.hpp"
#include "solvers/iterative/krylov/detail/arnoldi.hpp"
#include "solvers/iterative/krylov/detail/back_substitution.hpp"
#include "solvers/iterative/krylov/detail/givens.hpp"

#include <algorithm>
#include <optional>
#include <stdexcept>
#include <utility>
#include <vector>

namespace minicae {
    namespace {
        struct GMRESCycle {
            Vector x0;
            std::vector<Vector> basis;
            std::vector<Vector> H;
            std::vector<GivensTransform> transforms;
            Vector g;
            bool no_next_basis = false;
        };

        // 每个周期固定基准解，右端项只初始化一次。
        void start_cycle(GMRESCycle &cycle, const Vector &x, const Vector &r,
                         double beta, std::size_t limit) {
            const auto size = detail::checked_sum(limit, 1, "gmres: RHS size overflow");
            cycle.x0 = x;
            cycle.basis.clear();
            cycle.H.clear();
            cycle.transforms.clear();
            cycle.basis.push_back(r / beta);
            cycle.g = Vector(size);
            cycle.g[0] = beta;
        }

        std::optional<ConvergenceReason> gmres_step(const CompressedSparseRow &A, Vector &x,
                                                    GMRESCycle &cycle) {
            auto &[x0, basis, H, transforms, g, no_next_basis] = cycle;
            auto arnoldi_step_result = arnoldi_step(A, basis);
            no_next_basis = !arnoldi_step_result.next_basis;
            if (!no_next_basis) {
                basis.push_back(std::move(*arnoldi_step_result.next_basis));
            }
            H.push_back(std::move(arnoldi_step_result.h));

            std::size_t k = 0;
            for (; k < transforms.size(); ++k) {
                givens_rotation_step(transforms[k], H.back()[k], H.back()[k + 1]);
            }
            transforms.push_back(make_givens(H.back()[k], H.back()[k + 1]));
            givens_rotation_step(transforms[k], H.back()[k], H.back()[k + 1]);
            givens_rotation_step(transforms[k], g[k], g[k + 1]);

            // 回代只检查 g 的前 H.size() 项，第 H.size() + 1 项未参与回代，需要单独检查有限性。
            detail::ensure_finite<std::overflow_error>(g[H.size()], "gmres: RHS overflow");
            auto solution = back_substitution(H, g);
            if (!solution) {
                return ConvergenceReason::numerical_breakdown;
            }
            const Vector &y = *solution;
            Vector candidate = x0;
            for (std::size_t i = 0; i < y.size(); ++i) {
                candidate += basis[i] * y[i];
            }
            detail::ensure_finite<std::overflow_error>(candidate, "gmres: solution overflow");
            x = std::move(candidate);
            return std::nullopt;
        }
    } // namespace

    SolverResult gmres(const CompressedSparseRow &A, const Vector &b, Vector &x,
                       const GMRESOptions &options) {
        detail::validate_solver_inputs(A, b, x, options.solver, "gmres");
        if (options.restart == 0) {
            throw std::invalid_argument("gmres: restart must be positive");
        }
        const auto limit = std::min({options.restart, b.size(), options.solver.max_iterations});
        GMRESCycle cycle;
        Vector r;
        auto step = [&]() -> std::optional<ConvergenceReason> {
            // 上一步已经交给公共驱动检查真实残差，仍需迭代时才报告退化。
            if (cycle.no_next_basis) {
                return ConvergenceReason::numerical_breakdown;
            }
            if (cycle.H.empty() || cycle.H.size() == limit) {
                if (!cycle.H.empty()) {
                    r = detail::checked_result(b - A * x, "gmres: restart residual overflow");
                }
                const double beta = detail::checked_result(norm2(r), "gmres: residual norm overflow");
                if (beta == 0.0) {
                    return ConvergenceReason::numerical_breakdown;
                }
                start_cycle(cycle, x, r, beta, limit);
            }
            return gmres_step(A, x, cycle);
        };
        return detail::iterative_solve(A, b, x, options.solver, step, &r);
    }
} // namespace minicae
