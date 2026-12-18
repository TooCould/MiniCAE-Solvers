#include "solvers/iterative/krylov/detail/back_substitution.hpp"
#include "common/validation.hpp"

#include <stdexcept>

namespace minicae {

    std::optional<Vector> back_substitution(const std::vector<Vector> &R, const Vector &g) {
        const std::size_t k = R.size();
        if (g.size() < k) {
            throw std::invalid_argument("back_substitution: RHS must have at least k entries");
        }
        for (std::size_t j = 0; j < k; ++j) {
            const auto &column = R[j];
            if (column.size() <= j) {
                throw std::invalid_argument("back_substitution: column is missing its diagonal entry");
            }
            detail::ensure_finite(g[j], "back_substitution: RHS entries must be finite");
            for (std::size_t i = 0; i <= j; ++i) {
                detail::ensure_finite(column[i],
                                      "back_substitution: upper triangular entries must be finite");
            }
        }
        Vector solution_vector(k);
        for (std::size_t i = k; i > 0;) {
            --i;
            solution_vector[i] = g[i];
            for (std::size_t j = i + 1; j < k; ++j) {
                solution_vector[i] -= R[j][i] * solution_vector[j];
            }
            if (R[i][i] == 0.0) {
                // 检查零对角元并返回 nullopt
                return std::nullopt;
            }
            solution_vector[i] /= R[i][i];
            detail::ensure_finite<std::overflow_error>(
                solution_vector[i], "back_substitution: row result is not finite");
        }
        return solution_vector;
    }
} // namespace minicae
