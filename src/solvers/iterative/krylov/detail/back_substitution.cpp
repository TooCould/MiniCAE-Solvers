#include "solvers/iterative/krylov/detail/back_substitution.hpp"
#include "common/validation.hpp"

#include <stdexcept>

namespace minicae {

    std::optional<Vector> back_substitution(const std::vector<Vector> &R, const Vector &g) {
        const std::size_t k = R.size();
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
