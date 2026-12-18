#include "solvers/iterative/krylov/detail/arnoldi.hpp"
#include "common/validation.hpp"

#include <stdexcept>
#include <utility>

namespace minicae {
    ArnoldiStepResult arnoldi_step(const CompressedSparseRow &A, const std::vector<Vector> &basis) {
        if (A.rows() == 0 || A.rows() != A.cols()) {
            throw std::invalid_argument("arnoldi_step: matrix must be nonempty and square");
        }
        if (basis.empty() || basis.size() > A.rows()) {
            throw std::invalid_argument("arnoldi_step: basis count must be between 1 and matrix order");
        }
        for (const auto &v : basis) {
            if (v.size() != A.rows()) {
                throw std::invalid_argument("arnoldi_step: basis vector dimensions must match matrix order");
            }
        }
        for (double value : A.values()) {
            detail::ensure_finite(value, "arnoldi_step: matrix entries must be finite");
        }
        for (const auto &v : basis) {
            detail::ensure_finite(v, "arnoldi_step: basis entries must be finite");
        }
        ArnoldiStepResult result{Vector(detail::checked_sum(
                                     basis.size(), 1, "arnoldi_step: coefficient count overflow")),
                                 std::nullopt};
        Vector w = detail::checked_result(A * basis.back(),
                                          "arnoldi_step: SpMV produced NaN/Inf");
        for (std::size_t i = 0; i < basis.size(); ++i) {
            result.h[i] = detail::checked_result(dot(w, basis[i]),
                                                  "arnoldi_step: projection inner product overflow");
            axpy(-result.h[i], basis[i], w);
            detail::ensure_finite<std::overflow_error>(
                w, "arnoldi_step: projection subtraction overflow");
        }
        const double n2_w = detail::checked_result(norm2(w),
                                                    "arnoldi_step: remainder norm overflow");
        if (n2_w) {
            result.h[basis.size()] = n2_w;
            w /= n2_w;
            result.next_basis = std::move(w);
        }
        return result;
    }
} // namespace minicae
