#include "preconditioners/jacobi.hpp"
#include "common/validation.hpp"

#include <stdexcept>
#include <utility>

namespace minicae {
    void JacobiPreconditioner::setup(const CompressedSparseRow &A) {
        if (A.rows() != A.cols()) {
            throw std::invalid_argument("JacobiPreconditioner: expected a square matrix");
        }
        Vector d = diagonal(A);
        for (std::size_t i = 0; i < d.size(); ++i) {
            detail::ensure_finite(d[i], "JacobiPreconditioner: non-finite diagonal");
            if (d[i] == 0.0) {
                throw std::invalid_argument("JacobiPreconditioner: zero or missing diagonal");
            }
        }
        diagonal_ = std::move(d);
    }

    void JacobiPreconditioner::apply(const Vector &v, Vector &z) const {
        if (!diagonal_) {
            throw std::logic_error("JacobiPreconditioner: call setup before apply");
        }
        const Vector &d = *diagonal_;
        if (v.size() != d.size()) {
            throw std::invalid_argument("JacobiPreconditioner: input size mismatch");
        }
        detail::ensure_finite(v, "JacobiPreconditioner: non-finite input");
        Vector result(v.size());
        // TODO：逐元素求解 d[i] * result[i] = v[i]，用循环替换下一行。
        throw std::logic_error("JacobiPreconditioner: apply not implemented");
        detail::ensure_finite<std::overflow_error>(result, "JacobiPreconditioner: scaling overflow");
        z = std::move(result);
    }
} // namespace minicae
