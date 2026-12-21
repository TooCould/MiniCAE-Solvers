#include "solvers/iterative/krylov/detail/givens.hpp"
#include "common/validation.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace minicae {

    GivensTransform make_givens(double a, double b) {
        detail::ensure_finite(a, "make_givens: a must be finite");
        detail::ensure_finite(b, "make_givens: b must be finite");
        if (a == 0 && b == 0) {
            return GivensTransform();
        }
        const double r = detail::checked_result(std::hypot(a, b), "make_givens: norm overflow");
        GivensTransform transform(a / r, b / r);
        const auto normalized = [&transform] {
            const double squared = transform.c * transform.c + transform.s * transform.s;
            return std::abs(squared - 1.0) <= 8 * std::numeric_limits<double>::epsilon();
        };
        // 次正规数的相对舍入误差可能较大，仅在超出容差时修正。
        if (!normalized()) {
            const double norm = std::hypot(transform.c, transform.s);
            transform.c /= norm;
            transform.s /= norm;
            if (!normalized()) {
                throw std::runtime_error("make_givens: coefficients are not normalized");
            }
        }
        return transform;
    }

    void givens_rotation_step(const GivensTransform &transform, double &a, double &b) {
        constexpr auto message = "givens_rotation_step: rotation overflow";
        const double n_a = detail::checked_result(transform.c * a + transform.s * b, message);
        const double n_b = detail::checked_result(transform.c * b - transform.s * a, message);
        a = n_a;
        b = n_b;
    }

} // namespace minicae
