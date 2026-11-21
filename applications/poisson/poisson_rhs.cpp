#include "poisson_rhs.hpp"
#include "common/validation.hpp"

#include <stdexcept>

namespace minicae::applications {

    Vector make_poisson_2d_rhs(std::size_t nx, std::size_t ny, const ScalarField2D &source,
                               const ScalarField2D &boundary) {
        // 检查回调与尺寸，采样源项，加入各侧非零边界贡献。
        if (!source || !boundary) {
            throw std::invalid_argument("make_poisson_2d_rhs: callbacks must not be empty");
        }
        if (nx == 0 || ny == 0) {
            return Vector();
        }
        const std::size_t N =
            minicae::detail::checked_product(nx, ny, "make_poisson_2d_rhs: grid size overflow");
        Vector b(N);
        for (std::size_t iy = 0; iy < ny; ++iy) {
            for (std::size_t ix = 0; ix < nx; ++ix) {
                const double hx = 1.0 / (nx + 1);
                const double hy = 1.0 / (ny + 1);
                const double inv_hx2 = 1 / (hx * hx);
                const double inv_hy2 = 1 / (hy * hy);
                double x = (ix + 1) * hx;
                double y = (iy + 1) * hy;
                const std::size_t k = iy * nx + ix;
                const double source_value = source(x, y);
                minicae::detail::ensure_finite(
                    source_value, "make_poisson_2d_rhs: source value must be finite");
                b[k] = source_value;
                const auto add_boundary = [&](double boundary_x, double boundary_y,
                                              double weight) {
                    const double boundary_value = boundary(boundary_x, boundary_y);
                    minicae::detail::ensure_finite(
                        boundary_value, "make_poisson_2d_rhs: boundary value must be finite");
                    const double contribution = boundary_value * weight;
                    minicae::detail::ensure_finite<std::overflow_error>(
                        contribution, "make_poisson_2d_rhs: boundary weighting overflow");
                    const double sum = b[k] + contribution;
                    minicae::detail::ensure_finite<std::overflow_error>(
                        sum, "make_poisson_2d_rhs: RHS accumulation overflow");
                    b[k] = sum;
                };
                if (ix == 0) {
                    add_boundary(0, y, inv_hx2);
                }
                if (ix == nx - 1) {
                    add_boundary(1, y, inv_hx2);
                }
                if (iy == 0) {
                    add_boundary(x, 0, inv_hy2);
                }
                if (iy == ny - 1) {
                    add_boundary(x, 1, inv_hy2);
                }
            }
        }
        return b;
    }

} // namespace minicae::applications
