#include "poisson_matrix.hpp"
#include "../assembly/stencil_assembly.hpp"

#include <stdexcept>

namespace minicae::applications {

    CompressedSparseRow make_poisson_2d_matrix(std::size_t nx, std::size_t ny) {
        double hx = 1.0 / (nx + 1);
        double hy = 1.0 / (ny + 1);
        double inv_hx2 = 1.0 / (hx * hx);
        double inv_hy2 = 1.0 / (hy * hy);
        StencilGenerator poisson_stencil = [&](std::size_t, std::size_t,
                                               std::vector<StencilCoefficient> &out) {
            out.reserve(5);
            out.push_back({0, 0, 2 * (inv_hx2 + inv_hy2)});
            out.push_back({-1, 0, -inv_hx2});
            out.push_back({1, 0, -inv_hx2});
            out.push_back({0, -1, -inv_hy2});
            out.push_back({0, 1, -inv_hy2});
        };
        return assemble_stencil_2d(nx, ny, poisson_stencil);
    }

} // namespace minicae::applications
