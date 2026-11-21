#include "stencil_assembly.hpp"
#include "common/validation.hpp"
#include "detail/csr_assembly.hpp"

#include <map>
#include <optional>
#include <stdexcept>

namespace minicae::applications {
    namespace {
        std::optional<std::size_t> shifted_index(std::size_t index, int offset,
                                                 std::size_t extent) {
            if (index >= extent) {
                return std::nullopt;
            }
            if (offset < 0) {
                // 先加 1 再取反，避免对 INT_MIN 直接取反导致溢出。
                const std::size_t distance = static_cast<std::size_t>(-(offset + 1)) + 1;
                if (distance > index) {
                    return std::nullopt;
                }
                return index - distance;
            }
            const std::size_t distance = static_cast<std::size_t>(offset);
            if (distance >= extent - index) {
                return std::nullopt;
            }
            return index + distance;
        }
    } // namespace

    CompressedSparseRow assemble_stencil_2d(std::size_t nx, std::size_t ny,
                                            const StencilGenerator &generate_stencil) {
        if (!generate_stencil) {
            throw std::invalid_argument("assemble_stencil_2d: stencil generator must not be empty");
        }
        if (nx == 0 || ny == 0) {
            return CompressedSparseRow();
        }
        const std::size_t N = minicae::detail::checked_product(nx, ny, "assemble_stencil_2d: grid size overflow");
        detail::CsrAssembly assembly(N);
        for (std::size_t iy = 0; iy < ny; ++iy) {
            for (std::size_t ix = 0; ix < nx; ++ix) {
                // 当前行下标(第k个点)
                const std::size_t k = iy * nx + ix;
                std::vector<StencilCoefficient> stencil_coefficients;
                generate_stencil(ix, iy, stencil_coefficients);
                std::map<std::size_t, double> row_entries;
                for (StencilCoefficient p : stencil_coefficients) {
                    minicae::detail::ensure_finite(p.value,
                                          "assemble_stencil_2d: coefficients must be finite");
                    const auto neighbor_x = shifted_index(ix, p.dx, nx);
                    const auto neighbor_y = shifted_index(iy, p.dy, ny);
                    if (!neighbor_x || !neighbor_y) {
                        continue;
                    }
                    const std::size_t col = *neighbor_y * nx + *neighbor_x;
                    double &accumulated = row_entries[col]; // 新键初值为 0.0
                    const double sum = accumulated + p.value;
                    minicae::detail::ensure_finite<std::overflow_error>(
                        sum, "assemble_stencil_2d: coefficient sum overflow");
                    accumulated = sum;
                }
                for (const auto &[col, value] : row_entries) {
                    if (value != 0.0) {
                        assembly.append_entry(k, col, value);
                    }
                }
            }
        }
        return assembly.finish_csr();
    }
} // namespace minicae::applications
