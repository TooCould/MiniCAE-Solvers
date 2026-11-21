#include "standard_matrices.hpp"
#include "../assembly/detail/csr_assembly.hpp"
#include "common/validation.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace minicae::applications {
    CompressedSparseRow make_diagonal_matrix(const Vector &diagonal_values) {
        minicae::detail::ensure_finite(diagonal_values,
                                       "make_diagonal_matrix: diagonal values must be finite");
        const std::size_t len = diagonal_values.size();
        detail::CsrAssembly csr_assembly(len);
        for (std::size_t i = 0; i < len; ++i) {
            csr_assembly.append_entry(i, i, diagonal_values[i]);
        }
        return csr_assembly.finish_csr();
    }

    CompressedSparseRow make_tridiagonal_matrix(const Vector &lower_values,
                                                const Vector &diagonal_values,
                                                const Vector &upper_values) {
        const std::size_t len = diagonal_values.size();
        const std::size_t tridiagonal_len = len == 0 ? 0 : len - 1;
        if (lower_values.size() != tridiagonal_len || upper_values.size() != tridiagonal_len) {
            throw std::invalid_argument(
                "make_tridiagonal_matrix: off-diagonal lengths must be len - 1, or 0 when len = 0");
        }
        minicae::detail::ensure_finite(lower_values,
                                       "make_tridiagonal_matrix: lower values must be finite");
        minicae::detail::ensure_finite(diagonal_values,
                                       "make_tridiagonal_matrix: diagonal values must be finite");
        minicae::detail::ensure_finite(upper_values,
                                       "make_tridiagonal_matrix: upper values must be finite");

        detail::CsrAssembly assembly(len);
        for (std::size_t i = 0; i < len; ++i) {
            if (i > 0) {
                assembly.append_entry(i, i - 1, lower_values[i - 1]);
            }
            assembly.append_entry(i, i, diagonal_values[i]);
            if (i + 1 < len) {
                assembly.append_entry(i, i + 1, upper_values[i]);
            }
        }
        return assembly.finish_csr();
    }

    CompressedSparseRow make_nonsymmetric_tridiagonal_matrix(std::size_t n) {
        if (n == 0) {
            return CompressedSparseRow();
        }
        Vector diagonal_values(n, 4);
        Vector lower_values(n - 1, -1);
        Vector upper_values(n - 1, -2);
        return make_tridiagonal_matrix(lower_values, diagonal_values, upper_values);
    }

    CompressedSparseRow make_ill_conditioned_diagonal_matrix(std::size_t n, double min_diagonal) {
        minicae::detail::ensure_finite(
            min_diagonal, "make_ill_conditioned_diagonal_matrix: min_diagonal must be finite");
        if (min_diagonal < std::numeric_limits<double>::min() || min_diagonal > 1.0) {
            throw std::invalid_argument("make_ill_conditioned_diagonal_matrix: min_diagonal must "
                                        "be in [double min normal, 1]");
        }
        Vector diagonal_values(n);
        if (n == 0) {
            return CompressedSparseRow();
        }
        diagonal_values[0] = 1;
        for (std::size_t i = 1; i < n; ++i) {
            const double exponent = static_cast<double>(i) / static_cast<double>(n - 1);
            diagonal_values[i] = std::pow(min_diagonal, exponent);
        }
        return make_diagonal_matrix(diagonal_values);
    }

    CompressedSparseRow make_block_diagonal_matrix(const std::vector<CompressedSparseRow> &blocks) {
        std::size_t total_rows = 0, total_cols = 0, total_nnz = 0;

        for (const CompressedSparseRow &csr : blocks) {
            csr.validate();
            for (double value : csr.values()) {
                minicae::detail::ensure_finite(
                    value, "make_block_diagonal_matrix: block entries must be finite");
            }
            total_rows = minicae::detail::checked_sum(
                total_rows, csr.rows(), "make_block_diagonal_matrix: total row count overflow");
            total_cols = minicae::detail::checked_sum(
                total_cols, csr.cols(), "make_block_diagonal_matrix: total column count overflow");
            total_nnz = minicae::detail::checked_sum(
                total_nnz, csr.nnz(), "make_block_diagonal_matrix: total nnz overflow");
        }
        const std::size_t pointer_count = minicae::detail::checked_sum(
            total_rows, 1, "make_block_diagonal_matrix: row pointer size overflow");
        if (pointer_count > std::vector<std::size_t>().max_size() ||
            total_nnz > std::vector<std::size_t>().max_size() ||
            total_nnz > std::vector<double>().max_size()) {
            throw std::length_error("make_block_diagonal_matrix: container length limit exceeded");
        }
        detail::CsrAssembly assembly(total_rows, total_cols);
        assembly.col_indices.reserve(total_nnz);
        assembly.values.reserve(total_nnz);

        std::size_t row_offset = 0, col_offset = 0;
        for (const CompressedSparseRow &csr : blocks) {
            for (std::size_t i = 0; i < csr.rows(); ++i) {
                for (std::size_t j = csr.row_ptr()[i]; j < csr.row_ptr()[i + 1]; ++j) {
                    assembly.append_entry(row_offset + i, col_offset + csr.col_indices()[j], csr.values()[j]);
                }
            }
            row_offset += csr.rows();
            col_offset += csr.cols();
        }

        return assembly.finish_csr();
    }

} // namespace minicae::applications
