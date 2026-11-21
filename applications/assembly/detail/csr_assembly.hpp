#pragma once

#include "linalg/compressed_sparse_row.hpp"

#include <cstddef>
#include <limits>
#include <stdexcept>
#include <vector>

namespace minicae::applications::detail {

    // 内部共享工具：调用方按行、按列递增添加条目。
    struct CsrAssembly {
        std::vector<std::size_t> row_ptr;
        std::vector<std::size_t> col_indices;
        std::vector<double> values;

        explicit CsrAssembly(std::size_t n) : CsrAssembly(n, n) {}

        CsrAssembly(std::size_t rows, std::size_t cols) : rows_(rows), cols_(cols) {
            if (rows == std::numeric_limits<std::size_t>::max()) {
                throw std::length_error("CsrAssembly: row pointer size overflow");
            }
            row_ptr.assign(rows + 1, 0);
            col_indices.reserve(rows);
            values.reserve(rows);
        }

        void append_entry(std::size_t row, std::size_t col, double value) {
            if (row >= rows_ || col >= cols_) {
                throw std::out_of_range("CsrAssembly: row or column index out of range");
            }
            if (value == 0.0) {
                return;
            }
            ++row_ptr[row + 1];
            col_indices.push_back(col);
            values.push_back(value);
        }

        CompressedSparseRow finish_csr() {
            for (std::size_t i = 1; i < row_ptr.size(); ++i) {
                row_ptr[i] += row_ptr[i - 1];
            }
            return CompressedSparseRow(rows_, cols_, row_ptr, col_indices, values);
        }

    private:
        std::size_t rows_;
        std::size_t cols_;
    };

} // namespace minicae::applications::detail
