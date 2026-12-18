#pragma once

#include "solvers/solver_types.hpp"
#include "common/validation.hpp"
#include "linalg/compressed_sparse_row.hpp"

#include <stdexcept>
#include <string>

namespace minicae::detail {
    // 检查迭代求解器的公共输入条件。
    // 输入：
    //   A       - 元素有限的 n×n 系数矩阵
    //   b, x    - 长度为 n 的有限右端向量与初始解，必须是不同对象
    //   options - atol 和 rtol 均须有限且非负
    //   name    - 用于异常信息的求解器名称
    // 输出：
    //   校验通过时直接返回，不修改输入。对角元、对称性等由各求解器检查。
    // 异常：
    //   invalid_argument - 输入不满足上述条件
    inline void validate_solver_inputs(const CompressedSparseRow &A, const Vector &b,
                                       const Vector &x, const SolverOptions &options,
                                       const char *name) {
        if (&b == &x) {
            throw std::invalid_argument(
                std::string(name) + ": RHS and solution must be distinct objects");
        }
        if (A.rows() != A.cols()) {
            throw std::invalid_argument(std::string(name) + ": matrix must be square");
        }
        if (b.size() != A.rows() || x.size() != A.cols()) {
            throw std::invalid_argument(
                std::string(name) + ": matrix and vector dimensions mismatch");
        }
        detail::ensure_finite(options.atol, (std::string(name) + ": atol must be finite").c_str());
        detail::ensure_finite(options.rtol, (std::string(name) + ": rtol must be finite").c_str());
        if (options.atol < 0.0 || options.rtol < 0.0) {
            throw std::invalid_argument(std::string(name) + ": tolerances must be nonnegative");
        }
        const auto matrix_error = std::string(name) + ": matrix entries must be finite";
        for (double value : A.values()) {
            detail::ensure_finite(value, matrix_error.c_str());
        }
        detail::ensure_finite(b, (std::string(name) + ": RHS entries must be finite").c_str());
        detail::ensure_finite(
            x, (std::string(name) + ": initial solution entries must be finite").c_str());
    }

} // namespace minicae::detail
