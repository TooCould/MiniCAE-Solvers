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
        const auto msg = [name](const char *text) { return std::string(name) + ": " + text; };
        if (&b == &x) {
            throw std::invalid_argument(msg("RHS and solution must be distinct objects"));
        }
        if (A.rows() != A.cols()) {
            throw std::invalid_argument(msg("matrix must be square"));
        }
        if (b.size() != A.rows() || x.size() != A.cols()) {
            throw std::invalid_argument(msg("matrix and vector dimensions mismatch"));
        }
        ensure_finite(options.atol, msg("atol must be finite"));
        ensure_finite(options.rtol, msg("rtol must be finite"));
        if (options.atol < 0.0 || options.rtol < 0.0) {
            throw std::invalid_argument(msg("tolerances must be nonnegative"));
        }
        ensure_finite(A.values(), msg("matrix entries must be finite"));
        ensure_finite(b, msg("RHS entries must be finite"));
        ensure_finite(x, msg("initial solution entries must be finite"));
    }

} // namespace minicae::detail
