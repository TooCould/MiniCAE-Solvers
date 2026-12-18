#pragma once

#include "linalg/compressed_sparse_row.hpp"

#include <optional>

namespace minicae {
    class JacobiPreconditioner {
    public:
        // 提取方阵 A 的主对角线，供后续多次 apply 使用。
        // 非方阵、缺失或非有限的对角元、零对角元抛 invalid_argument。
        // 空方阵合法。重新设置失败时保留上次成功的结果。
        void setup(const CompressedSparseRow &A);

        // 求解 diag(A) z = v，覆盖输出 z，允许 v 和 z 为同一对象。
        // 未 setup 抛 logic_error，输入长度不符或非有限抛 invalid_argument，
        // 计算结果非有限抛 overflow_error。
        void apply(const Vector &v, Vector &z) const;

    private:
        std::optional<Vector> diagonal_;
    };
} // namespace minicae
