#pragma once

#include "linalg/vector.hpp"

#include <optional>
#include <vector>

namespace minicae {

    // 从最后一行向上回代，求解 k 阶上三角系统 Ry = g。
    // 输入：
    //   R - 按列存储，k = R.size()，第 j 列至少含 j + 1 项，仅使用 R[j][0..j]
    //   g - 变换后的右端向量，仅使用前 k 项
    // 输出：
    //   y - 长度为 k 的解向量，k 为 0 时返回有值的空向量
    //       遇到零对角元返回 std::nullopt，不设置近零阈值
    // 异常：
    //   invalid_argument - 列长度或右端向量长度不足或参与回代的输入含 NaN 或 Inf
    //   overflow_error   - 某行回代结果非有限
    std::optional<Vector> back_substitution(const std::vector<Vector> &R, const Vector &g);

} // namespace minicae
