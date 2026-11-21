#pragma once
#include "linalg/compressed_sparse_row.hpp"
#include "linalg/vector.hpp"

#include <cstddef>
#include <vector>

namespace minicae::applications {

    // 返回 n×n 的 CSR 对角矩阵，n = diagonal_values.size()。
    // A(i,i) = diagonal_values[i]，其余元素为 0；不存储显式零值。
    // 空向量返回 0×0 矩阵；负值和零值合法，输入保持不变。
    // 任一输入值为 NaN 或无穷值时抛出 std::invalid_argument。
    CompressedSparseRow make_diagonal_matrix(const Vector &diagonal_values);

    // 返回 n×n 的 CSR 三对角矩阵，n = diagonal_values.size()。
    // A(i,i) = diagonal_values[i]             (0 <= i < n)
    // A(i+1,i) = lower_values[i]             (0 <= i < n-1)
    // A(i,i+1) = upper_values[i]             (0 <= i < n-1)
    // n>0 时上下对角向量长度均须为 n-1；n=0 时两者必须为空。
    // n=1 时只含主对角线，上下对角向量为空；不存储显式零值。
    // 输入保持不变；长度不匹配或任一值非有限时抛出 std::invalid_argument。
    // 一般输入不保证对称或正定，不在此接口内进行 SPD 判定。
    CompressedSparseRow make_tridiagonal_matrix(const Vector &lower_values,
                                               const Vector &diagonal_values,
                                               const Vector &upper_values);

    // 固定非对称标准算例：返回 n×n CSR 三对角矩阵。
    // A(i,i)=4；A(i,i-1)=-1（i>0）；A(i,i+1)=-2（i+1<n）。
    // n=0 返回 0×0，n=1 返回 [4]；n>=2 时非对称，nnz=3*n-2。
    // n>0 时各行严格对角占优，因此非奇异；n>=2 时不满足 CG 的对称性要求。
    // 供一般非对称求解器（如 GMRES）使用，不承诺迭代次数或条件数。
    // n+1 或所需容器长度超出表示范围时抛 std::length_error。
    // 可复用 make_tridiagonal_matrix，无需重复实现 CSR 装配。
    CompressedSparseRow make_nonsymmetric_tridiagonal_matrix(std::size_t n);

    // 可控条件数的正对角标准算例，返回 n×n CSR；非空时为 SPD。
    // n>=2：d[i] = min_diagonal^(i/(n-1))，i=0,...,n-1。
    // 明确设置首项为 1、末项为 min_diagonal，其余项按几何间隔生成。
    // 数学上的 2-范数条件数为 1/min_diagonal；浮点生成存在舍入。
    // n=0 返回 0×0（不定义条件数）；n=1 返回 [1]，条件数为 1。
    // min_diagonal 必须有限且位于 [numeric_limits<double>::min(), 1]，
    // 即排除次正规数、零及负数，保证预期条件数在 double 范围内；否则 invalid_argument。
    // 无论 n 是否为零，都先验证 min_diagonal；取 1 时得到单位矩阵基线。
    // n+1 或所需容器长度超出表示范围时抛 std::length_error。
    // 可复用 make_diagonal_matrix；不要直接使用整数 i/(n-1)。
    CompressedSparseRow make_ill_conditioned_diagonal_matrix(
        std::size_t n, double min_diagonal = 1e-8);

    // 按输入顺序返回块对角拼接 diag(blocks[0], blocks[1], ...) 的 CSR。
    // 支持非方形块；输出行数、列数分别为各块行数、列数之和，nnz 为条目数之和。
    // 第 t 块的行、列偏移分别为前 t 块的累计行数和累计列数；块间没有额外条目。
    // 空列表返回 0×0；0×k、k×0 的块仍贡献对应维度与偏移。
    // 不修改输入；每块须为合法 CSR 且数值有限，否则抛 invalid_argument。
    // 行/列/nnz 累加、总行数+1 溢出或超出容器长度限制：length_error。
    // 返回标准 CSR；本接口不判断对称性、正定性或条件数。
    CompressedSparseRow make_block_diagonal_matrix(
        const std::vector<CompressedSparseRow> &blocks);

} // namespace minicae::applications
