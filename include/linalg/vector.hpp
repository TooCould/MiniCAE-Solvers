#pragma once

#include <cstddef>          // std::size_t
#include <initializer_list> // std::initializer_list
#include <vector>           // std::vector

namespace minicae {

    class Vector {
    public:
        // 1. 默认构造函数：创建空向量
        Vector() = default;

        // 2. 指定长度构造函数：元素默认初始化为 0.0
        explicit Vector(const std::size_t n, const double initial_value = 0.0);

        // 3. 初始化列表构造函数
        Vector(std::initializer_list<double> values);

        // 4. 查询向量长度
        std::size_t size() const noexcept;

        // 5. 元素访问：可读写
        double &operator[](std::size_t i);

        // 6. 元素访问：只读
        const double &operator[](std::size_t i) const;

        // 原地逐元素加减，返回自身以支持链式操作；允许 x += x / x -= x。
        // 尺寸不匹配抛 invalid_argument，且不修改自身；不分配新存储。
        // 与已有基础运算一致，NaN/Inf 按浮点规则传播，有限性由算法层检查。
        Vector &operator+=(const Vector &other);
        Vector &operator-=(const Vector &other);
        // 原地除法沿用 operator/ 的校验。非法输入不修改向量，溢出时前缀可能已更新。
        Vector &operator/=(double scalar);

    private:
        std::vector<double> data_;
    };

    // 基础运算
    // 向量加减
    Vector operator+(const Vector &x, const Vector &y);
    Vector operator-(const Vector &x, const Vector &y);

    // 标量乘法
    Vector operator*(double alpha, const Vector &x);
    Vector operator*(const Vector &x, double alpha);

    // 向量除以标量：逐元素直接相除，返回新向量，不修改 x。
    // x 的元素及 scalar 必须有限，scalar != 0（含拒绝 -0.0）；否则 invalid_argument。
    // 除法产生非有限结果抛 overflow_error；信息说明原因。
    // 空向量在标量合法时返回空向量；即使 x 为空也检查标量。
    // 不先计算倒数，避免微小 scalar 的倒数溢出；允许正常浮点下溢。
    Vector operator/(const Vector &x, double scalar);

    // 向量内积
    double dot(const Vector &x, const Vector &y);

    // L2 范数
    double norm2(const Vector &x);
    // 无穷范数
    double norm_inf(const Vector &x);

    // 取反
    Vector operator-(const Vector &x);
    // 原地取反：直接修改向量
    void negate(Vector &x);

    // 算法常用操作
    // y = alpha * x + y
    void axpy(double alpha, const Vector &x, Vector &y);

} // namespace minicae
