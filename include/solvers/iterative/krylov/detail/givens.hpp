#pragma once

namespace minicae {

    // G = [[c, s], [-s, c]]；默认值为恒等变换。
    struct GivensTransform {
        double c = 1.0;
        double s = 0.0;
        GivensTransform() = default;
        GivensTransform(double a, double b) : c(a), s(b) {};
    };

    // 构造 Givens 行变换 G，使 G·[a, b]ᵀ = [hypot(a, b), 0]ᵀ。
    // 输入：
    //   a - 目标列中上方的有限元素
    //   b - 目标列中下方待消去的有限元素
    // 输出：
    //   GivensTransform - 系数 c、s，满足 |c²+s²-1| <= 8ε，ε 为 double 的机器精度
    //                     a、b 同为零时返回恒等变换 (1, 0)
    // 异常：
    //   invalid_argument - 输入含 NaN 或 Inf
    //   overflow_error   - 范数或系数平方和非有限
    //   runtime_error    - 再次归一化后仍超出容差
    GivensTransform make_givens(double a, double b);

    // 对矩阵同一列或右端项中的两个元素执行一次 Givens 行变换。
    // 输入：
    //   transform - make_givens 构造的变换，同一次行变换的各列共用这组系数
    //   a, b      - 两个不同对象中的原值，调用者保证输入和结果有限
    // 输出：
    //   a - 原地更新为 c·a + s·b
    //   b - 原地更新为 c·b - s·a，两式均使用变换前的值
    // 异常：
    //   invalid_argument - a、b 引用同一对象，原值保持不变
    void givens_rotation_step(const GivensTransform &transform, double &a, double &b);

} // namespace minicae
