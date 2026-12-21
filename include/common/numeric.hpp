#pragma once

#include "validation.hpp"

#include <cmath>
#include <limits>
#include <stdexcept>

namespace minicae::detail {

    // 非负指标之比：参数顺序为分子（被除数）、分母（除数）。
    // 输入非负且不能为 NaN；0/任意非负数返回 0（包括 0/0、0/+Inf）。
    // 正数/0 返回正无穷（包括 +Inf/0）。其余情况要求输入有限。
    // 非零分母的有限数除法溢出抛出 overflow_error。
    inline double nonnegative_ratio(double numerator, double denominator,
                                    const char *overflow_message = "nonnegative_ratio: division overflow") {
        if (std::isnan(numerator) || std::isnan(denominator) ||
            numerator < 0.0 || denominator < 0.0) {
            throw std::invalid_argument("nonnegative_ratio: arguments must be nonnegative and not NaN");
        }
        if (numerator == 0.0) {
            return 0.0;
        }
        if (denominator == 0.0) {
            return std::numeric_limits<double>::infinity();
        }
        ensure_finite(numerator, "nonnegative_ratio: numerator must be finite");
        ensure_finite(denominator, "nonnegative_ratio: denominator must be finite");
        const double result = numerator / denominator;
        ensure_finite<std::overflow_error>(result, overflow_message);
        return result;
    }

} // namespace minicae::detail
