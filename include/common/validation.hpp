#pragma once

#include "linalg/vector.hpp"

#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace minicae::detail {

    // 正常返回保证输入有限，不修改输入；可指定异常类型，默认为 invalid_argument。
    template<class Exception = std::invalid_argument, class T,
             std::enable_if_t<std::is_arithmetic_v<T>, int> = 0>
    inline void ensure_finite(T value, const char *message) {
        if (!std::isfinite(value)) {
            throw Exception(message);
        }
    }

    template<class Exception = std::invalid_argument>
    inline void ensure_finite(const Vector &values, const char *message) {
        for (std::size_t i = 0; i < values.size(); ++i) {
            ensure_finite<Exception>(values[i], message);
        }
    }

    template<class Exception = std::invalid_argument>
    inline void ensure_finite(const std::vector<double> &values, const char *message) {
        for (double value : values) {
            ensure_finite<Exception>(value, message);
        }
    }

    template<class Exception = std::invalid_argument, class T>
    inline void ensure_finite(const T &value, const std::string &message) {
        ensure_finite<Exception>(value, message.c_str());
    }

    // 检查计算结果并返回；标量或 Vector 出现非有限值时抛 overflow_error。
    template<class T>
    inline T checked_result(T value, const char *message) {
        ensure_finite<std::overflow_error>(value, message);
        return value;
    }

    // 安全计算尺寸之和，溢出时抛出 length_error。
    inline std::size_t checked_sum(std::size_t a, std::size_t b, const char *message) {
        if (b > std::numeric_limits<std::size_t>::max() - a) {
            throw std::length_error(message);
        }
        return a + b;
    }

    // 安全计算尺寸乘积；任一因子为零则返回零，溢出时抛出 length_error。
    inline std::size_t checked_product(std::size_t a, std::size_t b, const char *message) {
        if (b != 0 && a > std::numeric_limits<std::size_t>::max() / b) {
            throw std::length_error(message);
        }
        return a * b;
    }

} // namespace minicae::detail
