#include "linalg/vector.hpp"
#include "common/validation.hpp"
#include <cmath>
#include <stdexcept>

minicae::Vector::Vector(const std::size_t n, const double initial_value)
    : data_(n, initial_value) {}

minicae::Vector::Vector(std::initializer_list<double> values) : data_(values) {}

std::size_t minicae::Vector::size() const noexcept { return this->data_.size(); }

double &minicae::Vector::operator[](std::size_t i) { return this->data_.at(i); }

const double &minicae::Vector::operator[](std::size_t i) const { return this->data_.at(i); }

minicae::Vector &minicae::Vector::operator+=(const Vector &other) {
    if (data_.size() != other.data_.size()) {
        throw std::invalid_argument("Vector +=: vector sizes must match");
    }
    for (std::size_t i = 0; i < data_.size(); ++i) {
        data_[i] += other.data_[i];
    }
    return *this;
}

minicae::Vector &minicae::Vector::operator-=(const Vector &other) {
    if (data_.size() != other.data_.size()) {
        throw std::invalid_argument("Vector -=: vector sizes must match");
    }
    for (std::size_t i = 0; i < data_.size(); ++i) {
        data_[i] -= other.data_[i];
    }
    return *this;
}

minicae::Vector minicae::operator+(const Vector &x, const Vector &y) {
    Vector result(x);
    axpy(1.0, y, result);
    return result;
}

minicae::Vector minicae::operator-(const Vector &x, const Vector &y) {
    Vector result(x);
    axpy(-1.0, y, result);
    return result;
}

minicae::Vector minicae::operator*(double alpha, const Vector &x) {
    Vector result(x);
    for (std::size_t i = 0; i < x.size(); ++i) {
        result[i] *= alpha;
    }
    return result;
}

minicae::Vector minicae::operator*(const Vector &x, double alpha) { return alpha * x; }

minicae::Vector minicae::operator/(const Vector &x, double scalar) {
    Vector result(x);
    result /= scalar;
    return result;
}

minicae::Vector &minicae::Vector::operator/=(double scalar) {
    detail::ensure_finite(scalar, "Vector / scalar: divisor must be finite");
    if (scalar == 0.0) {
        throw std::invalid_argument("Vector / scalar: divisor must be nonzero");
    }
    detail::ensure_finite(*this, "Vector / scalar: vector entries must be finite");
    for (double &value : data_) {
        value = detail::checked_result(value / scalar, "Vector / scalar: division produced NaN/Inf");
    }
    return *this;
}

double minicae::dot(const Vector &x, const Vector &y) {
    if (x.size() != y.size()) {
        throw std::invalid_argument("Vectors must be of the same size for dot product.");
    }
    double result = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        result += x[i] * y[i];
    }
    return result;
}

double minicae::norm2(const Vector &x) {
    double scale = 0.0;
    double ssq = 1.0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        const double a = std::abs(x[i]);
        if (std::isnan(a)) {
            return a; // Return NaN if any element is NaN
        }
        if (std::isinf(a)) {
            scale = a;
            continue;
        }
        if (a == 0.0 || std::isinf(scale)) {
            continue;
        }
        if (a > scale) {
            const double ratio = scale / a;
            ssq = 1.0 + ssq * ratio * ratio;
            scale = a;
        } else {
            ssq += (a / scale) * (a / scale);
        }
    }
    return scale * std::sqrt(ssq);
}

double minicae::norm_inf(const Vector &x) {
    double max = 0.0;
    for (std::size_t i = 0; i < x.size(); ++i) {
        const double a = std::abs(x[i]);
        if (std::isnan(a)) {
            return a;
        }
        if (a > max) {
            max = a;
        }
    }
    return max;
}

minicae::Vector minicae::operator-(const Vector &x) {
    Vector result(x);
    negate(result);
    return result;
}

void minicae::negate(Vector &x) {
    for (std::size_t i = 0; i < x.size(); ++i) {
        x[i] = -x[i];
    }
}

void minicae::axpy(double alpha, const Vector &x, Vector &y) {
    if (x.size() != y.size()) {
        throw std::invalid_argument("Vectors must be of the same size for axpy operation.");
    }
    for (std::size_t i = 0; i < x.size(); ++i) {
        y[i] += alpha * x[i];
    }
}
