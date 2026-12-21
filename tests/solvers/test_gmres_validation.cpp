#include "solvers/iterative/krylov/detail/givens.hpp"
#include "solvers/iterative/krylov/gmres.hpp"

#include <cmath>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>

using namespace minicae;

namespace {
void require(bool ok, const char *message) {
    if (!ok) throw std::runtime_error(message);
}

template<class F>
void rejects(F action) {
    try {
        action();
    } catch (const std::invalid_argument &) {
        return;
    }
    throw std::runtime_error("expected invalid_argument");
}

void validate() {
    // 两个最小次正规数的 hypot 舍入后仍等于最小次正规数。
    const double tiny = std::numeric_limits<double>::denorm_min();
    const auto rotation = make_givens(tiny, tiny);
    require(rotation.c == rotation.s && rotation.c > 0.0 &&
            std::abs(rotation.c * rotation.c + rotation.s * rotation.s - 1.0)
                <= 8 * std::numeric_limits<double>::epsilon(),
            "Givens rotation must remain normalized for subnormal inputs");

    // 分别使第一个和第二个旋转结果溢出，验证不会部分写回。
    const double max = std::numeric_limits<double>::max();
    for (double initial_b : {max, -max}) {
        double a = max, b = initial_b;
        try {
            givens_rotation_step(make_givens(1.0, 1.0), a, b);
            throw std::runtime_error("expected Givens rotation overflow");
        } catch (const std::overflow_error &) {
            require(a == max && b == initial_b, "Givens overflow modified inputs");
        }
    }

    const CompressedSparseRow A(3, 3, {0, 2, 5, 7}, {0, 1, 0, 1, 2, 1, 2},
                                {4, 1, -1, 5, 2, 1, 3});
    const Vector exact{1, -2, 3}, b = A * exact, initial{0, 1, 0};
    GMRESOptions o;
    o.solver.rtol = 1e-11;
    // 输出各次截断的候选解，供 Python 独立验证重启前后的轨迹。
    for (std::size_t restart : {1, 2, 8}) {
        o.restart = restart;
        for (std::size_t budget : {0, 1, 2, 3, 5, 100}) {
            Vector x = initial;
            o.solver.max_iterations = budget;
            const auto result = gmres(A, b, x, o);
            const auto k = result.iter_nums;
            require(k <= budget && result.residual_history.size() == k + 1, "iteration count");
            const double residual = norm2(b - A * x);
            require(std::abs(result.residual_history.back().absolute_residual - residual) < 1e-13,
                    "true residual");
            if (budget == 0) require(norm2(x - initial) == 0, "zero budget");
            if (budget == 100 || (restart >= 3 && budget >= 3)) {
                require(result.converged && norm2(x - exact) < 1e-9, "solution accuracy");
            } else {
                require(!result.converged && k == budget &&
                        result.convergence_reason == ConvergenceReason::max_iterations, "budget");
            }
            std::cout << restart << ' ' << budget << ' ' << k << ' ' << x[0] << ' '
                      << x[1] << ' ' << x[2] << ' ' << residual << '\n';
        }
    }
    Vector x = exact, empty;
    require(gmres(A, b, x).convergence_reason == ConvergenceReason::initial_residual, "initial");
    require(gmres({}, {}, empty).converged, "empty system");
    const CompressedSparseRow singular(2, 2, {0, 1, 1}, {0}, {2});
    Vector z(2);
    const auto success = gmres(singular, {4, 0}, z);
    require(success.converged && success.iter_nums == 1 && z[0] == 2, "happy breakdown");
    const auto failure = gmres(singular, {4, 1}, z);
    require(failure.convergence_reason == ConvergenceReason::numerical_breakdown &&
            failure.iter_nums == 0 && failure.residual_history.size() == 1 &&
            z[0] == 2 && z[1] == 0, "singular system changed x");
    o.restart = 0;
    o.solver.max_iterations = 0;
    rejects([&] { gmres(A, b, x, o); });
    rejects([&] { gmres(A, x, x); });
    rejects([&] { gmres(A, b, z); });
    rejects([&] { gmres(CompressedSparseRow(3, 2), b, z); });
    o.restart = 2;
    o.solver.rtol = -1;
    rejects([&] { gmres(A, b, x, o); });
    x[0] = std::numeric_limits<double>::quiet_NaN();
    rejects([&] { gmres(A, b, x); });
}
}

int main() {
    try {
        std::cout << std::setprecision(17);
        validate();
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
