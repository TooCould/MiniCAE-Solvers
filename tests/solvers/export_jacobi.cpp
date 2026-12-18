#include "solvers/iterative/stationary.hpp"
#include "solvers/iterative/krylov/cg.hpp"
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

int main(int argc, char **argv) {
    try {
        std::size_t n, nnz;
        minicae::SolverOptions options;
        if (!(std::cin >> n >> nnz >> options.atol >> options.rtol >> options.max_iterations)) {
            throw std::invalid_argument("invalid input header");
        }
        std::vector<std::size_t> rows(n + 1), columns(nnz);
        std::vector<double> values(nnz);
        for (auto &v : rows) std::cin >> v;
        for (auto &v : columns) std::cin >> v;
        for (auto &v : values) std::cin >> v;
        minicae::Vector b(n), x(n);
        for (std::size_t i = 0; i < n; ++i) std::cin >> b[i];
        for (std::size_t i = 0; i < n; ++i) std::cin >> x[i];
        if (!std::cin) throw std::invalid_argument("incomplete input");
        const minicae::CompressedSparseRow A(n, n, rows, columns, values);
        const auto solver = argc > 1 && std::string(argv[1]) == "cg" ? minicae::cg : argc > 1 && std::string(argv[1]) == "gauss_seidel"
                                ? minicae::gauss_seidel : minicae::jacobi;
        const auto result = solver(A, b, x, options);
        std::cout << std::setprecision(17) << result.converged << ' '
                  << static_cast<int>(result.convergence_reason) << ' ' << result.iter_nums << '\n';
        for (std::size_t i = 0; i < n; ++i) std::cout << x[i] << ' ';
        std::cout << '\n';
        for (const auto &m : result.residual_history) {
            if (m.solution_error) throw std::runtime_error("unexpected exact-solution metrics");
            std::cout << m.absolute_residual << ' ' << m.relative_residual << ' '
                      << m.backward_error << '\n';
        }
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
