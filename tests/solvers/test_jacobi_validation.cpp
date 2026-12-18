#include "solvers/iterative/stationary.hpp"

#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>

namespace {
    auto solve = minicae::jacobi;
    template<class Exception>
    void expect_exception(const minicae::CompressedSparseRow &A, const minicae::Vector &b,
                          minicae::Vector x, const minicae::SolverOptions &options,
                          const char *message_part) {
        const auto original = x;
        try {
            (void)solve(A, b, x, options);
        } catch (const Exception &error) {
            if (std::string(error.what()).find(message_part) == std::string::npos) {
                throw std::runtime_error("exception does not identify the cause");
            }
            for (std::size_t i = 0; i < x.size(); ++i) {
                // NaN 输入按 NaN 保持检查。
                if (x[i] != original[i] && !(x[i] != x[i] && original[i] != original[i])) {
                    throw std::runtime_error("validation failure modified x");
                }
            }
            return;
        }
        throw std::runtime_error("expected exception was not thrown");
    }
}

int main(int argc, char **argv) {
    if (argc > 1 && std::string(argv[1]) == "gauss_seidel") solve = minicae::gauss_seidel;
    try {
        using namespace minicae;
        const double nan = std::numeric_limits<double>::quiet_NaN();
        const double inf = std::numeric_limits<double>::infinity();
        const CompressedSparseRow A(1, 1, {0, 1}, {0}, {2.0});
        for (auto solver : {jacobi, gauss_seidel}) {
            for (std::size_t budget : {std::size_t{0}, std::size_t{1}}) {
                for (bool empty : {false, true}) {
                    Vector shared = empty ? Vector{} : Vector{4};
                    const CompressedSparseRow matrix = empty ? CompressedSparseRow{} : A;
                    SolverOptions alias_options;
                    alias_options.max_iterations = budget;
                    bool rejected = false;
                    try {
                        (void)solver(matrix, shared, shared, alias_options);
                    } catch (const std::invalid_argument &error) {
                        rejected = std::string(error.what()).find("distinct objects") != std::string::npos;
                    }
                    if (!rejected || shared.size() != (empty ? 0u : 1u) ||
                        (!empty && shared[0] != 4)) {
                        throw std::runtime_error("aliased RHS/solution must be rejected unchanged");
                    }
                }
            }
        }
        SolverOptions opts;
        opts.max_iterations = 0; // 即使不迭代，也须完整校验。
        // 共用驱动：无须迭代时正常返回。
        Vector gs_initial{2};
        const auto gs_exact = gauss_seidel(A, {4}, gs_initial, opts);
        if (!gs_exact.converged || gs_exact.iter_nums != 0 ||
            gs_exact.convergence_reason != ConvergenceReason::initial_residual ||
            gs_exact.residual_history.size() != 1) {
            throw std::runtime_error("GS shared driver initial convergence failed");
        }
        gs_initial[0] = 0;
        const auto gs_budget = gauss_seidel(A, {4}, gs_initial, opts);
        if (gs_budget.converged || gs_budget.iter_nums != 0 ||
            gs_budget.convergence_reason != ConvergenceReason::max_iterations ||
            gs_budget.residual_history.size() != 1 || gs_initial[0] != 0) {
            throw std::runtime_error("GS shared driver zero budget failed");
        }
        // 同一初值的一轮结果应区分 Jacobi 和前向 GS。
        const CompressedSparseRow coupled(2, 2, {0, 2, 4}, {0, 1, 0, 1}, {4, 1, 1, 3});
        Vector jx{0, 0}, gx{0, 0};
        SolverOptions one_step;
        one_step.max_iterations = 1;
        (void)jacobi(coupled, {9, 7}, jx, one_step);
        (void)gauss_seidel(coupled, {9, 7}, gx, one_step);
        if (jx[0] != 2.25 || jx[1] != 7.0 / 3.0 || gx[0] != 2.25 || gx[1] != 4.75 / 3.0) {
            throw std::runtime_error("Jacobi/GS one-step distinction failed");
        }
        for (bool exact : {false, true}) {
            Vector initial{exact ? 2.0 : 0.0};
            const auto state = solve(A, {4}, initial, opts);
            const auto reason = exact ? ConvergenceReason::initial_residual
                                      : ConvergenceReason::max_iterations;
            if (state.converged != exact || state.convergence_reason != reason ||
                state.iter_nums != 0 || state.residual_history.size() != 1 ||
                initial[0] != (exact ? 2.0 : 0.0)) {
                throw std::runtime_error("zero-budget initial-state check failed");
            }
        }
        Vector empty;
        const auto empty_state = solve(CompressedSparseRow{}, Vector{}, empty, opts);
        if (!empty_state.converged || empty_state.iter_nums != 0 ||
            empty_state.convergence_reason != ConvergenceReason::initial_residual ||
            empty_state.residual_history.size() != 1) {
            throw std::runtime_error("empty system check failed");
        }
        auto absolute_options = opts;
        absolute_options.atol = 4;
        Vector initial{0};
        if (!solve(A, {4}, initial, absolute_options).converged) {
            throw std::runtime_error("absolute tolerance equality failed");
        }
        auto relative_options = opts;
        relative_options.rtol = 1;
        if (!solve(A, {4}, initial, relative_options).converged) {
            throw std::runtime_error("relative tolerance equality failed");
        }
        expect_exception<std::invalid_argument>(CompressedSparseRow(1, 2), {0}, {0, 0}, opts, "square");
        expect_exception<std::invalid_argument>(A, {}, {0}, opts, "dimensions");
        expect_exception<std::invalid_argument>(A, {4}, {}, opts, "dimensions");
        for (double bad : {-1.0, nan, inf}) {
            auto invalid = opts;
            invalid.atol = bad;
            expect_exception<std::invalid_argument>(A, {4}, {2}, invalid, ":");
            invalid = opts;
            invalid.rtol = bad;
            expect_exception<std::invalid_argument>(A, {4}, {2}, invalid, ":");
        }
        for (double bad : {nan, inf}) {
            expect_exception<std::invalid_argument>(A, {bad}, {0}, opts, "RHS");
            expect_exception<std::invalid_argument>(A, {4}, {bad}, opts, "initial solution");
            expect_exception<std::invalid_argument>(
                CompressedSparseRow(1, 1, {0, 1}, {0}, {bad}), {4}, {0}, opts, "matrix entries");
        }
        expect_exception<std::invalid_argument>(CompressedSparseRow(1, 1), {0}, {0}, opts, "diagonal");
        opts.max_iterations = 1;
        expect_exception<std::overflow_error>(
            CompressedSparseRow(1, 1, {0, 1}, {0}, {1e-308}), {4}, {0}, opts, "row update");
        Vector x{0};
        const auto result = solve(A, {4}, x, opts);
        if (x[0] != 2 || !result.converged || result.iter_nums != 1 ||
            result.residual_history.size() != 2) {
            throw std::runtime_error("valid one-step solve failed");
        }
        std::cout << "Stationary solver validation: PASS\n";
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
