cmake_minimum_required(VERSION 3.21)

project(MiniCAE_Solvers VERSION 0.1.0 LANGUAGES CXX)

add_executable(minicae_demo
    src/main.cpp
    include/preconditioners/jacobi.hpp
    src/preconditioners/jacobi.cpp
    src/solvers/iterative/stationary.cpp
    src/solvers/iterative/krylov/cg.cpp
    src/solvers/iterative/krylov/detail/arnoldi.cpp
    include/solvers/iterative/krylov/detail/arnoldi.hpp
    src/solvers/iterative/krylov/detail/givens.cpp
    include/solvers/iterative/krylov/detail/givens.hpp
    src/solvers/iterative/krylov/detail/back_substitution.cpp
    include/solvers/iterative/krylov/detail/back_substitution.hpp
    src/solvers/iterative/krylov/gmres.cpp
    include/solvers/iterative/krylov/gmres.hpp
    include/solvers/iterative/krylov/cg.hpp
    include/solvers/detail/solver_validation.hpp
    include/solvers/detail/iterative_solver.hpp
    include/solvers/iterative/stationary.hpp
    include/solvers/solver_types.hpp
    src/linalg/solution_metrics.cpp
    include/linalg/solution_metrics.hpp
    applications/matrices/standard_matrices.cpp
    applications/matrices/standard_matrices.hpp
    applications/assembly/stencil_assembly.cpp
    applications/assembly/stencil_assembly.hpp
    applications/assembly/detail/csr_assembly.hpp
    applications/poisson/poisson_matrix.cpp
    applications/poisson/poisson_matrix.hpp
    applications/poisson/poisson_rhs.cpp
    applications/poisson/poisson_rhs.hpp
    src/linalg/vector.cpp
    src/linalg/dense_matrix.cpp
    src/linalg/coordinate_matrix.cpp
    include/linalg/coordinate_matrix.hpp
    src/linalg/compressed_sparse_row.cpp
    include/linalg/compressed_sparse_row.hpp
)
target_include_directories(minicae_demo PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")

if(CMAKE_SYSTEM_NAME STREQUAL "Darwin")
    set(MINICAE_PLATFORM "macOS")
else()
    set(MINICAE_PLATFORM "${CMAKE_SYSTEM_NAME}")
endif()
set(MINICAE_CONFIGURATION "$<IF:$<BOOL:$<CONFIG>>,$<CONFIG>,Unspecified>")
target_compile_definitions(minicae_demo PRIVATE
    MINICAE_PLATFORM="${MINICAE_PLATFORM}"
    MINICAE_CONFIGURATION="${MINICAE_CONFIGURATION}"
)

set_target_properties(minicae_demo PROPERTIES
    CXX_STANDARD 17
    CXX_STANDARD_REQUIRED YES
    CXX_EXTENSIONS NO
)

if(MSVC)
    target_compile_options(minicae_demo PRIVATE /W4 /utf-8 /EHsc)
else()
    target_compile_options(minicae_demo PRIVATE -Wall -Wextra -Wpedantic)
endif()

include(CTest)
if(BUILD_TESTING)
    add_executable(test_gmres_validation tests/solvers/test_gmres_validation.cpp
        src/solvers/iterative/krylov/gmres.cpp
        src/solvers/iterative/krylov/detail/arnoldi.cpp
        src/solvers/iterative/krylov/detail/givens.cpp
        src/solvers/iterative/krylov/detail/back_substitution.cpp src/linalg/solution_metrics.cpp
        src/linalg/compressed_sparse_row.cpp src/linalg/coordinate_matrix.cpp src/linalg/vector.cpp)
    target_include_directories(test_gmres_validation PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    set_target_properties(test_gmres_validation PROPERTIES
        CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES CXX_EXTENSIONS NO)
    if(MSVC)
        target_compile_options(test_gmres_validation PRIVATE /W4 /utf-8 /EHsc)
    else()
        target_compile_options(test_gmres_validation PRIVATE -Wall -Wextra -Wpedantic)
    endif()
    add_test(NAME gmres_validation COMMAND test_gmres_validation)
    set_tests_properties(gmres_validation PROPERTIES LABELS "solvers;gmres" TIMEOUT 10)

    foreach(arnoldi_target IN ITEMS test_arnoldi_validation export_arnoldi)
        add_executable(${arnoldi_target} tests/solvers/${arnoldi_target}.cpp
            src/solvers/iterative/krylov/detail/arnoldi.cpp src/linalg/vector.cpp
            src/linalg/compressed_sparse_row.cpp src/linalg/coordinate_matrix.cpp)
        target_include_directories(${arnoldi_target} PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
        set_target_properties(${arnoldi_target} PROPERTIES
            CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES CXX_EXTENSIONS NO)
        if(MSVC)
            target_compile_options(${arnoldi_target} PRIVATE /W4 /utf-8 /EHsc)
        else()
            target_compile_options(${arnoldi_target} PRIVATE -Wall -Wextra -Wpedantic)
        endif()
    endforeach()
    add_test(NAME arnoldi_validation COMMAND test_arnoldi_validation)
    set_tests_properties(arnoldi_validation PROPERTIES LABELS "solvers;arnoldi" TIMEOUT 10)
    add_executable(export_jacobi tests/solvers/export_jacobi.cpp src/solvers/iterative/krylov/cg.cpp
        src/solvers/iterative/stationary.cpp src/linalg/solution_metrics.cpp
        src/linalg/compressed_sparse_row.cpp src/linalg/coordinate_matrix.cpp src/linalg/vector.cpp)
    target_include_directories(export_jacobi PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    set_target_properties(export_jacobi PROPERTIES
        CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES CXX_EXTENSIONS NO)
    if(MSVC)
        target_compile_options(export_jacobi PRIVATE /W4 /utf-8 /EHsc)
    else()
        target_compile_options(export_jacobi PRIVATE -Wall -Wextra -Wpedantic)
    endif()
    add_executable(test_cg_validation tests/solvers/test_cg_validation.cpp
        src/solvers/iterative/krylov/cg.cpp src/linalg/solution_metrics.cpp
        src/linalg/compressed_sparse_row.cpp src/linalg/coordinate_matrix.cpp src/linalg/vector.cpp)
    target_include_directories(test_cg_validation PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    set_target_properties(test_cg_validation PROPERTIES
        CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES CXX_EXTENSIONS NO)
    if(MSVC)
        target_compile_options(test_cg_validation PRIVATE /W4 /utf-8 /EHsc)
    else()
        target_compile_options(test_cg_validation PRIVATE -Wall -Wextra -Wpedantic)
    endif()
    add_test(NAME cg_validation COMMAND test_cg_validation)
    set_tests_properties(cg_validation PROPERTIES LABELS "algorithms;cg" TIMEOUT 10)
    add_executable(test_jacobi_validation tests/solvers/test_jacobi_validation.cpp
        src/solvers/iterative/stationary.cpp src/linalg/solution_metrics.cpp
        src/linalg/compressed_sparse_row.cpp src/linalg/coordinate_matrix.cpp src/linalg/vector.cpp)
    target_include_directories(test_jacobi_validation PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    set_target_properties(test_jacobi_validation PROPERTIES
        CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES CXX_EXTENSIONS NO)
    if(MSVC)
        target_compile_options(test_jacobi_validation PRIVATE /W4 /utf-8 /EHsc)
    else()
        target_compile_options(test_jacobi_validation PRIVATE -Wall -Wextra -Wpedantic)
    endif()
    add_test(NAME jacobi_validation COMMAND test_jacobi_validation)
    set_tests_properties(jacobi_validation PROPERTIES LABELS "algorithms;jacobi" TIMEOUT 10)
    add_test(NAME gauss_seidel_validation COMMAND test_jacobi_validation gauss_seidel)
    set_tests_properties(gauss_seidel_validation PROPERTIES LABELS "algorithms;gauss_seidel" TIMEOUT 10)
    add_executable(test_block_diagonal_matrix tests/applications/test_block_diagonal_matrix.cpp
        applications/matrices/standard_matrices.cpp src/linalg/compressed_sparse_row.cpp
        src/linalg/coordinate_matrix.cpp src/linalg/vector.cpp)
    target_include_directories(test_block_diagonal_matrix PRIVATE
        "${CMAKE_CURRENT_SOURCE_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/include")
    set_target_properties(test_block_diagonal_matrix PROPERTIES
        CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES CXX_EXTENSIONS NO)
    if(MSVC)
        target_compile_options(test_block_diagonal_matrix PRIVATE /W4 /utf-8 /EHsc)
    else()
        target_compile_options(test_block_diagonal_matrix PRIVATE -Wall -Wextra -Wpedantic)
    endif()
    add_test(NAME block_diagonal_matrix COMMAND test_block_diagonal_matrix)
    set_tests_properties(block_diagonal_matrix PROPERTIES LABELS "applications;block_diagonal" TIMEOUT 10)
    add_executable(test_csr_assembly tests/applications/test_csr_assembly.cpp
        src/linalg/compressed_sparse_row.cpp src/linalg/coordinate_matrix.cpp src/linalg/vector.cpp)
    target_include_directories(test_csr_assembly PRIVATE
        "${CMAKE_CURRENT_SOURCE_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/include")
    set_target_properties(test_csr_assembly PROPERTIES
        CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES CXX_EXTENSIONS NO)
    if(MSVC)
        target_compile_options(test_csr_assembly PRIVATE /W4 /utf-8 /EHsc)
    else()
        target_compile_options(test_csr_assembly PRIVATE -Wall -Wextra -Wpedantic)
    endif()
    add_test(NAME csr_assembly COMMAND test_csr_assembly)
    set_tests_properties(csr_assembly PROPERTIES LABELS "applications;assembly" TIMEOUT 10)
    add_executable(export_solution_metrics tests/linalg/export_solution_metrics.cpp
        src/linalg/solution_metrics.cpp src/linalg/compressed_sparse_row.cpp
        src/linalg/coordinate_matrix.cpp src/linalg/vector.cpp)
    target_include_directories(export_solution_metrics PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    set_target_properties(export_solution_metrics PROPERTIES
        CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES CXX_EXTENSIONS NO)
    if(MSVC)
        target_compile_options(export_solution_metrics PRIVATE /W4 /utf-8 /EHsc)
    else()
        target_compile_options(export_solution_metrics PRIVATE -Wall -Wextra -Wpedantic)
    endif()
    add_executable(test_solution_metrics tests/linalg/test_solution_metrics.cpp
        src/linalg/solution_metrics.cpp src/linalg/compressed_sparse_row.cpp
        src/linalg/coordinate_matrix.cpp src/linalg/vector.cpp)
    target_include_directories(test_solution_metrics PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    set_target_properties(test_solution_metrics PROPERTIES
        CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES CXX_EXTENSIONS NO)
    if(MSVC)
        target_compile_options(test_solution_metrics PRIVATE /W4 /utf-8 /EHsc)
    else()
        target_compile_options(test_solution_metrics PRIVATE -Wall -Wextra -Wpedantic)
    endif()
    foreach(metric_case IN ITEMS normal zeros invalid_inputs overflows)
        add_test(NAME solution_metrics_${metric_case} COMMAND test_solution_metrics ${metric_case})
        set_tests_properties(solution_metrics_${metric_case} PROPERTIES LABELS "linalg;solution_metrics" TIMEOUT 10)
    endforeach()
    foreach(matrix_tool IN ITEMS test_standard_matrices export_standard_matrices
            test_poisson_matrix export_poisson_matrix test_poisson_rhs export_poisson_rhs)
        add_executable(${matrix_tool} tests/applications/${matrix_tool}.cpp
            applications/assembly/stencil_assembly.cpp
            applications/poisson/poisson_matrix.cpp
            applications/poisson/poisson_rhs.cpp
            applications/matrices/standard_matrices.cpp src/linalg/compressed_sparse_row.cpp
            src/linalg/coordinate_matrix.cpp src/linalg/vector.cpp)
        target_include_directories(${matrix_tool} PRIVATE
            "${CMAKE_CURRENT_SOURCE_DIR}" "${CMAKE_CURRENT_SOURCE_DIR}/include")
        set_target_properties(${matrix_tool} PROPERTIES
            CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES CXX_EXTENSIONS NO)
        if(MSVC)
            target_compile_options(${matrix_tool} PRIVATE /W4 /utf-8 /EHsc)
        else()
            target_compile_options(${matrix_tool} PRIVATE -Wall -Wextra -Wpedantic)
        endif()
    endforeach()
    add_test(NAME poisson_rhs COMMAND test_poisson_rhs)
    set_tests_properties(poisson_rhs PROPERTIES LABELS "applications;poisson;rhs" TIMEOUT 10)
    add_test(NAME poisson_matrix COMMAND test_poisson_matrix)
    set_tests_properties(poisson_matrix PROPERTIES LABELS "applications;poisson" TIMEOUT 10)
    add_test(NAME standard_matrices COMMAND test_standard_matrices)
    set_tests_properties(standard_matrices PROPERTIES LABELS "applications;standard_matrices" TIMEOUT 10)

    add_executable(export_compressed_sparse_row tests/linalg/export_compressed_sparse_row.cpp
        src/linalg/compressed_sparse_row.cpp src/linalg/coordinate_matrix.cpp src/linalg/vector.cpp)
    target_include_directories(export_compressed_sparse_row PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    set_target_properties(export_compressed_sparse_row PROPERTIES
        CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES CXX_EXTENSIONS NO)
    if(MSVC)
        target_compile_options(export_compressed_sparse_row PRIVATE /W4 /utf-8 /EHsc)
    else()
        target_compile_options(export_compressed_sparse_row PRIVATE -Wall -Wextra -Wpedantic)
    endif()

    add_executable(test_compressed_sparse_row tests/linalg/test_compressed_sparse_row.cpp
        src/linalg/compressed_sparse_row.cpp src/linalg/coordinate_matrix.cpp
        src/linalg/vector.cpp src/linalg/dense_matrix.cpp)
    target_include_directories(test_compressed_sparse_row PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    set_target_properties(test_compressed_sparse_row PROPERTIES
        CXX_STANDARD 17 CXX_STANDARD_REQUIRED YES CXX_EXTENSIONS NO)
    if(MSVC)
        target_compile_options(test_compressed_sparse_row PRIVATE /W4 /utf-8 /EHsc)
    else()
        target_compile_options(test_compressed_sparse_row PRIVATE -Wall -Wextra -Wpedantic)
    endif()
    foreach(csr_case IN ITEMS construction conversion invalid_structure matvec dense_reference
            diagonal norm_inf symmetry basic_ops_reference storage_scaling zero_based_indices)
        add_test(NAME csr_${csr_case} COMMAND test_compressed_sparse_row ${csr_case})
        set_tests_properties(csr_${csr_case} PROPERTIES LABELS "linalg;csr" TIMEOUT 10)
    endforeach()

    add_executable(export_coordinate_matrix tests/linalg/export_coordinate_matrix.cpp
        src/linalg/coordinate_matrix.cpp)
    target_include_directories(export_coordinate_matrix PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    set_target_properties(export_coordinate_matrix PROPERTIES
        CXX_STANDARD 17
        CXX_STANDARD_REQUIRED YES
        CXX_EXTENSIONS NO
    )
    if(MSVC)
        target_compile_options(export_coordinate_matrix PRIVATE /W4 /utf-8 /EHsc)
    else()
        target_compile_options(export_coordinate_matrix PRIVATE -Wall -Wextra -Wpedantic)
    endif()

    add_executable(test_coordinate_matrix tests/linalg/test_coordinate_matrix.cpp
        src/linalg/coordinate_matrix.cpp)
    target_include_directories(test_coordinate_matrix PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    set_target_properties(test_coordinate_matrix PROPERTIES
        CXX_STANDARD 17
        CXX_STANDARD_REQUIRED YES
        CXX_EXTENSIONS NO
    )
    if(MSVC)
        target_compile_options(test_coordinate_matrix PRIVATE /W4 /utf-8 /EHsc)
    else()
        target_compile_options(test_coordinate_matrix PRIVATE -Wall -Wextra -Wpedantic)
    endif()
    foreach(coordinate_case IN ITEMS construction sparse_dimensions insertion duplicates
            explicit_zeros bounds copy_assignment growth canonical_empty canonical_sort
            canonical_duplicates canonical_cancellation canonical_idempotence
            canonical_large_rows canonical_large_cols)
        add_test(NAME coordinate_matrix_${coordinate_case} COMMAND test_coordinate_matrix ${coordinate_case})
        set_tests_properties(coordinate_matrix_${coordinate_case} PROPERTIES
            LABELS "linalg;coordinate_matrix" TIMEOUT 10)
    endforeach()

    add_executable(export_dense_matrix tests/linalg/export_dense_matrix.cpp
        src/linalg/dense_matrix.cpp src/linalg/vector.cpp)
    target_include_directories(export_dense_matrix PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    set_target_properties(export_dense_matrix PROPERTIES
        CXX_STANDARD 17
        CXX_STANDARD_REQUIRED YES
        CXX_EXTENSIONS NO
    )
    if(MSVC)
        target_compile_options(export_dense_matrix PRIVATE /W4 /utf-8 /EHsc)
    else()
        target_compile_options(export_dense_matrix PRIVATE -Wall -Wextra -Wpedantic)
    endif()

    add_executable(test_dense_matrix tests/linalg/test_dense_matrix.cpp
        src/linalg/dense_matrix.cpp src/linalg/vector.cpp)
    target_include_directories(test_dense_matrix PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    set_target_properties(test_dense_matrix PROPERTIES
        CXX_STANDARD 17
        CXX_STANDARD_REQUIRED YES
        CXX_EXTENSIONS NO
    )
    if(MSVC)
        target_compile_options(test_dense_matrix PRIVATE /W4 /utf-8 /EHsc)
    else()
        target_compile_options(test_dense_matrix PRIVATE -Wall -Wextra -Wpedantic)
    endif()
    foreach(matrix_case IN ITEMS construction initial_value access const_access
            bounds_mutable bounds_const empty_shapes copy_assignment size_overflow
            transpose_rectangular transpose_empty matvec_rectangular matvec_special
            matvec_empty matvec_mismatch matmul_rectangular matmul_identity_zero
            matmul_self matmul_empty matmul_mismatch matmul_result_overflow)
        add_test(NAME dense_matrix_${matrix_case} COMMAND test_dense_matrix ${matrix_case})
        set_tests_properties(dense_matrix_${matrix_case} PROPERTIES LABELS "linalg;dense_matrix" TIMEOUT 10)
    endforeach()

    add_executable(export_vector tests/linalg/export_vector.cpp src/linalg/vector.cpp)
    target_include_directories(export_vector PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    set_target_properties(export_vector PROPERTIES
        CXX_STANDARD 17
        CXX_STANDARD_REQUIRED YES
        CXX_EXTENSIONS NO
    )
    if(MSVC)
        target_compile_options(export_vector PRIVATE /W4 /utf-8 /EHsc)
    else()
        target_compile_options(export_vector PRIVATE -Wall -Wextra -Wpedantic)
    endif()

    add_executable(test_vector tests/linalg/test_vector.cpp src/linalg/vector.cpp "src/linalg/dense_matrix.cpp")
    target_include_directories(test_vector PRIVATE "${CMAKE_CURRENT_SOURCE_DIR}/include")
    set_target_properties(test_vector PROPERTIES
        CXX_STANDARD 17
        CXX_STANDARD_REQUIRED YES
        CXX_EXTENSIONS NO
    )
    if(MSVC)
        target_compile_options(test_vector PRIVATE /W4 /utf-8 /EHsc)
    else()
        target_compile_options(test_vector PRIVATE -Wall -Wextra -Wpedantic)
    endif()
    foreach(vector_case IN ITEMS construction access copy assignment arithmetic scaling division
            dot norm2 norm_large norm_small norm_mixed_scales norm_nan norm_infinity
            negation axpy empty_operations mismatched_sizes bounds_mutable bounds_const)
        add_test(NAME vector_${vector_case} COMMAND test_vector ${vector_case})
        set_tests_properties(vector_${vector_case} PROPERTIES LABELS "linalg;vector" TIMEOUT 10)
    endforeach()
    add_test(NAME minicae_startup COMMAND minicae_demo)
    set_tests_properties(minicae_startup PROPERTIES
        PASS_REGULAR_EXPRESSION "MiniCAE-Solvers [(]${MINICAE_PLATFORM} ${MINICAE_CONFIGURATION}[)]: C[+][+]17 startup OK"
    )
endif()
