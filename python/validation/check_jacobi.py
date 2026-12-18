"""Independent NumPy Jacobi trajectories and SciPy reference solutions."""
import argparse
import json
from pathlib import Path
import subprocess
import numpy as np
from scipy import sparse
from scipy.linalg import solve_triangular
from scipy.sparse.linalg import spsolve


def ratio(a, b):
    return 0.0 if a == 0 else (float('inf') if b == 0 else a / b)


def metrics(A, b, x):
    r = b - A @ x
    absolute = np.linalg.norm(r)
    denominator = np.linalg.norm(A, np.inf) * np.linalg.norm(x, np.inf) + np.linalg.norm(b, np.inf)
    return [absolute, ratio(absolute, np.linalg.norm(b)), ratio(np.linalg.norm(r, np.inf), denominator)]


def reference(A, b, initial, atol, rtol, budget, method):
    x = initial.copy()
    history = []
    for k in range(budget + 1):
        m = metrics(A, b, x)
        history.append(m)
        if m[0] <= atol or m[1] <= rtol:
            reason = 0 if k == 0 else (1 if m[0] <= atol else 2)
            return x, history, [1, reason, k]
        if k == budget:
            return x, history, [0, 3, k]
        # Dense NumPy reference is independent of C++ CSR row traversal.
        off_diagonal = A - np.diag(np.diag(A))
        if method == "jacobi":
            x = (b - off_diagonal @ x) / np.diag(A)
        else:
            x = solve_triangular(np.tril(A), b - np.triu(A, 1) @ x, lower=True)


def cases():
    yield 'one_step', np.array([[2.]]), np.array([4.]), np.array([0.]), 0., 1e-8, 1
    yield 'exact_initial', np.array([[2.]]), np.array([4.]), np.array([2.]), 0., 1e-8, 0
    yield 'zero_budget', np.array([[2.]]), np.array([4.]), np.array([0.]), 0., 1e-8, 0
    yield 'absolute_equality', np.array([[2.]]), np.array([4.]), np.array([0.]), 4., 0., 0
    yield 'relative_equality', np.array([[2.]]), np.array([4.]), np.array([0.]), 0., 1., 0
    base = np.array([[4., 1.], [1., 3.]])
    for budget in [1, 2, 5, 100]:
        yield f'hand_{budget}', base, np.array([9., 7.]), np.zeros(2), 0., 1e-10, budget
    yield 'zero_rhs', base, np.zeros(2), np.array([1., -1.]), 1e-10, 0., 100
    yield 'zero_system', base, np.zeros(2), np.zeros(2), 0., 0., 0
    yield 'divergent', np.array([[1., 2.], [2., 1.]]), np.array([1., 1.]), np.zeros(2), 0., 1e-10, 8
    rng = np.random.default_rng(20261122)
    for n in [2, 5, 12]:
        A = rng.normal(size=(n, n))
        np.fill_diagonal(A, 0.)
        A += np.diag(np.abs(A).sum(axis=1) + 2.)
        exact = rng.normal(size=n)
        initial = rng.normal(size=n)
        for budget in [3, 200]:
            yield f'random_{n}_{budget}', A, A @ exact, initial, 1e-12, 1e-10, budget
    for nx, ny in [(2, 3), (4, 4), (7, 5)]:
        tx = sparse.diags([-np.ones(nx-1), 2*np.ones(nx), -np.ones(nx-1)], [-1, 0, 1]) * (nx+1)**2
        ty = sparse.diags([-np.ones(ny-1), 2*np.ones(ny), -np.ones(ny-1)], [-1, 0, 1]) * (ny+1)**2
        A = (sparse.kron(sparse.eye(ny), tx) + sparse.kron(ty, sparse.eye(nx))).toarray()
        exact = rng.normal(size=nx*ny)
        yield f'poisson_{nx}_{ny}', A, A @ exact, np.zeros(nx*ny), 0., 1e-10, 3000


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--method', choices=['jacobi', 'gauss_seidel'], default='jacobi')
    parser.add_argument('--exe', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    summary = args.output_dir / 'summary.json'
    summary.unlink(missing_ok=True)
    records = []
    for name, A, b, initial, atol, rtol, budget in cases():
        csr = sparse.csr_matrix(A)
        lines = [f'{len(b)} {csr.nnz} {atol:.17g} {rtol:.17g} {budget}']
        for data in [csr.indptr, csr.indices, csr.data, b, initial]:
            lines.append(' '.join(str(v) for v in data))
        data = '\n'.join(lines) + '\n'
        (args.output_dir / f'{name}_input.txt').write_text(data)
        result = subprocess.run([str(args.exe.resolve()), args.method], input=data, text=True, capture_output=True, check=True)
        (args.output_dir / f'{name}_cpp.txt').write_text(result.stdout)
        output = result.stdout.splitlines()
        status = [int(v) for v in output[0].split()]
        x = np.fromstring(output[1], sep=' ')
        history = np.loadtxt(output[2:], ndmin=2)
        expected_x, expected_history, expected_status = reference(A, b, initial, atol, rtol, budget, args.method)
        assert status == expected_status, (name, status, expected_status)
        assert len(history) == status[2] + 1, name
        np.testing.assert_allclose(x, expected_x, rtol=2e-10, atol=2e-12, err_msg=name)
        np.testing.assert_allclose(history, expected_history, rtol=2e-5, atol=2e-12, err_msg=name)
        np.testing.assert_allclose(history[-1], metrics(A, b, x), rtol=2e-5, atol=2e-12, err_msg=name)
        np.savetxt(args.output_dir / f'{name}_numpy_history.csv', expected_history, delimiter=',')
        if status[0]:
            # Includes approximate initial convergence with deliberately loose tolerance.
            if status[2] > 0:
                np.testing.assert_allclose(x, spsolve(csr, b), rtol=1e-7, atol=1e-8, err_msg=name)
            assert np.linalg.norm(b - A @ x) <= max(atol, rtol*np.linalg.norm(b)) * (1 + 1e-5) + 1e-13, name
        records.append({'case': name, 'converged': bool(status[0]), 'iter_nums': status[2]})
    summary.write_text(json.dumps(records, indent=2) + '\n')
    label = 'Jacobi' if args.method == 'jacobi' else 'Gauss-Seidel'
    print(f'{label} NumPy/SciPy validation: PASS ({len(records)} cases)')


if __name__ == '__main__':
    main()
