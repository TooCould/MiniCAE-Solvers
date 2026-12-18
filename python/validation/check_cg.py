"""Independent dense NumPy CG trajectories and SciPy CG/direct solutions."""
import argparse
import json
from pathlib import Path
import subprocess
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve, cg


def ratio(a, b):
    return 0.0 if a == 0 else (float('inf') if b == 0 else a / b)


def metrics(A, b, x):
    r = b - A @ x
    absolute = np.linalg.norm(r)
    denominator = np.linalg.norm(A, np.inf) * np.linalg.norm(x, np.inf) + np.linalg.norm(b, np.inf)
    return [absolute, ratio(absolute, np.linalg.norm(b)), ratio(np.linalg.norm(r, np.inf), denominator)]


def reference(A, b, initial, atol, rtol, budget, method):
    # Conventional dense CG: initial p=r; beta is computed after each full update.
    x = initial.copy()
    r = b - A @ x
    p = r.copy()
    rr = r @ r
    history = []
    for k in range(budget + 1):
        m = metrics(A, b, x)
        history.append(m)
        if m[0] <= atol or m[1] <= rtol:
            return x, history, [1, 0 if k == 0 else (1 if m[0] <= atol else 2), k]
        if k == budget:
            return x, history, [0, 3, k]
        if rr == 0:
            return x, history, [0, 5, k]
        q = A @ p
        curvature = p @ q
        if curvature <= 0:
            return x, history, [0, 4, k]
        alpha = rr / curvature
        x = x + alpha * p
        r = r - alpha * q
        next_rr = r @ r
        p = r + (next_rr / rr) * p
        rr = next_rr


def cases():
    A = np.array([[4., 1.], [1., 3.]])
    for budget in [0, 1, 2, 10]:
        yield f'hand_{budget}', A, np.array([9., 7.]), np.zeros(2), 0., 1e-10, budget
    for name, b, x, atol, rtol, budget in [
        ('exact', 2., 2., 0., 1e-10, 0),
        ('absolute_equality', 2., 0., 2., 0., 0),
        ('relative_equality', 2., 0., 0., 1., 0),
        ('last_step', 2., 0., 0., 1e-10, 1),
        ('zero_rhs', 0., 2., 0., 0., 2),
        ('zero_system', 0., 0., 0., 0., 2)]:
        yield name, np.eye(1), np.array([b]), np.array([x]), atol, rtol, budget
    yield 'negative_curvature', -np.eye(1), np.ones(1), np.zeros(1), 0., 1e-10, 10
    yield 'zero_curvature', np.zeros((1,1)), np.ones(1), np.zeros(1), 0., 1e-10, 10
    yield 'later_curvature', np.diag([1., -1.]), np.array([2.,1.]), np.zeros(2), 0., 1e-10, 10
    rng = np.random.default_rng(20261129)
    for n in [3, 8, 20]:
        R = rng.normal(size=(n,n))
        A = R.T @ R + 2 * n * np.eye(n)
        exact = rng.normal(size=n)
        initial = rng.normal(size=n)
        for budget in [1, 3, 100]:
            yield f'random_{n}_{budget}', A, A @ exact, initial, 1e-12, 1e-9, budget
    R = rng.normal(size=(20,20))
    A = R.T @ R + 2 * np.eye(20)
    yield 'roundoff_sensitive', A, A @ rng.normal(size=20), np.zeros(20), 1e-12, 1e-9, 100
    for nx, ny in [(2,3), (4,4), (7,5)]:
        tx = sparse.diags([-np.ones(nx-1), 2*np.ones(nx), -np.ones(nx-1)], [-1,0,1]) * (nx+1)**2
        ty = sparse.diags([-np.ones(ny-1), 2*np.ones(ny), -np.ones(ny-1)], [-1,0,1]) * (ny+1)**2
        A = (sparse.kron(sparse.eye(ny),tx) + sparse.kron(ty,sparse.eye(nx))).toarray()
        exact = rng.normal(size=nx*ny)
        yield f'poisson_{nx}_{ny}', A, A @ exact, np.zeros(nx*ny), 0., 1e-9, 300


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--method', choices=['cg'], default='cg')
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
        if name == 'roundoff_sensitive':
            # Finite precision can change late CG directions and iteration counts.
            assert status[0] == expected_status[0] == 1, name
        else:
            assert status == expected_status, (name, status, expected_status)
        assert len(history) == status[2] + 1, name
        np.testing.assert_allclose(x, expected_x, rtol=2e-10, atol=2e-12, err_msg=name)
        # CSR and BLAS accumulation order differs near exact convergence.
        rounding = 128 * np.finfo(float).eps * len(b) * max(1., np.linalg.norm(b), np.linalg.norm(A, np.inf)*np.linalg.norm(x))
        limit = 4 if name == 'roundoff_sensitive' else len(history)
        np.testing.assert_allclose(np.asarray(history)[:limit,0], np.asarray(expected_history)[:limit,0], rtol=2e-5, atol=rounding, err_msg=name)
        np.testing.assert_allclose(np.asarray(history)[:limit,1:], np.asarray(expected_history)[:limit,1:], rtol=2e-5, atol=rounding/max(1.,np.linalg.norm(b)), err_msg=name)
        np.testing.assert_allclose(history[-1], metrics(A, b, x), rtol=2e-5, atol=2e-12, err_msg=name)
        np.savetxt(args.output_dir / f'{name}_numpy_history.csv', expected_history, delimiter=',')
        if status[0]:
            # Includes approximate initial convergence with deliberately loose tolerance.
            if status[2] > 0:
                scipy_x, info = cg(csr, b, x0=initial, atol=atol, rtol=rtol, maxiter=max(1000, budget))
                assert info == 0, name
                np.testing.assert_allclose(x, scipy_x, rtol=1e-7, atol=1e-8, err_msg=name)
                np.testing.assert_allclose(x, spsolve(csr, b), rtol=1e-7, atol=1e-8, err_msg=name)
            assert np.linalg.norm(b - A @ x) <= max(atol, rtol*np.linalg.norm(b)) * (1 + 1e-5) + 1e-13, name
        records.append({'case': name, 'converged': bool(status[0]), 'iter_nums': status[2]})
    summary.write_text(json.dumps(records, indent=2) + '\n')
    label = 'CG'
    print(f'{label} NumPy/SciPy validation: PASS ({len(records)} cases)')


if __name__ == '__main__':
    main()
