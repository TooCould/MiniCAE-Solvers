"""Independent NumPy projections, Arnoldi reconstruction and orthogonality checks."""
import argparse
import json
from pathlib import Path
import subprocess
import numpy as np


def cases():
    yield 'identity', np.eye(3), np.eye(3)[:, :1]
    yield 'zero', np.zeros((3, 3)), np.eye(3)[:, :1]
    yield 'full_basis', np.diag([2., 3., 4.]), np.eye(3)
    yield 'tiny', np.array([[0., 0.], [1e-310, 0.]]), np.eye(2)[:, :1]
    rng = np.random.default_rng(20261201)
    for n in [4, 8, 20]:
        A = rng.normal(size=(n, n))
        for k in [1, 2, n-1]:
            Q, _ = np.linalg.qr(rng.normal(size=(n, k)))
            yield f'random_{n}_{k}', A, Q


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--exe', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    summary = args.output_dir / 'summary.json'
    summary.unlink(missing_ok=True)
    records = []
    for name, A, Q in cases():
        n, k = Q.shape
        data = f'{n} {k}\n' + '\n'.join(' '.join(format(v, '.17g') for v in row) for row in np.vstack((A, Q.T))) + '\n'
        (args.output_dir / f'{name}_input.txt').write_text(data)
        output = subprocess.run([str(args.exe.resolve())], input=data, text=True, capture_output=True, check=True).stdout
        (args.output_dir / f'{name}_cpp.txt').write_text(output)
        lines = output.splitlines()
        h = np.fromstring(lines[0], sep=' ')
        has_next = bool(int(lines[1]))
        assert len(h) == k+1 and np.isfinite(h).all() and h[-1] >= 0, name
        # Simultaneous dense projections are independent of C++ sequential MGS.
        w = A @ Q[:, -1]
        coefficients = Q.T @ w
        remainder = w - Q @ coefficients
        remainder_norm = np.hypot.reduce(remainder)
        scale = max(np.hypot.reduce(w), np.finfo(float).tiny)
        np.testing.assert_allclose(h[:-1] / scale, coefficients / scale, rtol=1e-11, atol=2e-13, err_msg=name)
        np.testing.assert_allclose(h[-1] / scale, remainder_norm / scale, rtol=1e-11, atol=2e-13, err_msg=name)
        reconstructed = Q @ h[:-1]
        if has_next:
            v = np.fromstring(lines[2], sep=' ')
            assert len(v) == n and h[-1] > 0 and np.isfinite(v).all(), name
            np.testing.assert_allclose(np.linalg.norm(v), 1., atol=2e-12, rtol=0, err_msg=name)
            np.testing.assert_allclose(Q.T @ v, 0., atol=2e-12, rtol=0, err_msg=name)
            reconstructed += h[-1] * v
        else:
            assert h[-1] == 0, name
        np.testing.assert_allclose(reconstructed / scale, w / scale, rtol=1e-11, atol=2e-13, err_msg=name)
        records.append({'case': name, 'has_next': has_next})
    summary.write_text(json.dumps(records, indent=2) + '\n')
    print(f'Arnoldi NumPy validation: PASS ({len(records)} cases)')


if __name__ == '__main__':
    main()
