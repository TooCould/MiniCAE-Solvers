"""Compare test_gmres_validation output with NumPy and SciPy."""
import argparse
import io
from pathlib import Path
import subprocess

import numpy as np
from scipy.sparse.linalg import gmres


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path)
    args = parser.parse_args()
    output = subprocess.check_output([str(args.executable.resolve())], text=True)
    rows = np.loadtxt(io.StringIO(output))
    A = np.array([[4., 1., 0.], [-1., 5., 2.], [0., 1., 3.]])
    b = A @ np.array([1., -2., 3.])
    x0 = np.array([0., 1., 0.])
    cases = {(m, n) for m in (1, 2, 8) for n in (0, 1, 2, 3, 5, 100)}
    assert rows.shape == (len(cases), 7)
    error = 0.
    for restart, budget, steps, *values in rows:
        m, n = int(restart), int(budget)
        cases.remove((m, n))
        x = np.array(values[:3])
        # 每周期直接在 A K 上解最小二乘，独立于 C++ 的 Givens 和回代。
        ref = x0.copy()
        remaining = int(steps)
        while remaining:
            count = min(m, remaining, len(b))
            r = b - A @ ref
            powers = [r]
            for _ in range(1, count):
                powers.append(A @ powers[-1])
            K = np.column_stack(powers)
            ref += K @ np.linalg.lstsq(A @ K, r, rcond=None)[0]
            remaining -= count
        np.testing.assert_allclose(x, ref, atol=1e-10, rtol=0)
        np.testing.assert_allclose(values[3], np.linalg.norm(b - A @ x), atol=1e-12)
        error = max(error, np.linalg.norm(x - ref))
        if n:
            # legacy 模式下 maxiter 统计内迭代步数。
            history = []
            expected, info = gmres(A, b, x0=x0, restart=m, maxiter=n, rtol=1e-11,
                                   atol=0., callback=history.append, callback_type="legacy")
            np.testing.assert_allclose(x, expected, atol=1e-10, rtol=0)
    print(f"{len(rows)} cases passed, max NumPy solution difference {error:.3e}")


if __name__ == "__main__":
    main()
