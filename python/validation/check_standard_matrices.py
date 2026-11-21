"""Compare C++ standard matrix generators with independent SciPy sparse constructors."""
import argparse
import csv
import io
from pathlib import Path
import subprocess
import sys

import numpy as np
import scipy
from scipy.sparse import block_diag, csr_matrix, diags
from scipy.sparse.linalg import spsolve


def cases():
    for kind in ("diagonal", "tridiagonal"):
        for name, d in [("empty", []), ("single", [2]), ("single_zero", [0]),
                        ("mixed", [2, 0, -3]), ("zeros", [0]*5)]:
            m = max(len(d)-1, 0)
            yield f"{kind}_{name}", kind, d, [0]*m, [0]*m, None
    yield "tridiagonal_hand", "tridiagonal", [4, 5, 6], [-1, -2], [7, 8], None
    yield "tridiagonal_sparse_bands", "tridiagonal", [0, 2, 0, 4], [0, -1, 0], [3, 0, -2], None
    rng = np.random.default_rng(20261111)
    for n in (2, 7, 31, 1000):
        d = rng.integers(-8, 9, n)/4
        lo = rng.integers(-8, 9, n-1)/4
        up = rng.integers(-8, 9, n-1)/4
        yield f"diagonal_random_{n}", "diagonal", d, [], [], None
        yield f"tridiagonal_random_{n}", "tridiagonal", d, lo, up, None
    for n in (1, 2, 17):
        yield f"tridiagonal_spd_{n}", "tridiagonal", [2]*n, [-1]*(n-1), [-1]*(n-1), None

    for n in (0, 1, 2, 3, 17, 1000):
        yield f"nonsymmetric_{n}", "nonsymmetric", [4]*n, [-1]*max(n-1, 0), [-2]*max(n-1, 0), None

    for n, eps in [(0,1e-8),(1,1e-8),(2,1e-8),(3,1e-8),(17,1e-8),(1000,1e-8),
                   (7,1.0),(7,1e-100),(7,np.finfo(float).tiny)]:
        d = np.geomspace(1.0,eps,n) if n>1 else ([1.] if n else [])
        yield f"ill_conditioned_{n}_{eps:.3g}", "ill_conditioned", d, [], [], eps


def block_cases():
    a = csr_matrix([[2.]])
    b = csr_matrix([[3., 4.]])
    fixed = [
        ("empty", []),
        ("single", [b]),
        ("rectangular_chain", [a, b, a]),
        ("zero_dimensions", [csr_matrix((2, 0)), a, csr_matrix((0, 2)), b]),
        ("zero_rows", [csr_matrix((0, 3)), csr_matrix((0, 2))]),
        ("zero_cols", [csr_matrix((2, 0)), csr_matrix((3, 0))]),
        ("zero_blocks", [csr_matrix((2, 3)), csr_matrix((1, 2))]),
        ("mixed", [csr_matrix([[0., -2.], [3., 0.]]), b, csr_matrix([[5.], [0.], [-1.]])]),
    ]
    for name, blocks in fixed:
        yield f"block_{name}", "block", blocks, [], [], None
    rng = np.random.default_rng(20261122)
    for count in (1, 2, 5, 13, 31):
        blocks = []
        for _ in range(count):
            rows, cols = rng.integers(0, 12, 2)
            dense = rng.integers(-8, 9, (rows, cols)) / 4
            dense[rng.random((rows, cols)) < .7] = 0
            blocks.append(csr_matrix(dense))
        yield f"block_random_{count}", "block", blocks, [], [], None


def parse(text):
    reader = csv.DictReader(io.StringIO(text))
    if reader.fieldnames != ["type", "index", "value"]:
        raise ValueError("Unexpected CSV header")
    result = {k: [] for k in ("rows", "cols", "nnz", "row_ptr", "col_indices", "values")}
    for row in reader:
        key = row["type"]
        if key not in result or int(row["index"]) != len(result[key]):
            raise ValueError("Unexpected field or index")
        result[key].append(float(row["value"]) if key == "values" else int(row["value"]))
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", required=True, type=Path)
    parser.add_argument("--output-dir", type=Path, default=Path("out/validation/standard_matrices"))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    summary = args.output_dir/"summary.csv"
    summary.unlink(missing_ok=True)
    exe = args.exe.resolve(strict=True)
    print(f"Python {sys.version.split()[0]}; NumPy {np.__version__}; SciPy {scipy.__version__}")
    results = []
    for name, kind, d, lo, up, min_diagonal in (*cases(), *block_cases()):
        n = len(d)
        vectors = [] if kind in ("nonsymmetric","ill_conditioned","block") else ([d] if kind == "diagonal" else [d, lo, up])
        text = f"{kind} {n}\n" + (f"{min_diagonal:.17g}\n" if min_diagonal is not None else "") + "".join(" ".join(f"{v:.17g}" for v in vec)+"\n" for vec in vectors)
        if kind == "block":
            for block in d:
                text += f"{block.shape[0]} {block.shape[1]} {block.nnz}\n"
                for array in (block.indptr, block.indices, block.data):
                    text += " ".join(format(v, ".17g") for v in array) + "\n"
        (args.output_dir/f"{name}_input.txt").write_text(text, encoding="utf-8")
        run = subprocess.run([str(exe)], input=text, text=True, encoding="utf-8",
                             capture_output=True, check=True, timeout=30)
        (args.output_dir/f"{name}_cpp.csv").write_text(run.stdout, encoding="utf-8")
        actual = parse(run.stdout)
        if kind == "block":
            reference = block_diag(d, format="csr") if d else csr_matrix((0, 0))
        elif n == 0:
            reference = csr_matrix((0, 0))
        elif kind in ("diagonal","ill_conditioned") or n == 1:
            reference = diags([d], [0], shape=(n, n), format="csr", dtype=np.float64)
        else:
            reference = diags([lo, d, up], [-1, 0, 1], shape=(n, n), format="csr", dtype=np.float64)
        reference.eliminate_zeros()
        reference.sort_indices()
        expected = {"rows": [reference.shape[0]], "cols": [reference.shape[1]], "nnz": [reference.nnz],
                    "row_ptr": reference.indptr.tolist(), "col_indices": reference.indices.tolist(),
                    "values": reference.data.tolist()}
        with (args.output_dir/f"{name}_scipy.csv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.writer(stream)
            writer.writerow(["type", "index", "value"])
            for key, values in expected.items():
                writer.writerows((key, i, v) for i, v in enumerate(values))
        for key, values in expected.items():
            if len(actual[key]) != len(values):
                raise ValueError(f"{name}: {key} length mismatch")
            if key == "values":
                np.testing.assert_allclose(actual[key], values, rtol=1e-12 if kind=="ill_conditioned" else 0, atol=0, equal_nan=False,
                                           err_msg=f"{name}: values")
            elif actual[key] != values:
                raise ValueError(f"{name}: {key} structure mismatch")
        if kind == "block":
            cpp = csr_matrix((actual["values"], actual["col_indices"], actual["row_ptr"]),
                             shape=reference.shape)
            x = np.arange(reference.shape[1], dtype=float) / 8
            np.testing.assert_allclose(cpp @ x, reference @ x, rtol=0, atol=0)
        # Small SPD examples only: check the actual C++ matrix against known eigenvalues.
        if "_spd_" in name:
            cpp = csr_matrix((actual["values"], actual["col_indices"], actual["row_ptr"]), shape=(n, n))
            eigenvalues = np.linalg.eigvalsh(cpp.toarray())
            known = 2-2*np.cos(np.arange(1, n+1)*np.pi/(n+1))
            np.testing.assert_allclose(eigenvalues, known, rtol=1e-12, atol=1e-12)
            if not np.all(eigenvalues > 0):
                raise ValueError(f"{name}: SPD example not positive definite")
        if kind == "nonsymmetric":
            cpp = csr_matrix((actual["values"], actual["col_indices"], actual["row_ptr"]), shape=(n, n))
            if n >= 2 and (cpp - cpp.T).nnz == 0:
                raise ValueError(f"{name}: expected a nonsymmetric matrix")
            if n:
                diagonal = np.abs(cpp.diagonal())
                off_diagonal_sum = np.asarray(abs(cpp).sum(axis=1)).ravel() - diagonal
                if not np.all(diagonal > off_diagonal_sum):
                    raise ValueError(f"{name}: expected strict diagonal dominance")
                rhs = np.ones(n)
                solution = spsolve(cpp, rhs)
                if not np.all(np.isfinite(solution)):
                    raise ValueError(f"{name}: reference solve failed")
                np.testing.assert_allclose(cpp @ solution, rhs, rtol=1e-12, atol=1e-12)
        expected_condition=observed_condition=""
        if kind=="ill_conditioned" and n:
            diagonal=np.asarray(actual["values"])
            if not np.all(np.isfinite(diagonal)) or not np.all(diagonal>0):
                raise ValueError(f"{name}: expected positive finite diagonal")
            if diagonal[0]!=1 or (n>1 and diagonal[-1]!=min_diagonal):
                raise ValueError(f"{name}: endpoint mismatch")
            expected_condition=1/min_diagonal if n>1 else 1.0
            observed_condition=float(diagonal.max()/diagonal.min())
            np.testing.assert_allclose(observed_condition,expected_condition,rtol=1e-12,atol=0)
            if n<=17:
                cpp=csr_matrix((actual["values"],actual["col_indices"],actual["row_ptr"]),shape=(n,n))
                np.testing.assert_allclose(np.linalg.cond(cpp.toarray()),expected_condition,rtol=1e-12,atol=0)
        results.append((name, kind, *reference.shape, reference.nnz, expected_condition, observed_condition, "PASS"))
        print(f"{name}: PASS")
    with summary.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.writer(stream)
        writer.writerow(["case", "kind", "rows", "cols", "nnz", "expected_condition_2", "observed_condition_2", "status"])
        writer.writerows(results)
    (args.output_dir/"environment.txt").write_text(
        f"Python {sys.version}\nNumPy {np.__version__}\nSciPy {scipy.__version__}\nExecutable {exe}\n", encoding="utf-8")
    print(f"Standard matrices SciPy validation: PASS ({len(results)} cases)")


if __name__ == "__main__":
    main()
