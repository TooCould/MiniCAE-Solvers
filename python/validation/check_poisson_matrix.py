"""Validate C++ unit-square Dirichlet Poisson matrices using SciPy Kronecker sums."""
import argparse
import csv
from pathlib import Path
import subprocess
import sys

import numpy as np
import scipy
from scipy.sparse import csr_matrix, diags, eye, kron
from check_standard_matrices import parse


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe", required=True, type=Path)
    parser.add_argument("--output-dir", type=Path, default=Path("out/validation/poisson_matrix"))
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    report = args.output_dir/"summary.csv"
    report.unlink(missing_ok=True)
    exe = args.exe.resolve(strict=True)
    print(f"Python {sys.version.split()[0]}; NumPy {np.__version__}; SciPy {scipy.__version__}")
    shapes = [(0,0),(0,4),(4,0),(1,1),(1,7),(8,1),(2,2),(2,3),(3,2),
              (4,7),(7,4),(8,8),(17,11),(32,25),(100,80)]
    results = []
    for nx, ny in shapes:
        name = f"grid_{nx}_{ny}"
        text = f"{nx} {ny}\n"
        (args.output_dir/f"{name}_input.txt").write_text(text, encoding="utf-8")
        run = subprocess.run([str(exe)], input=text, text=True, encoding="utf-8",
                             capture_output=True, check=True, timeout=30)
        (args.output_dir/f"{name}_cpp.csv").write_text(run.stdout, encoding="utf-8")
        actual = parse(run.stdout)
        n = nx*ny
        if not n:
            reference = csr_matrix((0,0))
        else:
            cx, cy = float(nx+1)**2, float(ny+1)**2
            tx = diags([np.full(nx-1,-cx),np.full(nx,2*cx),np.full(nx-1,-cx)],
                       [-1,0,1], shape=(nx,nx), format="csr", dtype=np.float64)
            ty = diags([np.full(ny-1,-cy),np.full(ny,2*cy),np.full(ny-1,-cy)],
                       [-1,0,1], shape=(ny,ny), format="csr", dtype=np.float64)
            reference = (kron(eye(ny),tx,format="csr") + kron(ty,eye(nx),format="csr"))
        reference.eliminate_zeros()
        reference.sort_indices()
        expected = {"rows":[n],"cols":[n],"nnz":[reference.nnz],
                    "row_ptr":reference.indptr.tolist(),"col_indices":reference.indices.tolist(),
                    "values":reference.data.tolist()}
        with (args.output_dir/f"{name}_scipy.csv").open("w",newline="",encoding="utf-8") as stream:
            writer=csv.writer(stream)
            writer.writerow(["type","index","value"])
            for key, values in expected.items():
                writer.writerows((key,i,v) for i,v in enumerate(values))
        for key, values in expected.items():
            if len(actual[key])!=len(values):
                raise ValueError(f"{name}: {key} length mismatch")
            if key=="values":
                np.testing.assert_allclose(actual[key],values,rtol=1e-12,atol=1e-12,equal_nan=False)
            elif actual[key]!=values:
                raise ValueError(f"{name}: {key} structure mismatch")
        if 0<n<=64:
            a=csr_matrix((actual["values"],actual["col_indices"],actual["row_ptr"]),shape=(n,n))
            spectrum=np.linalg.eigvalsh(a.toarray())
            known=np.sort((2*cx*(1-np.cos(np.arange(1,nx+1)*np.pi/(nx+1)))[None,:]
                           +2*cy*(1-np.cos(np.arange(1,ny+1)*np.pi/(ny+1)))[:,None]).ravel())
            np.testing.assert_allclose(spectrum,known,rtol=1e-12,atol=1e-12)
            if not np.all(spectrum>0):
                raise ValueError(f"{name}: not positive definite")
        results.append((name,nx,ny,n,reference.nnz,"PASS"))
        print(f"{name}: PASS")
    with report.open("w",newline="",encoding="utf-8") as stream:
        writer=csv.writer(stream)
        writer.writerow(["case","nx","ny","n","nnz","status"])
        writer.writerows(results)
    (args.output_dir/"environment.txt").write_text(
        f"Python {sys.version}\nNumPy {np.__version__}\nSciPy {scipy.__version__}\nExecutable {exe}\n",encoding="utf-8")
    print(f"Poisson matrix SciPy validation: PASS ({len(results)} cases)")


if __name__=="__main__":
    main()
