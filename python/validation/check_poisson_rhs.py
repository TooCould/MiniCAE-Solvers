"""Validate C++ Poisson RHS, nonzero Dirichlet data and second-order convergence."""
import argparse
import csv
import io
from pathlib import Path
import subprocess
import sys

import numpy as np
import scipy
from scipy.sparse import csr_matrix, diags, eye, kron
from scipy.sparse.linalg import spsolve
from check_standard_matrices import parse


def reference(nx, ny, kind):
    n = nx*ny
    if not n:
        return csr_matrix((0,0)), np.zeros(0), np.zeros(0)
    cx, cy = float(nx+1)**2, float(ny+1)**2
    tx = diags([np.full(nx-1,-cx),np.full(nx,2*cx),np.full(nx-1,-cx)],
               [-1,0,1],shape=(nx,nx),format="csr",dtype=np.float64)
    ty = diags([np.full(ny-1,-cy),np.full(ny,2*cy),np.full(ny-1,-cy)],
               [-1,0,1],shape=(ny,ny),format="csr",dtype=np.float64)
    a = kron(eye(ny),tx,format="csr") + kron(ty,eye(nx),format="csr")
    a.sort_indices()
    x, y = np.meshgrid(np.arange(1,nx+1)/(nx+1),np.arange(1,ny+1)/(ny+1))
    if kind == "sine":
        exact = np.sin(np.pi*x)*np.sin(np.pi*y)
        b = 2*np.pi**2*exact
    else:
        boundary = (lambda x,y:x+y) if kind == "linear" else (lambda x,y:x*x+y*y)
        exact = boundary(x,y)
        b = np.full((ny,nx),0.0 if kind == "linear" else -4.0)
        # Array boundary slices remain independent when nx or ny equals one.
        b[:,0] += cx*boundary(0,y[:,0])
        b[:,-1] += cx*boundary(1,y[:,-1])
        b[0,:] += cy*boundary(x[0,:],0)
        b[-1,:] += cy*boundary(x[-1,:],1)
    return a,b.ravel(),exact.ravel()


def read_cpp(text):
    reader = csv.DictReader(io.StringIO(text))
    if reader.fieldnames != ["type","index","value"]:
        raise ValueError("Unexpected CSV header")
    rhs = []
    matrix = io.StringIO()
    writer = csv.DictWriter(matrix,fieldnames=reader.fieldnames)
    writer.writeheader()
    for row in reader:
        if row["type"] == "rhs":
            if int(row["index"]) != len(rhs):
                raise ValueError("Nonsequential RHS index")
            rhs.append(float(row["value"]))
        else:
            writer.writerow(row)
    return parse(matrix.getvalue()),np.asarray(rhs)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe",required=True,type=Path)
    parser.add_argument("--output-dir",type=Path,default=Path("out/validation/poisson_rhs"))
    args=parser.parse_args()
    args.output_dir.mkdir(parents=True,exist_ok=True)
    report=args.output_dir/"summary.csv"
    convergence=args.output_dir/"convergence.csv"
    report.unlink(missing_ok=True)
    convergence.unlink(missing_ok=True)
    exe=args.exe.resolve(strict=True)
    print(f"Python {sys.version.split()[0]}; NumPy {np.__version__}; SciPy {scipy.__version__}")
    shapes=[(0,0),(0,3),(3,0),(1,1),(1,5),(6,1),(2,3),(3,2),(7,9),(16,11)]
    cases=[(nx,ny,kind) for kind in ("linear","quadratic") for nx,ny in shapes]
    cases += [(n,n,"sine") for n in (7,15,31,63)]
    results,levels=[],[]
    for nx,ny,kind in cases:
        name=f"{kind}_{nx}_{ny}"
        text=f"{nx} {ny} {kind}\n"
        (args.output_dir/f"{name}_input.txt").write_text(text,encoding="utf-8")
        run=subprocess.run([str(exe)],input=text,text=True,encoding="utf-8",
                           capture_output=True,check=True,timeout=30)
        (args.output_dir/f"{name}_cpp.csv").write_text(run.stdout,encoding="utf-8")
        actual,b=read_cpp(run.stdout)
        a_ref,b_ref,exact=reference(nx,ny,kind)
        n=nx*ny
        expected={"rows":[n],"cols":[n],"nnz":[a_ref.nnz],"row_ptr":a_ref.indptr.tolist(),
                  "col_indices":a_ref.indices.tolist()}
        for key,value in expected.items():
            if actual[key]!=value:
                raise ValueError(f"{name}: {key} mismatch")
        if len(actual["values"])!=a_ref.nnz or len(b)!=n:
            raise ValueError(f"{name}: data length mismatch")
        np.testing.assert_allclose(actual["values"],a_ref.data,rtol=1e-12,atol=1e-12,equal_nan=False)
        np.testing.assert_allclose(b,b_ref,rtol=1e-12,atol=1e-12,equal_nan=False)
        a=csr_matrix((actual["values"],actual["col_indices"],actual["row_ptr"]),shape=(n,n))
        # Solve the actual C++ matrix/RHS using a reference solver; no C++ solver is claimed.
        u=spsolve(a,b) if n else np.zeros(0)
        error=float(np.max(np.abs(u-exact),initial=0))
        residual=float(np.linalg.norm(b-a@u))
        relative=residual/max(1.0,float(np.linalg.norm(b)))
        exact_residual=float(np.linalg.norm(b-a@exact))
        if not np.all(np.isfinite(u)) or not np.isfinite(relative) or relative>1e-11:
            raise ValueError(f"{name}: solve/residual failure")
        if kind!="sine":
            if error>1e-11 or exact_residual/max(1.,float(np.linalg.norm(b)))>1e-11:
                raise ValueError(f"{name}: polynomial exact solution failure")
        else:
            levels.append((nx,1/(nx+1),error,relative))
        np.savetxt(args.output_dir/f"{name}_solution.csv",
                   np.column_stack((b,b_ref,u,exact)),delimiter=",",
                   header="cpp_rhs,scipy_rhs,scipy_solution,exact_solution",comments="")
        # Preserve independent matrix data alongside the RHS and solution evidence.
        with (args.output_dir/f"{name}_scipy.csv").open("w",newline="",encoding="utf-8") as stream:
            writer=csv.writer(stream)
            writer.writerow(["type","index","value"])
            for key,value in {**expected,"values":a_ref.data.tolist(),"rhs":b_ref.tolist()}.items():
                writer.writerows((key,i,v) for i,v in enumerate(value))
        results.append((name,nx,ny,error,residual,relative,exact_residual,"PASS"))
        print(f"{name}: PASS; max_error={error:.6g}; relative_residual={relative:.3g}")
    orders=[]
    for i,(n,h,error,residual) in enumerate(levels):
        order=float(np.log(levels[i-1][2]/error)/np.log(levels[i-1][1]/h)) if i else None
        if order is not None and not (1.8<order<2.2):
            raise ValueError(f"n={n}: expected second-order convergence, got {order}")
        orders.append((n,h,error,"" if order is None else order,residual))
    with convergence.open("w",newline="",encoding="utf-8") as stream:
        writer=csv.writer(stream)
        writer.writerow(["n","h","max_error","observed_order","relative_residual"])
        writer.writerows(orders)
    with report.open("w",newline="",encoding="utf-8") as stream:
        writer=csv.writer(stream)
        writer.writerow(["case","nx","ny","max_error","residual_l2","relative_residual",
                         "exact_solution_residual_l2","status"])
        writer.writerows(results)
    (args.output_dir/"environment.txt").write_text(
        f"Python {sys.version}\nNumPy {np.__version__}\nSciPy {scipy.__version__}\nExecutable {exe}\n",encoding="utf-8")
    print(f"Poisson RHS SciPy validation: PASS ({len(results)} cases)")
    print("Observed orders: "+", ".join(f"{row[3]:.4f}" for row in orders[1:]))


if __name__=="__main__":
    main()
