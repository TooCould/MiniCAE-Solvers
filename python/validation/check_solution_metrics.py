"""Compare C++ solution metrics with independent NumPy calculations."""
import argparse
import csv
import io
from pathlib import Path
import subprocess
import sys

import numpy as np


def cases():
    yield "empty", (0,0), [], [], [], None
    yield "empty_exact", (0,0), [], [], [], []
    yield "zero_rows", (0,3), [], [], [1,2,3], [1,1,1]
    yield "zero_cols", (3,0), [], [3,4,0], [], []
    hand = [(0,0,2),(0,2,-1),(1,1,3)]
    yield "hand_rectangle", (2,3), hand, [1,5], [1,2,3], None
    yield "hand_rectangle_exact", (2,3), hand, [1,5], [1,2,3], [1,1,1]
    yield "exact_solution", (2,2), [(0,0,2),(1,1,-3)], [4,-9], [2,3], [2,3]
    yield "zero_system", (2,3), [], [0,0], [0,0,0], [0,0,0]
    yield "zero_matrix_nonzero_rhs", (2,3), [], [3,4], [1,2,3], None
    yield "zero_rhs_positive_residual", (1,1), [(0,0,1)], [0], [2], None
    yield "zero_rhs_zero_residual", (1,1), [(0,0,1)], [0], [0], None
    yield "zero_exact_positive_error", (1,1), [(0,0,1)], [1], [2], [0]
    yield "zero_exact_zero_error", (1,1), [(0,0,1)], [1], [0], [0]
    yield "duplicates_cancel", (3,3), [(2,1,4),(0,2,2),(2,1,-4),(0,2,1)], [1,0,0], [0,0,1], [0,0,2]
    yield "small_finite", (1,1), [(0,0,1)], [1e-150], [2e-150], [1e-150]
    yield "large_finite", (1,1), [(0,0,1)], [1e150], [2e150], [1e150]
    rng=np.random.default_rng(20261121)
    for rows,cols in [(1,1),(1,7),(8,1),(5,9),(9,5),(17,17)]:
        entries=[(int(r),int(c),float(v)/4) for r,c,v in zip(
            rng.integers(rows,size=120),rng.integers(cols,size=120),rng.integers(-8,9,size=120))]
        b=rng.integers(-8,9,rows)/4
        x=rng.integers(-8,9,cols)/4
        exact=rng.integers(-8,9,cols)/4
        for known in (False,True):
            yield f"random_{rows}_{cols}_{'exact' if known else 'no_exact'}", (rows,cols),entries,b,x,exact if known else None


def ratio(numerator,denominator):
    if denominator==0:
        return 0.0 if numerator==0 else float("inf")
    return numerator/denominator


def reference(shape,entries,b,x,exact):
    a=np.zeros(shape,dtype=np.float64)
    # Independent dense assembly from original COO, never from exported C++ data.
    for row,col,value in entries:
        a[row,col]+=value
    residual=b-a@x
    l2=lambda vector: float(np.hypot.reduce(vector,initial=0.0))
    inf=lambda vector: float(np.max(np.abs(vector),initial=0.0))
    matrix_inf=float(np.max(np.sum(np.abs(a),axis=1),initial=0.0))
    absolute=l2(residual)
    result={"absolute_residual":absolute,"relative_residual":ratio(absolute,l2(b)),
            "backward_error":ratio(inf(residual),matrix_inf*inf(x)+inf(b)),
            "has_solution_error":int(exact is not None)}
    if exact is not None:
        error=l2(x-exact)
        result.update(absolute_error=error,relative_error=ratio(error,l2(exact)))
    return result


def read_cpp(text):
    reader=csv.DictReader(io.StringIO(text))
    if reader.fieldnames!=["metric","value"]:
        raise ValueError("Unexpected CSV header")
    result={}
    for row in reader:
        key=row["metric"]
        if key in result:
            raise ValueError("Duplicate metric")
        result[key]=int(row["value"]) if key=="has_solution_error" else float(row["value"])
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--exe",required=True,type=Path)
    parser.add_argument("--output-dir",type=Path,default=Path("out/validation/solution_metrics"))
    args=parser.parse_args()
    args.output_dir.mkdir(parents=True,exist_ok=True)
    report=args.output_dir/"summary.csv"
    report.unlink(missing_ok=True)
    exe=args.exe.resolve(strict=True)
    print(f"Python {sys.version.split()[0]}; NumPy {np.__version__}")
    results=[]
    for name,shape,entries,b,x,exact in cases():
        b,x=np.asarray(b,dtype=float),np.asarray(x,dtype=float)
        exact=None if exact is None else np.asarray(exact,dtype=float)
        text=f"{shape[0]} {shape[1]} {len(entries)} {int(exact is not None)}\n"
        text+=''.join(f"{r} {c} {v:.17g}\n" for r,c,v in entries)
        for vector in ([b,x] if exact is None else [b,x,exact]):
            text+=' '.join(f"{v:.17g}" for v in vector)+'\n'
        (args.output_dir/f"{name}_input.txt").write_text(text,encoding="utf-8")
        run=subprocess.run([str(exe)],input=text,text=True,encoding="utf-8",capture_output=True,check=True,timeout=10)
        (args.output_dir/f"{name}_cpp.csv").write_text(run.stdout,encoding="utf-8")
        actual=read_cpp(run.stdout)
        expected=reference(shape,entries,b,x,exact)
        with (args.output_dir/f"{name}_numpy.csv").open("w",newline="",encoding="utf-8") as stream:
            writer=csv.writer(stream);writer.writerow(["metric","value"]);writer.writerows(expected.items())
        if actual.keys()!=expected.keys():
            raise ValueError(f"{name}: missing or unexpected optional metrics")
        for key,value in expected.items():
            observed=actual[key]
            if key=="has_solution_error":
                if observed!=value: raise ValueError(f"{name}: exact-solution presence mismatch")
            elif np.isnan(observed):
                raise ValueError(f"{name}: {key} unexpectedly NaN")
            elif np.isinf(value):
                if observed!=value: raise ValueError(f"{name}: {key} infinity mismatch")
            else:
                # No absolute tolerance: small nonzero errors must not pass as zero.
                np.testing.assert_allclose(observed,value,rtol=1e-12,atol=0,equal_nan=False,
                                           err_msg=f"{name}: {key}")
        results.append((name,shape[0],shape[1],int(exact is not None),"PASS"))
        print(f"{name}: PASS")
    with report.open("w",newline="",encoding="utf-8") as stream:
        writer=csv.writer(stream);writer.writerow(["case","rows","cols","has_exact","status"]);writer.writerows(results)
    (args.output_dir/"environment.txt").write_text(
        f"Python {sys.version}\nNumPy {np.__version__}\nExecutable {exe}\n",encoding="utf-8")
    print(f"Solution metrics NumPy validation: PASS ({len(results)} cases)")


if __name__=="__main__":
    main()
