# MiniCAE-Solvers

使用 C++17 与 CMake 构建的小型数值代数学习项目。

## 当前进度

Phase 0：Windows 构建、运行、断点调试、CTest 和 Python 参考环境验证已通过；macOS Debug / Release 构建、运行、断点调试、CTest 和 Python 参考环境也已验证。

Phase 1：Vector、DenseMatrix、COO、CSR、SpMV 及基础矩阵操作已实现。Windows / macOS Debug / Release 各 67 项 CTest 通过；独立对照分别为 Vector 11 组、DenseMatrix 12 + 14 组、COO 14 组、CSR 26 组，均通过。Windows Release 既有模块独立对照及新增 CSR 验证也已通过，Phase 1 已验收。详见 `docs/MiniCAE-Solvers-Framework.md`。

Phase 2：macOS 已验收，标准矩阵、块对角拼接、Poisson 模板装配及非零边界 RHS 已实现。Debug / Release 各 76 项 CTest 通过；标准矩阵、Poisson 矩阵与 RHS 独立对照分别为 51、15、24 组，正弦解参考求解观察到二阶收敛。解评估模块各 28 组 NumPy 对照通过。Windows 本轮验证暂缓。

Phase 3：Jacobi / Gauss-Seidel / CG / GMRES(m) 已在 macOS 验收。Debug / Release 全工程各 82 项 CTest 通过。独立数值对照覆盖 Jacobi 和 GS 各 21 组、CG 26 组、Arnoldi 13 组、GMRES 18 组。Windows 验证暂缓。

Phase 4：已开始 Jacobi 预条件器。已提供统一的 setup / apply 接口约定和对角提取，apply 的逐元素缩放待实现。

## Visual Studio 文件夹开发

1. 使用“文件 → 打开 → 文件夹”打开项目根目录。
2. 等待 CMake 读取 `CMakePresets.json`，选择 `windows-debug`（显示名称为 `Windows x64 Debug`）。
3. 使用“生成 → 全部生成”编译，不需要启动 Build Insights 性能采集。
4. 在顶部“选择启动项”中选择 `minicae_demo.exe`。
5. 按 `Ctrl+F5` 运行；在 `src/main.cpp` 输出语句处设置断点后，按 `F5` 调试。
6. 打开“测试 → 测试资源管理器”，运行 `minicae_startup`。

程序正常运行时输出当前平台与构建模式，例如：

```text
MiniCAE-Solvers (Windows Debug): C++17 startup OK
```

切换并重新编译后，会自动显示 `Windows Release`、`macOS Debug` 或 `macOS Release`。
信息由 CMake 在编译时传入，反映当前运行的可执行文件所用的构建配置。

## 命令行构建与测试

需安装 CMake 3.21 或更新版本，以及支持 C++17 的编译器。配置、编译、测试命令均在项目根目录执行。

### Windows

在 Visual Studio 的 x64 Native Tools 命令提示符（CMD）中执行。命令行还需可找到 CMake、CTest 和 Ninja；VS 的 C++ CMake 工具包含这些程序，VS 界面会负责设置构建环境。

```bat
set VSLANG=1033
cmake --preset windows-debug --fresh
cmake --build --preset windows-debug
ctest --preset windows-debug
```

Windows Debug 使用上述方式重新配置；验证单个模块时，在构建命令后添加 `--target 目标名`。Release 将 `windows-debug` 替换为 `windows-release`。

### macOS

安装 Xcode Command Line Tools 和 CMake 后执行。预设使用系统 Apple Clang 和 Make，默认构建本机架构，适用于 Apple Silicon 或 Intel Mac。

```sh
cmake --preset macos-debug
cmake --build --preset macos-debug
ctest --preset macos-debug
```

需要 Release 时，将三条命令中的 `macos-debug` 均替换为 `macos-release`。

### 配置文件与构建目录

`CMakeLists.txt` 定义程序和测试；`CMakePresets.json` 保存共享的构建配置，应纳入版本管理。
机器专属配置可放入已被忽略的 `CMakeUserPresets.json`，不要将本机绝对工具路径写入共享预设。

如果 VS 仍只显示旧的 `x64-Debug` 配置，先关闭并重新打开项目文件夹；若仍未切换，在“工具 → 选项”中搜索 `CMake`，启用使用 `CMakePresets.json` 的选项，再重新打开文件夹。

## Python 独立验证环境

使用 Python 3.13.15。两台机器共用 `python/requirements.txt`，分别建立自己的 `.venv`，不复制或提交虚拟环境目录。以下命令均在项目根目录执行，直接调用环境中的 Python，无需激活环境。

### Windows CMD（命令提示符）

```bat
python -m venv .venv
.venv\Scripts\python.exe -m pip install --upgrade pip
.venv\Scripts\python.exe -m pip install -r python\requirements.txt
.venv\Scripts\python.exe python\validation\check_environment.py
```

### macOS 终端

先运行 `python --version`，确认该命令指向 Python 3.13.15，再执行：

```sh
python -m venv .venv
./.venv/bin/python -m pip install --upgrade pip
./.venv/bin/python -m pip install -r python/requirements.txt
./.venv/bin/python python/validation/check_environment.py
```

若已创建 `.venv`，跳过创建命令。脚本检查稠密与 CSR 矩阵向量乘法、已知解线性系统的求解结果和真实残差。成功时输出 `Python reference environment: PASS`；检查失败时返回非零退出码。
当前脚本只验证 Python 参考工具链，后续各 C++ 数值模块还需单独对照验证。

## Vector 与 NumPy 独立对照

`export_vector` 是独立的验证辅助程序，调用项目中实际实现的 Vector，读取标准输入并将计算结果以 CSV 输出。Python 脚本生成相同输入，运行该程序，再与 NumPy 的参考运算比较，不需要更换 VS 启动项。

覆盖 11 组输入：空向量、手算示例、单位向量、零系数、极大与极小数值，以及固定随机种子的不同长度向量。对照加减、左右数乘、取反、AXPY、内积和 L2 范数。范数参考采用 NumPy 的 `hypot.reduce`，避免直接平方导致中间溢出或下溢。

### Windows CMD

在 VS 的 x64 Native Tools 命令提示符中、项目根目录下执行：

```bat
set VSLANG=1033
cmake --preset windows-debug --fresh
cmake --build --preset windows-debug --target export_vector
.venv\Scripts\python.exe python\validation\check_vector.py --exe out\build\windows-debug\export_vector.exe --output-dir out\validation\vector\windows-debug
```

验证 Release 时，将上述命令中所有 `windows-debug` 替换为 `windows-release`。

### macOS 终端

```sh
cmake --build --preset macos-debug --target export_vector
./.venv/bin/python python/validation/check_vector.py --exe out/build/macos-debug/export_vector --output-dir out/validation/vector/macos-debug
```

macOS 首次构建前先执行 `cmake --preset macos-debug`。验证 Release 时，将上述命令中所有 `macos-debug` 替换为 `macos-release`。

成功时显示 `Vector NumPy validation: PASS (11 cases)`。输入、C++ 结果、NumPy 结果与成功汇总 `summary.csv` 保存在指定的输出目录；失败时脚本返回非零退出码，且不保留上一次的成功汇总。

当前对照程序的 Windows Debug / Release 构建与手算样例输出已验证；Windows Debug 的 11 组 NumPy 独立对照已通过，结果保存于 `out/validation/vector/windows-debug/`。macOS Debug / Release 的 11 组对照均已通过；Windows Release 对照已通过。NaN、无穷值及异常行为仍由 C++ CTest 覆盖，本脚本对照有限输入下的数值结果。

## DenseMatrix 转置与矩阵向量乘法的 NumPy 对照

`export_dense_matrix` 调用项目的 `transpose(A)` 与 `A * x`，输出实际计算结果；Python 独立用 `A.T` 和 `A @ x` 对照。12 组输入覆盖空矩阵、零行、零列、宽矩阵、长矩阵、单位矩阵、零矩阵、单行、单列和固定随机种子的不同形状矩阵。C++ 测试另外检查输入保持不变及尺寸不匹配异常。

### Windows CMD

```bat
set VSLANG=1033
cmake --preset windows-debug --fresh
cmake --build --preset windows-debug --target export_dense_matrix
.venv\Scripts\python.exe python\validation\check_dense_matrix.py --exe out\build\windows-debug\export_dense_matrix.exe --output-dir out\validation\dense_matrix\windows-debug
```

也可以在 VS 中“生成 → 全部生成”，然后只执行 Python 命令。Release 对照将所有 `windows-debug` 替换为 `windows-release`。

### macOS 终端

```sh
cmake --build --preset macos-debug --target export_dense_matrix
./.venv/bin/python python/validation/check_dense_matrix.py --exe out/build/macos-debug/export_dense_matrix --output-dir out/validation/dense_matrix/macos-debug
```

首次配置先执行 `cmake --preset macos-debug`。成功时显示 `DenseMatrix NumPy validation: PASS (12 cases)`，输入、C++ 结果、NumPy 结果及成功汇总保存在指定输出目录。Windows Debug 的 12 组 NumPy 对照已通过，结果位于 `out/validation/dense_matrix/windows-debug/`。macOS Debug / Release 的 12 组对照均已通过；Windows Release 对照已通过。

### 矩阵乘矩阵

同一脚本使用 `--matmul` 验证 `A * B`，NumPy 参考为 `A @ B`。14 组输入覆盖手算非方阵、左右单位矩阵、零矩阵、行乘列、列乘行、零行、零列、零内维及固定种子的随机矩阵。此前的转置与矩阵向量乘法模式保持不变。

Windows CMD：

```bat
set VSLANG=1033
cmake --preset windows-debug --fresh
cmake --build --preset windows-debug --target export_dense_matrix
.venv\Scripts\python.exe python\validation\check_dense_matrix.py --matmul --exe out\build\windows-debug\export_dense_matrix.exe --output-dir out\validation\dense_matrix\windows-debug
```

macOS 终端：

```sh
cmake --build --preset macos-debug --target export_dense_matrix
./.venv/bin/python python/validation/check_dense_matrix.py --matmul --exe out/build/macos-debug/export_dense_matrix --output-dir out/validation/dense_matrix/macos-debug
```

成功时显示 `DenseMatrix matmul NumPy validation: PASS (14 cases)`。矩阵乘矩阵的记录使用 `matmul_` 文件名前缀，成功汇总为 `summary_matmul.csv`，与此前的 12 组结果分别保存。Windows Debug / Release 的 C++ 测试与手算导出已通过；Windows Debug 的 14 组 NumPy 对照已验收，结果保存于 `out/validation/dense_matrix/windows-debug/summary_matmul.csv`。macOS Debug / Release 的 14 组对照均已通过；Windows Release 对照已通过。

## CoordinateMatrix 与 SciPy COO 独立对照

`export_coordinate_matrix` 从标准输入读取矩阵尺寸、原始条目数及逐行的 `row col value`，调用项目的 `insert()` 和 `canonicalize()`，然后以 CSV 输出实际结果。CSV 使用 `type,row,col,value` 四列：第一条 `shape` 记录矩阵行数、列数与整理后的 nnz；其余 `entry` 记录行号、列号和值。行列号使用整数读写，数值保留足够的 double 往返精度。

Python 脚本从同一份原始输入独立构造 SciPy `coo_matrix`，执行 `sum_duplicates()`、`eliminate_zeros()`，按行列排序参考结果，再逐项检查尺寸、nnz、坐标和值。对 C++ 输出不额外排序，确保能发现其顺序错误。全程使用稀疏三元组，不将大尺寸稀疏矩阵转换成稠密矩阵。

### Windows CMD

```bat
set VSLANG=1033
cmake --preset windows-debug --fresh
cmake --build --preset windows-debug --target export_coordinate_matrix
.venv\Scripts\python.exe python\validation\check_coordinate_matrix.py --exe out\build\windows-debug\export_coordinate_matrix.exe --output-dir out\validation\coordinate_matrix\windows-debug
```

也可以在 VS 中“生成 → 全部生成”，然后只执行 Python 命令。Release 对照将所有 `windows-debug` 替换为 `windows-release`。

### macOS 终端

```sh
cmake --build --preset macos-debug --target export_coordinate_matrix
./.venv/bin/python python/validation/check_coordinate_matrix.py --exe out/build/macos-debug/export_coordinate_matrix --output-dir out/validation/coordinate_matrix/macos-debug
```

14 组输入覆盖空形状、无序条目、多个重复项、完全抵消、中间和为零、显式零值、空行、超过 `2^53` 的大坐标及固定种子随机输入。重复项使用整数或可精确表示的小数，避免将不同浮点求和顺序混为坐标整理错误。

成功时显示 `CoordinateMatrix SciPy validation: PASS (14 cases)`。输出目录保存每组原始输入、`*_cpp.csv`、`*_scipy.csv` 和成功汇总 `summary.csv`。失败时脚本返回非零退出码并移除旧成功汇总。Windows Debug / Release 导出程序已编译并通过手算和大坐标 CSV 检查；Windows Debug 的 14 组 SciPy 对照已验收，结果位于 `out/validation/coordinate_matrix/windows-debug/`；macOS Debug / Release 的 14 组对照均已通过；Windows Release 对照已通过。

## CSR 转换与基础操作的 SciPy 独立对照

`export_compressed_sparse_row` 调用实际 C++ 实现，与 SciPy 对照 CSR 结构、SpMV、主对角线、无穷范数和对称性。26 组输入覆盖空形状、重复项、抵消、容差边界和固定种子随机矩阵。

### Windows CMD

```bat
set VSLANG=1033
cmake --preset windows-debug --fresh
cmake --build --preset windows-debug --target export_compressed_sparse_row
.venv\Scripts\python.exe python\validation\check_compressed_sparse_row.py --exe out\build\windows-debug\export_compressed_sparse_row.exe --output-dir out\validation\compressed_sparse_row\windows-debug
```

### macOS 终端

```sh
cmake --build --preset macos-debug --target export_compressed_sparse_row
./.venv/bin/python python/validation/check_compressed_sparse_row.py --exe out/build/macos-debug/export_compressed_sparse_row --output-dir out/validation/compressed_sparse_row/macos-debug
```

首次构建前先执行对应的 `cmake --preset`。Release 将命令中的 `debug` 替换为 `release`。

成功时显示 `CSR SciPy validation: PASS (26 cases)`，输入、C++ 结果、SciPy 结果和 `summary.csv` 保存在指定目录。Windows / macOS Debug / Release 各 26 组已通过。

## 标准矩阵的 NumPy / SciPy 独立对照

`export_standard_matrices` 对照对角矩阵、三对角矩阵、固定非对称算例、病态对角矩阵及块对角拼接的 CSR 结构与数值；51 组覆盖空矩阵、零值、矩形块及随机矩阵，并检查 SPD 特征值、非对称算例性质、病态算例条件数及块矩阵向量乘积。

### Windows CMD

```bat
set VSLANG=1033
cmake --preset windows-debug --fresh
cmake --build --preset windows-debug --target test_standard_matrices test_block_diagonal_matrix export_standard_matrices
ctest --preset windows-debug -L "standard_matrices|block_diagonal"
.venv\Scripts\python.exe python\validation\check_standard_matrices.py --exe out\build\windows-debug\export_standard_matrices.exe --output-dir out\validation\standard_matrices\windows-debug
```

### macOS 终端

```sh
cmake --preset macos-debug
cmake --build --preset macos-debug --target test_standard_matrices test_block_diagonal_matrix export_standard_matrices
ctest --preset macos-debug -L "standard_matrices|block_diagonal"
./.venv/bin/python python/validation/check_standard_matrices.py --exe out/build/macos-debug/export_standard_matrices --output-dir out/validation/standard_matrices/macos-debug
```

Release 将命令中的 `debug` 替换为 `release`。CTest 筛选预期 2 项通过；成功时显示 `Standard matrices SciPy validation: PASS (51 cases)`。输入、C++ 结果、SciPy 参考及 `summary.csv` 保存在指定目录；失败返回非零状态并移除旧成功汇总。

## 二维 Poisson 矩阵的 SciPy 独立对照

`export_poisson_matrix` 导出单位正方形上齐次 Dirichlet 边界的五点差分矩阵，与 SciPy Kronecker 和独立对照。15 组覆盖空网格、单行、单列、非方形及较大网格，并检查小矩阵的已知特征值。

### Windows CMD

```bat
set VSLANG=1033
cmake --preset windows-debug --fresh
cmake --build --preset windows-debug --target test_poisson_matrix export_poisson_matrix
ctest --preset windows-debug -L poisson
.venv\Scripts\python.exe python\validation\check_poisson_matrix.py --exe out\build\windows-debug\export_poisson_matrix.exe --output-dir out\validation\poisson_matrix\windows-debug
```

### macOS 终端

```sh
cmake --preset macos-debug
cmake --build --preset macos-debug --target test_poisson_matrix export_poisson_matrix
ctest --preset macos-debug -L poisson
./.venv/bin/python python/validation/check_poisson_matrix.py --exe out/build/macos-debug/export_poisson_matrix --output-dir out/validation/poisson_matrix/macos-debug
```

Release 将命令中的 `debug` 替换为 `release`。CTest 筛选预期 1 项通过；独立对照成功时显示 `Poisson matrix SciPy validation: PASS (15 cases)`。输入、C++ 结果、SciPy 参考和汇总保存在指定目录。macOS 两种配置已通过，Windows 暂缓验证。

## Poisson 右端项与网格收敛验证

`export_poisson_rhs` 导出实际 C++ 矩阵与 RHS，Python 独立检查源项及非零边界贡献，并用 SciPy 求解。24 组覆盖线性解、二次解和正弦解；后者在 7、15、31、63 阶内部网格上检验二阶收敛。当前求解由 SciPy 完成，自主求解器待后续实现。

### Windows CMD

```bat
set VSLANG=1033
cmake --preset windows-debug --fresh
cmake --build --preset windows-debug --target test_poisson_rhs export_poisson_rhs
ctest --preset windows-debug -L rhs
.venv\Scripts\python.exe python\validation\check_poisson_rhs.py --exe out\build\windows-debug\export_poisson_rhs.exe --output-dir out\validation\poisson_rhs\windows-debug
```

### macOS 终端

```sh
cmake --preset macos-debug
cmake --build --preset macos-debug --target test_poisson_rhs export_poisson_rhs
ctest --preset macos-debug -L rhs
./.venv/bin/python python/validation/check_poisson_rhs.py --exe out/build/macos-debug/export_poisson_rhs --output-dir out/validation/poisson_rhs/macos-debug
```

Release 将命令中的 `debug` 替换为 `release`。成功时显示 `Poisson RHS SciPy validation: PASS (24 cases)`；指定目录保存输入、C++ 与 SciPy 数据、解与残差汇总及 `convergence.csv`。失败返回非零状态并清除旧成功汇总。

## 解评估指标的 NumPy 独立对照

`export_solution_metrics` 调用实际 C++ 评估函数，独立对照绝对与相对残差、后向误差及可选已知解误差。28 组覆盖空输入、非方阵、零分母、已知解与固定种子随机系统；非法输入和溢出由 CTest 验证。

### Windows CMD

```bat
set VSLANG=1033
cmake --preset windows-debug --fresh
cmake --build --preset windows-debug --target test_solution_metrics export_solution_metrics
ctest --preset windows-debug -L solution_metrics
.venv\Scripts\python.exe python\validation\check_solution_metrics.py --exe out\build\windows-debug\export_solution_metrics.exe --output-dir out\validation\solution_metrics\windows-debug
```

### macOS 终端

```sh
cmake --preset macos-debug
cmake --build --preset macos-debug --target test_solution_metrics export_solution_metrics
ctest --preset macos-debug -L solution_metrics
./.venv/bin/python python/validation/check_solution_metrics.py --exe out/build/macos-debug/export_solution_metrics --output-dir out/validation/solution_metrics/macos-debug
```

Release 将命令中的 `debug` 替换为 `release`。CTest 筛选预期 4 项通过；独立对照显示 `Solution metrics NumPy validation: PASS (28 cases)`。指定目录保留输入、C++ 与 NumPy 结果及 `summary.csv`，失败时删除旧成功汇总。当前使用 double，中间溢出明确报错，不保证极端范围下仍可计算比值。macOS 两种配置已通过，Windows 暂缓验证。


## Jacobi 的 NumPy / SciPy 独立对照

`export_jacobi` 导出实际 C++ 解、状态及指标历史。Python 用稠密 NumPy 独立迭代，逐轮检查指标，并用 SciPy 参考解和独立真实残差检查收敛系统。21 组覆盖手算、零轮预算、初值收敛、容差等号、零 RHS、有限发散、随机非对称对角占优矩阵及三种 Poisson 网格。空系统、非法输入、拒绝别名和除法溢出由 C++ 测试覆盖。

### Windows CMD

```bat
set VSLANG=1033
cmake --preset windows-debug --fresh
cmake --build --preset windows-debug --target test_jacobi_validation export_jacobi
ctest --preset windows-debug -L jacobi
.venv\Scripts\python.exe python\validation\check_jacobi.py --exe out\build\windows-debug\export_jacobi.exe --output-dir out\validation\jacobi\windows-debug
```

### macOS 终端

```sh
cmake --preset macos-debug
cmake --build --preset macos-debug --target test_jacobi_validation export_jacobi
ctest --preset macos-debug -L jacobi
./.venv/bin/python python/validation/check_jacobi.py --exe out/build/macos-debug/export_jacobi --output-dir out/validation/jacobi/macos-debug
```

Release 将命令中的 `debug` 替换为 `release`。成功输出 `Jacobi NumPy/SciPy validation: PASS (21 cases)`；输出目录保存输入、C++ 输出、NumPy 指标历史和 `summary.json`，失败删除旧成功汇总。Windows 本轮验证继续暂缓。


### Gauss-Seidel 对照

复用上述导出程序与脚本，指定 `--method gauss_seidel`。Python 参考通过 SciPy 下三角求解执行每轮更新，独立对照前向 GS 的解及指标历史；同样包含 21 组输入。

Windows CMD：

```bat
set VSLANG=1033
cmake --preset windows-debug --fresh
cmake --build --preset windows-debug --target test_jacobi_validation export_jacobi
ctest --preset windows-debug -L "jacobi|gauss_seidel"
.venv\Scripts\python.exe python\validation\check_jacobi.py --method gauss_seidel --exe out\build\windows-debug\export_jacobi.exe --output-dir out\validation\gauss_seidel\windows-debug
```

macOS 终端：

```sh
cmake --preset macos-debug
cmake --build --preset macos-debug --target test_jacobi_validation export_jacobi
ctest --preset macos-debug -L "jacobi|gauss_seidel"
./.venv/bin/python python/validation/check_jacobi.py --method gauss_seidel --exe out/build/macos-debug/export_jacobi --output-dir out/validation/gauss_seidel/macos-debug
```

Release 将 `debug` 替换为 `release`。成功输出 `Gauss-Seidel NumPy/SciPy validation: PASS (21 cases)`。macOS 两种配置已通过，Windows 暂缓验证。


### CG 对照

复用 `export_jacobi`，指定 `cg` 导出实际解、状态和真实指标历史。独立稠密 NumPy CG 对照轨迹，SciPy CG 与直接解交叉检查最终解；26 组包含不同初值、不同条件数的 SPD 系统、Poisson、预算与容差边界、非正曲率。舍入敏感案例检查前期轨迹和最终解，不要求后期轨迹或迭代次数一致；所有案例均独立核对最终真实指标。非法输入、空系统、内积下溢、运算溢出和中断保留状态由 C++ 测试覆盖。

Windows CMD：

```bat
set VSLANG=1033
cmake --preset windows-debug --fresh
cmake --build --preset windows-debug --target test_cg_validation export_jacobi
ctest --preset windows-debug -L cg
.venv\Scripts\python.exe python\validation\check_cg.py --exe out\build\windows-debug\export_jacobi.exe --output-dir out\validation\cg\windows-debug
```

macOS 终端：

```sh
cmake --preset macos-debug
cmake --build --preset macos-debug --target test_cg_validation export_jacobi
ctest --preset macos-debug -L cg
./.venv/bin/python python/validation/check_cg.py --exe out/build/macos-debug/export_jacobi --output-dir out/validation/cg/macos-debug
```

Release 将 `debug` 替换为 `release`。成功输出 `CG NumPy/SciPy validation: PASS (26 cases)`；输出目录保存输入、C++ 输出、NumPy 历史和成功汇总。macOS 两种配置已通过，Windows 暂缓验证。


### Arnoldi 单步对照

13 组覆盖零矩阵、恒等矩阵、完整基、微小余量及随机非对称矩阵/不同基数量。NumPy 用稠密投影独立检查 Hessenberg 列、重构关系和新基正交性；C++ 测试覆盖多步精确算例、输入不变、非法输入及溢出。单遍 MGS 的有限精度正交性仍取决于问题条件，不增加重正交或近零阈值。

Windows CMD：

```bat
set VSLANG=1033
cmake --preset windows-debug --fresh
cmake --build --preset windows-debug --target test_arnoldi_validation export_arnoldi
ctest --preset windows-debug -L arnoldi
.venv\Scripts\python.exe python\validation\check_arnoldi.py --exe out\build\windows-debug\export_arnoldi.exe --output-dir out\validation\arnoldi\windows-debug
```

macOS 终端：

```sh
cmake --preset macos-debug
cmake --build --preset macos-debug --target test_arnoldi_validation export_arnoldi
ctest --preset macos-debug -L arnoldi
./.venv/bin/python python/validation/check_arnoldi.py --exe out/build/macos-debug/export_arnoldi --output-dir out/validation/arnoldi/macos-debug
```

Release 将 `debug` 替换为 `release`。成功输出 `Arnoldi NumPy validation: PASS (13 cases)`；输出目录保存输入、C++ 输出和成功汇总。macOS 两种配置已通过，Windows 暂缓验证。

### GMRES(m) 独立对照

在项目根目录运行下列命令。macOS 使用 Bash 或 Zsh。

```bash
cmake --preset macos-debug
cmake --build --preset macos-debug
ctest --preset macos-debug -L gmres --output-on-failure
./.venv/bin/python python/validation/check_gmres.py out/build/macos-debug/test_gmres_validation
```

Windows 使用 Visual Studio 开发者 PowerShell。

```powershell
cmake --preset windows-debug
cmake --build --preset windows-debug
ctest --preset windows-debug -L gmres --output-on-failure
.\.venv\Scripts\python.exe python\validation\check_gmres.py out\build\windows-debug\test_gmres_validation.exe
```

Release 将命令中的 `debug` 换成 `release`。C++ 测试覆盖提前停止、奇异系统、非法输入和重启。
Python 脚本读取同一测试程序的标准输出，在一个三阶非对称系统上组合 3 种重启长度与 6 种迭代预算。
NumPy 分周期求解最小二乘问题，SciPy 对照非零预算下的解、内迭代数和停止状态。成功时输出 `18 cases passed`。
