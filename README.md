# SCE-UA · C++

[简体中文](#简体中文) · [English](#english)

## 简体中文

这是卢家波在 CSDN 系列文章中介绍的独立 C++ 实现。SCE-UA（Shuffled Complex Evolution–University of Arizona）用于带上下界的连续变量目标函数最小化，常见用途包括水文模型参数率定。程序先对样本排序并划分复形，再独立演化各复形，随后将所有点合并、排序并重新划分。复形内部按排名加权抽取子复形，通过反射、收缩和随机抽样更新其中的最差点。

### 构建与运行

需要 CMake 3.16 或更新版本，以及支持 C++14 的编译器。源码仅使用 C++ 标准库。下列命令从仓库根目录执行。Windows 示例使用 Visual Studio 2022 的 C++ 工具链、CMake 3.21 或更新版本及 PowerShell。

```powershell
cmake -S . -B build -G "Visual Studio 17 2022"
cmake --build build --config Release
Push-Location examples/rosenbrock-2d
try {
    & ../../build/Release/sce-ua.exe
} finally {
    Pop-Location
}
```

Linux 和 macOS 可使用单配置生成器，例如 Unix Makefiles。

```sh
cmake -S . -B build -G "Unix Makefiles" -DCMAKE_BUILD_TYPE=Release
cmake --build build
(cd examples/rosenbrock-2d && ../../build/sce-ua)
```

程序从当前工作目录读取 `scein.txt`，并在同一目录生成 UTF-8 编码的 `sceout.txt`。二维案例的理论最小值是 0，对应 `(1, 1)`。SCE-UA 使用随机抽样，每次运行的结果可能不同。六维案例、手动控制参数顺序和自定义目标函数的步骤见[案例说明](examples/README.md#简体中文)。

### 博客与参考文献

- [〖算法〗02 SCE-UA 简介及源代码](https://blog.csdn.net/weixin_43012724/article/details/121401083)
- [〖算法〗03 SCE-UA 算法 C++ 实现](https://blog.csdn.net/weixin_43012724/article/details/121862991)
- Duan、Sorooshian 和 Gupta（1992），概念性降雨径流模型的全局优化。[Water Resources Research](https://doi.org/10.1029/91WR02985)
- Duan、Gupta 和 Sorooshian（1993），SCE 算法原理与测试。[Journal of Optimization Theory and Applications](https://doi.org/10.1007/BF00939380)
- Duan、Sorooshian 和 Gupta（1994），水文模型率定与控制参数选择。[Journal of Hydrology](https://doi.org/10.1016/0022-1694%2894%2990057-4)

这份 C++ 实现参考了段青云的原始 Fortran 程序、L. Shawn Matott 的 Ostrich C++ 实现、S. Van Hoey 的 Python 实现以及 Mostapha Kalami Heris 的 MATLAB 实现。新安江模型参数率定的应用见 [XAJ-SCEUA](https://github.com/lujiabo98/XAJ-SCEUA)。

如需引用本实现，可注明卢家波（2021），《SCE-UA 算法 C++ 实现》。代码按 MIT 许可发布，需保留版权和许可声明。[MIT 许可正文](LICENSE)

## English

This is Jiabo Lu's standalone C++ implementation from the linked CSDN series. SCE-UA (Shuffled Complex Evolution–University of Arizona) minimizes a continuous objective over bounded variables. One application is hydrological model calibration. The algorithm ranks the population and partitions it into complexes, evolves each complex independently, then combines, re-ranks, and repartitions the points. Within a complex, it draws a rank-weighted subcomplex and updates the worst point by reflection, contraction, or random sampling.

### Build and run

Use CMake 3.16 or later and a C++14 compiler. The program uses the C++ standard library. Run the following commands from the repository root. The Windows example uses the Visual Studio 2022 C++ toolchain, CMake 3.21 or later, and PowerShell.

```powershell
cmake -S . -B build -G "Visual Studio 17 2022"
cmake --build build --config Release
Push-Location examples/rosenbrock-2d
try {
    & ../../build/Release/sce-ua.exe
} finally {
    Pop-Location
}
```

On Linux or macOS, use a single-configuration generator such as Unix Makefiles.

```sh
cmake -S . -B build -G "Unix Makefiles" -DCMAKE_BUILD_TYPE=Release
cmake --build build
(cd examples/rosenbrock-2d && ../../build/sce-ua)
```

The program reads `scein.txt` from its working directory and writes a UTF-8 `sceout.txt` there. The two-dimensional example has a known minimum of 0 at `(1, 1)`. SCE-UA uses random sampling, so results can vary between runs. For the six-dimensional case, detailed input format, and custom objectives, see the [example guide](examples/README.md#english).

### Blog posts and references

- [02 · Introduction to SCE-UA and reference implementations (Chinese)](https://blog.csdn.net/weixin_43012724/article/details/121401083)
- [03 · A C++ implementation of SCE-UA (Chinese)](https://blog.csdn.net/weixin_43012724/article/details/121862991)
- Duan, Sorooshian, and Gupta (1992), global optimization for conceptual rainfall–runoff models. [Water Resources Research](https://doi.org/10.1029/91WR02985)
- Duan, Gupta, and Sorooshian (1993), formulation and evaluation of the SCE algorithm. [Journal of Optimization Theory and Applications](https://doi.org/10.1007/BF00939380)
- Duan, Sorooshian, and Gupta (1994), algorithm settings for watershed model calibration. [Journal of Hydrology](https://doi.org/10.1016/0022-1694%2894%2990057-4)

The C++ implementation draws on Qingyun Duan's original Fortran program, L. Shawn Matott's Ostrich C++ implementation, S. Van Hoey's Python implementation, and Mostapha Kalami Heris's MATLAB implementation. See [XAJ-SCEUA](https://github.com/lujiabo98/XAJ-SCEUA) for an application to Xin'anjiang model calibration.

To cite this implementation, use Jiabo Lu (2021), *SCE-UA in C++*. The source is released under the MIT License, which requires retaining the copyright and permission notices. [MIT License](LICENSE)
