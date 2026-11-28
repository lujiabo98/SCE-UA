# 案例 · Examples

[简体中文](#简体中文) · [English](#english)

## 简体中文

### Rosenbrock 函数

随仓库构建的程序最小化 Rosenbrock 函数。当变量数至少为 2 时，其理论最小值为 0，在所有分量等于 1 时取得。

```text
f(x) = ∑[100(xᵢ₊₁ − xᵢ²)² + (xᵢ − 1)²], i = 1, …, n − 1
```

| 案例 | 边界 | 用途 |
| --- | --- | --- |
| [二维](rosenbrock-2d/scein.txt) | [-2, 2] | 快速验证构建和运行，使用手动控制参数。 |
| [六维](rosenbrock-6d/scein.txt) | [-30, 30] | 复现博客所用的初始点和边界，使用默认控制参数。 |

按[构建步骤](../README.md#构建与运行)生成可执行文件。以任一案例目录为当前工作目录运行。每次运行会覆盖该目录的 `sceout.txt`。在结果中查看最优点、最优函数值和每轮洗牌的最优值。随机抽样会影响迭代轨迹和最终精度，可用已知最小值检查结果。

### 输入文件

每次运行读取 `scein.txt` 中第一个完整案例。首行是变量数，随后每个变量一行，顺序为**参数名、初始值、下限、上限**。参数名使用单个无空白的词。上下限及其差值应为有限数，下限严格小于上限，初始值应落在闭区间内。

变量行之后读取 `IDEFLT`。填 `0` 使用默认参数。填 `1` 时，按下列顺序提供 11 个值，空格和换行均可分隔。令 `n` 为变量数。

| 字段 | 默认值 | 含义 |
| --- | ---: | --- |
| `NGS` | 5 | 复形数。 |
| `NPG` | `2n + 1` | 每个复形的点数。 |
| `NPS` | `n + 1` | 每个子复形的点数，范围为 2 到 `NPG`。 |
| `ALPHA` | 1 | 每次抽取子复形后进行的演化步数。 |
| `BETA` | `2n + 1` | 每个复形在一轮洗牌前抽取并演化子复形的次数。 |
| `MAXN` | 5000 | 目标函数评估次数的上限，至少为 `NGS × NPG`。 |
| `KSTOP` | 10 | 检查最优值相对变化时回看的洗牌轮数。 |
| `PCENTO` | 0.1 | 最优值相对变化阈值，以比例输入，`0.1` 表示 10%。 |
| `PEPS` | 0.001 | 种群各维归一化极差的几何平均值阈值。 |
| `INIFLG` | 1 | `1` 将给定初始点纳入初始种群，`0` 只用随机点。 |
| `IPRINT` | 0 | `1` 在洗牌检查时额外向控制台打印排序后的种群。 |

### 自定义目标函数

在 [SCEUA.cpp](../SCEUA/SCEUA.cpp) 中替换 `SCEUA::functn`，令其以参数向量为输入并返回一个有限值，值越小越好。例如，下面的平移 Sphere 函数在各分量都等于 2 时取得最小值 0。为每个变量在 `scein.txt` 中设定包含 2 的范围，例如 `[-5, 5]`，重新构建后运行。

```cpp
double SCEUA::functn(int nopt, const std::vector<double>& x)
{
    // 将各分量到 2 的平方距离相加。
    // Sum the squared distances of the coordinates from 2.
    double total = 0.0;
    for (int i = 0; i < nopt; ++i)
    {
        const double difference = x.at(i) - 2.0;
        total += difference * difference;
    }
    return total;
}
```

## English

### Rosenbrock function

The supplied executable minimizes the Rosenbrock function. With at least two variables, its known minimum is 0 when all coordinates equal 1.

```text
f(x) = ∑[100(xᵢ₊₁ − xᵢ²)² + (xᵢ − 1)²], i = 1, …, n − 1
```

| Example | Bounds | Purpose |
| --- | --- | --- |
| [Two dimensions](rosenbrock-2d/scein.txt) | [-2, 2] | Check the build and run with explicit controls. |
| [Six dimensions](rosenbrock-6d/scein.txt) | [-30, 30] | Reproduce the starting point and bounds from the blog with default controls. |

Build the executable using the [build instructions](../README.md#build-and-run). Run it with either example directory as its working directory. Each run overwrites `sceout.txt` there. The file records the best point, the best objective value, and the sequence of best objective values after shuffling. Random sampling affects the search path and final accuracy. Use the known minimum to interpret the results.

### Input file

Each run reads the first complete case in `scein.txt`. Start with the number of variables, then supply one row per variable with its **name, initial value, lower bound, and upper bound**. Use a single token for each name. Provide finite bounds with a finite interval width, the lower bound strictly below the upper bound, and an initial value within the closed interval.

After the variable rows, enter `IDEFLT`. Enter `0` for default controls. For `1`, supply the following 11 values in order, separated by whitespace. Let `n` denote the number of variables.

| Field | Default | Meaning |
| --- | ---: | --- |
| `NGS` | 5 | Number of complexes. |
| `NPG` | `2n + 1` | Points per complex. |
| `NPS` | `n + 1` | Points per subcomplex, from 2 through `NPG`. |
| `ALPHA` | 1 | Evolution steps per selected subcomplex. |
| `BETA` | `2n + 1` | Subcomplex selections and evolutions per complex before shuffling. |
| `MAXN` | 5000 | Maximum objective evaluations, at least `NGS × NPG`. |
| `KSTOP` | 10 | Number of past shuffles used to measure relative change in the best objective. |
| `PCENTO` | 0.1 | Threshold for relative change in the best objective, entered as a fraction. `0.1` means 10%. |
| `PEPS` | 0.001 | Threshold for the geometric mean of the normalized population ranges across dimensions. |
| `INIFLG` | 1 | `1` includes the supplied starting point in the initial population. `0` samples the entire population. |
| `IPRINT` | 0 | `1` also prints the ranked population to the console at shuffle checkpoints. |

### Custom objective

Replace `SCEUA::functn` in [SCEUA.cpp](../SCEUA/SCEUA.cpp) with a function that takes the parameter vector and returns a finite value to minimize. The shifted Sphere function below has a minimum of 0 with all coordinates equal to 2. Give each variable bounds that include 2 in `scein.txt`, such as `[-5, 5]`, and then rebuild and run.

```cpp
double SCEUA::functn(int nopt, const std::vector<double>& x)
{
    // 将各分量到 2 的平方距离相加。
    // Sum the squared distances of the coordinates from 2.
    double total = 0.0;
    for (int i = 0; i < nopt; ++i)
    {
        const double difference = x.at(i) - 2.0;
        total += difference * difference;
    }
    return total;
}
```
