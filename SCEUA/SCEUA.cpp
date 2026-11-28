// SCE-UA C++ 实现，卢家波（河海大学），2021。
// SCE-UA C++ implementation by Jiabo Lu (Hohai University), 2021.
// SPDX-License-Identifier: MIT
//
// 算法和参考实现的出处见 README。
// See the README for the original algorithm and the implementations consulted.

#include "SCEUA.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <utility>

void SCEUA::Optimize()
{
    scein();
    sceua();
    sceout();
}

void SCEUA::scein()
{
    std::ifstream input("scein.txt");
    if (!input)
    {
        throw std::runtime_error("Cannot open scein.txt in the working directory / 无法打开工作目录中的 scein.txt");
    }
    if (!(input >> m_nopt) || m_nopt < 1)
    {
        throw std::runtime_error("Expected a positive variable count / 变量数必须为正整数");
    }

    m_xname.clear();
    m_a.clear();
    m_bl.clear();
    m_bu.clear();
    for (int i = 0; i < m_nopt; ++i)
    {
        std::string name;
        double initial = 0.0;
        double lower = 0.0;
        double upper = 0.0;
        if (!(input >> name >> initial >> lower >> upper) || !std::isfinite(initial) ||
            !std::isfinite(lower) || !std::isfinite(upper) || !std::isfinite(upper - lower) ||
            lower >= upper || initial < lower || initial > upper)
        {
            throw std::runtime_error("Invalid variable data at row / 变量数据有误，所在行: " +
                                     std::to_string(static_cast<long long>(i) + 2));
        }
        m_xname.push_back(name);
        m_a.push_back(initial);
        m_bl.push_back(lower);
        m_bu.push_back(upper);
    }

    int ideflt = 0;
    if (!(input >> ideflt) || (ideflt != 0 && ideflt != 1))
    {
        throw std::runtime_error("IDEFLT must be 0 (defaults) or 1 (manual) / IDEFLT 必须为 0（默认）或 1（手动）");
    }

    if (ideflt == 1)
    {
        int iniflg = 0;
        int iprint = 0;
        if (!(input >> m_ngs >> m_npg >> m_nps >> m_alpha >> m_beta
                    >> m_maxn >> m_kstop >> m_pcento >> m_peps >> iniflg >> iprint))
        {
            throw std::runtime_error("Missing or malformed SCE-UA controls / SCE-UA 控制参数缺失或格式有误");
        }
        if ((iniflg != 0 && iniflg != 1) || (iprint != 0 && iprint != 1))
        {
            throw std::runtime_error("INIFLG and IPRINT must each be 0 or 1 / INIFLG 和 IPRINT 均须为 0 或 1");
        }
        m_iniflg = iniflg == 1;
        m_iprint = iprint == 1;
    }
    else
    {
        if (m_nopt > (std::numeric_limits<int>::max() - 1) / 2)
        {
            throw std::runtime_error("Too many variables for the default settings / 变量数超出默认设置可支持的范围");
        }
        m_ngs = 5;
        m_npg = 2 * m_nopt + 1;
        m_nps = m_nopt + 1;
        m_alpha = 1;
        m_beta = m_npg;
        m_maxn = 5000;
        m_kstop = 10;
        m_pcento = 0.1;
        m_peps = 0.001;
        m_iniflg = true;
        m_iprint = false;
    }

    if (m_ngs < 1 || m_nps < 2 || m_nps > m_npg || m_alpha < 1 || m_beta < 1 ||
        m_kstop < 1 || !std::isfinite(m_pcento) || m_pcento < 0.0 ||
        !std::isfinite(m_peps) || m_peps < 0.0)
    {
        throw std::runtime_error("SCE-UA controls are outside their valid ranges / SCE-UA 控制参数超出有效范围");
    }
    if (m_maxn < 1 || m_ngs > m_maxn / m_npg)
    {
        throw std::runtime_error("MAXN must be at least NGS * NPG / MAXN 须至少等于 NGS * NPG");
    }
    m_npt = m_ngs * m_npg;
    // 只读取第一组配置，兼容原先在同一文件内存放多组参数的用法。
    // Read only the first configuration for compatibility with files containing multiple input blocks.
}

void SCEUA::sceua()
{
    std::vector<std::vector<double>> x(m_npt, std::vector<double>(m_nopt));
    std::vector<double> xf(m_npt);
    std::vector<std::vector<double>> cx(m_npg, std::vector<double>(m_nopt));
    std::vector<double> cf(m_npg);
    std::vector<double> xnstd(m_nopt, 0.1);
    std::vector<double> bound(m_nopt);
    for (int j = 0; j < m_nopt; ++j)
    {
        bound[j] = m_bu[j] - m_bl[j];
    }

    m_bestf.clear();
    m_icall = 0;
    double timeou = std::numeric_limits<double>::infinity();
    double gnrng = std::numeric_limits<double>::infinity();

    // 生成并排序初始种群，保留洗牌开始前的最优值。
    // Generate and rank the initial population, retaining the best value before shuffling.
    GenerateSample(x, xf, m_icall);
    RankPoints(x, xf);

    while (m_icall < m_maxn && timeou > m_pcento && gnrng > m_peps)
    {
        // 将排序种群交错划分为复形，各自进行 CCE 演化后放回种群。
        // Interleave the ranked population into complexes, evolve each by CCE, and reassemble the population.
        for (int k = 0; k < m_ngs && m_icall < m_maxn; ++k)
        {
            Partition2Complexes(k, x, xf, cx, cf);
            cce(cx, cf, xnstd, m_icall);
            ShuffleComplexes(k, x, xf, cx, cf);
        }

        RankPoints(x, xf);
        CheckConvergence(x, xnstd, bound, timeou, gnrng);
        if (m_iprint)
        {
            std::cout << "Ranked population after shuffle / 洗牌后的排序种群: " << m_bestf.size() - 1 << '\n';
            for (int i = 0; i < m_npt; ++i)
            {
                std::cout << xf[i];
                for (double value : x[i])
                {
                    std::cout << ' ' << value;
                }
                std::cout << '\n';
            }
        }
    }

    if (m_icall == m_maxn)
    {
        std::cout << "Stopped at the evaluation budget / 已达到目标函数评估次数上限\n";
    }
    else if (timeou <= m_pcento)
    {
        std::cout << "Stopped at the objective-change tolerance / 最优目标函数值的相对变化已达到收敛阈值\n";
    }
    else
    {
        std::cout << "Stopped at the population-range tolerance / 种群参数的相对变化范围已达到收敛阈值\n";
    }
}

void SCEUA::GenerateSample(std::vector<std::vector<double>>& x, std::vector<double>& xf, int& icall)
{
    for (int i = 0; i < m_npt; ++i)
    {
        if (i == 0 && m_iniflg)
        {
            x[i] = m_a;
        }
        else
        {
            getpnt(x[i]);
        }
        xf[i] = Evaluate(x[i], icall);
    }
    if (m_iniflg)
    {
        m_initialf = xf.front();
    }
}

void SCEUA::RankPoints(std::vector<std::vector<double>>& x, std::vector<double>& xf)
{
    sort(x, xf);
    m_bestx = x.front();
    m_bestf.push_back(xf.front());
}

void SCEUA::Partition2Complexes(int k, const std::vector<std::vector<double>>& x, const std::vector<double>& xf,
                               std::vector<std::vector<double>>& cx, std::vector<double>& cf) const
{
    for (int j = 0; j < m_npg; ++j)
    {
        const int index = k + m_ngs * j;
        cx[j] = x[index];
        cf[j] = xf[index];
    }
}

void SCEUA::cce(std::vector<std::vector<double>>& cx, std::vector<double>& cf,
                const std::vector<double>& xnstd, int& icall)
{
    std::vector<std::vector<double>> subcomplex(m_nps, std::vector<double>(m_nopt));
    std::vector<double> values(m_nps);
    std::vector<double> centroid(m_nopt);
    std::vector<double> candidate(m_nopt);
    std::vector<int> selected(m_nps);
    std::vector<std::pair<double, int>> keys(m_npg);
    std::uniform_real_distribution<double> uniform(0.0, 1.0);

    for (int ibeta = 0; ibeta < m_beta && icall < m_maxn; ++ibeta)
    {
        // 以三角形秩权重进行加权不放回抽样，选取最大的 NPS 个随机键 U^(1/w)。
        // Sample without replacement using triangular rank weights and the NPS largest random keys U^(1/w).
        for (int i = 0; i < m_npg; ++i)
        {
            const int weight = m_npg - i;
            keys[i] = {std::pow(uniform(m_random), 1.0 / weight), i};
        }
        std::sort(keys.begin(), keys.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
        for (int i = 0; i < m_nps; ++i)
        {
            selected[i] = keys[i].second;
        }
        std::sort(selected.begin(), selected.end());
        for (int i = 0; i < m_nps; ++i)
        {
            subcomplex[i] = cx[selected[i]];
            values[i] = cf[selected[i]];
        }

        for (int ialpha = 0; ialpha < m_alpha && icall < m_maxn; ++ialpha)
        {
            const double worst = values.back();
            // 计算排除最差点的形心，并关于形心反射最差点。
            // Compute the centroid excluding the worst point, then reflect that point through the centroid.
            for (int j = 0; j < m_nopt; ++j)
            {
                double mean = 0.0;
                for (int i = 0; i < m_nps - 1; ++i)
                {
                    mean += subcomplex[i][j] / (m_nps - 1);
                }
                centroid[j] = std::max(m_bl[j], std::min(m_bu[j], mean));
                candidate[j] = centroid[j] + (centroid[j] - subcomplex.back()[j]);
            }
            if (!InBounds(candidate))
            {
                getpnt(subcomplex.front(), xnstd, candidate);
            }
            double value = Evaluate(candidate, icall);
            bool replace = value < worst;

            // 若反射未改进，尝试收缩。若收缩也失败，尝试随机替换。
            // Try contraction if reflection fails to improve the worst point, then try a random replacement.
            if (!replace && icall < m_maxn)
            {
                for (int j = 0; j < m_nopt; ++j)
                {
                    candidate[j] = 0.5 * centroid[j] + 0.5 * subcomplex.back()[j];
                }
                value = Evaluate(candidate, icall);
                replace = value < worst;
            }
            if (!replace && icall < m_maxn)
            {
                getpnt(subcomplex.front(), xnstd, candidate);
                value = Evaluate(candidate, icall);
                replace = true;
            }
            if (replace)
            {
                subcomplex.back() = candidate;
                values.back() = value;
                sort(subcomplex, values);
            }
        }

        for (int i = 0; i < m_nps; ++i)
        {
            cx[selected[i]] = subcomplex[i];
            cf[selected[i]] = values[i];
        }
        sort(cx, cf);
    }
}

void SCEUA::ShuffleComplexes(int k, std::vector<std::vector<double>>& x, std::vector<double>& xf,
                            const std::vector<std::vector<double>>& cx, const std::vector<double>& cf) const
{
    for (int j = 0; j < m_npg; ++j)
    {
        const int index = k + m_ngs * j;
        x[index] = cx[j];
        xf[index] = cf[j];
    }
}

void SCEUA::CheckConvergence(const std::vector<std::vector<double>>& x, std::vector<double>& xnstd,
                             const std::vector<double>& bound, double& timeou, double& gnrng) const
{
    // 比较相隔 KSTOP 次洗牌的最优值，以窗口中绝对目标值的均值归一化。
    // Compare best values KSTOP shuffles apart, normalized by the mean absolute objective in that window.
    const auto window = static_cast<std::size_t>(m_kstop) + 1;
    if (m_bestf.size() >= window)
    {
        const auto first = m_bestf.end() - window;
        const double mean = std::accumulate(first, m_bestf.end(), 0.0,
            [window](double sum, double value) { return sum + std::abs(value) / window; });
        timeou = mean == 0.0 ? 0.0 : std::abs(m_bestf.back() / mean - *first / mean);
    }

    // 先把坐标归一化，再计算标准差和各维相对范围的几何平均。
    // Normalize coordinates before computing the standard deviation and geometric mean of relative ranges.
    double log_range_sum = 0.0;
    std::vector<double> normalized(m_npt);
    for (int j = 0; j < m_nopt; ++j)
    {
        for (int i = 0; i < m_npt; ++i)
        {
            normalized[i] = (x[i][j] - m_bl[j]) / bound[j];
        }
        const double mean = std::accumulate(normalized.begin(), normalized.end(), 0.0) / m_npt;
        double squared_deviation = 0.0;
        for (double value : normalized)
        {
            const double deviation = value - mean;
            squared_deviation += deviation * deviation;
        }
        xnstd[j] = std::sqrt(squared_deviation / m_npt);
        const auto extremes = std::minmax_element(normalized.begin(), normalized.end());
        log_range_sum += std::log(1.0e-20 + (*extremes.second - *extremes.first));
    }
    gnrng = std::exp(log_range_sum / m_nopt);
}

void SCEUA::getpnt(std::vector<double>& point)
{
    for (int j = 0; j < m_nopt; ++j)
    {
        std::uniform_real_distribution<double> uniform(m_bl[j], m_bu[j]);
        point[j] = uniform(m_random);
    }
}

void SCEUA::getpnt(const std::vector<double>& center, const std::vector<double>& scale,
                  std::vector<double>& point)
{
    // 沿用原 C++ 实现，将归一化标准差直接用于正态采样。
    // Retain the original C++ implementation's use of the normalized standard deviation as the Gaussian scale.
    for (int attempt = 0; attempt < 128; ++attempt)
    {
        for (int j = 0; j < m_nopt; ++j)
        {
            point[j] = center[j];
            if (scale[j] > 0.0)
            {
                std::normal_distribution<double> normal(center[j], scale[j]);
                point[j] = normal(m_random);
            }
        }
        if (InBounds(point))
        {
            return;
        }
    }
    // 极窄边界可能使正态拒绝采样持续失败。此时改为在整个可行域均匀采样。
    // If very narrow bounds repeatedly reject Gaussian samples, draw uniformly within the feasible box.
    getpnt(point);
}

void SCEUA::sort(std::vector<std::vector<double>>& x, std::vector<double>& xf)
{
    std::vector<std::pair<double, std::vector<double>>> ranked;
    ranked.reserve(xf.size());
    for (std::size_t i = 0; i < xf.size(); ++i)
    {
        ranked.emplace_back(xf[i], std::move(x[i]));
    }
    std::sort(ranked.begin(), ranked.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
    for (std::size_t i = 0; i < ranked.size(); ++i)
    {
        xf[i] = ranked[i].first;
        x[i] = std::move(ranked[i].second);
    }
}

bool SCEUA::InBounds(const std::vector<double>& point) const
{
    for (int j = 0; j < m_nopt; ++j)
    {
        if (!std::isfinite(point[j]) || point[j] < m_bl[j] || point[j] > m_bu[j])
        {
            return false;
        }
    }
    return true;
}

double SCEUA::Evaluate(const std::vector<double>& point, int& icall)
{
    const double value = functn(m_nopt, point);
    ++icall;
    if (!std::isfinite(value))
    {
        throw std::runtime_error("The objective returned a non-finite value / 目标函数返回了非有限值");
    }
    return value;
}

void SCEUA::sceout() const
{
    const auto write_result = [this](std::ostream& output)
    {
        output << std::setprecision(12);
        output << "Variable   Initial value   Lower bound   Upper bound / 变量   初始值   下限   上限\n";
        for (int j = 0; j < m_nopt; ++j)
        {
            output << m_xname[j] << "   " << m_a[j] << "   " << m_bl[j] << "   " << m_bu[j] << '\n';
        }
        output << "Initial objective value / 初始目标函数值: ";
        if (m_iniflg)
        {
            output << m_initialf;
        }
        else
        {
            output << "Not evaluated / 未评估";
        }
        output << "\nBest point / 最优点:";
        for (double value : m_bestx)
        {
            output << ' ' << value;
        }
        output << "\nBest objective value / 最优函数值: " << m_bestf.back() << '\n';
        output << "Objective evaluations / 目标函数调用次数: " << m_icall << '\n';
        output << "Shuffle steps / 洗牌步骤数: " << m_bestf.size() - 1 << '\n';
        output << "Best objective history, including initialization / 最优目标函数值历程（含初始化）:";
        for (double value : m_bestf)
        {
            output << ' ' << value;
        }
        output << '\n';
    };

    std::ofstream output("sceout.txt");
    if (!output)
    {
        throw std::runtime_error("Cannot open sceout.txt for writing / 无法打开 sceout.txt 以写入结果");
    }
    write_result(output);
    output.close();
    if (!output)
    {
        throw std::runtime_error("Cannot finish writing sceout.txt / 无法完成 sceout.txt 的写入");
    }
    write_result(std::cout);
}

double SCEUA::functn(int nopt, const std::vector<double>& x)
{
    // 修改此函数可以最小化自定义目标。x 包含 nopt 个决策变量，返回值须为有限实数。
    // Replace this function to minimize your own objective. x holds nopt decision variables and the return value must be finite.
    //
    // 历史配套测试函数的公式，供替换时参考。
    // Formulas for the benchmarks discussed with the original implementation, for use when replacing the objective.
    // Rastrigin: 10*n + sum(x_i^2 - 10*cos(2*pi*x_i)), x_i in [-5.12, 5.12].
    // Ackley: -20*exp(-0.2*sqrt(mean(x_i^2))) - exp(mean(cos(2*pi*x_i))) + 20 + e,
    //         x_i in [-32.768, 32.768].
    // Griewank: sum(x_i^2)/4000 - product(cos(x_i/sqrt(i))) + 1, i = 1,...,n, x_i in [-600, 600].
    // Schaffer F6: 0.5 + (sin(sqrt(r2))^2 - 0.5)/(1 + 0.001*r2)^2,
    //              r2 = x_1^2 + x_2^2, x_1 and x_2 in [-100, 100].
    //
    // Rosenbrock 函数的全局最小值为 0，此时所有变量均为 1。
    // The Rosenbrock function has a global minimum of 0 with all variables equal to 1.
    if (nopt < 2)
    {
        throw std::runtime_error("The Rosenbrock example requires at least two variables / Rosenbrock 案例需要至少两个变量");
    }
    double sum = 0.0;
    for (int i = 0; i < nopt - 1; ++i)
    {
        const double difference = x[i + 1] - x[i] * x[i];
        const double centered = x[i] - 1.0;
        sum += 100.0 * difference * difference + centered * centered;
    }
    return sum;
}
