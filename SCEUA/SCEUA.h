// SCE-UA C++ 实现，卢家波（河海大学），2021。
// SCE-UA C++ implementation by Jiabo Lu (Hohai University), 2021.
// SPDX-License-Identifier: MIT

#pragma once

#include <random>
#include <string>
#include <vector>

class SCEUA
{
public:
    // 读取工作目录中的 scein.txt，最小化目标函数并写入 sceout.txt。
    // Read scein.txt in the working directory, minimize the objective, and write sceout.txt.
    void Optimize();

private:
    void scein();
    void sceua();
    void sceout() const;

    void GenerateSample(std::vector<std::vector<double>>& x, std::vector<double>& xf, int& icall);
    void RankPoints(std::vector<std::vector<double>>& x, std::vector<double>& xf);
    void Partition2Complexes(int k, const std::vector<std::vector<double>>& x, const std::vector<double>& xf,
                             std::vector<std::vector<double>>& cx, std::vector<double>& cf) const;
    void cce(std::vector<std::vector<double>>& cx, std::vector<double>& cf,
             const std::vector<double>& xnstd, int& icall);
    void ShuffleComplexes(int k, std::vector<std::vector<double>>& x, std::vector<double>& xf,
                          const std::vector<std::vector<double>>& cx, const std::vector<double>& cf) const;
    void CheckConvergence(const std::vector<std::vector<double>>& x, std::vector<double>& xnstd,
                          const std::vector<double>& bound, double& timeou, double& gnrng) const;

    void getpnt(std::vector<double>& point);
    void getpnt(const std::vector<double>& center, const std::vector<double>& scale, std::vector<double>& point);
    static void sort(std::vector<std::vector<double>>& x, std::vector<double>& xf);
    bool InBounds(const std::vector<double>& point) const;
    double Evaluate(const std::vector<double>& point, int& icall);
    double functn(int nopt, const std::vector<double>& x);

    // 决策变量的维数、名称、初始点和可行区间。
    // Decision-variable dimension, names, initial point, and feasible intervals.
    int m_nopt = 0;
    std::vector<std::string> m_xname;
    std::vector<double> m_a;
    std::vector<double> m_bl;
    std::vector<double> m_bu;

    // 复形数、复形和子复形大小、CCE 内外循环次数、种群大小。
    // Number of complexes, complex and subcomplex sizes, CCE iteration counts, and population size.
    int m_ngs = 0;
    int m_npg = 0;
    int m_nps = 0;
    int m_alpha = 0;
    int m_beta = 0;
    int m_npt = 0;

    // 评估预算、收敛窗口、目标函数与种群范围的相对阈值。
    // Evaluation budget, convergence window, and relative objective and population-range tolerances.
    int m_maxn = 0;
    int m_kstop = 0;
    double m_pcento = 0.0;
    double m_peps = 0.0;

    // 是否将初始点纳入种群，以及是否输出每次洗牌后的完整种群。
    // Whether to include the initial point and whether to print the full population after each shuffle.
    bool m_iniflg = false;
    bool m_iprint = false;

    // 初始种群和各次洗牌的最优结果，以及最终评估次数。
    // Best results for the initial population and each shuffle, plus the final evaluation count.
    std::vector<double> m_bestx;
    std::vector<double> m_bestf;
    double m_initialf = 0.0;
    int m_icall = 0;
    std::mt19937 m_random{std::random_device{}()};
};
