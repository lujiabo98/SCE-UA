// SCE-UA 命令行入口 / SCE-UA command-line entry point.
// SPDX-License-Identifier: MIT

#include "SCEUA.h"

#include <exception>
#include <iostream>

int main()
{
    try
    {
        SCEUA optimization;
        optimization.Optimize();
    }
    catch (const std::exception& error)
    {
        std::cerr << "Error / 错误: " << error.what() << '\n';
        return 1;
    }
    return 0;
}
