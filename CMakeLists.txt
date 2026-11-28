cmake_minimum_required(VERSION 3.16)
project(SCEUA LANGUAGES CXX)

add_executable(sce-ua SCEUA/optimize.cpp SCEUA/SCEUA.cpp)
set_target_properties(sce-ua PROPERTIES
    CXX_STANDARD 14
    CXX_STANDARD_REQUIRED YES
    CXX_EXTENSIONS NO
)

# 让 MSVC 将双语源代码和输出字符串统一按 UTF-8 处理。
# Use UTF-8 for bilingual source and output strings under MSVC.
if(MSVC)
    target_compile_options(sce-ua PRIVATE /utf-8 /EHsc)
endif()
