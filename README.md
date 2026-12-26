# BigNUMBER
AI-assisted arbitrary precision C++ library (BigINT + BigFLOAT) with AVX2/NTT

BigNUMBER 数值运算库
====================

BigNUMBER 是一个基于 C++20 和 AVX2 的头文件库。BigINT 提供精确整数运算；
BigFLOAT 以 BigINT 为底层，按指定的有效位数进行十进制运算。

一 目录与编译
-------------

最简用法：只复制 single_include/BigNUMBER.hpp 到自己的包含目录，
无需其余源码，也不需要链接 BigNUMBER 二进制库。示例：

    #include <BigNUMBER.hpp>
    #include <iostream>

    int main() {
        using namespace bignumber::literals;
        const bignumber::BigINT n = bigint::fastPow(2_bi, 100);
        const bignumber::BigFLOAT x = bigfloat::sqrt(2_bf, 50);
        std::cout << n << '\n' << x << '\n';
    }

源码版目录：

    BigNUMBER.hpp              统一入口（需保留下方两个目录）
    BigINT/bigint.hpp          任意精度整数
    BigINT/bigintmath.hpp      整数数学扩展
    BigFLOAT/bigfloat.hpp      任意精度十进制数
    BigFLOAT/bigfloatmath.hpp  十进制数学扩展

只用 BigINT 时可以单独使用 BigINT 目录，原接口和使用说明不变。
使用 BigFLOAT 时请保留 BigINT 和 BigFLOAT 的相对目录关系。
统一入口仅引入类型和字面量别名。数学函数仍用 bigint:: 和 bigfloat::
区分，例如 bigint::sqrt 返回整数，bigfloat::sqrt 返回十进制数。

在支持 AVX2 的 x64 机器上，用 MSVC x64 Native Tools 命令行编译：

    cl /nologo /O2 /EHsc /utf-8 /arch:AVX2 /std:c++20 /Isingle_include examples\basic.cpp

使用 CMake 3.21+ 时，可将源码放在子目录 BigNUMBER，添加：

    add_subdirectory(BigNUMBER)
    target_link_libraries(my_app PRIVATE BigNUMBER::BigNUMBER)

将 my_app 替换为已有目标名。目标会传递包含目录、C++20、AVX2 和线程依赖。
修改源码后，在库根目录执行以下命令重新生成单文件版，不要直接编辑生成文件：

    cmake -P cmake/SingleHeader.cmake

字面量后缀须带下划线。使用时导入对应的 literals 命名空间：

    #include "BigINT/bigint.hpp"
    #include "BigFLOAT/bigfloat.hpp"

    using namespace bigint::literals;
    using namespace bigfloat::literals;

    const auto count = 18'446'744'073'709'551'616_bi;
    const auto signedCount = "-123456789012345678901"_bi;
    const auto amount = 0.12345678901234567890123456789_bf;
    const auto scaled = "1.25e-1000"_bf;

数字写法支持 C++ 的单引号分隔符及整数进制（前导 0 的整数为八进制）。
_bf 还支持十进制小数和科学计数法，不支持十六进制浮点写法。
带引号时按十进制字符串构造规则解析，可以在引号内写符号。两种写法
都直接解析原始数字，不经内置整数或浮点类型中转。_bf 保留完整输入，
精度至少为 100 个有效数字。

二 BigFLOAT 用法
----------------

    #include "BigFLOAT/bigfloatmath.hpp"
    #include <iostream>

    int main() {
        using bigfloat::BigFLOAT;
        const BigFLOAT one(1, 50), three(3, 50);
        std::cout << one / three << '\n';
        std::cout << one.divide(three, 200) << '\n';
        std::cout << bigfloat::sqrt(BigFLOAT("2", 50)) << '\n';
    }

第一行的 1/3 保留 50 个有效数字，第二行保留 200 个。位数是
十进制有效数字，不是小数点后的位数。循环小数不会持续生成。

- 默认精度为 100 个有效数字。未指定精度的字符串和 BigINT 构造
  保留完整输入，必要时自动提高精度。
- 显式精度须为正；构造和 rounded(p) 按最接近值舍入，正好在中点时
  选末位为偶数的结果。提高一个已有对象的精度不会恢复已舍去的数字。
- 二元算术取两个操作数的较高精度。混合运算中的隐式整数也有默认
  精度；若必须指定商的精度，用 divide(divisor, p)。流输入使用
  接收对象当前的精度。
- 系数和十进制指数都用 BigINT 存储。例如 1.25 表示为系数 125、
  指数 -2；零统一表示为系数 0、指数 0。指数不再受 int64_t 范围限制，
  如 BigFLOAT("1e-123456789012345678901234567890")。
- exponent() 返回 const bigint::BigINT&，可用 auto 读取。
  fromParts(coefficient, exponent, p) 接受 BigINT 指数，仍可传入普通整数。
  规范化会把系数的末尾零计入指数。常见指数的中间运算优先使用经过
  溢出检查的本机整数，超出范围就用 BigINT 精确计算；两条路径的精度
  和舍入规则相同。
- 有效位数由 std::size_t 指定，实际可计算的位数受内存和时间限制。
  大指数以科学计数法输出，不展开成零串。truncToInteger() 要生成一个
  完整 BigINT 时仍受可寻址大小和内存限制；超出可寻址大小抛出
  std::length_error，内存不足则可能抛出 std::bad_alloc。

三 数学运算
-----------

BigFLOAT 支持 + - * / %、复合赋值、比较、自增自减和流输入输出。
bigfloatmath.hpp 提供 sqrt、cbrt、hypot、fma、fastPow、pow、exp2、
ilog10、fmod、remainder、floor、ceil、trunc、round 和符号辅助函数。

- sqrt 和 cbrt 可显式指定结果精度。fma 在乘加完成后只舍入一次。
- pow 和 fastPow 使用整数指数，允许负指数。较大的幂以保护位计算，
  不保证所有接近舍入中点的输入都能正确舍入到最后一位。
- ilog10 返回向下取整的整数对数，不提供分数次幂或超越函数。
- round 采用最近整数且中点取偶。fmod 使用向零截断的商；
  remainder 使用最近整数商且中点取偶。
- 除数为零、负数开平方、零的负次幂等无效运算抛出 std::domain_error。
- 不使用 float 或 double 存储或计算，十进制输入请使用字符串。

四 示例验证
--------------------

在项目根目录运行以下命令，检查 2 的 100 次幂、1/3 和根号 2 的结果：

    cmake -S . -B build
    cmake --build build --config Release
    ctest --test-dir build -C Release --output-on-failure

以下为原项目的额外验证和基准说明，本发行包不含这些脚本及工具目录。
如已另行取得脚本，需要本机 Python 3.8 或更新版本，以及带
x64 C++ 工具的 Visual Studio；两个脚本会自动查找编译器。

    powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\verify.ps1
    powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\verify.ps1 -FullPower

verify.ps1 只验证正确性，不计时。默认用 Python int 验证 BigINT，用
Python Fraction 和整数运算验证 BigFLOAT，并将可精确表示的同一批
整数算例交给三方对拍。需要时可用 -Suite BigINT 或 -Suite BigFLOAT
选择单套，或用 -Seed 和 -RandomCases 控制随机覆盖。-FullPower 额外
逐位比较 BigINT 与 Python 的 3^10000000。

    powershell.exe -NoProfile -ExecutionPolicy Bypass -File .\benchmark.ps1

benchmark.ps1 使用 benchmark_tools 目录中的驱动。默认测试 64 位十进制
整数（另选重要运算使用 50,000 位）、3^4096 等整数幂和 100 有效位的
小数运算。可用 -SmallDigits、-LargeDigits、-Precision、-PowerExponent
和 -Rounds 调整；-LargeDigits 0 跳过大整数组。

- 同值整数运算与 Python int 对照，除法用恰好整除的输入，开方用完全
  平方数或完全立方数。小数行按同样有效位数和中点取偶规则与
  Python Decimal 对照，不把 BigINT 的截断商和 BigFLOAT 的小数商
  放在同一行比较。
- 每轮轮换顺序并核对四组输入的结果，报告多轮中位数。计时不含编译、
  通用输入构造、跨进程传输和校验输出；解析、格式化与内存流另有计时行。
  C++ 的复合赋值和自增自减计入每次测量所需的输入副本；Python 用
  不可变数值的对应表达式。很短的操作包含调用和循环开销。
- 控制台为微秒/次，benchmark_results.csv 为纳秒/次。可用 -OutputCsv
  另存。空列表示该类型没有对应运算或结果语义不同，不代表零耗时。

另有指数优化对照脚本（旧 int64 版、未优化宽指数版、现版）：

    python.exe -B .\bigint_optimization_checks\compare_exponent_optimization.py

该对照运行时共用同一份 BigINT，结果写到 benchmark_exponent_results.csv，
不覆盖常规三语言基准。

项目采用 MIT License。详见 LICENSE.txt。
