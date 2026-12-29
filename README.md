# BigNUMBER 数值运算库

BigNUMBER 是一个基于 C++20 和 AVX2 的头文件库。BigINT 提供精确整数运算；BigFLOAT 以 BigINT 为底层，按指定的有效位数进行十进制运算。

**此库需要支持 AVX2 的 x64 CPU。**

## 目录与编译

最简用法：只复制 `single_include/BigNUMBER.hpp` 到自己的包含目录，无需其余源码，也不需要链接 BigNUMBER 二进制库。

```cpp
#include <BigNUMBER.hpp>
#include <iostream>

int main() {
    using namespace bignumber::literals;
    const bignumber::BigINT n = bigint::fastPow(2_bi, 100);

    bigfloat::set_default_precision(50);
    const bignumber::BigFLOAT x = bigfloat::sqrt(2_bf);
    std::cout << n << '\n' << x << '\n';
}
```

源码版目录：

```text
BigNUMBER.hpp              统一入口（需保留下方两个目录）
BigINT/bigint.hpp          任意精度整数
BigINT/bigintmath.hpp      整数数学扩展
BigFLOAT/bigfloat.hpp      任意精度十进制数
BigFLOAT/bigfloatmath.hpp  十进制数学扩展
```

只用 BigINT 时可以单独使用 BigINT 目录，原接口和使用说明不变。使用 BigFLOAT 时请保留两个目录的相对位置。统一入口仅引入类型和字面量别名；数学函数仍用 `bigint::` 和 `bigfloat::` 区分，例如 `bigint::sqrt` 返回整数，`bigfloat::sqrt` 返回十进制数。

在支持 AVX2 的 x64 机器上，用 MSVC x64 Native Tools 命令行编译：

```bat
cl /nologo /O2 /EHsc /utf-8 /arch:AVX2 /std:c++20 /Isingle_include examples\basic.cpp
```

使用 CMake 3.21+ 时，可将源码放在子目录 `BigNUMBER`，添加：

```cmake
add_subdirectory(BigNUMBER)
target_link_libraries(my_app PRIVATE BigNUMBER::BigNUMBER)
```

将 `my_app` 替换为已有目标名。目标会传递包含目录、C++20、AVX2 和线程依赖。修改源码后，在库根目录执行以下命令重新生成单文件版，不要直接编辑生成文件：

```sh
cmake -P cmake/SingleHeader.cmake
```

## 内存上限

库默认把可追踪的内部内存上限设为 **2048 MiB（2 GiB）**。BigINT 和 BigFLOAT 共用同一个上限，主要覆盖 BigINT 数块、NTT 工作区和计划缓存；它限制的是库内部后续分配的总量，不会修改调用方已经拥有的输入缓冲区。建议在开始大规模计算前设置：

```cpp
bigint::set_max_memory(2048);       // 单位是 MiB，默认值也是 2048
// BigFLOAT 也可以调用 bigfloat::set_max_memory(2048)
std::size_t mib = bigint::max_memory();
std::size_t bytes = bigint::max_memory_bytes();
```

当下一次内部分配会使追踪用量超过上限时，库抛出 `bigint::out_of_memory`，它继承自 `std::bad_alloc`。上限按 MiB 指定且必须大于零；降低上限只影响后续分配，已经存在的对象不会被强制释放。操作系统本身拒绝分配时仍可能抛出标准的 `std::bad_alloc`。

字面量后缀须带下划线。使用时导入对应的 `literals` 命名空间：

```cpp
#include "BigINT/bigint.hpp"
#include "BigFLOAT/bigfloat.hpp"

using namespace bigint::literals;
using namespace bigfloat::literals;

const auto count = 18'446'744'073'709'551'616_bi;
const auto signedCount = "-123456789012345678901"_bi;
const auto amount = 0.12345678901234567890123456789_bf;
const auto scaled = "1.25e-1000"_bf;
```

数字写法支持 C++ 的单引号分隔符及整数进制（前导 `0` 的整数为八进制）。`_bf` 还支持十进制小数和科学计数法，不支持十六进制浮点写法。带引号时按十进制字符串构造规则解析，可以在引号内写符号。两种写法都直接解析原始数字，不经内置整数或浮点类型中转。`_bf` 保留完整输入，计算精度至少为当前默认精度。

## BigFLOAT 用法

```cpp
#include "BigFLOAT/bigfloatmath.hpp"
#include <iostream>

int main() {
    using namespace bigfloat::literals;

    bigfloat::set_default_precision(50);
    std::cout << 1_bf / 3_bf << '\n';
    const auto root = bigfloat::sqrt(2_bf);

    bigfloat::set_default_precision(200);
    std::cout << 1_bf / 3_bf << '\n';
    std::cout << root << '\n';
}
```

前两行的 `1/3` 分别保留 50 和 200 个有效数字；第三行的平方根仍保留 50 个有效数字。位数是十进制有效数字，不是小数点后的位数。循环小数只计算到所需精度，不会无限展开。

- 初始默认精度为 100 个有效数字。`bigfloat::set_default_precision(p)` 设置当前线程的默认精度，只影响之后创建且未显式指定精度的值，不改变已有对象。可用 `bigfloat::default_precision()` 查询。未指定精度的字符串和 BigINT 构造保留完整输入，必要时自动提高精度。
- 显式精度须为正；构造和 `rounded(p)` 按最接近值舍入，正好在中点时选末位为偶数的结果。提高一个已有对象的精度不会恢复已舍去的数字。
- 二元算术取两个操作数的较高精度。混合运算中的隐式整数也有默认精度；若必须指定商的精度，用 `divide(divisor, p)`。流输入使用接收对象当前的精度。
- 系数和十进制指数都用 BigINT 存储。例如 `1.25` 表示为系数 `125`、指数 `-2`；零统一表示为系数 `0`、指数 `0`。指数不再受 `int64_t` 范围限制，如 `BigFLOAT("1e-123456789012345678901234567890")`。
- `exponent()` 返回 `const bigint::BigINT&`，可用 `auto` 读取。`fromParts(coefficient, exponent, p)` 接受 BigINT 指数，仍可传入普通整数。规范化会把系数的末尾零计入指数。常见指数的中间运算优先使用经过溢出检查的本机整数，超出范围就用 BigINT 精确计算；两条路径的精度和舍入规则相同。
- 有效位数由 `std::size_t` 指定，实际可计算的位数受内存和时间限制。大指数以科学计数法输出，不展开成零串。`truncToInteger()` 要生成一个完整 BigINT 时仍受可寻址大小和内存限制；超出可寻址大小抛出 `std::length_error`，超过库的内存上限抛出 `bigint::out_of_memory`，操作系统拒绝分配时抛出 `std::bad_alloc`。

## 数学运算

BigFLOAT 支持 `+`、`-`、`*`、`/`、`%`、复合赋值、比较、自增自减和流输入输出。数学扩展提供 `sqrt`、`cbrt`、`hypot`、`fma`、`fastPow`、`pow`、`exp2`、`ilog10`、`fmod`、`remainder`、`floor`、`ceil`、`trunc`、`round` 和符号辅助函数。

- `sqrt` 和 `cbrt` 可显式指定结果精度。`fma` 在乘加完成后只舍入一次。
- `pow` 和 `fastPow` 使用整数指数，允许负指数。较大的幂以保护位计算，不保证所有接近舍入中点的输入都能正确舍入到最后一位。
- `ilog10` 返回向下取整的整数对数，不提供分数次幂或超越函数。
- `round` 采用最近整数且中点取偶。`fmod` 使用向零截断的商；`remainder` 使用最近整数商且中点取偶。
- 除数为零、负数开平方、零的负次幂等无效运算抛出 `std::domain_error`。
- 不使用 `float` 或 `double` 存储或计算，十进制输入请使用字符串或 `_bf` 字面量。
