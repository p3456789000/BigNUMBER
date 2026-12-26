#ifndef BIGINTMATH_HPP_INCLUDED
#define BIGINTMATH_HPP_INCLUDED

#include "bigint.hpp"

#include <algorithm>
#include <array>
#include <bit>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

// 本头文件提供整数数学扩展 结果仍为 BigINT 不转换为浮点数
namespace bigint {

namespace detail {

// 指数的位扫描也用于模幂 避免先构造十个十进制幂
template<class Value, class Multiply>
Value powerBinary(const Value& base, std::uint64_t exponent, Multiply multiply) {
    Value result = base;
    for (auto bit = std::bit_floor(exponent) >> 1; bit != 0; bit >>= 1) {
        result = multiply(result, result);
        if ((exponent & bit) != 0)
            result = multiply(result, base);
    }
    return result;
}

// 本机整数根只使用整数运算 不依赖浮点近似
inline std::uint64_t rootNative(std::uint64_t value, std::uint64_t degree) noexcept {
    if (value <= 1 || degree == 1)
        return value;
    const auto bits = std::bit_width(value);
    if (degree >= bits)
        return 1;
    auto high = std::uint64_t{1} << ((bits - 1) / degree + 1);
    if (degree == 2 || degree == 3) {
        while (true) {
            const auto next = degree == 2 ? (high + value / high) / 2
                : (2 * high + value / (high * high)) / 3;
            if (next >= high)
                return high;
            high = next;
        }
    }
    std::uint64_t low = 1;
    while (high - low > 1) {
        const auto mid = low + (high - low) / 2;
        const auto bound = value / mid;
        std::uint64_t term = 1, i = 0;
        while (i < degree && term <= bound) {
            term *= mid;
            ++i;
        }
        (i == degree ? low : high) = mid;
    }
    return low;
}

template<unsigned degree>
BigINT rootLarge(const BigINT& value, std::size_t digits) {
    static_assert(degree == 2 || degree == 3);
    // 取 17 至 19 位上界前缀 剩余位数是 degree 的整倍数
    const std::size_t shift = (digits - 17) / degree;
    const auto prefix = DecimalAccess::leadingMagnitude(value, shift * degree);
    BigINT estimate = DecimalAccess::shift(BigINT(rootNative(prefix, degree) + 1), shift);
    while (true) {
        BigINT denominator;
        if constexpr (degree == 3)
            denominator = estimate * estimate;
        BigINT next = value / (degree == 2 ? estimate : denominator);
        if constexpr (degree == 3)
            next += estimate + estimate;
        else
            next += estimate;
        DecimalAccess::divideMagnitudeByLimb(next, degree);
        if (next >= estimate)
            return estimate;
        estimate = std::move(next);
    }
}

// 指数超出机器整数范围时 逐位计算 result^10 * base^digit
// 乘法由调用方提供：可计算原值 也可在每一步先取模
template<class Multiply>
BigINT powerDecimal(const BigINT& base, std::string_view exponent, Multiply multiply) {
    std::array<BigINT, 10> powers;
    powers[1] = base;
    const int largest = *std::max_element(exponent.begin(), exponent.end()) - '0';
    for (int i = 2; i <= largest; ++i)
        powers[i] = multiply(powers[i - 1], base);
    BigINT result = powers[exponent.front() - '0'];
    for (const char digit : exponent.substr(1)) {
        const BigINT square = multiply(result, result);
        const BigINT fourth = multiply(square, square);
        const BigINT eighth = multiply(fourth, fourth);
        result = multiply(eighth, square);
        if (digit != '0')
            result = multiply(result, powers[digit - '0']);
    }
    return result;
}

} // namespace detail

// 符号和基础运算；整数没有带符号的零
inline BigINT abs(const BigINT& value) {
    BigINT result = value;
    if (detail::DecimalAccess::isNegative(result))
        detail::DecimalAccess::negate(result);
    return result;
}

inline BigINT fabs(const BigINT& value) {
    return bigint::abs(value);
}

inline BigINT copysign(const BigINT& magnitude, const BigINT& sign) {
    BigINT result = magnitude;
    if (detail::DecimalAccess::isNegative(magnitude) != detail::DecimalAccess::isNegative(sign))
        detail::DecimalAccess::negate(result);
    return result;
}

inline BigINT fdim(const BigINT& left, const BigINT& right) {
    return left > right ? left - right : BigINT(0);
}

inline BigINT fmin(const BigINT& left, const BigINT& right) {
    return left < right ? left : right;
}

inline BigINT fmax(const BigINT& left, const BigINT& right) {
    return left > right ? left : right;
}

inline BigINT fma(const BigINT& left, const BigINT& right, const BigINT& addend) {
    return left * right + addend;
}

// 结果初始化为 base（对应指数最高位的 1） 再扫描剩余位；零次幂返回 1
inline BigINT fastPow(const BigINT& base, std::uint64_t exp) {
    if (exp == 0)
        return BigINT(1);
    if (base.isZero())
        return BigINT(0);
    if (detail::DecimalAccess::singleLimbMagnitude(base) == 1)
        return BigINT(detail::DecimalAccess::isNegative(base) && (exp & 1) != 0 ? -1 : 1);
    return detail::powerBinary(base, exp, [](const BigINT& left, const BigINT& right) {
        return left * right;
    });
}

// 先拦截负的有符号指数 避免隐式转换成很大的无符号整数
template<class Integer>
    requires (std::is_integral_v<Integer> && std::is_signed_v<Integer>)
inline BigINT fastPow(const BigINT& base, Integer exp) {
    if (exp < 0)
        throw std::domain_error("BigINT power requires a nonnegative exponent");
    return fastPow(base, static_cast<std::uint64_t>(exp));
}

// 指数为非负 BigINT；能放入 uint64_t 时走快速幂 否则按十进制指数计算
inline BigINT pow(const BigINT& base, const BigINT& exponent) {
    if (exponent < 0)
        throw std::domain_error("BigINT power requires a nonnegative exponent");
    if (exponent.isZero() || base == 1)
        return BigINT(1);
    if (base.isZero())
        return BigINT(0);
    if (base == -1)
        return BigINT(detail::DecimalAccess::isOdd(exponent) ? -1 : 1);
    std::uint64_t nativeExponent;
    if (detail::DecimalAccess::tryNative(exponent, nativeExponent))
        return fastPow(base, nativeExponent);
    return detail::powerDecimal(base, exponent.toString(), [](const BigINT& left, const BigINT& right) {
        return left * right;
    });
}

inline BigINT exp2(const BigINT& exponent) {
    return bigint::pow(2, exponent);
}

// 整数 n 次根：非负数向下取整 负数只允许奇数次根并向零截断
inline BigINT iroot(const BigINT& value, const BigINT& degree) {
    using detail::DecimalAccess;
    if (degree.isZero() || DecimalAccess::isNegative(degree))
        throw std::domain_error("BigINT root requires a positive degree");
    if (DecimalAccess::singleLimbMagnitude(degree) == 1)
        return value;
    const bool negative = DecimalAccess::isNegative(value);
    if (negative && !DecimalAccess::isOdd(degree))
        throw std::domain_error("BigINT even root of a negative value");
    std::uint64_t nativeDegree = 0, magnitude;
    const bool native = DecimalAccess::tryNative(degree, nativeDegree);
    if (DecimalAccess::tryMagnitude(value, magnitude)) {
        BigINT result(detail::rootNative(magnitude, native ? nativeDegree : std::uint64_t{64}));
        if (negative)
            DecimalAccess::negate(result);
        return result;
    }
    const auto digits = value.digitCount();
    if (nativeDegree == 2)
        return detail::rootLarge<2>(value, digits);
    if (nativeDegree == 3) {
        if (!negative)
            return detail::rootLarge<3>(value, digits);
        BigINT result = detail::rootLarge<3>(-value, digits);
        DecimalAccess::negate(result);
        return result;
    }
    if (degree >= BigINT(digits) * 4)
        return BigINT(negative ? -1 : 1);

    // 十进制位数给出根的初始上界 次数较大时二分 其余用整数 Newton 迭代
    const std::size_t estimateDigits = native ? static_cast<std::size_t>(1 + (digits - 1) / nativeDegree) : 1;
    BigINT estimate = detail::DecimalAccess::decimalPower(estimateDigits);
    const BigINT absolute = bigint::abs(value);
    if (degree > BigINT(estimateDigits) * 4) {
        BigINT low(1);
        while (estimate - low > 1) {
            BigINT middle = low + estimate;
            detail::DecimalAccess::divideMagnitudeByLimb(middle, 2);
            if (bigint::pow(middle, degree) <= absolute)
                low = std::move(middle);
            else
                estimate = std::move(middle);
        }
        if (negative)
            detail::DecimalAccess::negate(low);
        return low;
    }
    const BigINT preceding = degree - 1;
    while (true) {
        const BigINT denominator = bigint::pow(estimate, preceding);
        BigINT next = (estimate * preceding + absolute / denominator) / degree;
        if (next >= estimate) {
            if (negative)
                detail::DecimalAccess::negate(estimate);
            return estimate;
        }
        estimate = std::move(next);
    }
}

inline BigINT sqrt(const BigINT& value) {
    return bigint::iroot(value, 2);
}

inline BigINT cbrt(const BigINT& value) {
    return bigint::iroot(value, 3);
}

// 平方和的平方根取整数下界
inline BigINT hypot(const BigINT& a, const BigINT& b) {
    return bigint::sqrt(a * a + b * b);
}

inline BigINT hypot(const BigINT& a, const BigINT& b, const BigINT& c) {
    return bigint::sqrt(a * a + b * b + c * c);
}

// 正整数的十进制对数向下取整 恰好是十进制位数减一
inline BigINT log10(const BigINT& value) {
    if (value <= 0)
        throw std::domain_error("BigINT logarithm requires a positive value");
    return BigINT(value.digitCount() - 1);
}

// 求最大的整数 k 使 base^k <= value；底数必须大于 1
inline BigINT ilog(const BigINT& value, const BigINT& base) {
    using detail::DecimalAccess;
    const auto baseLimb = DecimalAccess::singleLimbMagnitude(base);
    if (value.isZero() || DecimalAccess::isNegative(value) || base.isZero()
        || DecimalAccess::isNegative(base) || baseLimb == 1)
        throw std::domain_error("BigINT logarithm requires a positive value and a base greater than one");
    if (baseLimb == 10)
        return BigINT(value.digitCount() - 1);
    if (value < base)
        return BigINT(0);
    std::uint64_t nativeValue;
    if (DecimalAccess::tryMagnitude(value, nativeValue)) {
        if (baseLimb == 2)
            return BigINT(std::bit_width(nativeValue) - 1);
        std::uint64_t nativeBase;
        if (DecimalAccess::tryMagnitude(base, nativeBase)) {
            unsigned exponent = 0;
            do {
                nativeValue /= nativeBase;
                ++exponent;
            } while (nativeValue >= nativeBase);
            return BigINT(exponent);
        }
    }

    const std::size_t halfDigits = (value.digitCount() - 1) / 2;
    std::vector<BigINT> powers{base};
    while (powers.back().digitCount() - 1 <= halfDigits) {
        BigINT next = powers.back() * powers.back();
        if (next > value)
            break;
        powers.push_back(std::move(next));
    }
    // 从最大的平方幂开始试除 依次确定 k 的二进制位
    BigINT remaining = value;
    std::size_t exponent = 0;
    for (auto it = powers.rbegin(); it != powers.rend(); ++it) {
        // 计数通常能放在 size_t 只在理论上的极大值处转回 BigINT
        if (exponent > (std::numeric_limits<std::size_t>::max)() / 2) {
            BigINT wide(exponent);
            for (; it != powers.rend(); ++it) {
                wide += wide;
                if (remaining >= *it) {
                    remaining /= *it;
                    ++wide;
                }
            }
            return wide;
        }
        exponent *= 2;
        if (remaining >= *it) {
            remaining /= *it;
            ++exponent;
        }
    }
    return BigINT(exponent);
}

inline BigINT log2(const BigINT& value) {
    return bigint::ilog(value, 2);
}

// 与 % 一样 按向零截断的商求余
inline BigINT fmod(const BigINT& value, const BigINT& divisor) {
    return value % divisor;
}

// 按最接近的整数商求余；距离相同时取偶数商
inline BigINT remainder(const BigINT& value, const BigINT& divisor) {
    auto [quotient, rest] = BigINT::divmod(value, divisor);
    if (rest.isZero())
        return rest;
    const bool negative = detail::DecimalAccess::isNegative(rest);
    const BigINT gap = negative == detail::DecimalAccess::isNegative(divisor) ? divisor - rest : divisor + rest;
    const auto order = detail::DecimalAccess::compareMagnitude(rest, gap);
    if (order > 0 || (order == 0 && detail::DecimalAccess::isOdd(quotient))) {
        if (negative == detail::DecimalAccess::isNegative(divisor))
            rest -= divisor;
        else
            rest += divisor;
    }
    return rest;
}

// 输入已经是整数 floor、ceil、trunc 和 round 都原样返回
inline BigINT floor(const BigINT& value) {
    return value;
}

inline BigINT ceil(const BigINT& value) {
    return value;
}

inline BigINT trunc(const BigINT& value) {
    return value;
}

inline BigINT round(const BigINT& value) {
    return value;
}

// 大数尝试批量验证欧几里得商 失败则按原算法精确取余
inline BigINT gcd(BigINT left, BigINT right) {
    using detail::DecimalAccess;
    while (!right.isZero()) {
        std::uint64_t a, b;
        if (DecimalAccess::tryMagnitude(right, b)) {
            if (DecimalAccess::tryMagnitude(left, a))
                return BigINT(std::gcd(a, b));
            if (const auto limb = DecimalAccess::singleLimbMagnitude(right))
                return BigINT(std::gcd(DecimalAccess::magnitudeRemainder(left, limb), limb));
        }
        if (!DecimalAccess::reduceGcd(left, right)) {
            left %= right;
            std::swap(left, right);
        }
    }
    if (DecimalAccess::isNegative(left))
        DecimalAccess::negate(left);
    return left;
}

inline BigINT lcm(const BigINT& left, const BigINT& right) {
    if (left.isZero() || right.isZero())
        return BigINT(0);
    BigINT result = left / bigint::gcd(left, right) * right;
    if (detail::DecimalAccess::isNegative(result))
        detail::DecimalAccess::negate(result);
    return result;
}

// 模幂要求非负指数及正模数 在每次乘法后取模 结果落在 [0, modulus)
inline BigINT powmod(const BigINT& base, const BigINT& exponent, const BigINT& modulus) {
    using detail::DecimalAccess;
    if (DecimalAccess::isNegative(exponent) || modulus.isZero() || DecimalAccess::isNegative(modulus))
        throw std::domain_error("BigINT modular power requires a nonnegative exponent and a positive modulus");
    if (DecimalAccess::singleLimbMagnitude(modulus) == 1)
        return BigINT(0);
    if (exponent.isZero())
        return BigINT(1);
    std::uint64_t nativeExponent = 0;
    const bool native = DecimalAccess::tryNative(exponent, nativeExponent);
    std::uint32_t width;
    // 两个小模数余量的乘积总能在 uint64_t 内精确表示
    if (DecimalAccess::tryNative(modulus, width)) {
        std::uint64_t magnitude = 0;
        if (!DecimalAccess::tryMagnitude(base, magnitude)) {
            if (width < detail::BASE)
                magnitude = DecimalAccess::magnitudeRemainder(base, width);
            else
                DecimalAccess::tryMagnitude(base % modulus, magnitude);
        }
        const auto residue = magnitude % width;
        const auto factor = DecimalAccess::isNegative(base) && residue != 0 ? width - residue : residue;
        if (factor <= 1 || native)
            return BigINT(factor <= 1 ? factor : detail::modPow(factor, nativeExponent, width));
        // 大指数仍按十进制逐位计算 模乘在本机字长内完成
        const std::string digits = exponent.toString();
        std::array<std::uint64_t, 10> powers{1, factor};
        for (std::size_t i = 2; i < powers.size(); ++i)
            powers[i] = powers[i - 1] * factor % width;
        std::uint64_t result = 1;
        for (const char digit : digits)
            result = detail::modPow(result, 10, width) * powers[digit - '0'] % width;
        return BigINT(result);
    }
    BigINT factor = base % modulus;
    if (DecimalAccess::isNegative(factor))
        factor += modulus;
    if (factor.isZero() || DecimalAccess::singleLimbMagnitude(factor) == 1)
        return factor;
    const auto multiply = [&modulus](const BigINT& left, const BigINT& right) {
        return left * right % modulus;
    };
    if (native)
        return detail::powerBinary(factor, nativeExponent, multiply);
    return detail::powerDecimal(factor, exponent.toString(), multiply);
}

} // namespace bigint

#endif
