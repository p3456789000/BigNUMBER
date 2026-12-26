#ifndef BIGFLOATMATH_HPP_INCLUDED
#define BIGFLOATMATH_HPP_INCLUDED

#include "bigfloat.hpp"
#include "../BigINT/bigintmath.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>

namespace bigfloat {

namespace detail {

struct PowerTerm {
    BigINT coefficient;
    DecimalScale exponent;
};

// 用保护位限制中间系数的位数 指数运算始终保持精确
inline PowerTerm multiplyPowerTerms(const PowerTerm& left, const PowerTerm& right, std::size_t precision) {
    BigINT coefficient = left.coefficient * right.coefficient;
    auto exponent = left.exponent + right.exponent;
    exponent.offset(DecimalAccess::roundAndNormalize(coefficient, precision));
    return {std::move(coefficient), std::move(exponent)};
}

inline PowerTerm decimalPower(const PowerTerm& base, std::string_view exponent, std::size_t precision) {
    std::array<PowerTerm, 10> powers;
    powers[1] = base;
    const auto largest = static_cast<std::size_t>(*std::max_element(exponent.begin(), exponent.end()) - '0');
    for (std::size_t i = 2; i <= largest; ++i)
        powers[i] = multiplyPowerTerms(powers[i - 1], base, precision);
    PowerTerm result = powers[static_cast<std::size_t>(exponent.front() - '0')];
    for (const char digit : exponent.substr(1)) {
        const auto square = multiplyPowerTerms(result, result, precision);
        const auto fourth = multiplyPowerTerms(square, square, precision);
        const auto eighth = multiplyPowerTerms(fourth, fourth, precision);
        result = multiplyPowerTerms(eighth, square, precision);
        if (digit != '0')
            result = multiplyPowerTerms(result, powers[static_cast<std::size_t>(digit - '0')], precision);
    }
    return result;
}

inline BigFLOAT integerPower(const BigFLOAT& base, std::uint64_t count, bool inverse = false,
    const BigINT* wideExponent = nullptr) {
    const auto precision = base.precision();
    if (count == 0 && !wideExponent)
        return BigFLOAT(1, precision);
    if (base.isZero()) {
        if (inverse)
            throw std::domain_error("BigFLOAT zero cannot have a negative exponent");
        return BigFLOAT(0, precision);
    }
    if (!wideExponent && count == 1)
        return inverse ? BigFLOAT(1, precision).divide(base, precision) : base;
    const bool negative = base.isNegative() && (wideExponent ? DecimalAccess::isOdd(*wideExponent) : (count & 1) != 0);
    const auto scale = [&]() -> DecimalScale {
        if (base.exponent().isZero())
            return 0;
        if (wideExponent)
            return base.exponent() * *wideExponent;
        DecimalScale result(base.exponent() * BigINT(count));
        if (inverse)
            result.negate();
        return result;
    };
    if (DecimalAccess::singleLimbMagnitude(base.coefficient()) == 1)
        return FloatAccess::fromRaw(BigINT(negative ? -1 : 1), scale(), precision);

    const auto exactBudget = (std::max)(precision, std::size_t{4096});
    if (!wideExponent && count <= exactBudget / base.coefficient().digitCount()) {
        BigINT coefficient = bigint::fastPow(base.coefficient(), count);
        if (inverse)
            return FloatAccess::ratio(1, std::move(coefficient), scale(), precision);
        return FloatAccess::fromRaw(std::move(coefficient), scale(), precision);
    }

    // 大指数幂保留原有保护位数量和舍入次序 不展开完整整数系数
    const auto digits = wideExponent ? wideExponent->digitCount() : BigINT(count).digitCount();
    if (digits > (std::numeric_limits<std::size_t>::max)() - 8
        || precision > (std::numeric_limits<std::size_t>::max)() - digits - 8)
        throw std::length_error("BigFLOAT precision overflow");
    const auto work = precision + digits + 8;
    const PowerTerm factor{positiveMagnitude(base.coefficient()), base.exponent()};
    PowerTerm result;
    if (wideExponent) {
        const std::string token = wideExponent->toString();
        result = decimalPower(factor, std::string_view(token).substr(inverse ? 1 : 0), work);
    } else {
        result = bigint::detail::powerBinary(factor, count, [work](const PowerTerm& left, const PowerTerm& right) {
            return multiplyPowerTerms(left, right, work);
        });
    }
    if (negative)
        DecimalAccess::negate(result.coefficient);
    if (inverse) {
        result.exponent.negate();
        return FloatAccess::ratio(1, std::move(result.coefficient), std::move(result.exponent), precision);
    }
    return FloatAccess::fromRaw(std::move(result.coefficient), std::move(result.exponent), precision);
}

inline BigFLOAT integerPower(const BigFLOAT& base, const BigINT& exponent) {
    const bool inverse = DecimalAccess::isNegative(exponent);
    std::uint64_t count;
    if (DecimalAccess::tryMagnitude(exponent, count))
        return integerPower(base, count, inverse);
    return integerPower(base, 0, inverse, &exponent);
}

inline BigINT positivePower(const BigINT& base, unsigned degree) {
    const BigINT square = base * base;
    return degree == 2 ? square : square * base;
}

// 以目标精度的末位为单位 精确判断根在舍入中点的哪一侧
// 平方和中省略的极小正尾项只可能把恰好位于中点的根推到中点上方
inline BigFLOAT rootRounded(BigINT magnitude, const BigINT& exponent, std::size_t precision,
    unsigned degree, bool negative = false, bool tail = false) {
    checkPrecision(precision);
    const auto leadingDigits = magnitude.digitCount() - 1;
    DecimalScale place(exponent);
    place.offset(leadingDigits);
    const auto residue = place.divideFloor(degree);
    place.offset(precision - 1, true);
    // floor((exponent + leadingDigits) / degree) 的余数消去两个大指数的差
    auto units = precision - 1;
    std::size_t shift = 0, drop = 0;
    if (units <= ((std::numeric_limits<std::size_t>::max)() - residue) / degree) {
        units = units * degree + residue;
        if (units >= leadingDigits)
            shift = units - leadingDigits;
        else
            drop = leadingDigits - units;
    } else {
        shift = shiftCount(BigINT(units) * degree + residue - leadingDigits);
    }
    BigINT integral;
    if (drop != 0) {
        integral = magnitude;
        DecimalAccess::truncate(integral, drop);
    } else {
        DecimalAccess::shiftInPlace(magnitude, shift);
        integral = std::move(magnitude);
    }
    BigINT root = bigint::iroot(integral, degree);
    const BigINT midpoint = positivePower(root + root + 1, degree);
    const BigINT target = (drop != 0 ? magnitude : integral) * (1u << degree);
    int order;
    if (drop == 0) {
        order = DecimalAccess::compareMagnitude(target, midpoint);
    } else {
        // 比较带十进制移位的中点 不给中点实际补零
        const auto targetDigits = target.digitCount(), midpointDigits = midpoint.digitCount();
        if (targetDigits < midpointDigits || targetDigits - midpointDigits < drop)
            order = -1;
        else if (targetDigits - midpointDigits > drop)
            order = 1;
        else
            order = DecimalAccess::comparePadded(target, midpoint);
    }
    if (order > 0 || (order == 0 && (tail || DecimalAccess::isOdd(root))))
        ++root;
    if (negative)
        DecimalAccess::negate(root);
    return FloatAccess::fromRaw(std::move(root), std::move(place), precision);
}

struct SquareTerm {
    BigINT coefficient;
    BigINT exponent;
    BigINT position;
};

template<std::size_t count>
inline BigFLOAT norm(const std::array<const BigFLOAT*, count>& inputs) {
    std::size_t precision = 1, used = 0;
    std::array<const BigFLOAT*, count> nonzero;
    for (const BigFLOAT* value : inputs) {
        precision = (std::max)(precision, value->precision());
        if (!value->isZero())
            nonzero[used++] = value;
    }
    if (used == 0)
        return BigFLOAT(0, precision);
    if (used == 1)
        return nonzero[0]->isNegative() ? -nonzero[0]->rounded(precision) : nonzero[0]->rounded(precision);
    std::array<SquareTerm, count> terms;
    for (std::size_t i = 0; i < used; ++i) {
        const auto& value = *nonzero[i];
        auto& term = terms[i];
        term.coefficient = value.coefficient() * value.coefficient();
        term.exponent = DecimalScale::combine(value.exponent(), value.exponent()).take();
        term.position = adjustedExponent(term.coefficient, term.exponent);
    }
    std::sort(terms.begin(), terms.begin() + used, [](const SquareTerm& a, const SquareTerm& b) {
        return a.position > b.position;
    });
    BigINT coefficient = std::move(terms[0].coefficient);
    BigINT exponent = std::move(terms[0].exponent);
    bool tail = false;
    for (std::size_t i = 1; i < used; ++i) {
        const auto& term = terms[i];
        if (term.position < exponent) {
            DecimalScale place(exponent);
            place.offset(coefficient.digitCount() - 1);
            place.divideFloor(2);
            place.offset(precision - 1, true);
            const BigINT unit = (place + place).take();
            if (term.position + 1 < (std::min)(exponent, unit)) {
                tail = true;
                break;
            }
        }
        if (exponent == term.exponent) {
            coefficient += term.coefficient;
        } else if (exponent < term.exponent) {
            coefficient += shift10(term.coefficient, shiftCount(term.exponent - exponent));
        } else {
            DecimalAccess::shiftInPlace(coefficient, shiftCount(exponent - term.exponent));
            coefficient += term.coefficient;
            exponent = term.exponent;
        }
    }
    return rootRounded(std::move(coefficient), exponent, precision, 2, false, tail);
}

} // 命名空间 detail

inline BigFLOAT abs(const BigFLOAT& value) {
    return value.isNegative() ? -value : value;
}

inline BigFLOAT fabs(const BigFLOAT& value) {
    return bigfloat::abs(value);
}

inline BigFLOAT copysign(const BigFLOAT& magnitude, const BigFLOAT& sign) {
    return magnitude.isNegative() != sign.isNegative() ? -magnitude : magnitude;
}

inline BigFLOAT fdim(const BigFLOAT& left, const BigFLOAT& right) {
    return left > right ? left - right : BigFLOAT(0, (std::max)(left.precision(), right.precision()));
}

inline BigFLOAT fmin(const BigFLOAT& left, const BigFLOAT& right) {
    return left < right ? left : right;
}

inline BigFLOAT fmax(const BigFLOAT& left, const BigFLOAT& right) {
    return left > right ? left : right;
}

inline BigFLOAT fma(const BigFLOAT& left, const BigFLOAT& right, const BigFLOAT& addend) {
    const auto precision = (std::max)({left.precision(), right.precision(), addend.precision()});
    if (left.isZero() || right.isZero())
        return addend.rounded(precision);
    auto coefficient = left.coefficient() * right.coefficient();
    auto exponent = detail::DecimalScale::combine(left.exponent(), right.exponent());
    if (addend.isZero())
        return detail::FloatAccess::fromRaw(std::move(coefficient), std::move(exponent), precision);
    return detail::FloatAccess::sum(coefficient, std::move(exponent).take(), addend.coefficient(), addend.exponent(), precision);
}

inline BigFLOAT fastPow(const BigFLOAT& base, std::uint64_t exponent) {
    return detail::integerPower(base, exponent);
}

template<class Integer> requires (std::is_integral_v<Integer> && std::is_signed_v<Integer>)
inline BigFLOAT fastPow(const BigFLOAT& base, Integer exponent) {
    const auto bits = static_cast<std::uint64_t>(exponent);
    return detail::integerPower(base, exponent < 0 ? 0 - bits : bits, exponent < 0);
}

inline BigFLOAT pow(const BigFLOAT& base, const BigINT& exponent) {
    return detail::integerPower(base, exponent);
}

inline BigFLOAT exp2(const BigINT& exponent, std::size_t precision = default_precision()) {
    return bigfloat::pow(BigFLOAT(2, precision), exponent);
}

inline BigFLOAT sqrt(const BigFLOAT& value, std::size_t precision) {
    if (value.isNegative())
        throw std::domain_error("BigFLOAT square root of a negative value");
    if (value.isZero())
        return value.rounded(precision);
    return detail::rootRounded(value.coefficient(), value.exponent(), precision, 2);
}

inline BigFLOAT sqrt(const BigFLOAT& value) {
    return bigfloat::sqrt(value, value.precision());
}

inline BigFLOAT cbrt(const BigFLOAT& value, std::size_t precision) {
    if (value.isZero())
        return value.rounded(precision);
    return detail::rootRounded(detail::positiveMagnitude(value.coefficient()), value.exponent(),
        precision, 3, value.isNegative());
}

inline BigFLOAT cbrt(const BigFLOAT& value) {
    return bigfloat::cbrt(value, value.precision());
}

inline BigFLOAT hypot(const BigFLOAT& left, const BigFLOAT& right) {
    return detail::norm(std::array{&left, &right});
}

inline BigFLOAT hypot(const BigFLOAT& a, const BigFLOAT& b, const BigFLOAT& c) {
    return detail::norm(std::array{&a, &b, &c});
}

inline BigFLOAT trunc(const BigFLOAT& value) {
    return value.isInteger() ? value : BigFLOAT(value.truncToInteger(), value.precision());
}

inline BigFLOAT floor(const BigFLOAT& value) {
    if (value.isInteger())
        return value;
    BigINT integer = value.truncToInteger();
    if (value.isNegative())
        --integer;
    return detail::FloatAccess::fromRaw(std::move(integer), 0, value.precision());
}

inline BigFLOAT ceil(const BigFLOAT& value) {
    if (value.isInteger())
        return value;
    BigINT integer = value.truncToInteger();
    if (!value.isNegative())
        ++integer;
    return detail::FloatAccess::fromRaw(std::move(integer), 0, value.precision());
}

inline BigFLOAT round(const BigFLOAT& value) {
    if (value.isInteger())
        return value;
    using detail::DecimalAccess;
    std::uint64_t drop;
    if (!DecimalAccess::tryMagnitude(value.exponent(), drop) || drop > value.coefficient().digitCount())
        return BigFLOAT(0, value.precision());
    const auto digits = static_cast<std::size_t>(drop);
    const int order = DecimalAccess::compareDiscardedToHalf(value.coefficient(), digits);
    BigINT integer = value.coefficient();
    DecimalAccess::truncate(integer, digits);
    if (order > 0 || (order == 0 && DecimalAccess::isOdd(integer))) {
        if (value.isNegative())
            --integer;
        else
            ++integer;
    }
    return detail::FloatAccess::fromRaw(std::move(integer), 0, value.precision());
}

inline BigFLOAT fmod(const BigFLOAT& value, const BigFLOAT& divisor) {
    return value % divisor;
}

inline BigFLOAT remainder(const BigFLOAT& value, const BigFLOAT& divisor) {
    return detail::FloatAccess::nearestRemainder(value, divisor);
}

// 返回 log10(value) 向下取整后的精确整数 不计算小数部分
inline BigINT ilog10(const BigFLOAT& value) {
    if (value.isZero() || value.isNegative())
        throw std::domain_error("BigFLOAT logarithm requires a positive value");
    detail::DecimalScale scale(value.exponent());
    scale.offset(value.coefficient().digitCount() - 1);
    return std::move(scale).take();
}

} // 命名空间 bigfloat

#endif
