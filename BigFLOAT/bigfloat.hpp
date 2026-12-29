#ifndef BIGFLOAT_HPP_INCLUDED
#define BIGFLOAT_HPP_INCLUDED

#include "../BigINT/bigintmath.hpp"

#include <algorithm>
#include <charconv>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <ios>
#include <istream>
#include <limits>
#include <ostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>

namespace bigfloat {

using bigint::BigINT;
using bigint::out_of_memory;
inline constexpr std::size_t DEFAULT_PRECISION = 100;

inline void set_max_memory(std::size_t max_memory = bigint::default_max_memory) {
    bigint::set_max_memory(max_memory);
}

inline std::size_t max_memory() noexcept {
    return bigint::max_memory();
}

inline std::size_t max_memory_bytes() noexcept {
    return bigint::max_memory_bytes();
}

namespace detail {

using bigint::detail::DecimalAccess;
inline constinit thread_local std::size_t defaultPrecision = DEFAULT_PRECISION;

inline void checkPrecision(std::size_t precision) {
    if (precision == 0)
        throw std::invalid_argument("BigFLOAT precision must be positive");
}

inline int streamPrecisionIndex() {
    static const int index = std::ios_base::xalloc();
    return index;
}

struct StreamPrecision {
    int digits;

    friend std::ostream& operator<<(std::ostream& stream, StreamPrecision setting) {
        stream.iword(streamPrecisionIndex()) = 1;
        stream.precision(setting.digits);
        return stream;
    }
};

// 仅在确实需要移动系数数块时才把位数转换为本机大小
inline std::size_t shiftCount(const BigINT& amount) {
    std::size_t count = 0;
    if (!DecimalAccess::tryNative(amount, count))
        throw std::length_error("BigFLOAT decimal shift exceeds addressable size");
    return count;
}

// 本机整数只保存能精确表示的中间指数 最终仍返回 BigINT
class DecimalScale {
    using Native = std::int64_t;
    static constexpr Native Min = (std::numeric_limits<Native>::min)();
    static constexpr Native Max = (std::numeric_limits<Native>::max)();

    Native small_ = 0;
    BigINT wide_;

    static bool tryAdd(Native a, Native b, Native& result) noexcept {
        if ((b > 0 && a > Max - b) || (b < 0 && a < Min - b))
            return false;
        result = a + b;
        return true;
    }

    static bool trySubtract(Native a, Native b, Native& result) noexcept {
        if ((b > 0 && a < Min + b) || (b < 0 && a > Max + b))
            return false;
        result = a - b;
        return true;
    }

public:
    DecimalScale(Native value = 0) noexcept : small_(value) {}

    DecimalScale(const BigINT& value) {
        if (!DecimalAccess::tryNative(value, small_))
            wide_ = value;
    }

    DecimalScale(BigINT&& value) noexcept {
        if (!DecimalAccess::tryNative(value, small_))
            wide_ = std::move(value);
    }

    static DecimalScale parse(std::string_view text) {
        if (!text.empty()) {
            auto token = text;
            if (token.front() == '+')
                token.remove_prefix(1);
            if (!token.empty() && !(token.front() == '-' && text.front() == '+')) {
                Native nativeValue;
                const auto end = token.data() + token.size();
                const auto parsed = std::from_chars(token.data(), end, nativeValue);
                if (parsed.ec == std::errc{} && parsed.ptr == end)
                    return nativeValue;
            }
        }
        return BigINT(text);
    }

    static DecimalScale combine(const BigINT& a, const BigINT& b, bool subtract = false) {
        Native x, y, result;
        if (DecimalAccess::tryNative(a, x) && DecimalAccess::tryNative(b, y)
            && (subtract ? trySubtract(x, y, result) : tryAdd(x, y, result)))
            return result;
        return subtract ? a - b : a + b;
    }

    friend DecimalScale operator+(const DecimalScale& a, const DecimalScale& b) {
        if (a.wide_.isZero() && b.wide_.isZero()) {
            Native result;
            if (tryAdd(a.small_, b.small_, result))
                return result;
            return BigINT(a.small_) + BigINT(b.small_);
        }
        if (a.wide_.isZero())
            return b.wide_ + BigINT(a.small_);
        if (b.wide_.isZero())
            return a.wide_ + BigINT(b.small_);
        return a.wide_ + b.wide_;
    }

    void negate() {
        if (!wide_.isZero()) {
            DecimalAccess::negate(wide_);
        } else if (small_ == Min) {
            wide_ = -BigINT(small_);
            small_ = 0;
        } else {
            small_ = -small_;
        }
    }

    void offset(std::size_t amount, bool subtract = false) {
        if (amount == 0)
            return;
        if (wide_.isZero()) {
            // 无符号差值精确给出到对应边界的距离 包括横跨整个有符号区间
            const auto bits = static_cast<std::uint64_t>(small_);
            const auto room = subtract ? bits - static_cast<std::uint64_t>(Min)
                                       : static_cast<std::uint64_t>(Max) - bits;
            if (amount <= room) {
                small_ = static_cast<Native>(subtract ? bits - amount : bits + amount);
                return;
            }
            wide_ = BigINT(small_);
            small_ = 0;
        }
        if (subtract)
            wide_ -= BigINT(amount);
        else
            wide_ += BigINT(amount);
    }

    // 同时返回非负余数 负指数也严格向下取整
    std::uint32_t divideFloor(std::uint32_t divisor) {
        if (wide_.isZero()) {
            const auto width = static_cast<Native>(divisor);
            const auto remainder = small_ % width;
            small_ /= width;
            if (remainder < 0)
                --small_;
            return static_cast<std::uint32_t>(remainder < 0 ? remainder + width : remainder);
        }
        const bool negative = DecimalAccess::isNegative(wide_);
        const auto remainder = DecimalAccess::divideMagnitudeByLimb(wide_, divisor);
        if (negative && remainder != 0) {
            --wide_;
            return divisor - remainder;
        }
        return remainder;
    }

    BigINT take() && {
        if (wide_.isZero())
            return BigINT(small_);
        return std::move(wide_);
    }
};

// 调用方已确认 higher >= lower 本机有符号指数的差最多占满 uint64_t
inline bool tryExponentGap(const BigINT& higher, const BigINT& lower, std::uint64_t& gap) noexcept {
    std::int64_t a, b;
    if (!DecimalAccess::tryNative(higher, a) || !DecimalAccess::tryNative(lower, b))
        return false;
    gap = static_cast<std::uint64_t>(a) - static_cast<std::uint64_t>(b);
    return true;
}

inline BigINT positiveMagnitude(const BigINT& value) {
    return DecimalAccess::isNegative(value) ? -value : value;
}

inline BigINT shift10(const BigINT& value, std::size_t digits) {
    return DecimalAccess::shift(value, digits);
}

inline BigINT adjustedExponent(const BigINT& coefficient, const BigINT& exponent) {
    return exponent + BigINT(coefficient.digitCount() - 1);
}

inline std::strong_ordering comparePadded(const BigINT& left, const BigINT& right) {
    return DecimalAccess::comparePadded(left, right) <=> 0;
}

inline BigINT nearestQuotient(const BigINT& numerator, const BigINT& denominator) {
    auto [quotient, remainder] = BigINT::divmod(numerator, denominator);
    const BigINT gap = denominator - remainder;
    if (remainder > gap || (remainder == gap && DecimalAccess::isOdd(quotient)))
        ++quotient;
    return quotient;
}

// 按模数计算十进制移位 不必按指数差实际补零
inline BigINT power10Mod(std::uint64_t remaining, const BigINT& modulus) {
    BigINT result = BigINT(1) % modulus;
    BigINT factor = BigINT(10) % modulus;
    while (remaining != 0 && !result.isZero()) {
        if (remaining & 1)
            result = result * factor % modulus;
        remaining >>= 1;
        if (remaining != 0)
            factor = factor * factor % modulus;
    }
    return result;
}

inline BigINT power10Mod(const BigINT& exponent, const BigINT& modulus) {
    std::uint64_t remaining;
    if (DecimalAccess::tryNative(exponent, remaining))
        return power10Mod(remaining, modulus);
    return bigint::powmod(10, exponent, modulus);
}

// 文本先舍入再构造系数 长输入无需为每个将被丢弃的数字分配数块
inline void roundDigits(std::string& digits, DecimalScale& exponent, std::size_t precision) {
    const auto first = digits.find_first_not_of('0');
    if (first == std::string::npos) {
        digits.clear();
        return;
    }
    digits.erase(0, first);
    std::size_t shift = 0;
    if (digits.size() > precision) {
        shift = digits.size() - precision;
        const char firstDiscarded = digits[precision];
        const bool beyondHalf = firstDiscarded == '5'
            && digits.find_first_not_of('0', precision + 1) != std::string::npos;
        const bool roundUp = firstDiscarded > '5' || beyondHalf
            || (firstDiscarded == '5' && (digits[precision - 1] - '0') % 2 != 0);
        digits.resize(precision);
        if (roundUp) {
            const auto i = digits.find_last_not_of('9');
            if (i == std::string::npos) {
                digits = "1";
                shift += precision;
            } else {
                ++digits[i];
                std::fill(digits.begin() + i + 1, digits.end(), '0');
            }
        }
    }
    const auto kept = digits.find_last_not_of('0') + 1;
    exponent.offset(shift + (digits.size() - kept));
    digits.resize(kept);
}

struct FloatAccess;

} // 命名空间 detail

inline std::size_t default_precision() noexcept {
    return detail::defaultPrecision;
}

template<class Integer>
    requires (std::is_integral_v<Integer> && !std::is_same_v<Integer, bool>)
inline void set_default_precision(Integer digits) {
    if (digits <= 0)
        throw std::invalid_argument("BigFLOAT precision must be positive");
    if constexpr (sizeof(Integer) > sizeof(std::size_t)) {
        if (static_cast<std::make_unsigned_t<Integer>>(digits) > (std::numeric_limits<std::size_t>::max)())
            throw std::length_error("BigFLOAT precision exceeds addressable size");
    }
    detail::defaultPrecision = static_cast<std::size_t>(digits);
}

// 显式启用当前流的显示精度 不改变 BigFLOAT 的计算精度
inline detail::StreamPrecision setprecision(int digits) {
    if (digits < 0)
        throw std::invalid_argument("BigFLOAT display precision must not be negative");
    return {digits};
}

inline std::ios_base& fullprecision(std::ios_base& stream) {
    stream.iword(detail::streamPrecisionIndex()) = -1;
    return stream;
}

// 数值为 coefficient × 10^exponent 系数和指数都用 BigINT 存储
// 非零系数不含末尾零 精度为正数 表示十进制有效位数
class BigFLOAT {
    BigINT coefficient_;
    BigINT exponent_;
    std::size_t precision_;

    friend struct detail::FloatAccess;

    struct PrecisionTag {};
    BigFLOAT(PrecisionTag, std::size_t precision) noexcept : precision_(precision) {}

    static BigFLOAT finishDigits(std::string digits, detail::DecimalScale exponent, std::size_t precision,
        bool negative) {
        BigFLOAT result(PrecisionTag{}, precision);
        detail::roundDigits(digits, exponent, precision);
        if (digits.empty())
            return result;
        result.exponent_ = std::move(exponent).take();
        result.coefficient_ = BigINT(std::string_view(digits));
        if (negative)
            detail::DecimalAccess::negate(result.coefficient_);
        return result;
    }

    static BigFLOAT finish(BigINT coefficient, detail::DecimalScale exponent, std::size_t precision,
        int tieDirection = 0) {
        detail::checkPrecision(precision);
        BigFLOAT result(PrecisionTag{}, precision);
        if (coefficient.isZero())
            return result;
        exponent.offset(detail::DecimalAccess::roundAndNormalize(coefficient, precision, tieDirection));
        result.exponent_ = std::move(exponent).take();
        result.coefficient_ = std::move(coefficient);
        return result;
    }

    static BigFLOAT parse(std::string_view text, std::size_t precision, bool exact) {
        detail::checkPrecision(precision);
        bool negative = false;
        if (!text.empty() && (text.front() == '+' || text.front() == '-')) {
            negative = text.front() == '-';
            text.remove_prefix(1);
        }
        const auto marker = text.find_first_of("eE");
        const auto mantissa = text.substr(0, marker);
        auto exponent = marker == std::string_view::npos ? detail::DecimalScale{}
            : detail::DecimalScale::parse(text.substr(marker + 1));
        bool point = false;
        std::size_t fractionalDigits = 0;
        bigint::detail::memory_reservation digit_reservation(mantissa.size());
        std::string digits;
        digits.reserve(mantissa.size());
        for (const char ch : mantissa) {
            if (ch == '.' && !point) {
                point = true;
            } else if (ch >= '0' && ch <= '9') {
                digits.push_back(ch);
                fractionalDigits += point;
            } else {
                throw std::invalid_argument("Invalid BigFLOAT literal");
            }
        }
        if (digits.empty())
            throw std::invalid_argument("Invalid BigFLOAT literal");
        if (exact) {
            const auto first = digits.find_first_not_of('0');
            if (first != std::string::npos)
                precision = (std::max)(precision, digits.find_last_not_of('0') - first + 1);
        }
        exponent.offset(fractionalDigits, true);
        return finishDigits(std::move(digits), std::move(exponent), precision, negative);
    }

    // 两项不重叠且间隔足够大时 较小项只可能改变中点的舍入方向
    static BigFLOAT addRounded(const BigINT& a, const BigINT& aExponent,
        const BigINT& b, const BigINT& bExponent, std::size_t precision, bool subtract = false) {
        if (a.isZero())
            return finish(subtract ? -b : b, bExponent, precision);
        if (b.isZero())
            return finish(a, aExponent, precision);
        const auto order = aExponent <=> bExponent;
        if (order == 0)
            return finish(subtract ? a - b : a + b, aExponent, precision);
        const BigINT& higher = order > 0 ? a : b;
        const BigINT& lower = order > 0 ? b : a;
        const BigINT& highExponent = order > 0 ? aExponent : bExponent;
        const BigINT& lowExponent = order > 0 ? bExponent : aExponent;
        const auto lowerDigits = lower.digitCount();
        std::uint64_t gap = 0;
        bool negligible = false;
        if (!detail::tryExponentGap(highExponent, lowExponent, gap)) {
            const BigINT delta = highExponent - lowExponent;
            if (!detail::DecimalAccess::tryNative(delta, gap)) {
                // 此时指数差大于所有可寻址的系数位数 仍精确判断相对目标精度的距离
                if (delta - BigINT(lowerDigits) + BigINT(higher.digitCount() - 1) <= precision)
                    throw std::length_error("BigFLOAT decimal shift exceeds addressable size");
                negligible = true;
            }
        }
        if (!negligible && gap >= lowerDigits) {
            const auto leading = higher.digitCount() - 1;
            negligible = leading > precision || gap - lowerDigits > precision - leading;
        }
        if (negligible) {
            const bool sameSign = detail::DecimalAccess::isNegative(higher) == detail::DecimalAccess::isNegative(lower);
            return finish(subtract && order < 0 ? -higher : higher, highExponent, precision, sameSign != subtract ? 1 : -1);
        }
        if (gap > (std::numeric_limits<std::size_t>::max)())
            throw std::length_error("BigFLOAT decimal shift exceeds addressable size");
        BigINT aligned = detail::shift10(higher, static_cast<std::size_t>(gap));
        if (subtract) {
            aligned -= lower;
            if (order < 0)
                detail::DecimalAccess::negate(aligned);
        } else {
            aligned += lower;
        }
        return finish(std::move(aligned), lowExponent, precision);
    }

    // 先定位商的最高位 再用一次精确的 divmod 求商和余数并舍入
    static BigFLOAT divideRounded(BigINT numerator, BigINT denominator, detail::DecimalScale exponent,
        std::size_t precision) {
        detail::checkPrecision(precision);
        if (denominator.isZero())
            throw std::domain_error("BigFLOAT division by zero");
        if (numerator.isZero())
            return finish(BigINT(0), 0, precision);
        const bool negativeNumerator = detail::DecimalAccess::isNegative(numerator);
        const bool negativeDenominator = detail::DecimalAccess::isNegative(denominator);
        const bool negative = negativeNumerator != negativeDenominator;
        if (negativeNumerator)
            detail::DecimalAccess::negate(numerator);
        if (negativeDenominator)
            detail::DecimalAccess::negate(denominator);
        if (detail::DecimalAccess::singleLimbMagnitude(denominator) == 1) {
            if (negative)
                detail::DecimalAccess::negate(numerator);
            return finish(std::move(numerator), std::move(exponent), precision);
        }
        if (numerator == denominator)
            return finish(BigINT(negative ? -1 : 1), std::move(exponent), precision);

        // 缩放位数为 places + denominatorDigits - numeratorDigits 只转换实际使用的位数
        const auto places = precision - 1 + (detail::comparePadded(numerator, denominator) < 0);
        const auto numeratorDigits = numerator.digitCount();
        const auto denominatorDigits = denominator.digitCount();
        std::size_t shift;
        bool shiftNumerator = true;
        if (denominatorDigits >= numeratorDigits) {
            const auto gap = denominatorDigits - numeratorDigits;
            if (gap > (std::numeric_limits<std::size_t>::max)() - places)
                throw std::length_error("BigFLOAT decimal shift exceeds addressable size");
            shift = places + gap;
        } else {
            const auto gap = numeratorDigits - denominatorDigits;
            shiftNumerator = places >= gap;
            shift = shiftNumerator ? places - gap : gap - places;
        }
        if (shift != 0) {
            if (shiftNumerator)
                detail::DecimalAccess::shiftInPlace(numerator, shift);
            else
                detail::DecimalAccess::shiftInPlace(denominator, shift);
            exponent.offset(shift, shiftNumerator);
        }
        if (const auto divisor = detail::DecimalAccess::singleLimbMagnitude(denominator)) {
            // 单块除数只需一次原地除法 用原生余数判断中点
            const auto remainder = detail::DecimalAccess::divideMagnitudeByLimb(numerator, divisor);
            const auto twice = 2 * remainder;
            if (twice > divisor || (twice == divisor && detail::DecimalAccess::isOdd(numerator)))
                ++numerator;
            if (negative)
                detail::DecimalAccess::negate(numerator);
            return finish(std::move(numerator), std::move(exponent), precision);
        }
        BigINT rounded = detail::nearestQuotient(numerator, denominator);
        if (negative)
            detail::DecimalAccess::negate(rounded);
        return finish(std::move(rounded), std::move(exponent), precision);
    }

    static BigFLOAT remainderImpl(const BigFLOAT& left, const BigFLOAT& right, bool nearest) {
        if (right.isZero())
            throw std::domain_error("BigFLOAT division by zero");
        const auto precision = (std::max)(left.precision_, right.precision_);
        if (left.isZero())
            return finish(BigINT(0), 0, precision);
        BigINT a = detail::positiveMagnitude(left.coefficient_);
        BigINT b = detail::positiveMagnitude(right.coefficient_);
        const auto order = left.exponent_ <=> right.exponent_;
        const BigINT& exponent = order > 0 ? right.exponent_ : left.exponent_;
        std::uint64_t shift = 0;
        if (order > 0) {
            const bool nativeGap = detail::tryExponentGap(left.exponent_, right.exponent_, shift);
            // 位移较小时直接除一次 最多额外补两个十进制数块
            constexpr std::uint64_t directShiftLimit = 2 * bigint::detail::BASE_DIG;
            if (nativeGap && shift <= directShiftLimit) {
                detail::DecimalAccess::shiftInPlace(a, static_cast<std::size_t>(shift));
            } else {
                // 模 2b 同时保留余数和截断商的奇偶性
                const BigINT modulus = nearest ? b + b : b;
                a %= modulus;
                if (!a.isZero()) {
                    const BigINT factor = nativeGap ? detail::power10Mod(shift, modulus)
                        : detail::power10Mod(left.exponent_ - right.exponent_, modulus);
                    a = a * factor % modulus;
                }
            }
        } else if (order < 0) {
            if (!detail::tryExponentGap(right.exponent_, left.exponent_, shift)
                && !detail::DecimalAccess::tryNative(right.exponent_ - left.exponent_, shift))
                return left.rounded(precision);
            if (shift > a.digitCount())
                return left.rounded(precision);
            detail::DecimalAccess::shiftInPlace(b, static_cast<std::size_t>(shift));
        }
        if (!nearest) {
            if (const auto divisor = detail::DecimalAccess::singleLimbMagnitude(b)) {
                const auto magnitude = detail::DecimalAccess::magnitudeRemainder(a, divisor);
                return finish(BigINT(left.isNegative() ? -static_cast<std::int32_t>(magnitude)
                                                       : static_cast<std::int32_t>(magnitude)), exponent, precision);
            }
        }
        auto [quotient, remainder] = BigINT::divmod(a, b);
        if (nearest) {
            const BigINT gap = b - remainder;
            if (remainder > gap || (remainder == gap && detail::DecimalAccess::isOdd(quotient)))
                remainder -= b;
        }
        if (left.isNegative())
            detail::DecimalAccess::negate(remainder);
        return finish(std::move(remainder), exponent, precision);
    }

    std::string formatDecimal(std::ios_base::fmtflags flags, std::size_t places) const {
        using std::ios_base;
        const auto mode = flags & ios_base::floatfield;
        const bool fixed = mode == ios_base::fixed;
        const bool scientific = mode == ios_base::scientific;
        const bool showpoint = (flags & ios_base::showpoint) != 0;
        const bool negative = isNegative();
        std::string digits = coefficient_.toString();
        if (negative)
            digits.erase(0, 1);
        detail::DecimalScale scale(exponent_);
        const std::size_t significant = scientific ? places + 1 : (std::max)(places, std::size_t{1});
        if (fixed) {
            // 按小数位舍入 若保留位数恰为零 则中点舍入到偶数零
            auto retained = scale;
            retained.offset(digits.size());
            retained.offset(places);
            const BigINT count = std::move(retained).take();
            std::size_t kept;
            if (detail::DecimalAccess::isNegative(count) || count.isZero()) {
                const bool up = count.isZero()
                    && (digits.front() > '5' || (digits.front() == '5' && digits.size() > 1));
                digits = up ? "1" : "0";
                scale = detail::DecimalScale{};
                if (up)
                    scale.offset(places, true);
            } else if (detail::DecimalAccess::tryNative(count, kept) && kept < digits.size()) {
                detail::roundDigits(digits, scale, kept);
            }
        } else if (digits.size() > significant) {
            detail::roundDigits(digits, scale, significant);
        }

        scale.offset(digits.size() - 1);
        const BigINT adjusted = std::move(scale).take();
        if (!fixed && (scientific || showpoint))
            digits.resize(significant, '0');

        if (scientific || (!fixed && (adjusted < -4 || adjusted >= significant))) {
            if (digits.size() > 1 || showpoint)
                digits.insert(1, 1, '.');
            digits += (flags & ios_base::uppercase) != 0 ? 'E' : 'e';
            const std::string exponentText = adjusted.toString();
            const bool minus = exponentText.front() == '-';
            digits += minus ? '-' : '+';
            if (exponentText.size() - minus == 1)
                digits += '0';
            digits.append(exponentText, static_cast<std::size_t>(minus), std::string::npos);
        } else {
            std::size_t fractional = 0;
            if (detail::DecimalAccess::isNegative(adjusted)) {
                const auto zeros = detail::shiftCount(-adjusted - 1);
                digits.insert(0, zeros, '0');
                fractional = digits.size();
                digits.insert(0, "0.");
            } else {
                const auto whole = detail::shiftCount(adjusted + 1);
                if (whole < digits.size()) {
                    fractional = digits.size() - whole;
                    digits.insert(whole, 1, '.');
                } else {
                    digits.resize(whole, '0');
                    if (showpoint || (fixed && places != 0))
                        digits += '.';
                }
            }
            if (fixed && places > fractional)
                digits.append(places - fractional, '0');
        }
        if (negative || (flags & ios_base::showpos) != 0)
            digits.insert(0, 1, negative ? '-' : '+');
        return digits;
    }

public:
    BigFLOAT() noexcept : BigFLOAT(PrecisionTag{}, default_precision()) {}
    BigFLOAT(const BigFLOAT&) = default;
    BigFLOAT& operator=(const BigFLOAT& other) {
        if (this != &other)
            *this = BigFLOAT(other);
        return *this;
    }

    BigFLOAT(BigFLOAT&& other) noexcept
        : coefficient_(std::move(other.coefficient_)), exponent_(std::move(other.exponent_)),
          precision_(other.precision_) {}

    BigFLOAT& operator=(BigFLOAT&& other) noexcept {
        if (this != &other) {
            coefficient_ = std::move(other.coefficient_);
            exponent_ = std::move(other.exponent_);
            precision_ = other.precision_;
        }
        return *this;
    }

    explicit BigFLOAT(std::string_view text) : BigFLOAT(parse(text, default_precision(), true)) {}
    BigFLOAT(std::string_view text, std::size_t precision) : BigFLOAT(parse(text, precision, false)) {}

    template<class Integer> requires std::is_integral_v<Integer>
    BigFLOAT(Integer value) : BigFLOAT(BigINT(value)) {}

    template<class Integer> requires std::is_integral_v<Integer>
    BigFLOAT(Integer value, std::size_t precision) : BigFLOAT(BigINT(value), precision) {}

    BigFLOAT(const BigINT& value)
        : BigFLOAT(finish(value, 0, (std::max)(default_precision(), value.digitCount()))) {}

    BigFLOAT(const BigINT& value, std::size_t precision) : BigFLOAT(finish(value, 0, precision)) {}

    static BigFLOAT fromParts(const BigINT& coefficient, const BigINT& exponent,
        std::size_t precision = default_precision()) {
        return finish(coefficient, exponent, precision);
    }

    template<class Integer> requires (std::is_integral_v<Integer> && sizeof(Integer) <= sizeof(std::uint64_t))
    static BigFLOAT fromParts(const BigINT& coefficient, Integer exponent,
        std::size_t precision = default_precision()) {
        if constexpr (std::is_unsigned_v<Integer> && sizeof(Integer) == sizeof(std::uint64_t)) {
            if (exponent > static_cast<std::uint64_t>((std::numeric_limits<std::int64_t>::max)()))
                return finish(coefficient, BigINT(exponent), precision);
        }
        return finish(coefficient, static_cast<std::int64_t>(exponent), precision);
    }

    const BigINT& coefficient() const noexcept { return coefficient_; }
    const BigINT& exponent() const noexcept { return exponent_; }
    std::size_t precision() const noexcept { return precision_; }
    bool isZero() const noexcept { return coefficient_.isZero(); }
    bool isNegative() const noexcept { return detail::DecimalAccess::isNegative(coefficient_); }
    bool isInteger() const noexcept { return !detail::DecimalAccess::isNegative(exponent_); }

    BigFLOAT rounded(std::size_t precision) const {
        if (precision < precision_)
            return finish(coefficient_, exponent_, precision);
        BigFLOAT copy = *this;
        copy.precision_ = precision;
        return copy;
    }

    BigINT truncToInteger() const {
        if (exponent_.isZero())
            return coefficient_;
        const bool negative = detail::DecimalAccess::isNegative(exponent_);
        std::uint64_t shift;
        if (!detail::DecimalAccess::tryMagnitude(exponent_, shift)) {
            if (negative)
                return BigINT(0);
            throw std::length_error("BigFLOAT integer result exceeds addressable size");
        }
        const auto digits = coefficient_.digitCount();
        if (!negative) {
            if (shift > (std::numeric_limits<std::size_t>::max)() - digits)
                throw std::length_error("BigFLOAT integer result exceeds addressable size");
            return detail::shift10(coefficient_, static_cast<std::size_t>(shift));
        }
        if (shift >= digits)
            return BigINT(0);
        BigINT result = coefficient_;
        detail::DecimalAccess::truncate(result, static_cast<std::size_t>(shift));
        return result;
    }

    BigFLOAT divide(const BigFLOAT& divisor, std::size_t precision) const {
        return divideRounded(coefficient_, divisor.coefficient_,
            detail::DecimalScale::combine(exponent_, divisor.exponent_, true), precision);
    }

    BigFLOAT operator+() const { return *this; }
    BigFLOAT operator-() const {
        BigFLOAT result = *this;
        detail::DecimalAccess::negate(result.coefficient_);
        return result;
    }

    friend BigFLOAT operator+(const BigFLOAT& left, const BigFLOAT& right) {
        return addRounded(left.coefficient_, left.exponent_, right.coefficient_, right.exponent_,
            (std::max)(left.precision_, right.precision_));
    }
    friend BigFLOAT operator-(const BigFLOAT& left, const BigFLOAT& right) {
        return addRounded(left.coefficient_, left.exponent_, right.coefficient_, right.exponent_,
            (std::max)(left.precision_, right.precision_), true);
    }
    friend BigFLOAT operator*(const BigFLOAT& left, const BigFLOAT& right) {
        return finish(left.coefficient_ * right.coefficient_, detail::DecimalScale::combine(left.exponent_, right.exponent_),
            (std::max)(left.precision_, right.precision_));
    }
    friend BigFLOAT operator/(const BigFLOAT& left, const BigFLOAT& right) {
        return left.divide(right, (std::max)(left.precision_, right.precision_));
    }
    friend BigFLOAT operator%(const BigFLOAT& left, const BigFLOAT& right) {
        return remainderImpl(left, right, false);
    }

    BigFLOAT& operator+=(const BigFLOAT& other) { return *this = *this + other; }
    BigFLOAT& operator-=(const BigFLOAT& other) { return *this = *this - other; }
    BigFLOAT& operator*=(const BigFLOAT& other) { return *this = *this * other; }
    BigFLOAT& operator/=(const BigFLOAT& other) { return *this = *this / other; }
    BigFLOAT& operator%=(const BigFLOAT& other) { return *this = *this % other; }

    BigFLOAT& operator++() { return *this += BigFLOAT(1, precision_); }
    BigFLOAT operator++(int) { BigFLOAT previous = *this; ++*this; return previous; }
    BigFLOAT& operator--() { return *this -= BigFLOAT(1, precision_); }
    BigFLOAT operator--(int) { BigFLOAT previous = *this; --*this; return previous; }

    friend bool operator==(const BigFLOAT& left, const BigFLOAT& right) noexcept {
        return left.coefficient_ == right.coefficient_ && left.exponent_ == right.exponent_;
    }

    friend std::strong_ordering operator<=>(const BigFLOAT& left, const BigFLOAT& right) {
        const bool leftNegative = left.isNegative();
        if (left.isZero() || right.isZero() || leftNegative != right.isNegative())
            return left.coefficient_ <=> right.coefficient_;

        const auto exponentOrder = left.exponent_ <=> right.exponent_;
        if (exponentOrder == 0)
            return left.coefficient_ <=> right.coefficient_;

        const bool leftHigher = exponentOrder > 0;
        const BigFLOAT& higher = leftHigher ? left : right;
        const BigFLOAT& lower = leftHigher ? right : left;
        const auto higherDigits = higher.coefficient_.digitCount();
        const auto lowerDigits = lower.coefficient_.digitCount();
        // 比较最高有效位的位置 同位时按虚拟补零后的系数比较
        auto order = std::strong_ordering::greater;
        if (higherDigits < lowerDigits) {
            const auto digitGap = lowerDigits - higherDigits;
            std::uint64_t exponentGap;
            if (detail::tryExponentGap(higher.exponent_, lower.exponent_, exponentGap)
                || detail::DecimalAccess::tryNative(higher.exponent_ - lower.exponent_, exponentGap))
                order = exponentGap <=> digitGap;
            if (order == 0)
                order = detail::comparePadded(higher.coefficient_, lower.coefficient_);
        }
        return leftHigher != leftNegative ? order : 0 <=> order;
    }

    std::string toString() const {
        if (isZero())
            return "0";
        std::string text = coefficient_.toString();
        const std::size_t sign = isNegative() ? 1 : 0;
        const std::size_t digits = text.size() - sign;
        int exponent = 0;
        // 大指数用科学计数法输出 避免生成大量前导零或末尾零
        if (!detail::DecimalAccess::tryNative(exponent_, exponent) || exponent > 1000 || exponent < -1000) {
            if (digits != 1)
                text.insert(sign + 1, 1, '.');
            text += 'e';
            text += detail::adjustedExponent(coefficient_, exponent_).toString();
        } else if (exponent >= 0) {
            text.append(static_cast<std::size_t>(exponent), '0');
        } else {
            const auto fraction = static_cast<std::size_t>(-exponent);
            if (fraction < digits) {
                text.insert(text.size() - fraction, 1, '.');
            } else {
                text.insert(sign, fraction - digits, '0');
                text.insert(sign, "0.");
            }
        }
        return text;
    }

    friend std::ostream& operator<<(std::ostream& stream, const BigFLOAT& value) {
        const auto flags = stream.flags();
        const auto mode = flags & std::ios_base::floatfield;
        const auto active = stream.iword(detail::streamPrecisionIndex());
        if (active >= 0 && (active != 0 || mode == std::ios_base::fixed || mode == std::ios_base::scientific)) {
            const auto places = stream.precision();
            return stream << value.formatDecimal(flags, places < 0 ? 6 : static_cast<std::size_t>(places));
        }
        return stream << value.toString();
    }
    friend std::istream& operator>>(std::istream& stream, BigFLOAT& value) {
        std::string text;
        if (stream >> text) {
            try {
                value = parse(text, value.precision_, false);
            } catch (const std::invalid_argument&) {
                stream.setstate(std::ios::failbit);
            }
        }
        return stream;
    }
};

namespace detail {

struct FloatAccess {
    static BigFLOAT fromRaw(BigINT coefficient, DecimalScale exponent, std::size_t precision) {
        return BigFLOAT::finish(std::move(coefficient), std::move(exponent), precision);
    }

    static BigFLOAT ratio(BigINT numerator, BigINT denominator, DecimalScale exponent, std::size_t precision) {
        return BigFLOAT::divideRounded(std::move(numerator), std::move(denominator), std::move(exponent), precision);
    }

    static BigFLOAT sum(const BigINT& a, const BigINT& aExponent, const BigINT& b,
        const BigINT& bExponent, std::size_t precision) {
        return BigFLOAT::addRounded(a, aExponent, b, bExponent, precision);
    }

    static BigFLOAT nearestRemainder(const BigFLOAT& left, const BigFLOAT& right) {
        return BigFLOAT::remainderImpl(left, right, true);
    }
};

} // 命名空间 detail

namespace literals {

// 直接读取源码拼写 不先转换为 double 或 long double
inline BigFLOAT operator""_bf(const char* text) {
    return bigint::detail::parseNumericLiteral(text, [](std::string_view token) {
        const auto base = bigint::detail::IntegerLiteral::radix(token);
        if (base == 2 || base == 16 || (base == 8 && token.find_first_of(".eE") == std::string_view::npos))
            return BigFLOAT(bigint::detail::IntegerLiteral::parse(token));
        return BigFLOAT(token);
    });
}

inline BigFLOAT operator""_bf(const char* text, std::size_t size) {
    return BigFLOAT(std::string_view(text, size));
}

} // 命名空间 literals
} // 命名空间 bigfloat

#endif
