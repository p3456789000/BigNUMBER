#ifndef BIGINT_HPP_INCLUDED
#define BIGINT_HPP_INCLUDED

#include <algorithm>
#include <atomic>
#include <bit>
#include <compare>
#include <cstddef>
#include <cstdint>
#include <future>
#include <immintrin.h>
#include <istream>
#include <limits>
#include <memory>
#include <mutex>
#include <new>
#include <ostream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <thread>
#include <type_traits>
#include <utility>
#include <vector>

#ifndef BIGINT_NTT_PREALIGN
#define BIGINT_NTT_PREALIGN 0
#endif

namespace bigint {

class out_of_memory : public std::bad_alloc {
public:
    const char* what() const noexcept override {
        return "BigNUMBER maximum memory limit exceeded";
    }
};

inline constexpr std::size_t default_max_memory = 2048;

namespace detail {

inline constexpr std::size_t memory_unit = std::size_t{1} << 20;
inline constexpr std::size_t ntt_buffer_alignment = 64;
inline constinit std::atomic<std::size_t> memory_limit_bytes{
    default_max_memory * memory_unit};
inline constinit std::atomic<std::size_t> memory_used_bytes{0};

inline void reserve_memory(std::size_t bytes) {
    if (bytes == 0)
        return;
    auto current = memory_used_bytes.load(std::memory_order_relaxed);
    while (true) {
        const auto limit = memory_limit_bytes.load(std::memory_order_acquire);
        if (current > limit || bytes > limit - current)
            throw out_of_memory{};
        if (memory_used_bytes.compare_exchange_weak(current, current + bytes,
            std::memory_order_acq_rel, std::memory_order_relaxed))
            return;
    }
}

inline void release_memory(std::size_t bytes) noexcept {
    if (bytes != 0)
        memory_used_bytes.fetch_sub(bytes, std::memory_order_release);
}

class memory_reservation {
    std::size_t bytes_;

public:
    explicit memory_reservation(std::size_t bytes) : bytes_(bytes) {
        reserve_memory(bytes_);
    }
    memory_reservation(const memory_reservation&) = delete;
    memory_reservation& operator=(const memory_reservation&) = delete;
    ~memory_reservation() { release_memory(bytes_); }
};

inline void set_max_memory(std::size_t max_memory) {
    if (max_memory == 0 || max_memory > (std::numeric_limits<std::size_t>::max)() / memory_unit)
        throw std::invalid_argument("BigNUMBER max_memory must be a positive MiB value");
    memory_limit_bytes.store(max_memory * memory_unit, std::memory_order_release);
}

inline std::size_t max_memory() noexcept {
    return memory_limit_bytes.load(std::memory_order_acquire) / memory_unit;
}

inline std::size_t max_memory_bytes() noexcept {
    return memory_limit_bytes.load(std::memory_order_acquire);
}

template<class t, bool aligned = false>
struct memory_allocator {
    using value_type = t;
    template<class u>
    struct rebind {
        using other = memory_allocator<u, aligned>;
    };
    using is_always_equal = std::true_type;

    memory_allocator() noexcept = default;
    template<class u>
    memory_allocator(const memory_allocator<u, aligned>&) noexcept {}

    [[nodiscard]] t* allocate(std::size_t count) {
        if (count > (std::numeric_limits<std::size_t>::max)() / sizeof(t))
            throw std::bad_array_new_length();
        const auto bytes = count * sizeof(t);
        reserve_memory(bytes);
        try {
            if constexpr (aligned)
                return static_cast<t*>(::operator new(bytes, std::align_val_t{ntt_buffer_alignment}));
            else
                return static_cast<t*>(::operator new(bytes));
        } catch (...) {
            release_memory(bytes);
            throw;
        }
    }

    void deallocate(t* data, std::size_t count) noexcept {
        if (data == nullptr)
            return;
        const auto bytes = count * sizeof(t);
        if constexpr (aligned)
            ::operator delete(data, std::align_val_t{ntt_buffer_alignment});
        else
            ::operator delete(data);
        release_memory(bytes);
    }

    template<class u>
    bool operator==(const memory_allocator<u, aligned>&) const noexcept { return true; }
};

// 两种分配方式只改变 NTT 工作区和旋转因子表的起始地址
static_assert(BIGINT_NTT_PREALIGN == 0 || BIGINT_NTT_PREALIGN == 1);
using limb_allocator = memory_allocator<std::uint32_t, false>;
using aligned_limb_allocator = memory_allocator<std::uint32_t, true>;
using LimbBuffer = std::vector<std::uint32_t, limb_allocator>;
using NttBuffer = std::conditional_t<BIGINT_NTT_PREALIGN != 0,
    std::vector<std::uint32_t, aligned_limb_allocator>, LimbBuffer>;

// 每块存 5 位十进制数；双模数 NTT 使用共同支持的长度上限 2^26
inline constexpr std::uint64_t BASE = 100000;
inline constexpr int BASE_DIG = 5;
inline constexpr std::uint32_t DECIMAL_POWERS[] = {1, 10, 100, 1000, 10000};
inline constexpr std::size_t SCHOOLBOOK_LIMIT = 64;
inline constexpr std::size_t PACKED_MULTIPLY_MIN = 24;
inline constexpr std::size_t PACKED_MULTIPLY_MAX = 128;
static_assert(BASE_DIG == 5 && DECIMAL_POWERS[BASE_DIG - 1] * 10 == BASE);
static_assert((SCHOOLBOOK_LIMIT - 1) <= (std::numeric_limits<std::uint64_t>::max)() / BASE / (BASE - 1));
struct DecimalAccess;
struct IntegerLiteral;

// 单块除数的定点倒数只计算一次 商至多低估 1 用真实余数修正
class LimbDivision {
    static constexpr int Bits = 64 - std::bit_width(BASE - 1);
    static constexpr auto Scale = std::uint64_t{1} << Bits;
    static_assert(BASE * BASE < Scale);
    std::uint32_t divisor_;
    std::uint64_t reciprocal_;

public:
    explicit LimbDivision(std::uint32_t divisor) noexcept
        : divisor_(divisor), reciprocal_(Scale / divisor) {}

    std::uint32_t step(std::uint32_t digit, std::uint32_t& remainder) const noexcept {
        const auto current = remainder * BASE + digit;
        const auto estimate = (current * reciprocal_) >> Bits;
        const auto rest = current - estimate * divisor_;
        const bool correct = rest >= divisor_;
        remainder = static_cast<std::uint32_t>(rest - (correct ? divisor_ : 0));
        return static_cast<std::uint32_t>(estimate + correct);
    }
};

inline constexpr unsigned limbDigits(std::uint32_t limb) noexcept {
    return limb >= 10000 ? 5 : limb >= 1000 ? 4 : limb >= 100 ? 3 : limb >= 10 ? 2 : 1;
}
inline constexpr std::uint32_t MOD1 = 1811939329;
inline constexpr std::uint32_t MOD2 = 2013265921;
inline constexpr std::uint32_t ROOT1 = 13;
inline constexpr std::uint32_t ROOT2 = 31;
inline constexpr std::size_t MAX_NTT_SIZE = std::size_t{1} << 26;
inline constexpr std::size_t NTT_PARALLEL_PRODUCT = std::size_t{1} << 15;
inline constexpr std::size_t NTT_PARALLEL_SQUARE = std::size_t{1} << 16;
inline constexpr std::size_t NTT_PLAN_CACHE_LIMIT = std::size_t{1} << 21;
inline constexpr std::size_t NEWTON_DIV_THRESHOLD = 256;

// 双模数乘积必须大于尚未进位的最大卷积系数 CRT 才能唯一恢复它
static_assert((MAX_NTT_SIZE / 2) * (BASE - 1) * (BASE - 1)
    < static_cast<std::uint64_t>(MOD1) * MOD2);
static_assert(MOD1 < (std::uint32_t{1} << 31) && MOD2 < (std::uint32_t{1} << 31));
static_assert((MOD1 - 1) % MAX_NTT_SIZE == 0 && (MOD2 - 1) % MAX_NTT_SIZE == 0);

constexpr std::uint64_t modPow(std::uint64_t value, std::uint64_t exp, std::uint64_t mod) {
    std::uint64_t result = 1;
    while (exp) {
        if (exp & 1)
            result = result * value % mod;
        value = value * value % mod;
        exp >>= 1;
    }
    return result;
}

// Shoup 模乘：预存 floor(factor * 2^32 / mod) 用乘法高位估商 至多再减一次模数
template<std::uint32_t mod>
inline std::uint32_t shoupMultiply(std::uint32_t value, std::uint32_t factor, std::uint32_t quotient) {
    const std::uint64_t estimate = (static_cast<std::uint64_t>(value) * quotient) >> 32;
    const std::uint64_t remainder = static_cast<std::uint64_t>(value) * factor - estimate * mod;
    return static_cast<std::uint32_t>(remainder >= mod ? remainder - mod : remainder);
}

// AVX2 的 32×32 位无符号乘法一次只处理偶数通道；奇数通道先移位 再拼出 8 路高位
inline __m256i multiplyHigh8(__m256i value, __m256i factor) {
    const auto even = _mm256_mul_epu32(value, factor);
    const auto odd = _mm256_mul_epu32(_mm256_srli_epi64(value, 32), _mm256_srli_epi64(factor, 32));
    return _mm256_blend_epi32(_mm256_srli_epi64(even, 32), odd, 0xaa);
}

inline __m256i shoupMultiply8(__m256i value, __m256i factor, __m256i quotient, __m256i mod) {
    const auto estimate = multiplyHigh8(value, quotient);
    const auto product = _mm256_mullo_epi32(value, factor);
    const auto remainder = _mm256_sub_epi32(product, _mm256_mullo_epi32(estimate, mod));
    return _mm256_min_epu32(remainder, _mm256_sub_epi32(remainder, mod));
}

// 用模数的定点倒数向量化生成 Shoup 商；估计值最多小 1 由余数判定是否补 1
template<std::uint32_t mod>
inline __m256i shoupQuotient8(__m256i value) {
    constexpr std::uint64_t reciprocal = ~std::uint64_t{0} / mod;
    constexpr auto high = static_cast<std::uint32_t>(reciprocal >> 32);
    constexpr auto low = static_cast<std::uint32_t>(reciprocal);
    const auto p = _mm256_set1_epi32(static_cast<int>(mod));
    auto estimate = multiplyHigh8(value, _mm256_set1_epi32(static_cast<int>(low)));
    if constexpr (std::has_single_bit(high))
        estimate = _mm256_add_epi32(estimate, _mm256_slli_epi32(value, std::countr_zero(high)));
    else
        estimate = _mm256_add_epi32(estimate, _mm256_mullo_epi32(value, _mm256_set1_epi32(static_cast<int>(high))));
    const auto remainder = _mm256_sub_epi32(_mm256_setzero_si256(), _mm256_mullo_epi32(estimate, p));
    return _mm256_sub_epi32(estimate, _mm256_cmpeq_epi32(_mm256_max_epu32(remainder, p), remainder));
}

inline __m256i evenLanes8(const std::uint32_t* source) {
    const auto lo = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(source));
    const auto hi = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(source + 8));
    const auto pairs = _mm256_castps_si256(_mm256_shuffle_ps(_mm256_castsi256_ps(lo), _mm256_castsi256_ps(hi), 0x88));
    return _mm256_permute4x64_epi64(pairs, 0xd8);
}

// 半长度为 width 的阶段使用 [width, 2 * width) 里的旋转因子及配套 Shoup 商
template<std::uint32_t mod, std::uint32_t primitiveRoot>
class NttPlan {
public:
    NttBuffer roots;
    NttBuffer quotients;

    static constexpr bool supports(std::size_t n) noexcept {
        return std::has_single_bit(n) && n <= MAX_NTT_SIZE && ((mod - 1) & (n - 1)) == 0;
    }

    explicit NttPlan(std::size_t n) {
        if (!supports(n))
            throw std::length_error("Unsupported NTT length");
        roots.resize(n);
        quotients.resize(n);
        if (n == 1)
            return;
        const std::size_t half = n / 2;
        const auto step = static_cast<std::uint32_t>(modPow(primitiveRoot, (mod - 1) / n, mod));
        const auto stepQuotient = static_cast<std::uint32_t>((static_cast<std::uint64_t>(step) << 32) / mod);
        std::uint32_t value = 1;
        // 先算出连续 8 个幂 再用 step^8 同步推进 8 个通道
        if (half >= 8) {
            alignas(32) std::uint32_t seed[8];
            for (auto& item : seed) {
                item = value;
                value = shoupMultiply<mod>(value, step, stepQuotient);
            }
            const auto p = _mm256_set1_epi32(static_cast<int>(mod));
            const auto factor = _mm256_set1_epi32(static_cast<int>(value));
            const auto factorQuotient = _mm256_set1_epi32(static_cast<int>((static_cast<std::uint64_t>(value) << 32) / mod));
            auto values = _mm256_load_si256(reinterpret_cast<const __m256i*>(seed));
            for (std::size_t j = 0; j < half; j += 8) {
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(roots.data() + half + j), values);
                _mm256_storeu_si256(reinterpret_cast<__m256i*>(quotients.data() + half + j), shoupQuotient8<mod>(values));
                values = shoupMultiply8(values, factor, factorQuotient, p);
            }
        } else {
            for (std::size_t j = 0; j < half; ++j) {
                roots[half + j] = value;
                quotients[half + j] = static_cast<std::uint32_t>((static_cast<std::uint64_t>(value) << 32) / mod);
                value = shoupMultiply<mod>(value, step, stepQuotient);
            }
        }
        // 小一号阶段的步长是当前步长的平方 直接从大表取偶数项
        for (std::size_t width = half / 2; width != 0; width /= 2) {
            if (width >= 8) {
                for (std::size_t j = 0; j < width; j += 8) {
                    const std::size_t source = 2 * (width + j);
                    _mm256_storeu_si256(reinterpret_cast<__m256i*>(roots.data() + width + j), evenLanes8(roots.data() + source));
                    _mm256_storeu_si256(reinterpret_cast<__m256i*>(quotients.data() + width + j), evenLanes8(quotients.data() + source));
                }
            } else {
                for (std::size_t j = 0; j < width; ++j) {
                    roots[width + j] = roots[2 * width + 2 * j];
                    quotients[width + j] = quotients[2 * width + 2 * j];
                }
            }
        }
    }
};

// 每个模数只保留一份最大计划 较短长度可直接使用表的前缀
// 共享计划只读 替换时仍在使用的旧计划由持有者保留
template<std::uint32_t mod, std::uint32_t primitiveRoot>
inline std::shared_ptr<const NttPlan<mod, primitiveRoot>> getNttPlan(std::size_t n) {
    using Plan = NttPlan<mod, primitiveRoot>;
    if (!Plan::supports(n))
        throw std::length_error("Unsupported NTT length");
    // 静态对象析构期间若缓存已释放 则临时建表 不再访问缓存对象
    static constinit bool cacheDestroyed = false;
    if (n > NTT_PLAN_CACHE_LIMIT || cacheDestroyed)
        return std::make_shared<const Plan>(n);

    struct Cache {
        std::mutex mutex;
        std::shared_ptr<const Plan> plan;
        ~Cache() { cacheDestroyed = true; }
    };
    static Cache cache;
    const std::lock_guard lock(cache.mutex);
    if (!cache.plan || cache.plan->roots.size() < n)
        cache.plan = std::make_shared<const Plan>(n);
    return cache.plan;
}

// 普通卷积有两次正变换 同对象平方只有一次 因此分别判断规模
inline bool shouldParallelNtt(std::size_t n, bool square) noexcept {
    if (n < (square ? NTT_PARALLEL_SQUARE : NTT_PARALLEL_PRODUCT))
        return false;
    static const bool hasMultipleThreads = std::thread::hardware_concurrency() > 1;
    return hasMultipleThreads;
}

inline __m256i addMod8(__m256i a, __m256i b, __m256i mod) {
    const auto sum = _mm256_add_epi32(a, b);
    return _mm256_min_epu32(sum, _mm256_sub_epi32(sum, mod));
}

inline __m256i subtractMod8(__m256i a, __m256i b, __m256i mod) {
    const auto diff = _mm256_sub_epi32(a, b);
    return _mm256_min_epu32(diff, _mm256_add_epi32(diff, mod));
}

template<int half>
inline __m256i nttPartner8(__m256i x) {
    if constexpr (half == 1)
        return _mm256_shuffle_epi32(x, _MM_SHUFFLE(2, 3, 0, 1));
    else if constexpr (half == 2)
        return _mm256_shuffle_epi32(x, _MM_SHUFFLE(1, 0, 3, 2));
    else
        return _mm256_permute2x128_si256(x, x, 0x01);
}

template<int half, bool invert>
inline __m256i nttSmallStage8(__m256i x, __m256i w, __m256i q, __m256i p) {
    constexpr int upper = half == 1 ? 0xaa : half == 2 ? 0xcc : 0xf0;
    if constexpr (invert && half != 1)
        x = shoupMultiply8(x, w, q, p);
    const auto paired = nttPartner8<half>(x);
    const auto sum = addMod8(x, paired, p);
    auto diff = subtractMod8(paired, x, p);
    if constexpr (!invert && half != 1)
        diff = shoupMultiply8(diff, w, q, p);
    return _mm256_blend_epi32(sum, diff, upper);
}

// 长度 2、4、8 的蝶形合在同一寄存器中完成 每 8 项只读写一次
template<std::uint32_t mod, std::uint32_t primitiveRoot, bool invert>
void nttSmallStages(std::uint32_t* data, std::size_t n, const NttPlan<mod, primitiveRoot>& plan) {
    constexpr int oneQuotient = static_cast<int>((std::uint64_t{1} << 32) / mod);
    const auto p = _mm256_set1_epi32(static_cast<int>(mod));
    const auto w2 = static_cast<int>(plan.roots[3]);
    const auto q2 = static_cast<int>(plan.quotients[3]);
    const auto roots2 = _mm256_setr_epi32(1, 1, 1, w2, 1, 1, 1, w2);
    const auto quotients2 = _mm256_setr_epi32(oneQuotient, oneQuotient, oneQuotient, q2,
        oneQuotient, oneQuotient, oneQuotient, q2);
    const auto roots4 = _mm256_setr_epi32(1, 1, 1, 1, 1, static_cast<int>(plan.roots[5]),
        static_cast<int>(plan.roots[6]), static_cast<int>(plan.roots[7]));
    const auto quotients4 = _mm256_setr_epi32(oneQuotient, oneQuotient, oneQuotient, oneQuotient,
        oneQuotient, static_cast<int>(plan.quotients[5]), static_cast<int>(plan.quotients[6]),
        static_cast<int>(plan.quotients[7]));
    for (std::size_t i = 0; i < n; i += 8) {
        auto* position = reinterpret_cast<__m256i*>(data + i);
        auto x = _mm256_loadu_si256(position);
        if constexpr (invert) {
            x = nttSmallStage8<1, true>(x, p, p, p);
            x = nttSmallStage8<2, true>(x, roots2, quotients2, p);
            x = nttSmallStage8<4, true>(x, roots4, quotients4, p);
        } else {
            x = nttSmallStage8<4, false>(x, roots4, quotients4, p);
            x = nttSmallStage8<2, false>(x, roots2, quotients2, p);
            x = nttSmallStage8<1, false>(x, p, p, p);
        }
        _mm256_storeu_si256(position, x);
    }
}

// 正向用 DIF（先加减再模乘） 逆向用 DIT（先模乘再加减）
template<std::uint32_t mod, std::uint32_t primitiveRoot, bool invert, bool packed>
void nttStage(std::uint32_t* data, std::size_t n, std::size_t len,
              const NttPlan<mod, primitiveRoot>& plan) {
    const std::size_t half = len / 2;
    const auto* roots = plan.roots.data() + half;
    const auto* quotients = plan.quotients.data() + half;
    if constexpr (packed) {
        const auto p = _mm256_set1_epi32(static_cast<int>(mod));
        for (std::size_t start = 0; start < n; start += len) {
            auto* lo = data + start;
            auto* hi = lo + half;
            for (std::size_t j = 0; j < half; j += 8) {
                auto* low = reinterpret_cast<__m256i*>(lo + j);
                auto* high = reinterpret_cast<__m256i*>(hi + j);
                const auto u = _mm256_loadu_si256(low);
                const auto v = _mm256_loadu_si256(high);
                const auto w = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(roots + j));
                const auto q = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(quotients + j));
                if constexpr (invert) {
                    const auto product = shoupMultiply8(v, w, q, p);
                    _mm256_storeu_si256(low, addMod8(u, product, p));
                    _mm256_storeu_si256(high, subtractMod8(u, product, p));
                } else {
                    _mm256_storeu_si256(low, addMod8(u, v, p));
                    _mm256_storeu_si256(high, shoupMultiply8(subtractMod8(u, v, p), w, q, p));
                }
            }
        }
    } else {
        for (std::size_t start = 0; start < n; start += len) {
            for (std::size_t j = 0; j < half; ++j) {
                const auto u = data[start + j];
                const auto v = data[start + j + half];
                if constexpr (invert) {
                    const auto product = shoupMultiply<mod>(v, roots[j], quotients[j]);
                    const auto sum = u + product;
                    data[start + j] = sum >= mod ? sum - mod : sum;
                    data[start + j + half] = u >= product ? u - product : u + mod - product;
                } else {
                    const auto sum = u + v;
                    const auto diff = u >= v ? u - v : u + mod - v;
                    data[start + j] = sum >= mod ? sum - mod : sum;
                    data[start + j + half] = shoupMultiply<mod>(diff, roots[j], quotients[j]);
                }
            }
        }
    }
}

// 四段数据留在寄存器中完成两级跨块蝶形 避免写回和重读中间结果
template<std::uint32_t mod, std::uint32_t primitiveRoot, bool invert>
void nttStagePair(std::uint32_t* data, std::size_t n, std::size_t len,
    const NttPlan<mod, primitiveRoot>& plan) {
    const std::size_t quarter = len / 4;
    const auto* roots = plan.roots.data() + quarter;
    const auto* quotients = plan.quotients.data() + quarter;
    const auto p = _mm256_set1_epi32(static_cast<int>(mod));
    const auto multiply = [p, roots, quotients](__m256i value, std::size_t i) {
        return shoupMultiply8(value, _mm256_loadu_si256(reinterpret_cast<const __m256i*>(roots + i)),
            _mm256_loadu_si256(reinterpret_cast<const __m256i*>(quotients + i)), p);
    };
    for (std::size_t start = 0; start < n; start += len) {
        auto* a = reinterpret_cast<__m256i*>(data + start);
        auto* b = reinterpret_cast<__m256i*>(data + start + quarter);
        auto* c = reinterpret_cast<__m256i*>(data + start + 2 * quarter);
        auto* d = reinterpret_cast<__m256i*>(data + start + 3 * quarter);
        for (std::size_t j = 0; j < quarter; j += 8) {
            const auto index = j / 8;
            const auto u0 = _mm256_loadu_si256(a + index);
            const auto u1 = _mm256_loadu_si256(b + index);
            const auto u2 = _mm256_loadu_si256(c + index);
            const auto u3 = _mm256_loadu_si256(d + index);
            if constexpr (invert) {
                const auto v1 = multiply(u1, j);
                const auto v3 = multiply(u3, j);
                const auto s0 = addMod8(u0, v1, p);
                const auto s1 = subtractMod8(u0, v1, p);
                const auto t0 = multiply(addMod8(u2, v3, p), quarter + j);
                const auto t1 = multiply(subtractMod8(u2, v3, p), 2 * quarter + j);
                _mm256_storeu_si256(a + index, addMod8(s0, t0, p));
                _mm256_storeu_si256(b + index, addMod8(s1, t1, p));
                _mm256_storeu_si256(c + index, subtractMod8(s0, t0, p));
                _mm256_storeu_si256(d + index, subtractMod8(s1, t1, p));
            } else {
                const auto s0 = addMod8(u0, u2, p);
                const auto s1 = addMod8(u1, u3, p);
                const auto t0 = multiply(subtractMod8(u0, u2, p), quarter + j);
                const auto t1 = multiply(subtractMod8(u1, u3, p), 2 * quarter + j);
                _mm256_storeu_si256(a + index, addMod8(s0, s1, p));
                _mm256_storeu_si256(b + index, multiply(subtractMod8(s0, s1, p), j));
                _mm256_storeu_si256(c + index, addMod8(t0, t1, p));
                _mm256_storeu_si256(d + index, multiply(subtractMod8(t0, t1, p), j));
            }
        }
    }
}

template<std::uint32_t mod, std::uint32_t primitiveRoot, bool invert, unsigned level>
void nttCrossStages(std::uint32_t* data, std::size_t n, std::size_t tile,
    const NttPlan<mod, primitiveRoot>& plan) {
    for (std::size_t len = invert ? tile * 2 : n; len > tile && len <= n;) {
        const auto next = invert ? len * 2 : len / 2;
        if constexpr (level == 3) {
            if (next > tile && next <= n) {
                nttStagePair<mod, primitiveRoot, invert>(data, n, invert ? next : len, plan);
                len = invert ? next * 2 : next / 2;
                continue;
            }
        }
        nttStage<mod, primitiveRoot, invert, true>(data, n, len, plan);
        len = next;
    }
}

// 三级软件分块上限（单位为元素数） 用于限制工作集 不强制指定物理缓存
inline constexpr std::size_t NTT_L1_TILE = std::size_t{1} << 11;
inline constexpr std::size_t NTT_L2_TILE = std::size_t{1} << 13;
inline constexpr std::size_t NTT_L3_TILE = std::size_t{1} << 17;
static_assert(NTT_L1_TILE < NTT_L2_TILE && NTT_L2_TILE < NTT_L3_TILE);

// DIF 先做跨块阶段 再递归处理各块；DIT 顺序相反 块内阶段可以复用缓存
template<std::uint32_t mod, std::uint32_t primitiveRoot, bool invert, unsigned level>
void nttCachePass(std::uint32_t* data, std::size_t n, const NttPlan<mod, primitiveRoot>& plan) {
    constexpr std::size_t limit = level == 1 ? NTT_L1_TILE : level == 2 ? NTT_L2_TILE : NTT_L3_TILE;
    const std::size_t tile = (std::min)(n, limit);
    if constexpr (!invert)
        nttCrossStages<mod, primitiveRoot, false, level>(data, n, tile, plan);
    for (std::size_t offset = 0; offset < n; offset += tile) {
        auto* block = data + offset;
        if constexpr (level > 1) {
            nttCachePass<mod, primitiveRoot, invert, level - 1>(block, tile, plan);
        } else {
            if constexpr (invert)
                nttSmallStages<mod, primitiveRoot, true>(block, tile, plan);
            for (std::size_t len = invert ? 16 : tile; len >= 16 && len <= tile;
                 len = invert ? len * 2 : len / 2)
                nttStage<mod, primitiveRoot, invert, true>(block, tile, len, plan);
            if constexpr (!invert)
                nttSmallStages<mod, primitiveRoot, false>(block, tile, plan);
        }
    }
    if constexpr (invert)
        nttCrossStages<mod, primitiveRoot, true, level>(data, n, tile, plan);
}

template<std::uint32_t mod, std::uint32_t primitiveRoot, bool invert>
void nttPass(std::uint32_t* data, std::size_t n, const NttPlan<mod, primitiveRoot>& plan) {
    if (n <= 1)
        return;
    if (n < 8) {
        for (std::size_t len = invert ? 2 : n; len >= 2 && len <= n;
             len = invert ? len * 2 : len / 2)
            nttStage<mod, primitiveRoot, invert, false>(data, n, len, plan);
    } else {
        if (n > NTT_L3_TILE)
            nttCachePass<mod, primitiveRoot, invert, 3>(data, n, plan);
        else if (n > NTT_L2_TILE)
            nttCachePass<mod, primitiveRoot, invert, 2>(data, n, plan);
        else
            nttCachePass<mod, primitiveRoot, invert, 1>(data, n, plan);
    }
}

template<std::uint32_t mod, std::uint32_t primitiveRoot, bool invert, class Allocator>
void nttImpl(std::vector<std::uint32_t, Allocator>& a, const NttPlan<mod, primitiveRoot>& plan) {
    const std::size_t n = a.size();
    if (n <= 1)
        return;
    nttPass<mod, primitiveRoot, invert>(a.data(), n, plan);
    if constexpr (invert) {
        // 因 mod ≡ 1 (mod n) 以 (-v) mod n 为系数加上模数后可整除 n
        const int shift = std::countr_zero(n);
        const auto mask = static_cast<std::uint32_t>(n - 1);
        const auto step = (mod - 1) >> shift;
        const auto shift8 = _mm_cvtsi32_si128(shift);
        const auto mask8 = _mm256_set1_epi32(static_cast<int>(mask));
        const auto step8 = _mm256_set1_epi32(static_cast<int>(step));
        std::size_t i = 0;
        for (; i + 8 <= n; i += 8) {
            auto* position = reinterpret_cast<__m256i*>(a.data() + i);
            const auto v = _mm256_loadu_si256(position);
            const auto q = _mm256_and_si256(_mm256_sub_epi32(_mm256_setzero_si256(), v), mask8);
            const auto upper = _mm256_srl_epi32(_mm256_add_epi32(v, mask8), shift8);
            _mm256_storeu_si256(position, _mm256_add_epi32(upper, _mm256_mullo_epi32(q, step8)));
        }
        for (; i < n; ++i) {
            const auto v = a[i];
            a[i] = ((v + mask) >> shift) + ((0u - v) & mask) * step;
        }
        // 两个方向共用正向旋转因子；逆变换归一化后还需将索引 i 换为 -i mod n
        std::reverse(a.begin() + 1, a.end());
    }
}

template<std::uint32_t mod, std::uint32_t primitiveRoot, class Allocator>
void ntt(std::vector<std::uint32_t, Allocator>& a, bool invert) {
    if (a.size() <= 1)
        return;
    const auto plan = getNttPlan<mod, primitiveRoot>(a.size());
    if (invert) {
        nttImpl<mod, primitiveRoot, true>(a, *plan);
    } else {
        nttImpl<mod, primitiveRoot, false>(a, *plan);
    }
}

template<std::uint32_t mod, std::uint32_t primitiveRoot, class Allocator>
NttBuffer forwardNttInput(const std::vector<std::uint32_t, Allocator>& input,
    std::size_t n, const NttPlan<mod, primitiveRoot>& plan) {
    NttBuffer values;
    values.reserve(n);
    values.insert(values.end(), input.begin(), input.end());
    values.resize(n);
    const std::size_t half = n / 2;
    auto* data = values.data();
    // 首级 DIF 的右输入全为零时 左输出不变 只计算右半区中可能非零的项
    if (n >= 16 && input.size() <= half) {
        const auto* roots = plan.roots.data() + half;
        const auto* quotients = plan.quotients.data() + half;
        const auto p = _mm256_set1_epi32(static_cast<int>(mod));
        std::size_t j = 0;
        for (; j + 8 <= input.size(); j += 8) {
            const auto value = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(data + j));
            const auto w = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(roots + j));
            const auto q = _mm256_loadu_si256(reinterpret_cast<const __m256i*>(quotients + j));
            _mm256_storeu_si256(reinterpret_cast<__m256i*>(data + half + j), shoupMultiply8(value, w, q, p));
        }
        for (; j < input.size(); ++j)
            data[half + j] = shoupMultiply<mod>(data[j], roots[j], quotients[j]);
        nttPass<mod, primitiveRoot, false>(data, half, plan);
        nttPass<mod, primitiveRoot, false>(data + half, half, plan);
    } else {
        nttPass<mod, primitiveRoot, false>(data, n, plan);
    }
    return values;
}

template<std::uint32_t mod>
constexpr std::uint32_t montgomeryInverse() {
    std::uint32_t inverse = 1;
    for (int i = 0; i < 5; ++i)
        inverse *= 2u - mod * inverse;
    return inverse;
}

// 频域逐点乘法用 Montgomery 约减求 a*b/2^32 (mod p) 不做整数除法
inline __m256i montgomeryMultiply8(__m256i a, __m256i b, __m256i mod, __m256i inverse) {
    const auto even = _mm256_mul_epu32(a, b);
    const auto odd = _mm256_mul_epu32(_mm256_srli_epi64(a, 32), _mm256_srli_epi64(b, 32));
    const auto evenCorrection = _mm256_mul_epu32(_mm256_mul_epu32(even, inverse), mod);
    const auto oddCorrection = _mm256_mul_epu32(_mm256_mul_epu32(odd, inverse), mod);
    const auto evenResult = _mm256_srli_epi64(_mm256_sub_epi64(even, evenCorrection), 32);
    const auto oddResult = _mm256_sub_epi64(odd, oddCorrection);
    const auto result = _mm256_blend_epi32(evenResult, oddResult, 0xaa);
    return _mm256_add_epi32(result, _mm256_and_si256(_mm256_srai_epi32(result, 31), mod));
}

template<std::uint32_t mod, bool square>
void multiplySpectrum(std::uint32_t* left, const std::uint32_t* right, std::size_t n) {
    constexpr auto inverse = montgomeryInverse<mod>();
    static_assert(mod * inverse == 1u);
    const auto p = _mm256_set1_epi32(static_cast<int>(mod));
    const auto pinv = _mm256_set1_epi32(static_cast<int>(inverse));
    for (std::size_t i = 0; i < n; i += 8) {
        auto* ptr = reinterpret_cast<__m256i*>(left + i);
        const auto a = _mm256_loadu_si256(ptr);
        const auto b = square ? a : _mm256_loadu_si256(reinterpret_cast<const __m256i*>(right + i));
        _mm256_storeu_si256(ptr, montgomeryMultiply8(a, b, p, pinv));
    }
}

// 用 2^32/n 同时补偿 Montgomery 比例和逆变换长度 并在此遍交换逆向索引
template<std::uint32_t mod>
void finishMontgomeryInverse(NttBuffer& values) {
    const std::size_t n = values.size();
    const auto factor = static_cast<std::uint32_t>(((std::uint64_t{1} << 32) / n) % mod);
    const auto quotient = static_cast<std::uint32_t>((static_cast<std::uint64_t>(factor) << 32) / mod);
    const auto p = _mm256_set1_epi32(static_cast<int>(mod));
    const auto w = _mm256_set1_epi32(static_cast<int>(factor));
    const auto q = _mm256_set1_epi32(static_cast<int>(quotient));
    const auto reverse = _mm256_setr_epi32(7, 6, 5, 4, 3, 2, 1, 0);
    std::size_t lo = 1, hi = n;
    for (; hi - lo >= 16; lo += 8) {
        hi -= 8;
        auto* first = reinterpret_cast<__m256i*>(values.data() + lo);
        auto* last = reinterpret_cast<__m256i*>(values.data() + hi);
        const auto a = shoupMultiply8(_mm256_loadu_si256(first), w, q, p);
        const auto b = shoupMultiply8(_mm256_loadu_si256(last), w, q, p);
        _mm256_storeu_si256(first, _mm256_permutevar8x32_epi32(b, reverse));
        _mm256_storeu_si256(last, _mm256_permutevar8x32_epi32(a, reverse));
    }
    while (lo < hi) {
        --hi;
        const auto a = values[lo], b = values[hi];
        values[lo++] = shoupMultiply<mod>(b, factor, quotient);
        values[hi] = shoupMultiply<mod>(a, factor, quotient);
    }
    values[0] = shoupMultiply<mod>(values[0], factor, quotient);
}

// 在一个素数下做卷积；同一对象平方时只需一次正变换
template<std::uint32_t mod, std::uint32_t primitiveRoot, class AllocatorA, class AllocatorB>
NttBuffer convolutionMod(
    const std::vector<std::uint32_t, AllocatorA>& a,
    const std::vector<std::uint32_t, AllocatorB>& b,
    std::size_t nttSize,
    std::size_t resultSize,
    bool square) {
    const auto sharedPlan = getNttPlan<mod, primitiveRoot>(nttSize);
    const auto& plan = *sharedPlan;
    auto x = forwardNttInput(a, nttSize, plan);
    if (nttSize >= 16) {
        if (square) {
            multiplySpectrum<mod, true>(x.data(), nullptr, nttSize);
        } else {
            const auto y = forwardNttInput(b, nttSize, plan);
            multiplySpectrum<mod, false>(x.data(), y.data(), nttSize);
        }
        nttPass<mod, primitiveRoot, true>(x.data(), nttSize, plan);
        finishMontgomeryInverse<mod>(x);
    } else {
        if (square) {
            for (auto& value : x)
                value = static_cast<std::uint32_t>(static_cast<std::uint64_t>(value) * value % mod);
        } else {
            const auto y = forwardNttInput(b, nttSize, plan);
            for (std::size_t i = 0; i < nttSize; ++i)
                x[i] = static_cast<std::uint32_t>(static_cast<std::uint64_t>(x[i]) * y[i] % mod);
        }
        nttImpl<mod, primitiveRoot, true>(x, plan);
    }
    x.resize(resultSize);
    return x;
}

} // namespace detail

// 统一限制库内部数块和 NTT 工作区的新分配 单位是 MiB
inline void set_max_memory(std::size_t max_memory = default_max_memory) {
    detail::set_max_memory(max_memory);
}

inline std::size_t max_memory() noexcept {
    return detail::max_memory();
}

inline std::size_t max_memory_bytes() noexcept {
    return detail::max_memory_bytes();
}

// 带符号的任意精度整数 d 从低位到高位存绝对值 零用空块数组表示且无负号
class BigINT {
    friend struct detail::DecimalAccess;
    friend struct detail::IntegerLiteral;

    detail::LimbBuffer d;
    bool neg = false;

    void trim() {
        while (!d.empty() && d.back() == 0)
            d.pop_back();
        if (isZero())
            neg = false;
    }

    int compareMagnitude(const BigINT& other) const noexcept {
        if (d.size() != other.d.size())
            return d.size() < other.d.size() ? -1 : 1;
        for (std::size_t i = d.size(); i > 0; --i) {
            if (d[i - 1] != other.d[i - 1])
                return d[i - 1] < other.d[i - 1] ? -1 : 1;
        }
        return 0;
    }

    void addMagnitude(const BigINT& other) {
        const std::size_t otherSize = other.d.size();
        const std::size_t size = (std::max)(d.size(), otherSize);
        if (size == d.max_size())
            throw std::length_error("BigINT addition size overflow");
        d.reserve(size + 1);
        d.resize(size, 0);
        std::uint32_t carry = 0;
        for (std::size_t i = 0; i < otherSize; ++i) {
            const auto value = d[i] + other.d[i] + carry;
            carry = value >= detail::BASE;
            d[i] = static_cast<std::uint32_t>(carry ? value - detail::BASE : value);
        }
        for (std::size_t i = otherSize; carry && i < size; ++i) {
            const auto value = d[i] + carry;
            carry = value >= detail::BASE;
            d[i] = static_cast<std::uint32_t>(carry ? value - detail::BASE : value);
        }
        if (carry)
            d.push_back(carry);
    }

    // 调用方保证当前绝对值不小于 other 借位不会越过最高块
    void subtractMagnitude(const BigINT& other) {
        const std::size_t otherSize = other.d.size();
        std::int32_t borrow = 0;
        for (std::size_t i = 0; i < otherSize || borrow; ++i) {
            std::int32_t value = static_cast<std::int32_t>(d[i]) - borrow
                - (i < otherSize ? static_cast<std::int32_t>(other.d[i]) : 0);
            borrow = value < 0;
            if (borrow)
                value += static_cast<std::int32_t>(detail::BASE);
            d[i] = static_cast<std::uint32_t>(value);
        }
        trim();
    }

    void incrementMagnitude() {
        std::size_t i = 0;
        while (i < d.size() && d[i] == detail::BASE - 1)
            ++i;
        if (i == d.size())
            d.push_back(1);
        else
            ++d[i];
        std::fill(d.begin(), d.begin() + i, 0);
    }

    void decrementMagnitude() {
        std::size_t i = 0;
        while (d[i] == 0) {
            d[i] = static_cast<std::uint32_t>(detail::BASE - 1);
            ++i;
        }
        --d[i];
        trim();
    }

    BigINT multiplySmall(std::uint32_t factor) const {
        BigINT result;
        result.d.resize(d.size() + 1);
        std::uint64_t carry = 0;
        for (std::size_t i = 0; i < d.size(); ++i) {
            const std::uint64_t value = static_cast<std::uint64_t>(d[i]) * factor + carry;
            result.d[i] = static_cast<std::uint32_t>(value % detail::BASE);
            carry = value / detail::BASE;
        }
        result.d.back() = static_cast<std::uint32_t>(carry);
        result.trim();
        return result;
    }

    // 每条对角线最多 63 个乘积 加上进位后仍小于 63*BASE^2
    template<bool square>
    BigINT multiplySchoolbook(const BigINT& other) const {
        const auto* a = &d;
        const auto* b = &other.d;
        if constexpr (!square) {
            if (a->size() > b->size())
                std::swap(a, b);
        }
        const std::size_t n = a->size(), m = b->size(), count = n + m - 1;
        BigINT result;
        result.d.resize(count + 1);
        std::uint64_t carry = 0;
        for (std::size_t k = 0; k < count; ++k) {
            const std::size_t first = k < m ? 0 : k - m + 1;
            std::uint64_t value = carry;
            if constexpr (square) {
                const std::size_t middle = k / 2;
                std::uint64_t cross = 0;
                for (std::size_t i = first; i < (k + 1) / 2; ++i)
                    cross += static_cast<std::uint64_t>((*a)[i]) * (*a)[k - i];
                value += 2 * cross;
                if (k % 2 == 0)
                    value += static_cast<std::uint64_t>((*a)[middle]) * (*a)[middle];
            } else {
                const std::size_t end = (std::min)(k + 1, n);
                for (std::size_t i = first; i < end; ++i)
                    value += static_cast<std::uint64_t>((*a)[i]) * (*b)[k - i];
            }
            carry = value / detail::BASE;
            result.d[k] = static_cast<std::uint32_t>(value - carry * detail::BASE);
        }
        result.d.back() = static_cast<std::uint32_t>(carry);
        result.neg = neg != other.neg;
        result.trim();
        return result;
    }

    // 有界小数组一次累加完整卷积 用 AVX2 并行四个乘积 最后统一进位
    template<bool square>
    BigINT multiplyPacked(const BigINT& other) const {
        constexpr auto limit = detail::PACKED_MULTIPLY_MAX;
        static_assert(limit < (std::numeric_limits<std::uint64_t>::max)() / detail::BASE / detail::BASE);
        alignas(32) std::uint64_t coefficients[2 * limit - 1];
        const auto n = d.size(), m = other.d.size(), count = n + m - 1;
        std::fill_n(coefficients, count, std::uint64_t{0});
        const auto* input = other.d.data();
        for (std::size_t i = 0; i < n; ++i) {
            const auto limb = d[i];
            std::size_t j = 0;
            if constexpr (square) {
                coefficients[2 * i] += static_cast<std::uint64_t>(limb) * limb;
                j = i + 1;
            }
            const auto factor = square ? 2 * limb : limb;
            const auto factors = _mm256_set1_epi64x(factor);
            auto* output = coefficients + i;
            for (; j + 4 <= m; j += 4) {
                const auto v = _mm_loadu_si128(reinterpret_cast<const __m128i*>(input + j));
                const auto products = _mm256_mul_epu32(factors, _mm256_cvtepu32_epi64(v));
                auto* ptr = reinterpret_cast<__m256i*>(output + j);
                _mm256_storeu_si256(ptr, _mm256_add_epi64(_mm256_loadu_si256(ptr), products));
            }
            for (; j < m; ++j)
                output[j] += static_cast<std::uint64_t>(factor) * input[j];
        }
        BigINT result;
        result.d.resize(count + 1);
        std::uint64_t carry = 0;
        for (std::size_t i = 0; i < count; ++i) {
            const auto value = coefficients[i] + carry;
            carry = value / detail::BASE;
            result.d[i] = static_cast<std::uint32_t>(value - carry * detail::BASE);
        }
        result.d.back() = static_cast<std::uint32_t>(carry);
        result.neg = neg != other.neg;
        result.trim();
        return result;
    }

    static void addProductBlock(BigINT& result, const BigINT& value, std::size_t offset,
        std::uint32_t factor = 1) noexcept {
        std::uint64_t carry = 0;
        for (std::size_t k = 0; k < value.d.size() || carry; ++k) {
            const std::uint64_t sum = result.d[offset + k] + carry
                + (k < value.d.size() ? static_cast<std::uint64_t>(value.d[k]) * factor : 0);
            carry = sum / detail::BASE;
            result.d[offset + k] = static_cast<std::uint32_t>(sum - carry * detail::BASE);
        }
    }

    // 差值形式的 Karatsuba 不会因两半相加而多出一个数块
    BigINT multiplyKaratsuba(const BigINT& other, std::size_t split) const {
        const auto part = [](const BigINT& value, std::size_t begin, std::size_t end) {
            BigINT result;
            result.d.assign(value.d.begin() + begin, value.d.begin() + end);
            result.trim();
            return result;
        };
        BigINT low, high, cross;
        {
            const BigINT a0 = part(*this, 0, split);
            BigINT a1 = part(*this, split, d.size());
            if (this == &other) {
                low = a0 * a0;
                high = a1 * a1;
                a1 -= a0;
                cross = a1 * a1;
                cross.neg = !cross.isZero();
            } else {
                BigINT b0 = part(other, 0, split);
                const BigINT b1 = part(other, split, other.d.size());
                low = a0 * b0;
                high = a1 * b1;
                a1 -= a0;
                b0 -= b1;
                cross = a1 * b0;
            }
        }
        cross += low;
        cross += high;

        BigINT result;
        result.d.assign(d.size() + other.d.size(), 0);
        addProductBlock(result, low, 0);
        addProductBlock(result, cross, split);
        addProductBlock(result, high, split * 2);
        result.neg = neg != other.neg;
        result.trim();
        return result;
    }

    // 超过单次 NTT 长度上限时 分块乘积按位移累加；平方只计算一半非对角块并加倍
    BigINT multiplyBlocked(const BigINT& other) const {
        constexpr std::size_t blockSize = detail::MAX_NTT_SIZE / 2;
        BigINT result;
        result.d.assign(d.size() + other.d.size(), 0);
        const bool square = this == &other;
        for (std::size_t i = 0; i < d.size(); i += blockSize) {
            BigINT a;
            a.d.assign(d.begin() + i, d.begin() + (std::min)(i + blockSize, d.size()));
            a.trim();
            if (a.isZero())
                continue;
            for (std::size_t j = square ? i : 0; j < other.d.size(); j += blockSize) {
                if (square && i == j) {
                    addProductBlock(result, a * a, i + j);
                } else {
                    BigINT b;
                    b.d.assign(other.d.begin() + j, other.d.begin() + (std::min)(j + blockSize, other.d.size()));
                    b.trim();
                    if (!b.isZero())
                        addProductBlock(result, a * b, i + j, square ? 2 : 1);
                }
            }
        }
        result.neg = neg != other.neg;
        result.trim();
        return result;
    }

    BigINT multiplyOversized(const BigINT& other) const {
        constexpr std::size_t block = detail::MAX_NTT_SIZE / 2;
        const auto longer = (std::max)(d.size(), other.d.size());
        const auto shorter = (std::min)(d.size(), other.d.size());
        const auto chunks = (longer - 1) / block + 1;
        const auto split = ((chunks + 1) / 2) * block;
        const auto full = (chunks - 1) * block;
        // 小块数和短尾优先沿用分块路径 递归只处理规模接近的超限乘数
        if (chunks >= 4 && shorter > split && shorter >= longer - longer / 8
            && (chunks >= 8 || (shorter >= full && shorter - full >= block / 2))) {
            try {
                return multiplyKaratsuba(other, split);
            } catch (const out_of_memory&) {
                throw;
            } catch (const std::bad_alloc&) {
                // 递归工作区不足时回退到峰值内存较低的逐块乘法
            }
        }
        return multiplyBlocked(other);
    }

    static BigINT limbPower(std::size_t exponent) {
        BigINT result;
        if (exponent >= result.d.max_size())
            throw std::length_error("BigINT division size overflow");
        result.d.resize(exponent + 1, 0);
        result.d.back() = 1;
        return result;
    }

    BigINT highLimbs(std::size_t count) const {
        BigINT result;
        result.d.assign(d.end() - count, d.end());
        return result;
    }

    // 去掉低位块相当于除以 BASE^count；Newton 修正项需要对负数向下取整
    void divideByLimbPower(std::size_t count, bool roundDown = false) {
        const auto end = d.begin() + (std::min)(count, d.size());
        const bool round = roundDown && neg && std::any_of(d.begin(), end,
            [](std::uint32_t limb) { return limb != 0; });
        if (count >= d.size()) {
            if (round) {
                d.resize(1);
                d[0] = 1;
            } else {
                d.clear();
                neg = false;
            }
        } else {
            d.erase(d.begin(), end);
            if (round)
                incrementMagnitude();
        }
    }

    // 将除数绝对值按块数归一化 用 Newton 迭代求放大 BASE^precision 倍的倒数下界
    // 截断的除数前缀向上修正 避免倒数估计超过真值
    static BigINT lowerReciprocal(const BigINT& divisor, std::size_t precision) {
        const std::size_t size = (std::min)(divisor.d.size(), precision + 3);
        if (precision <= 2) {
            BigINT prefix = divisor.highLimbs(size);
            if (size != divisor.d.size())
                prefix.incrementMagnitude();
            return divmod(limbPower(size + precision), prefix).first;
        }

        const std::size_t current = precision / 2 + 1;
        BigINT inverse = lowerReciprocal(divisor, current);
        BigINT prefix = divisor.highLimbs(size);
        if (size != divisor.d.size())
            prefix.incrementMagnitude();
        // 在整数缩放下计算 Newton 更新 y + y*(1 - b*y) 并保持下界
        BigINT correction = limbPower(size + current);
        correction -= prefix * inverse;
        correction *= inverse;
        correction.divideByLimbPower(size + current * 2 - precision, true);
        inverse.d.insert(inverse.d.begin(), precision - current, 0);
        inverse += correction;
        return inverse;
    }

    static std::pair<BigINT, BigINT> divmodReciprocal(const BigINT& dividend, const BigINT& divisor) {
        const std::size_t precision = dividend.d.size() - divisor.d.size() + 1;
        const BigINT inverse = lowerReciprocal(divisor, precision);
        const std::size_t prefixSize = (std::min)(dividend.d.size(), precision + 1);
        BigINT quotient = prefixSize == dividend.d.size() ? dividend * inverse : dividend.highLimbs(prefixSize) * inverse;
        quotient.divideByLimbPower(prefixSize + 1);
        quotient.neg = false;
        // 估出的商不会偏大 且至多差 1；用精确乘积求余并作一次校正
        const BigINT product = quotient * divisor;
        BigINT remainder = dividend;
        remainder.neg = false;
        remainder.subtractMagnitude(product);
        if (remainder.compareMagnitude(divisor) >= 0) {
            quotient.incrementMagnitude();
            remainder.subtractMagnitude(divisor);
        }
        quotient.neg = !quotient.isZero() && dividend.neg != divisor.neg;
        remainder.neg = !remainder.isZero() && dividend.neg;
        return {std::move(quotient), std::move(remainder)};
    }

public:
    BigINT() = default;
    BigINT(const BigINT&) = default;
    BigINT& operator=(const BigINT&) = default;

    // 移动后把源对象规范化为零 无需分配内存就能继续参与运算
    BigINT(BigINT&& other) noexcept : d(std::move(other.d)), neg(std::exchange(other.neg, false)) {
        other.d.clear();
    }

    BigINT& operator=(BigINT&& other) noexcept {
        if (this != &other) {
            d = std::move(other.d);
            other.d.clear();
            neg = std::exchange(other.neg, false);
        }
        return *this;
    }

    // 有符号最小值不能直接取反；先加 1 后取反 再转成无符号补回 1
    template<class Integer, std::enable_if_t<std::is_integral_v<Integer>, int> = 0>
    BigINT(Integer x) {
        std::uint64_t value = static_cast<std::uint64_t>(x);
        if constexpr (std::is_signed_v<Integer>) {
            if (x < 0) {
                neg = true;
                value = static_cast<std::uint64_t>(-(x + 1)) + 1;
            }
        }
        while (value) {
            d.push_back(static_cast<std::uint32_t>(value % detail::BASE));
            value /= detail::BASE;
        }
    }

    // 接受可选正负号和十进制数字；去掉前导零后 从右向左每 5 位组块
    explicit BigINT(std::string_view text) {
        std::size_t begin = 0;
        if (!text.empty() && (text.front() == '-' || text.front() == '+')) {
            neg = text.front() == '-';
            begin = 1;
        }
        if (begin == text.size())
            throw std::invalid_argument("Invalid integer");
        for (std::size_t i = begin; i < text.size(); ++i) {
            if (text[i] < '0' || text[i] > '9')
                throw std::invalid_argument("Invalid integer");
        }
        while (begin < text.size() && text[begin] == '0')
            ++begin;
        if (begin == text.size()) {
            neg = false;
            return;
        }
        d.reserve((text.size() - begin - 1) / detail::BASE_DIG + 1);
        for (std::size_t end = text.size(); end > begin;) {
            const std::size_t start = end - begin > detail::BASE_DIG ? end - detail::BASE_DIG : begin;
            std::uint32_t block = 0;
            for (std::size_t i = start; i < end; ++i)
                block = block * 10 + static_cast<std::uint32_t>(text[i] - '0');
            d.push_back(block);
            end = start;
        }
    }

    bool isZero() const noexcept {
        return d.empty();
    }

    // 返回十进制位数 不计符号；零有一位
    std::size_t digitCount() const {
        if (isZero())
            return 1;
        const std::size_t topDigits = detail::limbDigits(d.back());
        if (d.size() - 1 > (static_cast<std::size_t>(-1) - topDigits) / detail::BASE_DIG)
            throw std::length_error("BigINT decimal length overflow");
        return (d.size() - 1) * detail::BASE_DIG + topDigits;
    }

    // 一次分配输出缓冲 低位块补零到 5 位 最高块不补零
    std::string toString() const {
        if (isZero())
            return "0";
        const std::size_t count = digitCount();
        if (count > std::string().max_size() - (neg ? 1 : 0))
            throw std::length_error("BigINT string size overflow");
        const auto text_size = count + (neg ? 1 : 0);
        detail::memory_reservation reservation(text_size);
        std::string text(text_size, '0');
        std::size_t end = text.size();
        for (std::size_t i = 0; i + 1 < d.size(); ++i) {
            std::uint32_t block = d[i];
            for (int j = 0; j < detail::BASE_DIG; ++j) {
                text[--end] = static_cast<char>('0' + block % 10);
                block /= 10;
            }
        }
        std::uint32_t top = d.back();
        do {
            text[--end] = static_cast<char>('0' + top % 10);
            top /= 10;
        } while (top);
        if (neg)
            text[0] = '-';
        return text;
    }

    // 一次返回 {商, 余数}：商向零截断 非零余数与被除数同号；除零抛出异常
    static std::pair<BigINT, BigINT> divmod(const BigINT& dividend, const BigINT& divisor) {
        if (divisor.isZero())
            throw std::domain_error("BigINT division by zero");
        const int order = dividend.compareMagnitude(divisor);
        if (order < 0)
            return {BigINT(0), dividend};
        if (order == 0)
            return {BigINT(dividend.neg != divisor.neg ? -1 : 1), BigINT(0)};
        // 只有除数和估算的商都足够大时 才改用 Newton 倒数法
        if (divisor.d.size() >= detail::NEWTON_DIV_THRESHOLD
            && dividend.d.size() - divisor.d.size() + 1 >= detail::NEWTON_DIV_THRESHOLD)
            return divmodReciprocal(dividend, divisor);
        BigINT quotient, remainder;
        quotient.neg = dividend.neg != divisor.neg;
        if (divisor.d.size() == 1) {
            quotient.d.resize(dividend.d.size());
            const detail::LimbDivision division(divisor.d[0]);
            std::uint32_t carry = 0;
            for (std::size_t i = dividend.d.size(); i > 0; --i)
                quotient.d[i - 1] = division.step(dividend.d[i - 1], carry);
            if (carry != 0)
                remainder.d.push_back(carry);
        } else {
            const std::size_t n = divisor.d.size();
            const std::size_t quotientSize = dividend.d.size() - n + 1;
            if (dividend.d.size() == dividend.d.max_size())
                throw std::length_error("BigINT division size overflow");
            // Knuth D：先放大两个绝对值 使除数最高块至少为 BASE/2 便于估计每块商
            const auto scale = static_cast<std::uint32_t>(detail::BASE / (divisor.d.back() + 1));
            BigINT u;
            u.d.resize(dividend.d.size() + 1);
            const BigINT scaledDivisor = scale == 1 ? BigINT() : divisor.multiplySmall(scale);
            const BigINT& v = scale == 1 ? divisor : scaledDivisor;
            if (scale == 1) {
                std::copy(dividend.d.begin(), dividend.d.end(), u.d.begin());
            } else {
                std::uint64_t carry = 0;
                for (std::size_t i = 0; i < dividend.d.size(); ++i) {
                    const std::uint64_t product = static_cast<std::uint64_t>(dividend.d[i]) * scale + carry;
                    carry = product / detail::BASE;
                    u.d[i] = static_cast<std::uint32_t>(product - carry * detail::BASE);
                }
                u.d.back() = static_cast<std::uint32_t>(carry);
            }
            const detail::LimbDivision estimateDivision(v.d[n - 1]);
            quotient.d.assign(quotientSize, 0);
            for (std::size_t position = quotientSize; position > 0; --position) {
                const std::size_t j = position - 1;
                std::uint32_t rest = u.d[j + n];
                std::uint64_t digit;
                if (rest < v.d[n - 1]) {
                    digit = estimateDivision.step(u.d[j + n - 1], rest);
                } else {
                    // 当前余数小于 BASE 倍除数 因此这里的最高块只可能等于除数最高块
                    digit = detail::BASE - 1;
                    rest = u.d[j + n - 1] + v.d[n - 1];
                }
                while (rest < detail::BASE && digit * v.d[n - 2] > rest * detail::BASE + u.d[j + n - 2]) {
                    --digit;
                    rest += v.d[n - 1];
                }
                // carry 是 BASE 减去实际借位 合并乘法进位和减法借位
                constexpr auto bias = (detail::BASE - 1) * detail::BASE;
                std::uint64_t carry = detail::BASE;
                for (std::size_t i = 0; i < n; ++i) {
                    const auto value = bias - digit * v.d[i] + u.d[j + i] + carry;
                    carry = value / detail::BASE;
                    u.d[j + i] = static_cast<std::uint32_t>(value - carry * detail::BASE);
                }
                const auto top = u.d[j + n] + carry;
                const bool negative = top < detail::BASE;
                u.d[j + n] = static_cast<std::uint32_t>(negative ? top : top - detail::BASE);
                // 若乘减后为负 估商多了 1 把除数加回
                if (negative) {
                    --digit;
                    std::uint32_t addCarry = 0;
                    for (std::size_t i = 0; i < n; ++i) {
                        const std::uint32_t sum = u.d[j + i] + v.d[i] + addCarry;
                        addCarry = sum >= detail::BASE;
                        u.d[j + i] = static_cast<std::uint32_t>(addCarry ? sum - detail::BASE : sum);
                    }
                    const std::uint32_t sum = u.d[j + n] + addCarry;
                    u.d[j + n] = static_cast<std::uint32_t>(sum >= detail::BASE ? sum - detail::BASE : sum);
                }
                quotient.d[j] = static_cast<std::uint32_t>(digit);
            }
            // 余数与原工作区大小接近时直接复用 否则只保留余数所需的空间
            if (u.d.size() - n <= n) {
                u.d.resize(n);
                remainder = std::move(u);
            } else {
                remainder.d.assign(u.d.begin(), u.d.begin() + n);
            }
            if (scale != 1) {
                const detail::LimbDivision division(scale);
                std::uint32_t carry = 0;
                for (std::size_t i = n; i > 0; --i)
                    remainder.d[i - 1] = division.step(remainder.d[i - 1], carry);
            }
        }
        remainder.neg = dividend.neg;
        quotient.trim();
        remainder.trim();
        return {std::move(quotient), std::move(remainder)};
    }

    // 一元正负号
    BigINT operator+() const {
        return *this;
    }

    BigINT operator-() const {
        BigINT result = *this;
        if (!result.isZero())
            result.neg = !result.neg;
        return result;
    }

    // 二元算术：+、-、*、/、%
    friend BigINT operator+(BigINT left, const BigINT& right) {
        left += right;
        return left;
    }

    friend BigINT operator-(BigINT left, const BigINT& right) {
        left -= right;
        return left;
    }

    // 小规模操作数走单块或竖式乘法 较大操作数用双模数 NTT
    BigINT operator*(const BigINT& other) const {
        if (isZero() || other.isZero())
            return BigINT(0);
        if (d.size() == 1 || other.d.size() == 1) {
            BigINT result = d.size() == 1 ? other.multiplySmall(d[0]) : multiplySmall(other.d[0]);
            result.neg = neg != other.neg;
            return result;
        }
        if (d.size() > d.max_size() - other.d.size())
            throw std::length_error("BigINT allocation size overflow");
        const bool square = this == &other;
        const auto shorter = (std::min)(d.size(), other.d.size());
        if (shorter >= detail::PACKED_MULTIPLY_MIN
            && (std::max)(d.size(), other.d.size()) <= detail::PACKED_MULTIPLY_MAX)
            return square ? multiplyPacked<true>(other) : multiplyPacked<false>(other);
        if (shorter < detail::SCHOOLBOOK_LIMIT)
            return square ? multiplySchoolbook<true>(other) : multiplySchoolbook<false>(other);
        const std::size_t resultSize = d.size() + other.d.size() - 1;
        if (resultSize > detail::MAX_NTT_SIZE)
            return multiplyOversized(other);
        const std::size_t nttSize = std::bit_ceil(resultSize);
        detail::NttBuffer c1, c2;
        // 仅在足以摊平调度开销时并行处理两组模卷积
        if (detail::shouldParallelNtt(nttSize, square)) {
            auto worker = std::async(std::launch::async | std::launch::deferred, [&] {
                return detail::convolutionMod<detail::MOD1, detail::ROOT1>(d, other.d, nttSize, resultSize, square);
            });
            c2 = detail::convolutionMod<detail::MOD2, detail::ROOT2>(d, other.d, nttSize, resultSize, square);
            c1 = worker.get();
        } else {
            c1 = detail::convolutionMod<detail::MOD1, detail::ROOT1>(d, other.d, nttSize, resultSize, square);
            c2 = detail::convolutionMod<detail::MOD2, detail::ROOT2>(d, other.d, nttSize, resultSize, square);
        }
        // CRT 合成真实卷积系数 同时从低块到高块逐项处理 BASE 进位
        constexpr auto inverse = static_cast<std::uint32_t>(detail::modPow(detail::MOD1, detail::MOD2 - 2, detail::MOD2));
        constexpr auto quotient = static_cast<std::uint32_t>((static_cast<std::uint64_t>(inverse) << 32) / detail::MOD2);
        BigINT result;
        result.d.resize(resultSize + 1);
        std::uint64_t carry = 0;
        for (std::size_t i = 0; i < resultSize; ++i) {
            const std::uint64_t r1 = c1[i];
            const auto delta = static_cast<std::uint32_t>(c2[i] >= r1 ? c2[i] - r1 : c2[i] + detail::MOD2 - r1);
            const auto multiplier = detail::shoupMultiply<detail::MOD2>(delta, inverse, quotient);
            const std::uint64_t value = r1 + static_cast<std::uint64_t>(detail::MOD1) * multiplier + carry;
            result.d[i] = static_cast<std::uint32_t>(value % detail::BASE);
            carry = value / detail::BASE;
        }
        // m 块和 n 块的乘积小于 BASE^(m+n) 最后最多还有一个进位块
        result.d.back() = static_cast<std::uint32_t>(carry);
        result.neg = neg != other.neg;
        result.trim();
        return result;
    }

    friend BigINT operator/(const BigINT& left, const BigINT& right) {
        return divmod(left, right).first;
    }

    friend BigINT operator%(const BigINT& left, const BigINT& right) {
        return divmod(left, right).second;
    }

    // 复合赋值；异号相加时用较大绝对值减较小绝对值 再确定符号
    BigINT& operator+=(const BigINT& other) {
        if (other.isZero())
            return *this;
        if (isZero()) {
            *this = other;
            return *this;
        }
        if (neg == other.neg) {
            addMagnitude(other);
        } else if (compareMagnitude(other) >= 0) {
            subtractMagnitude(other);
        } else {
            BigINT result = other;
            result.subtractMagnitude(*this);
            *this = std::move(result);
        }
        return *this;
    }

    BigINT& operator-=(const BigINT& other) {
        if (this == &other) {
            d.clear();
            neg = false;
            return *this;
        }
        if (other.isZero())
            return *this;
        if (neg != other.neg) {
            addMagnitude(other);
        } else if (compareMagnitude(other) >= 0) {
            subtractMagnitude(other);
        } else {
            BigINT result = other;
            result.subtractMagnitude(*this);
            result.neg = !result.neg;
            *this = std::move(result);
        }
        return *this;
    }

    BigINT& operator*=(const BigINT& other) {
        *this = *this * other;
        return *this;
    }

    BigINT& operator/=(const BigINT& other) {
        *this = divmod(*this, other).first;
        return *this;
    }

    BigINT& operator%=(const BigINT& other) {
        *this = divmod(*this, other).second;
        return *this;
    }

    // 自增、自减；后缀版本返回修改前的值
    BigINT& operator++() {
        if (neg)
            decrementMagnitude();
        else
            incrementMagnitude();
        return *this;
    }

    BigINT operator++(int) {
        BigINT previous = *this;
        ++*this;
        return previous;
    }

    BigINT& operator--() {
        if (isZero()) {
            d.push_back(1);
            neg = true;
        } else if (neg) {
            incrementMagnitude();
        } else {
            decrementMagnitude();
        }
        return *this;
    }

    BigINT operator--(int) {
        BigINT previous = *this;
        --*this;
        return previous;
    }

    // == 和 <=> 提供 C++20 的完整比较；两个负数的绝对值顺序需要反转
    friend bool operator==(const BigINT& left, const BigINT& right) noexcept {
        return left.neg == right.neg && left.d == right.d;
    }

    friend std::strong_ordering operator<=>(const BigINT& left, const BigINT& right) noexcept {
        if (left.neg != right.neg)
            return left.neg ? std::strong_ordering::less : std::strong_ordering::greater;
        const int order = left.compareMagnitude(right);
        return (left.neg ? -order : order) <=> 0;
    }

    // 流输出使用十进制；输入读一个记号 格式错误则置 failbit 保留旧值
    friend std::ostream& operator<<(std::ostream& os, const BigINT& value) {
        return os << value.toString();
    }

    friend std::istream& operator>>(std::istream& is, BigINT& value) {
        std::string text;
        if (is >> text) {
            try {
                value = BigINT(std::string_view(text));
            } catch (const std::invalid_argument&) {
                is.setstate(std::ios::failbit);
            }
        }
        return is;
    }
};

namespace detail {

// BigFLOAT 共用的十进制数块运算 不改变 BigINT 的公开接口和零的表示
struct DecimalAccess {
    static bool isNegative(const BigINT& value) noexcept {
        return value.neg;
    }

    static int compareMagnitude(const BigINT& left, const BigINT& right) noexcept {
        return left.compareMagnitude(right);
    }

    // Lehmer 批量取余 用高位区间验证每个商 再一次性更新两个完整整数
    static bool reduceGcd(BigINT& left, BigINT& right) noexcept {
        const auto size = left.d.size();
        if (size < 6 || size != right.d.size())
            return false;
        constexpr auto base = static_cast<std::int64_t>(BASE);
        const auto head = [size](const BigINT& value) {
            return (value.d[size - 1] * base + value.d[size - 2]) * base + value.d[size - 3];
        };
        auto x = head(left), y = head(right);
        if (x <= y)
            return false;

        constexpr std::int64_t limit = 100000000;
        std::int64_t a = 1, b = 0, c = 0, d = 1;
        unsigned steps = 0;
        const auto low = [](std::int64_t u, std::int64_t v) {
            return (std::min)(u, std::int64_t{0}) + (std::min)(v, std::int64_t{0});
        };
        const auto high = [](std::int64_t u, std::int64_t v) {
            return (std::max)(u, std::int64_t{0}) + (std::max)(v, std::int64_t{0});
        };
        while (y != 0) {
            const auto q = x / y;
            if (q > limit)
                break;
            const auto e = a - q * c, f = b - q * d;
            if (e < -limit || e > limit || f < -limit || f > limit)
                break;
            const auto r = x - q * y;
            // 每个被截去的尾部归一化后都在 [0,1) 内
            if (r + low(e, f) < 0 || r + high(e, f) >= y + low(c, d))
                break;
            x = y;
            y = r;
            a = c;
            b = d;
            c = e;
            d = f;
            ++steps;
        }
        if (steps < 2)
            return false;

        // 给有符号进位加固定偏置 令每块都可用无符号常数除法
        constexpr auto bias = 2 * limit;
        constexpr auto padding = (base - 1) * bias;
        std::uint64_t carryLeft = bias, carryRight = bias;
        for (std::size_t i = 0; i < size; ++i) {
            const auto l = static_cast<std::int64_t>(left.d[i]);
            const auto r = static_cast<std::int64_t>(right.d[i]);
            const auto first = static_cast<std::uint64_t>(padding + a * l + b * r) + carryLeft;
            const auto second = static_cast<std::uint64_t>(padding + c * l + d * r) + carryRight;
            carryLeft = first / BASE;
            carryRight = second / BASE;
            left.d[i] = static_cast<std::uint32_t>(first - carryLeft * BASE);
            right.d[i] = static_cast<std::uint32_t>(second - carryRight * BASE);
        }
        left.neg = right.neg = false;
        left.trim();
        right.trim();
        return true;
    }

    static bool tryMagnitude(const BigINT& value, std::uint64_t& out) noexcept {
        static_assert((std::numeric_limits<std::uint64_t>::max)() / BASE / BASE / BASE > 0);
        const auto size = value.d.size();
        if (size <= 1) {
            out = size == 0 ? 0 : value.d.front();
            return true;
        }
        if (size > 4)
            return false;
        std::uint64_t magnitude = value.d.back();
        for (std::size_t i = size - 1; i > 1; --i)
            magnitude = magnitude * BASE + value.d[i - 1];
        const auto low = value.d.front();
        if (size == 4 && magnitude > ((std::numeric_limits<std::uint64_t>::max)() - low) / BASE)
            return false;
        out = magnitude * BASE + low;
        return true;
    }

    // 调用方保证去掉低位后至多保留 19 个十进制数字
    static std::uint64_t leadingMagnitude(const BigINT& value, std::size_t drop) noexcept {
        const auto offset = drop / BASE_DIG;
        const auto divisor = DECIMAL_POWERS[drop % BASE_DIG];
        if (offset >= value.d.size())
            return 0;
        std::uint64_t prefix = 0;
        for (std::size_t i = value.d.size(); i > offset + 1; --i)
            prefix = prefix * BASE + value.d[i - 1];
        return prefix * (BASE / divisor) + value.d[offset] / divisor;
    }

    template<class Integer>
    static bool tryNative(const BigINT& value, Integer& out) noexcept {
        static_assert(std::is_integral_v<Integer> && !std::is_same_v<Integer, bool>);
        static_assert(sizeof(Integer) <= sizeof(std::uint64_t));
        constexpr auto positiveLimit = static_cast<std::uint64_t>((std::numeric_limits<Integer>::max)());
        if constexpr (std::is_unsigned_v<Integer>) {
            if (value.neg)
                return false;
        }
        std::uint64_t magnitude = 0;
        if (!tryMagnitude(value, magnitude) || magnitude > positiveLimit + value.neg)
            return false;
        if constexpr (std::is_signed_v<Integer>) {
            if (value.neg) {
                out = magnitude > positiveLimit ? (std::numeric_limits<Integer>::min)()
                    : static_cast<Integer>(-static_cast<std::int64_t>(magnitude));
                return true;
            }
        }
        out = static_cast<Integer>(magnitude);
        return true;
    }

    static void negate(BigINT& value) noexcept {
        if (!value.isZero())
            value.neg = !value.neg;
    }

    // 正整数单块除法原地生成商 余数直接返回给 BigFLOAT 做精确舍入
    static std::uint32_t divideMagnitudeByLimb(BigINT& value, std::uint32_t divisor) noexcept {
        const LimbDivision division(divisor);
        std::uint32_t remainder = 0;
        for (std::size_t i = value.d.size(); i != 0; --i)
            value.d[i - 1] = division.step(value.d[i - 1], remainder);
        value.trim();
        return remainder;
    }

    static std::uint32_t magnitudeRemainder(const BigINT& value, std::uint32_t divisor) noexcept {
        const LimbDivision division(divisor);
        std::uint32_t remainder = 0;
        for (std::size_t i = value.d.size(); i != 0; --i)
            division.step(value.d[i - 1], remainder);
        return remainder;
    }

    static std::uint32_t singleLimbMagnitude(const BigINT& value) noexcept {
        return value.d.size() == 1 ? value.d[0] : 0;
    }

    static bool isOdd(const BigINT& value) noexcept {
        return !value.d.empty() && (value.d[0] & 1u) != 0;
    }

    static BigINT shift(const BigINT& value, std::size_t digits) {
        if (digits == 0 || value.isZero())
            return value;
        const std::size_t limbs = digits / BASE_DIG;
        const auto factor = DECIMAL_POWERS[digits % BASE_DIG];
        const bool extra = factor != 1 && value.d.back() >= BASE / factor;
        if (limbs > value.d.max_size() - value.d.size() - extra)
            throw std::length_error("BigINT decimal shift size overflow");
        BigINT result;
        result.d.resize(limbs + value.d.size() + extra);
        if (factor == 1) {
            std::copy(value.d.begin(), value.d.end(), result.d.begin() + limbs);
        } else {
            std::uint64_t carry = 0;
            for (std::size_t i = 0; i < value.d.size(); ++i) {
                const auto product = value.d[i] * static_cast<std::uint64_t>(factor) + carry;
                carry = product / BASE;
                result.d[limbs + i] = static_cast<std::uint32_t>(product - carry * BASE);
            }
            if (extra)
                result.d.back() = static_cast<std::uint32_t>(carry);
        }
        result.neg = value.neg;
        return result;
    }

    // 已有独占系数时原地移动 只在确实需要新数块时扩容
    static void shiftInPlace(BigINT& value, std::size_t digits) {
        if (digits == 0 || value.isZero())
            return;
        if (digits >= BASE_DIG) {
            value = shift(value, digits);
            return;
        }
        const auto factor = DECIMAL_POWERS[digits];
        auto& limbs = value.d;
        const auto size = limbs.size();
        const bool extra = limbs.back() >= BASE / factor;
        if (extra)
            limbs.resize(size + 1);
        std::uint64_t carry = 0;
        for (std::size_t i = 0; i < size; ++i) {
            const auto product = limbs[i] * static_cast<std::uint64_t>(factor) + carry;
            carry = product / BASE;
            limbs[i] = static_cast<std::uint32_t>(product - carry * BASE);
        }
        if (extra)
            limbs.back() = static_cast<std::uint32_t>(carry);
    }

    static BigINT decimalPower(std::size_t digits) {
        BigINT result = BigINT::limbPower(digits / BASE_DIG);
        result.d.back() = DECIMAL_POWERS[digits % BASE_DIG];
        return result;
    }

    // 丢掉完整低块 再把剩余块除以 10^r；负数仍向零截断
    static void truncate(BigINT& value, std::size_t digits) {
        const std::size_t limbs = digits / BASE_DIG;
        if (limbs >= value.d.size()) {
            value.d.clear();
            value.neg = false;
            return;
        }
        if (limbs != 0)
            value.d.erase(value.d.begin(), value.d.begin() + limbs);
        const auto remainder = digits % BASE_DIG;
        if (remainder != 0) {
            const auto factor = DECIMAL_POWERS[remainder];
            const auto width = BASE / factor;
            std::uint32_t carry = 0;
            for (std::size_t i = value.d.size(); i != 0; --i) {
                const auto limb = value.d[i - 1];
                const auto quotient = limb / factor;
                value.d[i - 1] = static_cast<std::uint32_t>(carry * width + quotient);
                carry = limb - quotient * factor;
            }
            value.trim();
        }
    }

    // 规范化只扫描低位零块以及第一个非零块中的末尾零
    static std::size_t stripTrailingZeros(BigINT& value) {
        if (value.isZero() || value.d[0] % 10 != 0)
            return 0;
        std::size_t limbs = 0;
        while (value.d[limbs] == 0)
            ++limbs;
        std::size_t digits = limbs * BASE_DIG;
        for (auto limb = value.d[limbs]; limb % 10 == 0; limb /= 10)
            ++digits;
        truncate(value, digits);
        return digits;
    }

    // 比较被舍弃部分与 10^digits/2；低于分界块的非零值是 sticky 位
    static int compareDiscardedToHalf(const BigINT& value, std::size_t digits) noexcept {
        if (digits == 0)
            return -1;
        const std::size_t i = (digits - 1) / BASE_DIG;
        if (i >= value.d.size())
            return -1;
        const std::uint32_t place = DECIMAL_POWERS[(digits - 1) % BASE_DIG];
        const std::uint32_t limb = static_cast<std::uint32_t>(value.d[i] % (10 * place));
        const std::uint32_t half = 5 * place;
        if (limb != half)
            return limb < half ? -1 : 1;
        for (std::size_t j = 0; j < i; ++j) {
            if (value.d[j] != 0)
                return 1;
        }
        return 0;
    }

    static std::size_t roundAndNormalize(BigINT& value, std::size_t precision, int tieDirection = 0) {
        const std::size_t count = value.digitCount();
        std::size_t shift = 0;
        if (!value.isZero() && count > precision) {
            shift = count - precision;
            const int order = compareDiscardedToHalf(value, shift);
            truncate(value, shift);
            // 更小的加数只影响恰好中点；其余情况仍按最近值舍入
            if (order > 0 || (order == 0 && (tieDirection > 0 || (tieDirection == 0 && isOdd(value)))))
                value.incrementMagnitude();
        }
        return shift + stripTrailingZeros(value);
    }

    // 虚拟补零时只读取相邻两个块 不分配对齐后的数
    static std::uint32_t shiftedLimb(const BigINT& value, std::size_t i,
        std::size_t offset, std::uint32_t factor) noexcept {
        if (i < offset)
            return 0;
        i -= offset;
        const std::uint64_t low = i < value.d.size() ? static_cast<std::uint64_t>(value.d[i]) * factor : 0;
        if (factor == 1)
            return static_cast<std::uint32_t>(low);
        const auto previous = i != 0 && i <= value.d.size() ? value.d[i - 1] : 0;
        return static_cast<std::uint32_t>(low % BASE + previous / (BASE / factor));
    }

    static int comparePadded(const BigINT& left, const BigINT& right) {
        const std::size_t leftDigits = left.digitCount(), rightDigits = right.digitCount();
        if (leftDigits == rightDigits)
            return left.compareMagnitude(right);
        const BigINT& longer = leftDigits > rightDigits ? left : right;
        const BigINT& shorter = leftDigits > rightDigits ? right : left;
        const std::size_t gap = leftDigits > rightDigits ? leftDigits - rightDigits : rightDigits - leftDigits;
        const std::size_t offset = gap / BASE_DIG;
        const auto factor = DECIMAL_POWERS[gap % BASE_DIG];
        for (std::size_t i = longer.d.size(); i != 0; --i) {
            const auto padded = shiftedLimb(shorter, i - 1, offset, factor);
            if (longer.d[i - 1] != padded)
                return (longer.d[i - 1] < padded) == (leftDigits > rightDigits) ? -1 : 1;
        }
        return 0;
    }
};

// 数字字面量由编译器检查分隔符 引号中的字符串仍按普通构造规则解析
template<class Parser>
inline auto parseNumericLiteral(std::string_view text, Parser parse) {
    if (text.find('\'') == std::string_view::npos)
        return parse(text);
    std::string digits;
    digits.reserve(text.size());
    for (const char ch : text) {
        if (ch != '\'')
            digits.push_back(ch);
    }
    return parse(std::string_view(digits));
}

struct IntegerLiteral {
    static unsigned radix(std::string_view text) noexcept {
        if (text.size() < 2 || text.front() != '0')
            return 10;
        if (text[1] == 'x' || text[1] == 'X')
            return 16;
        if (text[1] == 'b' || text[1] == 'B')
            return 2;
        return 8;
    }

    static BigINT parse(std::string_view text) {
        const unsigned base = radix(text);
        if (base == 10)
            return BigINT(text);
        if (base == 2 || base == 16)
            text.remove_prefix(2);
        if (text.empty())
            throw std::invalid_argument("Invalid BigINT literal");
        BigINT result;
        // 用十进制数块逐位累积 不受内置整数宽度限制
        for (const char ch : text) {
            std::uint32_t digit;
            if (ch >= '0' && ch <= '9')
                digit = static_cast<std::uint32_t>(ch - '0');
            else if (ch >= 'a' && ch <= 'f')
                digit = static_cast<std::uint32_t>(ch - 'a' + 10);
            else if (ch >= 'A' && ch <= 'F')
                digit = static_cast<std::uint32_t>(ch - 'A' + 10);
            else
                throw std::invalid_argument("Invalid BigINT literal");
            if (digit >= base)
                throw std::invalid_argument("Invalid BigINT literal");
            for (auto& limb : result.d) {
                const auto current = limb * base + digit;
                limb = static_cast<std::uint32_t>(current % BASE);
                digit = static_cast<std::uint32_t>(current / BASE);
            }
            if (digit != 0)
                result.d.push_back(digit);
        }
        return result;
    }
};

} // namespace detail

namespace literals {

// 直接读取源码拼写 不先转换为内置整数
inline BigINT operator""_bi(const char* text) {
    return detail::parseNumericLiteral(text, detail::IntegerLiteral::parse);
}

inline BigINT operator""_bi(const char* text, std::size_t size) {
    return BigINT(std::string_view(text, size));
}

} // 命名空间 literals
} // namespace bigint

#endif
