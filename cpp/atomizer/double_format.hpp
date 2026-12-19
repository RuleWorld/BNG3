#pragma once

#include <charconv>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string_view>

namespace bng::atomizer {

// Apple libc++ only provides floating-point std::to_chars when deploying to
// macOS 13.3+. macOS wheels target macOS 11.0 (-mmacosx-version-min=11.0), so
// gate floating-point std::to_chars on libc++'s availability macro (matching
// cpp/engine/OdeIntegrator.cpp) and provide an exact shortest round-tripping
// fallback for older deployment targets.
#if defined(_LIBCPP_AVAILABILITY_HAS_TO_CHARS_FLOATING_POINT)
#if _LIBCPP_AVAILABILITY_HAS_TO_CHARS_FLOATING_POINT
#define BNG3_ATOMIZER_HAS_FP_TO_CHARS 1
#endif
#elif defined(__cpp_lib_to_chars) && __cpp_lib_to_chars >= 201611L
#define BNG3_ATOMIZER_HAS_FP_TO_CHARS 1
#endif

inline std::size_t format_double_general(char* buf, std::size_t buf_size, double value) {
#if defined(BNG3_ATOMIZER_HAS_FP_TO_CHARS)
    auto r = std::to_chars(buf, buf + buf_size, value);
    return (r.ec == std::errc{}) ? static_cast<std::size_t>(r.ptr - buf) : 0;
#else
    for (int prec = 15; prec <= 17; ++prec) {
        int n = std::snprintf(buf, buf_size, "%.*g", prec, value);
        if (n <= 0 || static_cast<std::size_t>(n) >= buf_size) continue;
        if (prec == 17 || std::strtod(buf, nullptr) == value) {
            return static_cast<std::size_t>(n);
        }
    }
    return 0;
#endif
}

inline std::size_t format_double_scientific(char* buf, std::size_t buf_size, double value) {
#if defined(BNG3_ATOMIZER_HAS_FP_TO_CHARS)
    auto r = std::to_chars(buf, buf + buf_size, value, std::chars_format::scientific);
    return (r.ec == std::errc{}) ? static_cast<std::size_t>(r.ptr - buf) : 0;
#else
    // Find shortest mantissa precision whose scientific notation round-trips to `value`.
    char tmp[64];
    int chosen_n = 0;
    for (int prec = 0; prec <= 16; ++prec) {
        int n = std::snprintf(tmp, sizeof(tmp), "%.*e", prec, value);
        if (n <= 0 || static_cast<std::size_t>(n) >= sizeof(tmp)) continue;
        if (prec == 16 || std::strtod(tmp, nullptr) == value) {
            chosen_n = n;
            break;
        }
    }
    if (chosen_n <= 0) return 0;
    // Strip any trailing fractional zeros before 'e' to match std::to_chars shortest form.
    std::string_view sv(tmp, static_cast<std::size_t>(chosen_n));
    const std::size_t epos = sv.find('e');
    if (epos == std::string_view::npos) {
        if (sv.size() >= buf_size) return 0;
        std::memcpy(buf, sv.data(), sv.size());
        return sv.size();
    }
    std::size_t mant_end = epos;
    if (sv.substr(0, epos).find('.') != std::string_view::npos) {
        while (mant_end > 0 && sv[mant_end - 1] == '0') --mant_end;
        if (mant_end > 0 && sv[mant_end - 1] == '.') --mant_end;
    }
    const std::size_t exp_len = sv.size() - epos;
    const std::size_t total = mant_end + exp_len;
    if (total >= buf_size) return 0;
    std::memcpy(buf, sv.data(), mant_end);
    std::memcpy(buf + mant_end, sv.data() + epos, exp_len);
    buf[total] = '\0';
    return total;
#endif
}

} // namespace bng::atomizer
