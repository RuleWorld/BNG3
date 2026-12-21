#pragma once

#include <charconv>
#include <cmath>
#include <cstdio>
#include <string>
#include <string_view>

namespace bng::io {
namespace detail {

inline std::string escapeJsonString(std::string_view text) {
    std::string out;
    out.reserve(text.size() + 4);
    const char* data = text.data();
    const std::size_t len = text.size();
    std::size_t spanStart = 0;
    for (std::size_t i = 0; i < len; ++i) {
        const unsigned char c = static_cast<unsigned char>(data[i]);
        const char* esc = nullptr;
        switch (c) {
            case '"': esc = "\\\""; break;
            case '\\': esc = "\\\\"; break;
            case '\b': esc = "\\b"; break;
            case '\f': esc = "\\f"; break;
            case '\n': esc = "\\n"; break;
            case '\r': esc = "\\r"; break;
            case '\t': esc = "\\t"; break;
            default:
                if (c >= 0x20) continue;
                break;
        }
        if (i > spanStart) {
            out.append(data + spanStart, i - spanStart);
        }
        if (esc) {
            out.append(esc, 2);
        } else {
            char buf[8];
            std::snprintf(buf, sizeof(buf), "\\u%04x", static_cast<unsigned int>(c));
            out.append(buf, 6);
        }
        spanStart = i + 1;
    }
    if (len > spanStart) {
        out.append(data + spanStart, len - spanStart);
    }
    return out;
}

inline std::string formatJsonDouble(double val) {
    if (!std::isfinite(val)) {
        return "null";
    }
    char buf[32];
#if defined(__cpp_lib_to_chars) && __cpp_lib_to_chars >= 201611L
    auto [ptr, ec] = std::to_chars(buf, buf + sizeof(buf), val, std::chars_format::general, 15);
    if (ec == std::errc{}) {
        return std::string(buf, static_cast<std::size_t>(ptr - buf));
    }
#endif
    const int n = std::snprintf(buf, sizeof(buf), "%.15g", val);
    return n > 0 ? std::string(buf, static_cast<std::size_t>(n)) : std::string("0");
}

} // namespace detail

using detail::escapeJsonString;
using detail::formatJsonDouble;

} // namespace bng::io
