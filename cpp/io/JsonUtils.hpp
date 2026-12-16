#pragma once

#include <cmath>
#include <iomanip>
#include <sstream>
#include <string>

namespace bng::io {
namespace detail {

inline std::string escapeJsonString(const std::string& text) {
    std::string out;
    out.reserve(text.size() + 4);
    for (unsigned char c : text) {
        switch (c) {
            case '"': out += "\\\""; break;
            case '\\': out += "\\\\"; break;
            case '\b': out += "\\b"; break;
            case '\f': out += "\\f"; break;
            case '\n': out += "\\n"; break;
            case '\r': out += "\\r"; break;
            case '\t': out += "\\t"; break;
            default:
                if (c < 0x20) {
                    std::ostringstream hex;
                    hex << "\\u" << std::hex << std::setw(4) << std::setfill('0') << static_cast<int>(c);
                    out += hex.str();
                } else {
                    out.push_back(static_cast<char>(c));
                }
                break;
        }
    }
    return out;
}

inline std::string formatJsonDouble(double val) {
    if (!std::isfinite(val)) {
        return "null";
    }
    std::ostringstream oss;
    oss << std::setprecision(15) << val;
    return oss.str();
}

} // namespace detail

using detail::escapeJsonString;
using detail::formatJsonDouble;

} // namespace bng::io
