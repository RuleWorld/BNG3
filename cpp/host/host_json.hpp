#pragma once

#include <charconv>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <stdexcept>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace bng::host {

// ---------------------------------------------------------------------------
// Zero-allocation JSON escaping & double formatting helpers
// ---------------------------------------------------------------------------

inline void appendJsonEscaped(std::string& out, std::string_view input) {
    const char* data = input.data();
    const std::size_t len = input.size();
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
}

inline void appendJsonDouble(std::string& out, double v) {
    if (!std::isfinite(v)) {
        out.append("null", 4);
        return;
    }
    char buf[32];
    const int n = std::snprintf(buf, sizeof(buf), "%.17g", v);
    if (n > 0) {
        out.append(buf, static_cast<std::size_t>(n));
    } else {
        out.append("0", 1);
    }
}

inline std::string jsonDoubleStr(double v) {
    std::string out;
    appendJsonDouble(out, v);
    return out;
}

struct JsonQuoted {
    std::string_view value;
};

struct JsonNullableQuoted {
    std::string_view value;
    bool present;
};

struct JsonNumber {
    double value;
};

struct JsonNullableNumber {
    double value;
    bool present;
};

struct JsonNullableU32 {
    uint32_t value;
    bool present;
};

inline JsonQuoted jsonString(std::string_view s) noexcept { return JsonQuoted{s}; }

inline JsonNullableQuoted jsonNullableString(std::string_view s) noexcept {
    return JsonNullableQuoted{s, !s.empty()};
}

inline JsonNumber jsonDouble(double v) noexcept { return JsonNumber{v}; }

inline JsonNullableNumber jsonNullableDouble(bool present, double v) noexcept {
    return JsonNullableNumber{v, present};
}

inline JsonNullableU32 jsonNullableU32(bool present, uint32_t v) noexcept {
    return JsonNullableU32{v, present};
}

// Lightweight direct-to-string JSON builder (replaces std::ostringstream in
// host ABI modules to avoid iostream/locale overhead and temporary strings).
class JsonWriter {
public:
    explicit JsonWriter(std::size_t reserveBytes = 256) {
        buf_.reserve(reserveBytes);
    }

    JsonWriter& operator<<(const char* s) {
        if (s) buf_.append(s);
        return *this;
    }

    JsonWriter& operator<<(std::string_view s) {
        buf_.append(s.data(), s.size());
        return *this;
    }

    JsonWriter& operator<<(const std::string& s) {
        buf_.append(s);
        return *this;
    }

    JsonWriter& operator<<(char c) {
        buf_.push_back(c);
        return *this;
    }

    JsonWriter& operator<<(JsonQuoted q) {
        buf_.push_back('"');
        appendJsonEscaped(buf_, q.value);
        buf_.push_back('"');
        return *this;
    }

    JsonWriter& operator<<(JsonNullableQuoted q) {
        if (!q.present) {
            buf_.append("null", 4);
        } else {
            buf_.push_back('"');
            appendJsonEscaped(buf_, q.value);
            buf_.push_back('"');
        }
        return *this;
    }

    JsonWriter& operator<<(JsonNumber n) {
        appendJsonDouble(buf_, n.value);
        return *this;
    }

    JsonWriter& operator<<(JsonNullableNumber n) {
        if (!n.present) {
            buf_.append("null", 4);
        } else {
            appendJsonDouble(buf_, n.value);
        }
        return *this;
    }

    JsonWriter& operator<<(JsonNullableU32 u) {
        if (!u.present) {
            buf_.append("null", 4);
        } else {
            (*this) << u.value;
        }
        return *this;
    }

    JsonWriter& operator<<(double v) {
        appendJsonDouble(buf_, v);
        return *this;
    }

    template <typename IntT,
              std::enable_if_t<std::is_integral_v<IntT> && !std::is_same_v<IntT, bool> &&
                                   !std::is_same_v<IntT, char>,
                               int> = 0>
    JsonWriter& operator<<(IntT v) {
        char tmp[32];
        auto [ptr, ec] = std::to_chars(tmp, tmp + sizeof(tmp), v);
        if (ec == std::errc{}) {
            buf_.append(tmp, static_cast<std::size_t>(ptr - tmp));
        }
        return *this;
    }

    const std::string& str() const noexcept { return buf_; }
    std::string&& takeString() noexcept { return std::move(buf_); }

    std::vector<uint8_t> toBytes() const {
        return std::vector<uint8_t>(buf_.begin(), buf_.end());
    }

private:
    std::string buf_;
};

// ---------------------------------------------------------------------------
// Flat-storage recursive-descent UTF-8 JSON parser
// ---------------------------------------------------------------------------

struct JsonValue {
    enum class Kind : uint8_t { Null, Bool, Number, String, Array, Object };
    struct Member;
    Kind kind = Kind::Null;
    bool boolVal = false;
    double numVal = 0.0;
    std::string strVal;
    std::vector<JsonValue> arrVal;
    std::vector<Member> objVal;

    JsonValue() noexcept;
    ~JsonValue();
    JsonValue(const JsonValue&);
    JsonValue& operator=(const JsonValue&);
    JsonValue(JsonValue&&) noexcept;
    JsonValue& operator=(JsonValue&&) noexcept;

    bool isNull() const noexcept { return kind == Kind::Null; }
    bool isBool() const noexcept { return kind == Kind::Bool; }
    bool isNumber() const noexcept { return kind == Kind::Number; }
    bool isString() const noexcept { return kind == Kind::String; }
    bool isArray() const noexcept { return kind == Kind::Array; }
    bool isObject() const noexcept { return kind == Kind::Object; }
};

struct JsonValue::Member {
    std::string first;
    JsonValue second;
};

inline JsonValue::JsonValue() noexcept = default;
inline JsonValue::~JsonValue() = default;
inline JsonValue::JsonValue(const JsonValue&) = default;
inline JsonValue& JsonValue::operator=(const JsonValue&) = default;
inline JsonValue::JsonValue(JsonValue&&) noexcept = default;
inline JsonValue& JsonValue::operator=(JsonValue&&) noexcept = default;

class JsonParser {
public:
    explicit JsonParser(std::string_view s) noexcept : s_(s) {}

    bool parseRootObject(JsonValue& out, std::string& err) {
        skipWs();
        if (!parseObject(out, err, 0)) return false;
        skipWs();
        if (pos_ != s_.size()) {
            err = "Trailing bytes after JSON object";
            return false;
        }
        return true;
    }

private:
    static constexpr int kMaxDepth = 64;

    static bool isDigit(char c) noexcept { return c >= '0' && c <= '9'; }

    char peek() const noexcept { return pos_ < s_.size() ? s_[pos_] : '\0'; }

    bool consume(char c) noexcept {
        if (pos_ < s_.size() && s_[pos_] == c) {
            ++pos_;
            return true;
        }
        return false;
    }

    void skipWs() noexcept {
        while (pos_ < s_.size()) {
            const char c = s_[pos_];
            if (c == ' ' || c == '\t' || c == '\n' || c == '\r') {
                ++pos_;
            } else {
                break;
            }
        }
    }

    bool parseString(std::string& out, std::string& err) {
        if (!consume('"')) {
            err = "Expected '\"' for JSON string";
            return false;
        }
        out.clear();
        std::size_t spanStart = pos_;
        while (pos_ < s_.size()) {
            const char c = s_[pos_++];
            if (c == '"') {
                if (pos_ - 1 > spanStart) {
                    out.append(s_.data() + spanStart, (pos_ - 1) - spanStart);
                }
                return true;
            }
            if (c == '\\') {
                if (pos_ - 1 > spanStart) {
                    out.append(s_.data() + spanStart, (pos_ - 1) - spanStart);
                }
                if (pos_ >= s_.size()) {
                    err = "Unterminated JSON string escape";
                    return false;
                }
                const char e = s_[pos_++];
                switch (e) {
                    case '"': out.push_back('"'); break;
                    case '\\': out.push_back('\\'); break;
                    case '/': out.push_back('/'); break;
                    case 'b': out.push_back('\b'); break;
                    case 'f': out.push_back('\f'); break;
                    case 'n': out.push_back('\n'); break;
                    case 'r': out.push_back('\r'); break;
                    case 't': out.push_back('\t'); break;
                    case 'u': {
                        if (pos_ + 4 > s_.size()) {
                            err = "Incomplete \\u escape in JSON string";
                            return false;
                        }
                        unsigned int code = 0;
                        for (int i = 0; i < 4; ++i) {
                            const char h = s_[pos_++];
                            code <<= 4;
                            if (h >= '0' && h <= '9') code |= static_cast<unsigned int>(h - '0');
                            else if (h >= 'a' && h <= 'f') code |= static_cast<unsigned int>(h - 'a' + 10);
                            else if (h >= 'A' && h <= 'F') code |= static_cast<unsigned int>(h - 'A' + 10);
                            else {
                                err = "Invalid hex digit in \\u escape";
                                return false;
                            }
                        }
                        if (code < 0x80) {
                            out.push_back(static_cast<char>(code));
                        } else if (code < 0x800) {
                            out.push_back(static_cast<char>(0xC0 | (code >> 6)));
                            out.push_back(static_cast<char>(0x80 | (code & 0x3F)));
                        } else {
                            out.push_back(static_cast<char>(0xE0 | (code >> 12)));
                            out.push_back(static_cast<char>(0x80 | ((code >> 6) & 0x3F)));
                            out.push_back(static_cast<char>(0x80 | (code & 0x3F)));
                        }
                        break;
                    }
                    default:
                        err = "Unknown JSON escape sequence";
                        return false;
                }
                spanStart = pos_;
            }
        }
        err = "Unterminated JSON string";
        return false;
    }

    bool parseObject(JsonValue& out, std::string& err, int depth) {
        if (depth > kMaxDepth) {
            err = "JSON nesting depth exceeded";
            return false;
        }
        if (!consume('{')) {
            err = "Expected '{' in JSON object";
            return false;
        }
        out = JsonValue{};
        out.kind = JsonValue::Kind::Object;
        skipWs();
        if (consume('}')) return true;
        while (true) {
            skipWs();
            std::string key;
            if (!parseString(key, err)) return false;
            skipWs();
            if (!consume(':')) {
                err = "Expected ':' after JSON key '" + key + "'";
                return false;
            }
            skipWs();
            JsonValue val;
            if (!parseValue(val, err, depth + 1)) return false;
            bool replaced = false;
            for (auto& kv : out.objVal) {
                if (kv.first == key) {
                    kv.second = std::move(val);
                    replaced = true;
                    break;
                }
            }
            if (!replaced) {
                out.objVal.push_back(JsonValue::Member{std::move(key), std::move(val)});
            }
            skipWs();
            if (consume(',')) continue;
            if (consume('}')) break;
            err = "Expected ',' or '}' in JSON object";
            return false;
        }
        return true;
    }

    bool parseArray(JsonValue& out, std::string& err, int depth) {
        if (depth > kMaxDepth) {
            err = "JSON nesting depth exceeded";
            return false;
        }
        if (!consume('[')) {
            err = "Expected '[' in JSON array";
            return false;
        }
        out = JsonValue{};
        out.kind = JsonValue::Kind::Array;
        skipWs();
        if (consume(']')) return true;
        while (true) {
            skipWs();
            JsonValue elem;
            if (!parseValue(elem, err, depth + 1)) return false;
            out.arrVal.push_back(std::move(elem));
            skipWs();
            if (consume(',')) continue;
            if (consume(']')) break;
            err = "Expected ',' or ']' in JSON array";
            return false;
        }
        return true;
    }

    bool parseValue(JsonValue& out, std::string& err, int depth) {
        skipWs();
        const char c = peek();
        if (c == '{') return parseObject(out, err, depth);
        if (c == '[') return parseArray(out, err, depth);
        if (c == '"') {
            out = JsonValue{};
            out.kind = JsonValue::Kind::String;
            return parseString(out.strVal, err);
        }
        if (s_.substr(pos_, 4) == "true") {
            pos_ += 4;
            out = JsonValue{};
            out.kind = JsonValue::Kind::Bool;
            out.boolVal = true;
            return true;
        }
        if (s_.substr(pos_, 5) == "false") {
            pos_ += 5;
            out = JsonValue{};
            out.kind = JsonValue::Kind::Bool;
            out.boolVal = false;
            return true;
        }
        if (s_.substr(pos_, 4) == "null") {
            pos_ += 4;
            out = JsonValue{};
            out.kind = JsonValue::Kind::Null;
            return true;
        }
        if (c == '-' || isDigit(c)) {
            const std::size_t start = pos_;
            if (s_[pos_] == '-') ++pos_;
            while (pos_ < s_.size() && isDigit(s_[pos_])) ++pos_;
            if (pos_ < s_.size() && s_[pos_] == '.') {
                ++pos_;
                while (pos_ < s_.size() && isDigit(s_[pos_])) ++pos_;
            }
            if (pos_ < s_.size() && (s_[pos_] == 'e' || s_[pos_] == 'E')) {
                ++pos_;
                if (pos_ < s_.size() && (s_[pos_] == '+' || s_[pos_] == '-')) ++pos_;
                while (pos_ < s_.size() && isDigit(s_[pos_])) ++pos_;
            }
            const std::size_t tokLen = pos_ - start;
            char stackBuf[64];
            std::string heapBuf;
            const char* cstr = nullptr;
            if (tokLen < sizeof(stackBuf)) {
                std::memcpy(stackBuf, s_.data() + start, tokLen);
                stackBuf[tokLen] = '\0';
                cstr = stackBuf;
            } else {
                heapBuf.assign(s_.data() + start, tokLen);
                cstr = heapBuf.c_str();
            }
            char* endPtr = nullptr;
            const double v = std::strtod(cstr, &endPtr);
            if (!endPtr || static_cast<std::size_t>(endPtr - cstr) != tokLen) {
                err = "Invalid JSON number: " + std::string(s_.substr(start, tokLen));
                return false;
            }
            out = JsonValue{};
            out.kind = JsonValue::Kind::Number;
            out.numVal = v;
            return true;
        }
        err = "Unsupported or invalid JSON value";
        return false;
    }

    std::string_view s_;
    std::size_t pos_ = 0;
};

// ---------------------------------------------------------------------------
// Zero-allocation string_view field lookup helpers
// ---------------------------------------------------------------------------

inline const JsonValue* getField(const JsonValue& obj, std::string_view key) noexcept {
    if (!obj.isObject()) return nullptr;
    for (const auto& kv : obj.objVal) {
        if (kv.first == key) return &kv.second;
    }
    return nullptr;
}

inline bool getOptionalString(const JsonValue& obj, std::string_view key, std::string& out) {
    const JsonValue* v = getField(obj, key);
    if (!v || !v->isString()) return false;
    out = v->strVal;
    return true;
}

inline bool getOptionalNumber(const JsonValue& obj, std::string_view key, double& out) noexcept {
    const JsonValue* v = getField(obj, key);
    if (!v || !v->isNumber()) return false;
    out = v->numVal;
    return true;
}

inline bool getOptionalFiniteNumber(const JsonValue& obj, std::string_view key, double& out) noexcept {
    const JsonValue* v = getField(obj, key);
    if (!v || !v->isNumber() || !std::isfinite(v->numVal)) return false;
    out = v->numVal;
    return true;
}

inline bool getOptionalBool(const JsonValue& obj, std::string_view key, bool& out) noexcept {
    const JsonValue* v = getField(obj, key);
    if (!v || !v->isBool()) return false;
    out = v->boolVal;
    return true;
}

inline std::vector<std::string> getOptionalStringArray(const JsonValue& obj, std::string_view key) {
    std::vector<std::string> out;
    const JsonValue* v = getField(obj, key);
    if (!v || !v->isArray()) return out;
    out.reserve(v->arrVal.size());
    for (const auto& elem : v->arrVal) {
        if (elem.isString()) out.push_back(elem.strVal);
    }
    return out;
}

inline std::vector<double> getOptionalNumberArray(const JsonValue& obj, std::string_view key) {
    std::vector<double> out;
    const JsonValue* v = getField(obj, key);
    if (!v || !v->isArray()) return out;
    out.reserve(v->arrVal.size());
    for (const auto& elem : v->arrVal) {
        if (!elem.isNumber() || !std::isfinite(elem.numVal)) {
            throw std::runtime_error("Expected array of finite numbers for '" + std::string(key) + "'");
        }
        out.push_back(elem.numVal);
    }
    return out;
}

}  // namespace bng::host
