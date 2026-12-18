#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

#include "host_abi.h"

#include "ast/Expression.hpp"
#include "ast/Model.hpp"
#include "compile/Capabilities.hpp"
#include "compile/Document.hpp"
#include "parser/BNGAstVisitor.hpp"

#include "NFcore/NFcore.hh"
#include "NFinput/NFinput_fromAst.hh"

#ifndef BNG3_VERSION_STRING
#define BNG3_VERSION_STRING "3.0.0a1"
#endif

#ifndef BNG3_GIT_COMMIT
#define BNG3_GIT_COMMIT "unknown"
#endif

namespace {

static constexpr const char* kModuleName = "bng3_nf";

// ---------------------------------------------------------------------------
// Recursive-descent UTF-8 JSON parser & emitter
// ---------------------------------------------------------------------------

std::string jsonEscape(std::string_view input) {
    std::string out;
    out.reserve(input.size() + 8);
    for (unsigned char c : input) {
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
                    char buf[8];
                    std::snprintf(buf, sizeof(buf), "\\u%04x", c);
                    out += buf;
                } else {
                    out.push_back(static_cast<char>(c));
                }
        }
    }
    return out;
}

std::string jsonString(std::string_view s) {
    return "\"" + jsonEscape(s) + "\"";
}

std::string jsonDouble(double v) {
    if (!std::isfinite(v)) {
        return "null";
    }
    std::ostringstream oss;
    oss << std::setprecision(17) << v;
    return oss.str();
}

struct JsonValue {
    enum class Kind { Null, Bool, Number, String, Array, Object };
    Kind kind = Kind::Null;
    bool boolVal = false;
    double numVal = 0.0;
    std::string strVal;
    std::vector<JsonValue> arrVal;
    std::map<std::string, JsonValue> objVal;

    bool isNull() const { return kind == Kind::Null; }
    bool isBool() const { return kind == Kind::Bool; }
    bool isNumber() const { return kind == Kind::Number; }
    bool isString() const { return kind == Kind::String; }
    bool isArray() const { return kind == Kind::Array; }
    bool isObject() const { return kind == Kind::Object; }
};

class JsonParser {
public:
    explicit JsonParser(std::string_view s) : s_(s) {}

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

    char peek() const { return pos_ < s_.size() ? s_[pos_] : '\0'; }

    bool consume(char c) {
        if (pos_ < s_.size() && s_[pos_] == c) {
            ++pos_;
            return true;
        }
        return false;
    }

    void skipWs() {
        while (pos_ < s_.size() &&
               (s_[pos_] == ' ' || s_[pos_] == '\t' || s_[pos_] == '\n' ||
                s_[pos_] == '\r')) {
            ++pos_;
        }
    }

    bool parseString(std::string& out, std::string& err) {
        if (!consume('"')) {
            err = "Expected '\"' for JSON string";
            return false;
        }
        out.clear();
        while (pos_ < s_.size()) {
            char c = s_[pos_++];
            if (c == '"') return true;
            if (c == '\\') {
                if (pos_ >= s_.size()) {
                    err = "Unterminated JSON string escape";
                    return false;
                }
                char e = s_[pos_++];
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
                            char h = s_[pos_++];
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
            } else {
                out.push_back(c);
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
            out.objVal[std::move(key)] = std::move(val);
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
        char c = peek();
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
        if (c == '-' || (c >= '0' && c <= '9')) {
            const std::size_t start = pos_;
            if (s_[pos_] == '-') ++pos_;
            while (pos_ < s_.size() && std::isdigit(static_cast<unsigned char>(s_[pos_]))) ++pos_;
            if (pos_ < s_.size() && s_[pos_] == '.') {
                ++pos_;
                while (pos_ < s_.size() && std::isdigit(static_cast<unsigned char>(s_[pos_]))) ++pos_;
            }
            if (pos_ < s_.size() && (s_[pos_] == 'e' || s_[pos_] == 'E')) {
                ++pos_;
                if (pos_ < s_.size() && (s_[pos_] == '+' || s_[pos_] == '-')) ++pos_;
                while (pos_ < s_.size() && std::isdigit(static_cast<unsigned char>(s_[pos_]))) ++pos_;
            }
            std::string token(s_.substr(start, pos_ - start));
            char* endPtr = nullptr;
            double v = std::strtod(token.c_str(), &endPtr);
            if (!endPtr || static_cast<std::size_t>(endPtr - token.c_str()) != token.size()) {
                err = "Invalid JSON number: " + token;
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

const JsonValue* getField(const JsonValue& obj, const std::string& key) {
    if (!obj.isObject()) return nullptr;
    auto it = obj.objVal.find(key);
    return it == obj.objVal.end() ? nullptr : &it->second;
}

bool getOptionalString(const JsonValue& obj, const std::string& key, std::string& out) {
    const JsonValue* v = getField(obj, key);
    if (!v || !v->isString()) return false;
    out = v->strVal;
    return true;
}

bool getOptionalNumber(const JsonValue& obj, const std::string& key, double& out) {
    const JsonValue* v = getField(obj, key);
    if (!v || !v->isNumber()) return false;
    out = v->numVal;
    return true;
}

bool getOptionalBool(const JsonValue& obj, const std::string& key, bool& out) {
    const JsonValue* v = getField(obj, key);
    if (!v || !v->isBool()) return false;
    out = v->boolVal;
    return true;
}

// ---------------------------------------------------------------------------
// Handle / Context bookkeeping
// ---------------------------------------------------------------------------

struct ResponseObject {
    std::vector<std::vector<uint8_t>> buffers;
};

struct HostContext {
    uint32_t nextHandleId = 1;
    std::unordered_map<uint32_t, std::unique_ptr<ResponseObject>> responses;
};

struct ContextRegistry {
    uint32_t nextCtxId = 1;
    std::unordered_map<uint32_t, std::unique_ptr<HostContext>> contexts;
};

ContextRegistry& registry() {
    static ContextRegistry reg;
    return reg;
}

HostContext* findContext(uint32_t ctx) {
    if (ctx == 0) return nullptr;
    auto& m = registry().contexts;
    auto it = m.find(ctx);
    return it == m.end() ? nullptr : it->second.get();
}

uint32_t storeResponse(HostContext& ctx, std::unique_ptr<ResponseObject> resp) {
    uint32_t handle = ctx.nextHandleId++;
    if (handle == 0) handle = ctx.nextHandleId++;
    ctx.responses.emplace(handle, std::move(resp));
    return handle;
}

std::unique_ptr<ResponseObject> makeJsonResponse(const std::string& json) {
    auto resp = std::make_unique<ResponseObject>();
    resp->buffers.emplace_back(json.begin(), json.end());
    return resp;
}

std::vector<uint8_t> packDoublesLE(const std::vector<double>& values) {
    if (values.size() > (std::numeric_limits<std::size_t>::max() / sizeof(double))) {
        throw std::overflow_error("Buffer size overflow");
    }
    std::vector<uint8_t> bytes(values.size() * sizeof(double));
    if (!values.empty()) {
        std::memcpy(bytes.data(), values.data(), bytes.size());
    }
    return bytes;
}

std::string lowercase(std::string s) {
    std::transform(s.begin(), s.end(), s.begin(),
                   [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
    return s;
}

struct Provenance {
    bool networkFree = true;
    std::string engineCore = "nfcore";
    bool xmlBypassed = true;
    bool fallbackUsed = false;
    bool truncated = false;
    std::string truncationReason;  // empty -> null
    bool hasLastValidTime = false;
    double lastValidTime = 0.0;
    uint32_t phasesExecuted = 0;
    uint32_t phasesRequested = 0;
    std::string solver = "nfcore";
    bool hasSeed = false;
    uint32_t seed = 0;
};

void appendProvenanceJson(std::ostringstream& oss, const Provenance& p) {
    oss << "{"
        << "\"network_free\":" << (p.networkFree ? "true" : "false") << ","
        << "\"engine_core\":" << jsonString(p.engineCore) << ","
        << "\"xml_bypassed\":" << (p.xmlBypassed ? "true" : "false") << ","
        << "\"fallback_used\":" << (p.fallbackUsed ? "true" : "false") << ","
        << "\"truncated\":" << (p.truncated ? "true" : "false") << ","
        << "\"truncation_reason\":"
        << (p.truncationReason.empty() ? "null" : jsonString(p.truncationReason)) << ","
        << "\"last_valid_time\":"
        << (p.hasLastValidTime ? jsonDouble(p.lastValidTime) : "null") << ","
        << "\"phases_executed\":" << p.phasesExecuted << ","
        << "\"phases_requested\":" << p.phasesRequested << ","
        << "\"bng3_commit\":" << jsonString(BNG3_GIT_COMMIT) << ","
        << "\"abi_version\":" << BNG_HOST_ABI_VERSION << ","
        << "\"module\":" << jsonString(kModuleName) << ","
        << "\"solver\":" << jsonString(p.solver) << ","
        << "\"seed\":" << (p.hasSeed ? std::to_string(p.seed) : "null")
        << "}";
}

struct DiagnosticItem {
    std::string severity = "error";
    std::string code;
    std::string stage;
    std::string message;
    bool hasLine = false;
    uint32_t line = 0;
    bool hasColumn = false;
    uint32_t column = 0;
    std::string entity;
};

void appendDiagnosticsJson(std::ostringstream& oss,
                           const std::vector<DiagnosticItem>& diags) {
    oss << "[";
    for (std::size_t i = 0; i < diags.size(); ++i) {
        if (i > 0) oss << ",";
        const auto& d = diags[i];
        oss << "{\"severity\":" << jsonString(d.severity);
        if (!d.code.empty()) oss << ",\"code\":" << jsonString(d.code);
        if (!d.stage.empty()) oss << ",\"stage\":" << jsonString(d.stage);
        oss << ",\"message\":" << jsonString(d.message);
        if (d.hasLine) oss << ",\"line\":" << d.line;
        if (d.hasColumn) oss << ",\"column\":" << d.column;
        if (!d.entity.empty()) oss << ",\"entity\":" << jsonString(d.entity);
        oss << "}";
    }
    oss << "]";
}

std::string buildErrorJson(const std::string& op,
                           const std::string& status,
                           const std::string& stage,
                           const std::string& errorCode,
                           const std::string& message,
                           const Provenance& prov,
                           const std::vector<DiagnosticItem>& diags = {},
                           const std::vector<std::string>& warnings = {}) {
    std::ostringstream oss;
    oss << "{"
        << "\"ok\":false,"
        << "\"status\":" << jsonString(status) << ","
        << "\"op\":" << jsonString(op) << ","
        << "\"abi_version\":" << BNG_HOST_ABI_VERSION << ","
        << "\"buffers\":[],"
        << "\"warnings\":[";
    for (std::size_t i = 0; i < warnings.size(); ++i) {
        if (i > 0) oss << ",";
        oss << jsonString(warnings[i]);
    }
    oss << "],\"diagnostics\":";
    if (!diags.empty()) {
        appendDiagnosticsJson(oss, diags);
    } else {
        DiagnosticItem item;
        item.severity = "error";
        item.code = errorCode;
        item.stage = stage;
        item.message = message;
        appendDiagnosticsJson(oss, {item});
    }
    oss << ",\"error\":{"
        << "\"stage\":" << jsonString(stage) << ","
        << "\"code\":" << jsonString(errorCode) << ","
        << "\"message\":" << jsonString(message)
        << "},"
        << "\"provenance\":";
    appendProvenanceJson(oss, prov);
    oss << "}";
    return oss.str();
}

// ---------------------------------------------------------------------------
// Hosted model inspection helpers (fail-closed FS / TFUN & breakpoint scan)
// ---------------------------------------------------------------------------

bool expressionHasFileTfun(const bng::ast::Expression& expr) {
    if (!expr.tableFilePath().empty()) {
        return true;
    }
    for (const auto& child : expr.args()) {
        if (expressionHasFileTfun(child)) return true;
    }
    return false;
}

bool modelHasFileBackedTfun(const bng::ast::Model& model) {
    for (const auto& p : model.getParameters().all()) {
        if (expressionHasFileTfun(p.getExpression())) return true;
    }
    for (const auto& c : model.getCompartments()) {
        if (c.getVolumeExpression() && expressionHasFileTfun(*c.getVolumeExpression())) {
            return true;
        }
    }
    for (const auto& s : model.getSeedSpecies()) {
        if (expressionHasFileTfun(s.getAmount())) return true;
    }
    for (const auto& f : model.getFunctions()) {
        if (expressionHasFileTfun(f.getExpression())) return true;
    }
    for (const auto& r : model.getReactionRules()) {
        for (const auto& rate : r.getRates()) {
            if (expressionHasFileTfun(rate)) return true;
        }
        if (r.getDelayExpression() && expressionHasFileTfun(*r.getDelayExpression())) {
            return true;
        }
    }
    return false;
}

void registerClockBreakpoints(NFcore::System& nfSystem, const bng::ast::Model& model) {
    const auto evalConstExpr = [&](const bng::ast::Expression& e, double& out) -> bool {
        try {
            const double v = e.evaluate(
                [&](const std::string& dep) {
                    return model.getParameters().evaluate(dep, 0.0);
                },
                0.0);
            if (std::isfinite(v)) {
                out = v;
                return true;
            }
        } catch (...) {
        }
        return false;
    };
    const auto isClockExpr = [](const bng::ast::Expression& e) -> bool {
        if (e.kind() == bng::ast::ExpressionKind::Identifier) {
            const std::string n = lowercase(e.name());
            return n == "time" || n == "t";
        }
        if (e.kind() == bng::ast::ExpressionKind::Function && e.args().empty()) {
            return lowercase(e.name()) == "time";
        }
        return false;
    };
    std::function<bool(const bng::ast::Expression&, double&, double&)> extractAffineClock;
    extractAffineClock = [&](const bng::ast::Expression& e, double& slope, double& intercept) -> bool {
        if (isClockExpr(e)) {
            slope = 1.0;
            intercept = 0.0;
            return true;
        }
        if (e.kind() == bng::ast::ExpressionKind::Unary && e.args().size() == 1) {
            double s = 0.0, b = 0.0;
            if (!extractAffineClock(e.args()[0], s, b)) return false;
            if (e.name() == "-") { slope = -s; intercept = -b; return true; }
            if (e.name() == "+") { slope = s; intercept = b; return true; }
            return false;
        }
        if (e.kind() == bng::ast::ExpressionKind::Binary && e.args().size() == 2) {
            double s1 = 0.0, b1 = 0.0, s2 = 0.0, b2 = 0.0;
            if (!extractAffineClock(e.args()[0], s1, b1) ||
                !extractAffineClock(e.args()[1], s2, b2)) {
                return false;
            }
            const auto& op = e.name();
            if (op == "+") { slope = s1 + s2; intercept = b1 + b2; return true; }
            if (op == "-") { slope = s1 - s2; intercept = b1 - b2; return true; }
            if (op == "*") {
                if (s1 == 0.0) { slope = b1 * s2; intercept = b1 * b2; return true; }
                if (s2 == 0.0) { slope = s1 * b2; intercept = b1 * b2; return true; }
            }
            if (op == "/" && s2 == 0.0 && b2 != 0.0) {
                slope = s1 / b2;
                intercept = b1 / b2;
                return true;
            }
            return false;
        }
        double c = 0.0;
        if (evalConstExpr(e, c)) {
            slope = 0.0;
            intercept = c;
            return true;
        }
        return false;
    };
    std::function<void(const bng::ast::Expression&)> scanBreakpoints;
    scanBreakpoints = [&](const bng::ast::Expression& e) {
        if (e.kind() == bng::ast::ExpressionKind::Binary && e.args().size() == 2) {
            const auto& op = e.name();
            if (op == "<" || op == "<=" || op == ">" || op == ">=" ||
                op == "==" || op == "!=" || op == "~=") {
                const auto trySurface = [&](const bng::ast::Expression& lhs,
                                            const bng::ast::Expression& rhs) {
                    const auto diff = bng::ast::Expression::binary("-", lhs, rhs);
                    double slope = 0.0, intercept = 0.0;
                    if (extractAffineClock(diff, slope, intercept) && slope != 0.0) {
                        const double knot = -intercept / slope;
                        if (std::isfinite(knot)) {
                            nfSystem.addTimeBreakpoint(knot);
                        }
                    }
                };
                const auto& lhs = e.args()[0];
                const auto& rhs = e.args()[1];
                const std::string lhsL =
                    lhs.kind() == bng::ast::ExpressionKind::Function ? lowercase(lhs.name()) : "";
                const std::string rhsL =
                    rhs.kind() == bng::ast::ExpressionKind::Function ? lowercase(rhs.name()) : "";
                if ((lhsL == "min" || lhsL == "max") && !lhs.args().empty()) {
                    for (const auto& arg : lhs.args()) trySurface(arg, rhs);
                } else if ((rhsL == "min" || rhsL == "max") && !rhs.args().empty()) {
                    for (const auto& arg : rhs.args()) trySurface(lhs, arg);
                } else {
                    trySurface(lhs, rhs);
                }
            }
        }
        for (const auto& child : e.args()) {
            scanBreakpoints(child);
        }
    };
    for (const auto& fn : model.getFunctions()) {
        scanBreakpoints(fn.getExpression());
    }
    for (const auto& rule : model.getReactionRules()) {
        for (const auto& rate : rule.getRates()) {
            scanBreakpoints(rate);
        }
    }
}

struct CoutCaptureGuard {
    std::ostringstream buf;
    std::streambuf* prev;
    CoutCaptureGuard() : prev(std::cout.rdbuf(buf.rdbuf())) {}
    ~CoutCaptureGuard() { std::cout.rdbuf(prev); }
};

// ---------------------------------------------------------------------------
// Request handlers
// ---------------------------------------------------------------------------

std::unique_ptr<ResponseObject> handleHello() {
    Provenance prov;
    prov.networkFree = true;
    prov.engineCore = "nfcore";
    prov.xmlBypassed = true;
    prov.fallbackUsed = false;
    prov.solver = "nfcore";

    std::ostringstream oss;
    oss << "{"
        << "\"ok\":true,"
        << "\"status\":\"complete\","
        << "\"op\":\"hello\","
        << "\"abi_version\":" << BNG_HOST_ABI_VERSION << ","
        << "\"module_kind\":" << jsonString(kModuleName) << ","
        << "\"bng3_version\":" << jsonString(BNG3_VERSION_STRING) << ","
        << "\"bng3_commit\":" << jsonString(BNG3_GIT_COMMIT) << ","
#ifdef __EMSCRIPTEN__
        << "\"target\":\"wasm32-emscripten\","
#else
        << "\"target\":\"native\","
#endif
        << "\"capabilities\":[\"hello\",\"nf_run\"],"
        << "\"limits\":{"
        << "\"max_species\":" << BNG_HOST_DEFAULT_MAX_SPECIES << ","
        << "\"max_reactions\":" << BNG_HOST_DEFAULT_MAX_REACTIONS << ","
        << "\"max_iterations\":" << BNG_HOST_DEFAULT_MAX_ITERATIONS << ","
        << "\"max_sim_steps\":" << BNG_HOST_DEFAULT_MAX_SIM_STEPS << ","
        << "\"max_events\":" << BNG_HOST_DEFAULT_MAX_EVENTS << ","
        << "\"max_firing_events\":" << BNG_HOST_DEFAULT_MAX_FIRING_EVENTS << ","
        << "\"max_scan_pts\":" << BNG_HOST_DEFAULT_MAX_SCAN_PTS
        << "},"
        << "\"buffers\":[],"
        << "\"warnings\":[],"
        << "\"diagnostics\":[],"
        << "\"provenance\":";
    appendProvenanceJson(oss, prov);
    oss << "}";
    return makeJsonResponse(oss.str());
}

std::unique_ptr<ResponseObject> handleNfRun(const JsonValue& req) {
    Provenance prov;
    prov.networkFree = true;
    prov.engineCore = "nfcore";
    prov.xmlBypassed = true;
    prov.fallbackUsed = false;
    prov.solver = "nfcore";
    prov.phasesRequested = 1;

    std::string bnglSource;
    if (!getOptionalString(req, "bngl_source", bnglSource) || bnglSource.empty()) {
        return makeJsonResponse(buildErrorJson(
            "nf_run", "failed", "transport", "MISSING_SOURCE",
            "Request field 'bngl_source' must be a non-empty BNGL string", prov));
    }

    std::string sourceName = "inline.bngl";
    getOptionalString(req, "source_name", sourceName);

    std::string engine = "nfcore";
    if (getOptionalString(req, "engine", engine)) {
        engine = lowercase(engine);
        if (engine == "nfnext") {
            return makeJsonResponse(buildErrorJson(
                "nf_run", "unsupported", "capability", "UNSUPPORTED_ENGINE",
                "engine='nfnext' is not enabled in PR-B3 bng3_nf; use engine='nfcore'",
                prov));
        }
        if (engine != "nfcore") {
            return makeJsonResponse(buildErrorJson(
                "nf_run", "failed", "capability", "INVALID_ENGINE",
                "Unsupported NFsim engine '" + engine + "'; expected 'nfcore'",
                prov));
        }
    }

    // Reject file-backed or unsupported options explicitly (fail closed)
    bool binaryOutput = false;
    if (getOptionalBool(req, "binary_output", binaryOutput) && binaryOutput) {
        return makeJsonResponse(buildErrorJson(
            "nf_run", "unsupported", "capability", "HOST_FS_UNSUPPORTED",
            "binary_output filesystem export is unsupported in hosted WASM mode",
            prov));
    }

    if (const JsonValue* stopIfVal = getField(req, "stop_if");
        stopIfVal && !stopIfVal->isNull() &&
        (!stopIfVal->isString() || !stopIfVal->strVal.empty())) {
        return makeJsonResponse(buildErrorJson(
            "nf_run", "unsupported", "capability", "UNSUPPORTED_OPTION",
            "stop_if is not supported on network-free (NFsim) simulation",
            prov));
    }

    if (const JsonValue* sampleTimesVal = getField(req, "sample_times");
        sampleTimesVal && !sampleTimesVal->isNull() &&
        (!sampleTimesVal->isArray() || !sampleTimesVal->arrVal.empty())) {
        return makeJsonResponse(buildErrorJson(
            "nf_run", "unsupported", "capability", "UNSUPPORTED_OPTION",
            "sample_times is not supported on network-free (NFsim) simulation",
            prov));
    }

    bool continueFlag = false;
    if (getOptionalBool(req, "continue", continueFlag) && continueFlag) {
        return makeJsonResponse(buildErrorJson(
            "nf_run", "unsupported", "capability", "UNSUPPORTED_OPTION",
            "Standalone bng3_nf nf_run does not retain cross-call particle continuation state yet",
            prov));
    }

    double tStart = 0.0;
    double tEnd = 0.0;
    if (!getOptionalNumber(req, "t_end", tEnd)) {
        return makeJsonResponse(buildErrorJson(
            "nf_run", "failed", "capability", "MISSING_OPTION",
            "nf_run requires finite numeric 't_end'", prov));
    }
    getOptionalNumber(req, "t_start", tStart);

    double nStepsNum = 100.0;
    getOptionalNumber(req, "n_steps", nStepsNum);

    double maxSimStepsNum = static_cast<double>(BNG_HOST_DEFAULT_MAX_SIM_STEPS);
    getOptionalNumber(req, "max_sim_steps", maxSimStepsNum);

    double maxEventsNum = static_cast<double>(BNG_HOST_DEFAULT_MAX_EVENTS);
    getOptionalNumber(req, "max_events", maxEventsNum);

    double equil = 0.0;
    getOptionalNumber(req, "equil", equil);

    double utlNum = -1.0;
    const bool hasUtl = getOptionalNumber(req, "utl", utlNum);

    double gmlNum = 200000.0;
    const bool hasGml = getOptionalNumber(req, "gml", gmlNum);

    bool cb = true;
    getOptionalBool(req, "cb", cb);

    double seedNum = 0.0;
    const bool hasSeed = getOptionalNumber(req, "seed", seedNum);

    if (!std::isfinite(tStart) || !std::isfinite(tEnd) || tEnd < tStart ||
        !std::isfinite(tEnd - tStart) ||
        !std::isfinite(equil) || equil < 0.0 ||
        !std::isfinite(maxSimStepsNum) || maxSimStepsNum < 1.0 ||
        maxSimStepsNum > static_cast<double>(BNG_HOST_DEFAULT_MAX_SIM_STEPS) ||
        std::floor(maxSimStepsNum) != maxSimStepsNum ||
        !std::isfinite(nStepsNum) || nStepsNum < 1.0 || nStepsNum > maxSimStepsNum ||
        std::floor(nStepsNum) != nStepsNum ||
        !std::isfinite(maxEventsNum) || maxEventsNum < 1.0 ||
        maxEventsNum > 1e12 || std::floor(maxEventsNum) != maxEventsNum ||
        (hasUtl && (!std::isfinite(utlNum) || utlNum < -1.0 || std::floor(utlNum) != utlNum)) ||
        (hasGml && (!std::isfinite(gmlNum) || gmlNum < -1.0 || std::floor(gmlNum) != gmlNum)) ||
        (hasSeed && (!std::isfinite(seedNum) || seedNum < 0.0 ||
                     seedNum > static_cast<double>(std::numeric_limits<uint32_t>::max()) ||
                     std::floor(seedNum) != seedNum))) {
        return makeJsonResponse(buildErrorJson(
            "nf_run", "failed", "capability", "INVALID_NUMERIC_OPTION",
            "Simulation numeric options must be finite and within valid bounds", prov));
    }

    if (hasSeed) {
        prov.hasSeed = true;
        prov.seed = static_cast<uint32_t>(seedNum);
    }

    const std::size_t nSteps = static_cast<std::size_t>(nStepsNum);
    const std::uint64_t maxEvents = static_cast<std::uint64_t>(maxEventsNum);
    const int utl = hasUtl ? static_cast<int>(utlNum) : -1;
    const int gml = hasGml ? static_cast<int>(gmlNum) : 200000;

    // 1. Parse BNGL source via canonical single parse pipeline.
    std::unique_ptr<bng::ast::Model> model;
    try {
        model = bng::parser::parseModelSource(bnglSource, sourceName);
    } catch (const std::exception& ex) {
        return makeJsonResponse(buildErrorJson(
            "nf_run", "failed", "parse", "PARSE_ERROR", ex.what(), prov));
    }
    if (!model) {
        return makeJsonResponse(buildErrorJson(
            "nf_run", "failed", "parse", "PARSE_ERROR",
            "parseModelSource returned null model", prov));
    }

    if (model->getEventFormatVersion().has_value()) {
        return makeJsonResponse(buildErrorJson(
            "nf_run", "unsupported", "capability", "UNSUPPORTED_FEATURE",
            bng::ast::kUnsupportedEventExecutionMessage, prov));
    }

    // Fail closed on file-backed TFUN in hosted zero-FS WASM mode.
    if (modelHasFileBackedTfun(*model)) {
        return makeJsonResponse(buildErrorJson(
            "nf_run", "unsupported", "capability", "HOST_FS_UNSUPPORTED",
            "File-backed tfun() is unsupported in hosted zero-FS WASM mode", prov));
    }

    // 2. Apply structured parameter & compartment overrides before compiling.
    if (const JsonValue* paramOverrides = getField(req, "parameter_overrides");
        paramOverrides && !paramOverrides->isNull()) {
        if (!paramOverrides->isObject()) {
            return makeJsonResponse(buildErrorJson(
                "nf_run", "failed", "transport", "INVALID_ARG",
                "parameter_overrides must be a JSON object", prov));
        }
        try {
            auto& plist = model->getParameters();
            for (const auto& [name, val] : paramOverrides->objVal) {
                if (!val.isNumber() || !std::isfinite(val.numVal)) {
                    return makeJsonResponse(buildErrorJson(
                        "nf_run", "failed", "capability", "INVALID_NUMERIC_OPTION",
                        "Non-finite or non-numeric parameter override for '" + name + "'",
                        prov));
                }
                plist.add(bng::ast::Parameter(name, bng::ast::Expression::number(val.numVal)));
            }
            plist.evaluateAll(tStart);
            model->refreshParameterDependentCompartments();
        } catch (const std::exception& ex) {
            return makeJsonResponse(buildErrorJson(
                "nf_run", "failed", "compile", "PARAMETER_OVERRIDE_ERROR",
                ex.what(), prov));
        }
    }

    if (const JsonValue* compOverrides = getField(req, "compartment_overrides");
        compOverrides && !compOverrides->isNull()) {
        if (!compOverrides->isObject()) {
            return makeJsonResponse(buildErrorJson(
                "nf_run", "failed", "transport", "INVALID_ARG",
                "compartment_overrides must be a JSON object", prov));
        }
        for (const auto& [name, val] : compOverrides->objVal) {
            if (!val.isNumber() || !std::isfinite(val.numVal) || val.numVal <= 0.0) {
                return makeJsonResponse(buildErrorJson(
                    "nf_run", "failed", "capability", "INVALID_NUMERIC_OPTION",
                    "Compartment override for '" + name + "' must be positive finite number",
                    prov));
            }
            bool found = false;
            for (auto& comp : model->getCompartments()) {
                if (comp.getName() == name) {
                    comp.setVolume(val.numVal);
                    found = true;
                    break;
                }
            }
            if (!found) {
                return makeJsonResponse(buildErrorJson(
                    "nf_run", "failed", "compile", "UNKNOWN_COMPARTMENT",
                    "Unknown compartment in compartment_overrides: '" + name + "'",
                    prov));
            }
        }
    }

    NFinput::SeedAmountOverrides seedAmountOverrides;
    if (const JsonValue* spOverrides = getField(req, "species_overrides");
        spOverrides && !spOverrides->isNull()) {
        if (!spOverrides->isObject()) {
            return makeJsonResponse(buildErrorJson(
                "nf_run", "failed", "transport", "INVALID_ARG",
                "species_overrides must be a JSON object", prov));
        }
        for (const auto& [pattern, val] : spOverrides->objVal) {
            if (!val.isNumber() || !std::isfinite(val.numVal) || val.numVal < 0.0) {
                return makeJsonResponse(buildErrorJson(
                    "nf_run", "failed", "capability", "INVALID_NUMERIC_OPTION",
                    "Species override for '" + pattern + "' must be non-negative finite number",
                    prov));
            }
            seedAmountOverrides[pattern] = val.numVal;
        }
    }

    // 3. Compile Document & verify NFsim capability.
    std::unique_ptr<bng::compile::Document> doc;
    try {
        doc = std::make_unique<bng::compile::Document>(*model);
    } catch (const std::exception& ex) {
        return makeJsonResponse(buildErrorJson(
            "nf_run", "failed", "compile", "COMPILE_ERROR", ex.what(), prov));
    }

    std::vector<DiagnosticItem> diags;
    for (const auto& d : doc->diagnostics()) {
        DiagnosticItem item;
        item.severity = d.severity == bng::compile::Severity::Error
            ? "error"
            : (d.severity == bng::compile::Severity::Warning ? "warning" : "info");
        item.stage = "compile";
        item.message = d.message;
        if (d.source) {
            item.hasLine = true;
            item.line = static_cast<uint32_t>(d.source->line);
            item.hasColumn = true;
            item.column = static_cast<uint32_t>(d.source->column);
        }
        if (d.entity) item.entity = *d.entity;
        diags.push_back(std::move(item));
    }
    if (!doc->valid()) {
        return makeJsonResponse(buildErrorJson(
            "nf_run", "failed", "compile", "COMPILE_INVALID",
            "Compiled document has errors", prov, diags));
    }

    const auto capReport = bng::compile::capabilitiesFor(
        *model, bng::compile::BackendKind::NFsim, &doc->model());
    for (const auto& d : capReport.diagnostics()) {
        DiagnosticItem item;
        item.severity = d.severity == bng::compile::Severity::Error
            ? "error"
            : (d.severity == bng::compile::Severity::Warning ? "warning" : "info");
        item.stage = "capability";
        item.message = d.message;
        if (d.source) {
            item.hasLine = true;
            item.line = static_cast<uint32_t>(d.source->line);
            item.hasColumn = true;
            item.column = static_cast<uint32_t>(d.source->column);
        }
        if (d.entity) item.entity = *d.entity;
        diags.push_back(std::move(item));
    }
    if (!capReport.isSupported()) {
        return makeJsonResponse(buildErrorJson(
            "nf_run", "unsupported", "capability", "UNSUPPORTED_MODEL_FEATURE",
            "Model uses features unsupported by NFsim backend", prov, diags));
    }

    // 4. Construct NFcore::System directly from AST (no XML fallback).
    struct SystemDeleter {
        void operator()(NFcore::System* p) const noexcept { delete p; }
    };
    using SystemPtr = std::unique_ptr<NFcore::System, SystemDeleter>;

    int suggestedTraversalLimit = -1;
    std::string directUnavailableReason;
    bool directSemanticsUnsupported = false;
    SystemPtr nfSystem;
    {
        CoutCaptureGuard coutGuard;
        try {
            nfSystem.reset(NFinput::buildSystemFromAstWithSeedOverrides(
                *model,
                cb,
                cb,
                gml,
                /*verbose=*/false,
                suggestedTraversalLimit,
                /*sourcePath=*/{},
                seedAmountOverrides,
                &directUnavailableReason,
                &directSemanticsUnsupported));
        } catch (const std::exception& ex) {
            return makeJsonResponse(buildErrorJson(
                "nf_run", "failed", "compile", "NF_INIT_ERROR", ex.what(), prov, diags));
        }
    }

    if (!nfSystem) {
        const std::string reason = directUnavailableReason.empty()
            ? "Direct AST initialization for NFsim returned null without XML fallback"
            : directUnavailableReason;
        return makeJsonResponse(buildErrorJson(
            "nf_run",
            directSemanticsUnsupported ? "unsupported" : "failed",
            "compile",
            directSemanticsUnsupported ? "NF_SEMANTICS_UNSUPPORTED" : "NF_DIRECT_INIT_UNAVAILABLE",
            reason,
            prov,
            diags));
    }

    // 5. Configure and run NFcore::System in memory.
    std::vector<std::string> warnings;
    std::vector<std::string> obsNames;
    std::vector<double> timePoints;
    std::vector<std::vector<double>> obsSeries;
    std::uint64_t eventCount = 0;

    try {
        CoutCaptureGuard coutGuard;

        nfSystem->setEvaluateComplexScopedLocalFunctions(true);
        nfSystem->useConnectivityFlag(false);
        registerClockBreakpoints(*nfSystem, *model);

        const int automaticTraversalLimit = nfSystem->needsWholeComplexTraversal()
            ? NFcore::ReactionClass::NO_LIMIT
            : std::max(3, suggestedTraversalLimit);
        const int effectiveTraversalLimit =
            utl >= 0 ? utl : automaticTraversalLimit;
        nfSystem->setUniversalTraversalLimit(effectiveTraversalLimit);

        nfSystem->setCurrentTime(tStart);
        if (hasSeed) {
            nfSystem->seedRNG(static_cast<unsigned long>(prov.seed));
        }
        nfSystem->prepareForSimulation();

        if (equil > 0.0) {
            nfSystem->equilibrate(equil);
        }

        for (auto* obs : nfSystem->getObsToOutput()) {
            if (obs) obsNames.push_back(obs->getName());
        }
        const std::size_t nObs = obsNames.size();
        obsSeries.resize(nObs);

        const auto recordObservables = [&]() {
            std::size_t idx = 0;
            for (auto* obs : nfSystem->getObsToOutput()) {
                if (obs) {
                    obsSeries[idx].push_back(static_cast<double>(obs->getCount()));
                    ++idx;
                }
            }
        };

        const double span = tEnd - tStart;
        const double stepCount = static_cast<double>(nSteps);
        const double dt = span / stepCount;
        if (!std::isfinite(dt)) {
            throw std::invalid_argument("t_end - t_start step size must be finite");
        }
        const double maxAbsTime = std::max(std::abs(tStart), std::abs(tEnd));
        const double timeSpacing = maxAbsTime - std::nextafter(maxAbsTime, 0.0);
        const bool useIndexedGrid = dt <= timeSpacing;

        double checkpoint = tStart;
        timePoints.reserve(nSteps + 1);
        timePoints.push_back(tStart);
        recordObservables();

        for (std::size_t index = 0; index < nSteps; ++index) {
            const std::size_t step = index + 1;
            if (step == nSteps) {
                checkpoint = tEnd;
            } else if (useIndexedGrid) {
                const double fraction = static_cast<double>(step) / stepCount;
                checkpoint = std::clamp(std::fma(fraction, span, tStart), tStart, tEnd);
            } else {
                checkpoint = std::min(checkpoint + dt, tEnd);
            }

            nfSystem->stepTo(checkpoint);
            const std::uint64_t currentEvents =
                static_cast<std::uint64_t>(std::max(0, nfSystem->getGlobalEventCounter()));
            if (currentEvents > maxEvents) {
                prov.truncated = true;
                prov.truncationReason = "maxEvents";
                prov.hasLastValidTime = true;
                prov.lastValidTime = timePoints.back();
                eventCount = currentEvents;
                warnings.push_back(
                    "NFsim simulation exceeded max_events budget (" +
                    std::to_string(maxEvents) + ") at t=" +
                    jsonDouble(prov.lastValidTime));
                break;
            }
            timePoints.push_back(checkpoint);
            recordObservables();
        }
        if (!prov.truncated) {
            eventCount = static_cast<std::uint64_t>(std::max(0, nfSystem->getGlobalEventCounter()));
            prov.hasLastValidTime = true;
            prov.lastValidTime = timePoints.back();
        }
    } catch (const std::exception& ex) {
        return makeJsonResponse(buildErrorJson(
            "nf_run", "failed", "simulation", "NF_SIMULATION_ERROR",
            ex.what(), prov, diags));
    }

    prov.phasesExecuted = 1;

    const std::size_t sampleCount = timePoints.size();
    const std::size_t observableCount = obsNames.size();
    std::vector<double> obsCols(observableCount * sampleCount, 0.0);
    for (std::size_t o = 0; o < observableCount; ++o) {
        for (std::size_t t = 0; t < sampleCount; ++t) {
            const double v = obsSeries[o][t];
            if (!std::isfinite(v)) {
                return makeJsonResponse(buildErrorJson(
                    "nf_run", "failed", "simulation", "NONFINITE_RESULT",
                    "NFsim produced non-finite observable value", prov, diags));
            }
            obsCols[o * sampleCount + t] = v;
        }
    }

    const double finalTime = timePoints.back();
    const bool reachedRequestedEnd = !prov.truncated &&
        std::abs(finalTime - tEnd) <= 1e-9 * std::max(1.0, std::abs(tEnd));

    std::ostringstream oss;
    oss << "{"
        << "\"ok\":true,"
        << "\"status\":" << jsonString(prov.truncated ? "limit" : "complete") << ","
        << "\"op\":\"nf_run\","
        << "\"abi_version\":" << BNG_HOST_ABI_VERSION << ","
        << "\"sample_count\":" << sampleCount << ","
        << "\"observable_count\":" << observableCount << ","
        << "\"species_count\":0,"
        << "\"final_time\":" << jsonDouble(finalTime) << ","
        << "\"reached_requested_end\":" << (reachedRequestedEnd ? "true" : "false") << ","
        << "\"event_count\":" << eventCount << ","
        << "\"observable_names\":[";
    for (std::size_t o = 0; o < observableCount; ++o) {
        if (o > 0) oss << ",";
        oss << jsonString(obsNames[o]);
    }
    oss << "],\"species_names\":[],"
        << "\"terminal_state\":{"
        << "\"time\":" << jsonDouble(finalTime) << ","
        << "\"species_names\":[],"
        << "\"species_concentrations\":[],"
        << "\"observable_names\":[";
    for (std::size_t o = 0; o < observableCount; ++o) {
        if (o > 0) oss << ",";
        oss << jsonString(obsNames[o]);
    }
    oss << "],\"observable_values\":[";
    for (std::size_t o = 0; o < observableCount; ++o) {
        if (o > 0) oss << ",";
        oss << jsonDouble(obsSeries[o].back());
    }
    oss << "]},\"buffers\":["
        << "{\"index\":1,\"name\":\"time\",\"role\":\"time\",\"dtype\":\"f64_le\","
        << "\"layout\":\"contiguous\",\"rows\":" << sampleCount << ",\"cols\":1,"
        << "\"headers\":[\"time\"]},"
        << "{\"index\":2,\"name\":\"observables\",\"role\":\"observables\",\"dtype\":\"f64_le\","
        << "\"layout\":\"column_major\",\"rows\":" << sampleCount << ",\"cols\":" << observableCount
        << ",\"headers\":[";
    for (std::size_t o = 0; o < observableCount; ++o) {
        if (o > 0) oss << ",";
        oss << jsonString(obsNames[o]);
    }
    oss << "]}],"
        << "\"warnings\":[";
    for (std::size_t i = 0; i < warnings.size(); ++i) {
        if (i > 0) oss << ",";
        oss << jsonString(warnings[i]);
    }
    oss << "],\"diagnostics\":";
    appendDiagnosticsJson(oss, diags);
    oss << ",\"provenance\":";
    appendProvenanceJson(oss, prov);
    oss << "}";

    auto resp = makeJsonResponse(oss.str());
    resp->buffers.push_back(packDoublesLE(timePoints));
    resp->buffers.push_back(packDoublesLE(obsCols));
    return resp;
}

}  // namespace

extern "C" {

BNG_HOST_EXPORT uint32_t bng_host_abi(void) {
    return BNG_HOST_ABI_VERSION;
}

BNG_HOST_EXPORT uint32_t bng_host_open(void) {
    auto& reg = registry();
    uint32_t id = reg.nextCtxId++;
    if (id == 0) id = reg.nextCtxId++;
    reg.contexts.emplace(id, std::make_unique<HostContext>());
    return id;
}

BNG_HOST_EXPORT int32_t bng_host_call(uint32_t ctx,
                                      const uint8_t* req_json,
                                      uint32_t req_len,
                                      uint32_t* out_resp_handle) {
    if (!out_resp_handle) return BNG_HOST_ERR_INVALID_ARG;
    *out_resp_handle = 0;
    HostContext* context = findContext(ctx);
    if (!context) return BNG_HOST_ERR_INVALID_CTX;
    if (!req_json || req_len == 0) return BNG_HOST_ERR_INVALID_ARG;

    Provenance baseProv;
    baseProv.networkFree = true;
    baseProv.engineCore = "nfcore";
    baseProv.xmlBypassed = true;
    baseProv.fallbackUsed = false;
    baseProv.solver = "nfcore";

    try {
        std::string_view reqView(reinterpret_cast<const char*>(req_json), req_len);
        JsonValue parsed;
        std::string parseErr;
        JsonParser parser(reqView);
        if (!parser.parseRootObject(parsed, parseErr)) {
            auto resp = makeJsonResponse(buildErrorJson(
                "", "failed", "transport", "INVALID_JSON", parseErr, baseProv));
            *out_resp_handle = storeResponse(*context, std::move(resp));
            return BNG_HOST_OK;
        }

        std::string op;
        if (!getOptionalString(parsed, "op", op)) {
            auto resp = makeJsonResponse(buildErrorJson(
                "", "failed", "transport", "MISSING_OP",
                "JSON request must contain string field 'op'", baseProv));
            *out_resp_handle = storeResponse(*context, std::move(resp));
            return BNG_HOST_OK;
        }

        std::unique_ptr<ResponseObject> resp;
        if (op == "hello") {
            resp = handleHello();
        } else if (op == "nf_run") {
            resp = handleNfRun(parsed);
        } else {
            resp = makeJsonResponse(buildErrorJson(
                op, "unsupported", "capability", "UNSUPPORTED_OP",
                "Unsupported op in bng3_nf: '" + op + "'", baseProv));
        }

        *out_resp_handle = storeResponse(*context, std::move(resp));
        return BNG_HOST_OK;
    } catch (const std::exception& ex) {
        auto resp = makeJsonResponse(buildErrorJson(
            "", "failed", "transport", "INTERNAL_EXCEPTION", ex.what(), baseProv));
        *out_resp_handle = storeResponse(*context, std::move(resp));
        return BNG_HOST_OK;
    } catch (...) {
        return BNG_HOST_ERR_INTERNAL;
    }
}

BNG_HOST_EXPORT int32_t bng_host_buffer_size(uint32_t ctx,
                                             uint32_t resp_handle,
                                             uint32_t buf_idx,
                                             uint32_t* out_bytes) {
    if (!out_bytes) return BNG_HOST_ERR_INVALID_ARG;
    *out_bytes = 0;
    HostContext* context = findContext(ctx);
    if (!context) return BNG_HOST_ERR_INVALID_CTX;
    auto it = context->responses.find(resp_handle);
    if (it == context->responses.end()) return BNG_HOST_ERR_INVALID_HANDLE;
    const auto& bufs = it->second->buffers;
    if (buf_idx >= bufs.size()) return BNG_HOST_ERR_INVALID_BUFFER;
    if (bufs[buf_idx].size() > std::numeric_limits<uint32_t>::max()) {
        return BNG_HOST_ERR_OUT_OF_RANGE;
    }
    *out_bytes = static_cast<uint32_t>(bufs[buf_idx].size());
    return BNG_HOST_OK;
}

BNG_HOST_EXPORT int32_t bng_host_copy(uint32_t ctx,
                                      uint32_t resp_handle,
                                      uint32_t buf_idx,
                                      uint32_t offset,
                                      uint8_t* dst,
                                      uint32_t n) {
    HostContext* context = findContext(ctx);
    if (!context) return BNG_HOST_ERR_INVALID_CTX;
    auto it = context->responses.find(resp_handle);
    if (it == context->responses.end()) return BNG_HOST_ERR_INVALID_HANDLE;
    const auto& bufs = it->second->buffers;
    if (buf_idx >= bufs.size()) return BNG_HOST_ERR_INVALID_BUFFER;
    const auto& src = bufs[buf_idx];
    const uint64_t end = static_cast<uint64_t>(offset) + static_cast<uint64_t>(n);
    if (end > src.size()) return BNG_HOST_ERR_OUT_OF_RANGE;
    if (n > 0) {
        if (!dst) return BNG_HOST_ERR_INVALID_ARG;
        std::memcpy(dst, src.data() + offset, n);
    }
    return BNG_HOST_OK;
}

BNG_HOST_EXPORT int32_t bng_host_release(uint32_t ctx, uint32_t handle) {
    HostContext* context = findContext(ctx);
    if (!context) return BNG_HOST_ERR_INVALID_CTX;
    auto it = context->responses.find(handle);
    if (it == context->responses.end()) return BNG_HOST_ERR_INVALID_HANDLE;
    context->responses.erase(it);
    return BNG_HOST_OK;
}

BNG_HOST_EXPORT void bng_host_close(uint32_t ctx) {
    if (ctx == 0) return;
    registry().contexts.erase(ctx);
}

BNG_HOST_EXPORT void* bng_host_alloc(uint32_t n) {
    if (n == 0) n = 1;
    return std::malloc(n);
}

BNG_HOST_EXPORT void bng_host_free(void* p) {
    std::free(p);
}

}  // extern "C"
