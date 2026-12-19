#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <iomanip>
#include <limits>
#include <map>
#include <memory>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <utility>
#include <vector>

#include "host_abi.h"

#include "atomizer/atomizer.hpp"
#include "actions/InMemoryActionExecutor.hpp"
#include "analysis/BifurcationAnalyzer.hpp"
#include "analysis/BpslEvaluator.hpp"
#include "analysis/CrntAnalyzer.hpp"
#include "analysis/DenseLinAlg.hpp"
#include "analysis/FimAnalyzer.hpp"
#include "analysis/FluxAnalyzer.hpp"
#include "analysis/LnaAnalyzer.hpp"
#include "analysis/NcaAnalyzer.hpp"
#include "analysis/FirstPassageTime.hpp"
#include "analysis/NetworkMetrics.hpp"
#include "analysis/QssaReducer.hpp"
#include "analysis/ParameterEstimation.hpp"
#include "analysis/ResidualAnalyzer.hpp"
#include "ast/Model.hpp"
#include "compile/StaticValidator.hpp"
#include "engine/NetworkGenerator.hpp"
#include "engine/OdeIntegrator.hpp"
#include "analysis/RuleBlocker.hpp"
#include "io/JsonUtils.hpp"
#include "io/BnglWriter.hpp"
#include "io/NetWriter.hpp"
#include "io/OmexManifestWriter.hpp"
#include "io/SbmlMultiWriter.hpp"
#include "io/SbmlWriter.hpp"
#include "io/SedmlWriter.hpp"
#include "io/XppOdeWriter.hpp"
#include "parser/BNGAstVisitor.hpp"

#ifndef BNG3_VERSION_STRING
#define BNG3_VERSION_STRING "3.0.0a1"
#endif

#ifndef BNG3_GIT_COMMIT
#define BNG3_GIT_COMMIT "unknown"
#endif

namespace {

static constexpr const char* kModuleName = "bng3_interchange";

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
    if (!v || !v->isNumber() || !std::isfinite(v->numVal)) return false;
    out = v->numVal;
    return true;
}

bool getOptionalBool(const JsonValue& obj, const std::string& key, bool& out) {
    const JsonValue* v = getField(obj, key);
    if (!v || !v->isBool()) return false;
    out = v->boolVal;
    return true;
}

std::vector<std::string> getOptionalStringArray(const JsonValue& obj, const std::string& key) {
    std::vector<std::string> out;
    const JsonValue* v = getField(obj, key);
    if (!v || !v->isArray()) return out;
    out.reserve(v->arrVal.size());
    for (const auto& elem : v->arrVal) {
        if (elem.isString()) out.push_back(elem.strVal);
    }
    return out;
}

std::vector<double> getOptionalNumberArray(const JsonValue& obj, const std::string& key) {
    std::vector<double> out;
    const JsonValue* v = getField(obj, key);
    if (!v || !v->isArray()) return out;
    out.reserve(v->arrVal.size());
    for (const auto& elem : v->arrVal) {
        if (!elem.isNumber() || !std::isfinite(elem.numVal)) {
            throw std::runtime_error("Expected array of finite numbers for '" + key + "'");
        }
        out.push_back(elem.numVal);
    }
    return out;
}

std::map<std::string, double> parseNumericMap(const JsonValue* val) {
    std::map<std::string, double> out;
    if (!val || !val->isObject()) return out;
    for (const auto& [k, v] : val->objVal) {
        if (v.isNumber() && std::isfinite(v.numVal)) {
            out[k] = v.numVal;
        }
    }
    return out;
}

std::string lowercaseCopy(std::string s) {
    for (char& c : s) {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    return s;
}

// ---------------------------------------------------------------------------
// Handle / Context bookkeeping
// ---------------------------------------------------------------------------

struct ResponseObject {
    std::vector<std::vector<uint8_t>> buffers;
};

struct HostContext {
    uint32_t nextHandle = 1;
    std::unordered_map<uint32_t, std::unique_ptr<ResponseObject>> responses;
};

struct ContextRegistry {
    uint32_t nextCtx = 1;
    std::unordered_map<uint32_t, std::unique_ptr<HostContext>> contexts;
};

ContextRegistry& registry() {
    static ContextRegistry reg;
    return reg;
}

HostContext* findContext(uint32_t ctx) {
    auto it = registry().contexts.find(ctx);
    return it == registry().contexts.end() ? nullptr : it->second.get();
}

uint32_t storeResponse(HostContext& ctx, std::unique_ptr<ResponseObject> resp) {
    uint32_t h = 0;
    do {
        h = ctx.nextHandle++;
        if (h == 0) h = ctx.nextHandle++;
    } while (ctx.responses.find(h) != ctx.responses.end());
    ctx.responses.emplace(h, std::move(resp));
    return h;
}

// ---------------------------------------------------------------------------
// Provenance & error envelopes
// ---------------------------------------------------------------------------

struct Provenance {
    std::string engineCore = "interchange";
    bool networkFree = false;
    bool xmlBypassed = true;
    bool fallbackUsed = false;
};

void appendProvenanceJson(std::ostringstream& oss, const Provenance& p) {
    oss << "{"
        << "\"network_free\":" << (p.networkFree ? "true" : "false") << ","
        << "\"engine_core\":" << jsonString(p.engineCore) << ","
        << "\"xml_bypassed\":" << (p.xmlBypassed ? "true" : "false") << ","
        << "\"fallback_used\":" << (p.fallbackUsed ? "true" : "false") << ","
        << "\"bng3_version\":" << jsonString(BNG3_VERSION_STRING) << ","
        << "\"bng3_commit\":" << jsonString(BNG3_GIT_COMMIT) << ","
        << "\"abi_version\":" << BNG_HOST_ABI_VERSION << ","
        << "\"truncated\":false,"
        << "\"truncation_reason\":null,"
        << "\"last_valid_time\":null,"
        << "\"phases_executed\":0,"
        << "\"phases_requested\":0,"
        << "\"module\":" << jsonString(kModuleName)
        << "}";
}

std::string buildErrorJson(const std::string& op,
                           const std::string& status,
                           const std::string& stage,
                           const std::string& code,
                           const std::string& message,
                           const Provenance& prov,
                           const std::vector<std::string>& unsupportedPackages = {},
                           const std::string& nativeRouteHint = {}) {
    std::ostringstream oss;
    oss << "{"
        << "\"ok\":false,"
        << "\"status\":" << jsonString(status) << ","
        << "\"op\":" << jsonString(op) << ","
        << "\"abi_version\":" << BNG_HOST_ABI_VERSION << ","
        << "\"buffers\":[],"
        << "\"warnings\":[],"
        << "\"diagnostics\":[{\"severity\":\"error\",\"code\":" << jsonString(code)
        << ",\"stage\":" << jsonString(stage)
        << ",\"message\":" << jsonString(message) << "}],"
        << "\"error\":{\"stage\":" << jsonString(stage)
        << ",\"code\":" << jsonString(code)
        << ",\"message\":" << jsonString(message) << "}";
    if (!unsupportedPackages.empty()) {
        oss << ",\"unsupported_packages\":[";
        for (std::size_t i = 0; i < unsupportedPackages.size(); ++i) {
            if (i > 0) oss << ",";
            oss << jsonString(unsupportedPackages[i]);
        }
        oss << "]";
    }
    if (!nativeRouteHint.empty()) {
        oss << ",\"native_route_hint\":" << jsonString(nativeRouteHint);
    }
    oss << ",\"provenance\":";
    appendProvenanceJson(oss, prov);
    oss << "}";
    return oss.str();
}

std::unique_ptr<ResponseObject> makeJsonResponse(const std::string& jsonStr) {
    auto resp = std::make_unique<ResponseObject>();
    resp->buffers.emplace_back(jsonStr.begin(), jsonStr.end());
    return resp;
}

// ---------------------------------------------------------------------------
// Shared model loading + override helpers
// ---------------------------------------------------------------------------

struct PreparedModel {
    std::unique_ptr<bng::ast::Model> model;
    std::unique_ptr<bng::actions::InMemoryActionExecutor> exec;
};

PreparedModel parseAndApplyOverrides(const std::string& bnglSource,
                                     const JsonValue& req,
                                     bool ensureNet,
                                     const bng::actions::InMemoryExecutionOptions& execOpts) {
    PreparedModel pm;
    pm.model = bng::parser::parseModel(bnglSource);
    if (!pm.model) {
        throw std::runtime_error("Failed to parse BNGL source");
    }
    if (bng::actions::InMemoryActionExecutor::hasFileBackedTfun(*pm.model)) {
        throw std::runtime_error(
            "HOST_FS_UNSUPPORTED: File-backed tfun() requires filesystem access, which is disabled in hosted profile");
    }
    pm.exec = std::make_unique<bng::actions::InMemoryActionExecutor>(*pm.model);

    if (const auto pMap = parseNumericMap(getField(req, "parameter_overrides")); !pMap.empty()) {
        pm.exec->applyParameterOverrides(pMap);
    }
    if (const auto cMap = parseNumericMap(getField(req, "compartment_overrides")); !cMap.empty()) {
        pm.exec->applyCompartmentOverrides(cMap);
    }
    if (const auto sMap = parseNumericMap(getField(req, "species_overrides")); !sMap.empty()) {
        pm.exec->applySpeciesOverrides(sMap);
    }
    if (ensureNet) {
        pm.exec->ensureNetwork(execOpts);
        if (!pm.exec->state().network.has_value()) {
            throw std::runtime_error("Network generation failed to produce a network");
        }
    }
    return pm;
}

bng::engine::OdeOptions parseOdeOptions(const JsonValue* optsObj) {
    bng::engine::OdeOptions opts;
    opts.method = "cvode";
    opts.tStart = 0.0;
    opts.tEnd = 10.0;
    opts.nSteps = 100;
    if (!optsObj || !optsObj->isObject()) return opts;

    std::string m;
    if (getOptionalString(*optsObj, "method", m) && !m.empty()) {
        opts.method = lowercaseCopy(m);
    } else if (getOptionalString(*optsObj, "solver", m) && !m.empty()) {
        opts.method = lowercaseCopy(m);
    }
    double d = 0.0;
    if (const auto tp = getOptionalNumberArray(*optsObj, "time_points"); !tp.empty()) {
        opts.sampleTimes = tp;
        opts.tStart = tp.front();
        opts.tEnd = tp.back();
        if (tp.size() > 1) opts.nSteps = tp.size() - 1;
    }
    if (getOptionalNumber(*optsObj, "t_start", d)) opts.tStart = d;
    if (getOptionalNumber(*optsObj, "t_end", d)) opts.tEnd = d;
    if (getOptionalNumber(*optsObj, "n_steps", d) && d >= 1.0) {
        opts.nSteps = static_cast<std::size_t>(d);
    }
    if (getOptionalNumber(*optsObj, "atol", d)) opts.atol = d;
    if (getOptionalNumber(*optsObj, "rtol", d)) opts.rtol = d;
    bool b = false;
    if (getOptionalBool(*optsObj, "sparse", b)) opts.sparse = b;
    return opts;
}

bng::analysis::DenseMatrix parseObservedValuesMatrix(const JsonValue& optsObj,
                                                     std::size_t nTimes,
                                                     std::size_t nObs) {
    const JsonValue* val = getField(optsObj, "observed_values");
    if (!val || !val->isArray()) {
        throw std::runtime_error("MISSING_OPTION: 'options.observed_values' array is required");
    }
    bng::analysis::DenseMatrix mat(nTimes, nObs, 0.0);
    if (val->arrVal.size() == nTimes && !val->arrVal.empty() && val->arrVal[0].isArray()) {
        for (std::size_t r = 0; r < nTimes; ++r) {
            const auto& row = val->arrVal[r];
            if (!row.isArray() || row.arrVal.size() != nObs) {
                throw std::runtime_error("observed_values row dimension mismatch");
            }
            for (std::size_t c = 0; c < nObs; ++c) {
                if (!row.arrVal[c].isNumber() || !std::isfinite(row.arrVal[c].numVal)) {
                    throw std::runtime_error("observed_values entries must be finite numbers");
                }
                mat(r, c) = row.arrVal[c].numVal;
            }
        }
        return mat;
    }
    if (val->arrVal.size() == nTimes * nObs) {
        for (std::size_t r = 0; r < nTimes; ++r) {
            for (std::size_t c = 0; c < nObs; ++c) {
                const auto& cell = val->arrVal[r * nObs + c];
                if (!cell.isNumber() || !std::isfinite(cell.numVal)) {
                    throw std::runtime_error("observed_values entries must be finite numbers");
                }
                mat(r, c) = cell.numVal;
            }
        }
        return mat;
    }
    throw std::runtime_error("observed_values shape must match [time_points.length][observable_names.length]");
}

std::string mapImportSeverity(std::string_view sev) {
    if (sev == "dropped" || sev == "approximated" || sev == "warning") {
        return "warning";
    }
    if (sev == "error") {
        return "error";
    }
    return "info";
}

void appendImportWarningsArray(std::ostringstream& oss,
                               const std::vector<bng::atomizer::SBMLImportWarning>& warnings) {
    oss << "[";
    for (std::size_t i = 0; i < warnings.size(); ++i) {
        if (i > 0) oss << ",";
        oss << jsonString("[" + warnings[i].category + "] " + warnings[i].message);
    }
    oss << "]";
}

void appendImportDiagnosticsArray(std::ostringstream& oss,
                                  const std::vector<bng::atomizer::SBMLImportWarning>& warnings) {
    oss << "[";
    for (std::size_t i = 0; i < warnings.size(); ++i) {
        if (i > 0) oss << ",";
        oss << "{\"severity\":" << jsonString(mapImportSeverity(warnings[i].severity))
            << ",\"code\":" << jsonString(warnings[i].category)
            << ",\"stage\":\"interchange\""
            << ",\"message\":" << jsonString(warnings[i].message) << "}";
    }
    oss << "]";
}

std::string findFirstWarningMessage(const std::vector<bng::atomizer::SBMLImportWarning>& warnings,
                                    bool packageDroppedOnly,
                                    const std::string& fallback) {
    for (const auto& w : warnings) {
        if (packageDroppedOnly) {
            if (w.category.rfind("package:", 0) == 0 && w.severity == "dropped") {
                return w.message;
            }
        } else if (w.severity == "dropped" || w.severity == "approximated") {
            return w.message;
        }
    }
    return fallback;
}

// ---------------------------------------------------------------------------
// Operation handlers
// ---------------------------------------------------------------------------

std::unique_ptr<ResponseObject> handleHello() {
    Provenance prov;
    std::ostringstream oss;
    oss << "{"
        << "\"ok\":true,"
        << "\"status\":\"complete\","
        << "\"op\":\"hello\","
        << "\"abi_version\":" << BNG_HOST_ABI_VERSION << ","
        << "\"bng3_version\":" << jsonString(BNG3_VERSION_STRING) << ","
        << "\"bng3_commit\":" << jsonString(BNG3_GIT_COMMIT) << ","
        << "\"module_kind\":" << jsonString(kModuleName) << ","
#ifdef __EMSCRIPTEN__
        << "\"target\":\"wasm32-emscripten\","
#else
        << "\"target\":\"native\","
#endif
        << "\"capabilities\":["
        << "\"hello\",\"sbml_to_bngl\",\"bngl_to_export\",\"analyze\""
        << "],"
        << "\"limits\":{"
        << "\"max_buffer_bytes\":268435456,"
        << "\"default_max_species\":100000,"
        << "\"default_max_reactions\":500000,"
        << "\"default_max_iterations\":1000"
        << "},"
        << "\"buffers\":[],"
        << "\"warnings\":[],"
        << "\"diagnostics\":[],"
        << "\"provenance\":";
    appendProvenanceJson(oss, prov);
    oss << "}";
    return makeJsonResponse(oss.str());
}

std::unique_ptr<ResponseObject> handleSbmlToBngl(const JsonValue& req) {
    Provenance prov;
    std::string sbmlXml;
    if (!getOptionalString(req, "sbml_xml", sbmlXml) || sbmlXml.empty()) {
        return makeJsonResponse(buildErrorJson(
            "sbml_to_bngl", "failed", "transport", "MISSING_SBML_XML",
            "sbml_to_bngl requires non-empty string 'sbml_xml'", prov));
    }

    bng::atomizer::AtomizerOptions atomOpts = bng::atomizer::default_atomizer_options();
    atomOpts.quiet_mode = true;
    atomOpts.source_path = std::nullopt;
    std::string sourceName = "model.sbml";
    if (const JsonValue* opts = getField(req, "options"); opts && opts->isObject()) {
        getOptionalBool(*opts, "atomize", atomOpts.atomize);
        getOptionalString(*opts, "source_name", sourceName);
        getOptionalBool(*opts, "bng2_dialect", atomOpts.bng2_dialect);
        getOptionalBool(*opts, "allow_lossy", atomOpts.allow_lossy);
        getOptionalBool(*opts, "use_id", atomOpts.use_id);
        getOptionalBool(*opts, "annotation", atomOpts.annotation);
        double tEnd = atomOpts.t_end;
        if (getOptionalNumber(*opts, "t_end", tEnd)) {
            atomOpts.t_end = tEnd;
        }
        double nStepsD = 0.0;
        if (getOptionalNumber(*opts, "n_steps", nStepsD) && nStepsD >= 1.0) {
            atomOpts.n_steps = static_cast<std::size_t>(nStepsD);
        }
        getOptionalString(*opts, "actions", atomOpts.actions);
        getOptionalBool(*opts, "replace_loc_params", atomOpts.replace_loc_params);
    }

    const auto res = bng::atomizer::atomize_sbml(sbmlXml, atomOpts);

    if (!res.unsupported_packages.empty()) {
        const std::string msg = findFirstWarningMessage(
            res.import_warnings, true,
            "SBML package '" + res.unsupported_packages.front() +
                "' is not supported in hosted interchange; use bionetgen.from_sbml()");
        return makeJsonResponse(buildErrorJson(
            "sbml_to_bngl", "unsupported", "interchange", "UNSUPPORTED_SBML_PACKAGE",
            msg, prov, res.unsupported_packages, "bionetgen.from_sbml()"));
    }

    bool hasUnloweredAlgebraicRule = false;
    for (const auto& w : res.import_warnings) {
        if (w.category == "algebraicRule" && w.severity == "dropped") {
            hasUnloweredAlgebraicRule = true;
            break;
        }
    }
    if (!hasUnloweredAlgebraicRule && res.model.has_value()) {
        for (const auto& r : res.model->rules) {
            if (r.type == "algebraic") {
                hasUnloweredAlgebraicRule = true;
                break;
            }
        }
    }

    // DAE models require SUNDIALS IDA and must fail closed regardless of allow_lossy.
    if (res.requires_ida || hasUnloweredAlgebraicRule) {
        return makeJsonResponse(buildErrorJson(
            "sbml_to_bngl", "unsupported", "interchange", "UNSUPPORTED_SBML_FEATURE",
            "SBML model requires SUNDIALS IDA DAE solver (not enabled in hosted profile); use bionetgen.from_sbml()",
            prov, {}, "bionetgen.from_sbml()"));
    }

    if (!atomOpts.allow_lossy && res.has_lossy_warnings) {
        const std::string msg = findFirstWarningMessage(
            res.import_warnings, false,
            "SBML model contains constructs that cannot be losslessly lowered; use bionetgen.from_sbml()");
        return makeJsonResponse(buildErrorJson(
            "sbml_to_bngl", "unsupported", "interchange", "UNSUPPORTED_SBML_FEATURE",
            msg, prov, {}, "bionetgen.from_sbml()"));
    }

    if (!res.success) {
        return makeJsonResponse(buildErrorJson(
            "sbml_to_bngl", "failed", "parse", "SBML_PARSE_ERROR",
            res.error.empty() ? "Failed to parse SBML XML" : res.error, prov));
    }

    const std::string& bnglOut = res.bngl;
    if (bnglOut.empty()) {
        return makeJsonResponse(buildErrorJson(
            "sbml_to_bngl", "failed", "interchange", "EXPORT_ERROR",
            "Atomizer produced empty BNGL output", prov));
    }

    auto resp = std::make_unique<ResponseObject>();
    resp->buffers.emplace_back();
    resp->buffers.emplace_back(bnglOut.begin(), bnglOut.end());

    std::ostringstream oss;
    oss << "{"
        << "\"ok\":true,"
        << "\"status\":\"complete\","
        << "\"op\":\"sbml_to_bngl\","
        << "\"abi_version\":" << BNG_HOST_ABI_VERSION << ","
        << "\"bngl_source\":" << jsonString(bnglOut) << ","
        << "\"buffers\":[{"
        << "\"index\":1,\"name\":\"bngl\",\"role\":\"bngl\",\"dtype\":\"utf8\","
        << "\"layout\":\"contiguous\",\"rows\":1,\"cols\":1,\"headers\":["
        << jsonString(sourceName) << "]}],"
        << "\"warnings\":";
    appendImportWarningsArray(oss, res.import_warnings);
    oss << ",\"diagnostics\":";
    appendImportDiagnosticsArray(oss, res.import_warnings);
    oss << ",\"provenance\":";
    appendProvenanceJson(oss, prov);
    oss << "}";

    const std::string metaJson = oss.str();
    resp->buffers[0].assign(metaJson.begin(), metaJson.end());
    return resp;
}

std::unique_ptr<ResponseObject> handleBnglToExport(const JsonValue& req) {
    Provenance prov;
    std::string bnglSource;
    if (!getOptionalString(req, "bngl_source", bnglSource) || bnglSource.empty()) {
        return makeJsonResponse(buildErrorJson(
            "bngl_to_export", "failed", "transport", "MISSING_BNGL_SOURCE",
            "bngl_to_export requires non-empty string 'bngl_source'", prov));
    }
    std::string format;
    if (!getOptionalString(req, "format", format) || format.empty()) {
        return makeJsonResponse(buildErrorJson(
            "bngl_to_export", "failed", "transport", "MISSING_FORMAT",
            "bngl_to_export requires string 'format'", prov));
    }
    format = lowercaseCopy(format);

    std::string sourceName = "model.bngl";
    getOptionalString(req, "source_name", sourceName);

    const JsonValue* optsObj = getField(req, "options");
    bng::actions::InMemoryExecutionOptions execOpts;
    execOpts.failClosedOnHostFs = true;

    try {
        const bool needsNetwork =
            (format == "net" || format == "ode");
        PreparedModel pm = parseAndApplyOverrides(bnglSource, req, needsNetwork, execOpts);

        std::string text;
        std::vector<bng::io::OmexArchiveEntry> archiveFiles;
        bool isArchive = false;

        if (format == "bngl_formatted") {
            bng::io::BnglWriter::FormatOptions fmtOpts;
            if (optsObj && optsObj->isObject()) {
                double num = 0.0;
                if (getOptionalNumber(*optsObj, "indent_size", num) && num >= 0.0) {
                    fmtOpts.indentSize = static_cast<std::size_t>(num);
                }
                getOptionalBool(*optsObj, "align_columns", fmtOpts.alignColumns);
                getOptionalBool(*optsObj, "preserve_comments", fmtOpts.preserveComments);
                getOptionalBool(*optsObj, "collapse_blank_lines", fmtOpts.collapseBlankLines);
            }
            text = bng::io::BnglWriter::formatSource(bnglSource, fmtOpts);
        } else if (format == "bngl") {
            bool includeNet = false;
            bool evalExpr = false;
            bool pretty = false;
            if (optsObj && optsObj->isObject()) {
                getOptionalBool(*optsObj, "include_network", includeNet);
                getOptionalBool(*optsObj, "evaluate_expressions", evalExpr);
                getOptionalBool(*optsObj, "pretty", pretty);
            }
            if (pretty && !includeNet && !evalExpr) {
                bng::io::BnglWriter::FormatOptions fmtOpts;
                if (optsObj && optsObj->isObject()) {
                    double num = 0.0;
                    if (getOptionalNumber(*optsObj, "indent_size", num) && num >= 0.0) {
                        fmtOpts.indentSize = static_cast<std::size_t>(num);
                    }
                    getOptionalBool(*optsObj, "align_columns", fmtOpts.alignColumns);
                    getOptionalBool(*optsObj, "preserve_comments", fmtOpts.preserveComments);
                    getOptionalBool(*optsObj, "collapse_blank_lines", fmtOpts.collapseBlankLines);
                }
                text = bng::io::BnglWriter::formatSource(bnglSource, fmtOpts);
            } else {
                if (includeNet) {
                    pm.exec->ensureNetwork(execOpts);
                }
                text = pm.exec->exportBngl(includeNet, evalExpr);
                if (pretty) {
                    text = bng::io::BnglWriter::formatSource(text);
                }
            }
        } else if (format == "net") {
            text = bng::io::NetWriter::writeToString(
                *pm.model, *pm.exec->state().network);
        } else if (format == "ode") {
            bng::io::XppOdeOptions xppOpts;
            if (optsObj && optsObj->isObject()) {
                getOptionalString(*optsObj, "model_name", xppOpts.modelName);
            }
            if (xppOpts.modelName.empty()) {
                xppOpts.modelName = !pm.model->getModelName().empty()
                    ? pm.model->getModelName() : sourceName;
            }
            text = bng::io::XppOdeWriter::write(
                *pm.model, *pm.exec->state().network, xppOpts);
        } else if (format == "sbml") {
            bng::io::SbmlWriter::Options sbmlOpts;
            double num = 0.0;
            bool b = true;
            if (optsObj && optsObj->isObject()) {
                if (getOptionalNumber(*optsObj, "level", num)) sbmlOpts.level = static_cast<int>(num);
                if (getOptionalNumber(*optsObj, "version", num)) sbmlOpts.version = static_cast<int>(num);
                if (getOptionalBool(*optsObj, "networks_export", b)) sbmlOpts.networksExport = b;
                if (getOptionalNumber(*optsObj, "start_time", num)) sbmlOpts.startTime = num;
            }
            const bng::engine::GeneratedNetwork* netPtr = nullptr;
            if (sbmlOpts.networksExport) {
                pm.exec->ensureNetwork(execOpts);
                netPtr = &*pm.exec->state().network;
            }
            text = bng::io::SbmlWriter::write(*pm.model, netPtr, sbmlOpts);
        } else if (format == "sbml_multi") {
            bng::io::SbmlMultiWriter::Options multiOpts;
            double num = 0.0;
            if (optsObj && optsObj->isObject()) {
                if (getOptionalNumber(*optsObj, "level", num)) multiOpts.level = static_cast<int>(num);
                if (getOptionalNumber(*optsObj, "version", num)) multiOpts.version = static_cast<int>(num);
                if (getOptionalNumber(*optsObj, "multi_version", num)) multiOpts.multiVersion = static_cast<int>(num);
            }
            text = bng::io::SbmlMultiWriter::write(*pm.model, multiOpts);
        } else if (format == "sedml") {
            bng::io::SedmlOptions sedOpts;
            if (optsObj && optsObj->isObject()) {
                getOptionalString(*optsObj, "model_name", sedOpts.modelName);
                getOptionalString(*optsObj, "model_source", sedOpts.modelSource);
                getOptionalString(*optsObj, "model_language", sedOpts.modelLanguage);
                getOptionalString(*optsObj, "method", sedOpts.method);
                getOptionalNumber(*optsObj, "t_start", sedOpts.tStart);
                getOptionalNumber(*optsObj, "t_end", sedOpts.tEnd);
                double steps = 100.0;
                if (getOptionalNumber(*optsObj, "n_steps", steps) && steps >= 1.0) {
                    sedOpts.nSteps = static_cast<int>(steps);
                }
                const auto obs = getOptionalStringArray(*optsObj, "observables");
                if (!obs.empty()) sedOpts.observables = obs;
                double d = 0.0;
                if (getOptionalNumber(*optsObj, "atol", d)) sedOpts.atol = d;
                if (getOptionalNumber(*optsObj, "rtol", d)) sedOpts.rtol = d;
            }
            text = bng::io::SedmlWriter::write(*pm.model, sedOpts);
        } else if (format == "omex") {
            bng::io::OmexOptions omexOpts;
            omexOpts.bnglCode = bnglSource;
            bool includeSbml = false;
            if (optsObj && optsObj->isObject()) {
                getOptionalString(*optsObj, "model_name", omexOpts.modelName);
                getOptionalString(*optsObj, "sbml_xml", omexOpts.sbmlXml);
                getOptionalString(*optsObj, "sedml_xml", omexOpts.sedmlXml);
                getOptionalBool(*optsObj, "include_metadata", omexOpts.includeMetadata);
                getOptionalBool(*optsObj, "include_sbml", includeSbml);
                if (const JsonValue* metaObj = getField(*optsObj, "metadata");
                    metaObj && metaObj->isObject()) {
                    getOptionalString(*metaObj, "title", omexOpts.metadata.title);
                    getOptionalString(*metaObj, "description", omexOpts.metadata.description);
                    getOptionalString(*metaObj, "created", omexOpts.metadata.created);
                    getOptionalString(*metaObj, "modified", omexOpts.metadata.modified);
                    const auto creators = getOptionalStringArray(*metaObj, "creators");
                    if (!creators.empty()) omexOpts.metadata.creators = creators;
                }
                if (const JsonValue* simObj = getField(*optsObj, "simulation_options");
                    simObj && simObj->isObject()) {
                    getOptionalString(*simObj, "method", omexOpts.simulationOptions.method);
                    getOptionalNumber(*simObj, "t_start", omexOpts.simulationOptions.tStart);
                    getOptionalNumber(*simObj, "t_end", omexOpts.simulationOptions.tEnd);
                    double steps = 100.0;
                    if (getOptionalNumber(*simObj, "n_steps", steps) && steps >= 1.0) {
                        omexOpts.simulationOptions.nSteps = static_cast<int>(steps);
                    }
                }
            }
            if (includeSbml && omexOpts.sbmlXml.empty()) {
                pm.exec->ensureNetwork(execOpts);
                omexOpts.sbmlXml = bng::io::SbmlWriter::write(
                    *pm.model, &*pm.exec->state().network);
            }
            const auto bundle = bng::io::OmexManifestWriter::buildArchiveBundle(*pm.model, omexOpts);
            archiveFiles = bundle.entries;
            text = bundle.manifestXml;
            isArchive = true;
        } else {
            return makeJsonResponse(buildErrorJson(
                "bngl_to_export", "unsupported", "capability", "UNSUPPORTED_FORMAT",
                "Unsupported export format in bng3_interchange: '" + format + "'", prov));
        }

        auto resp = std::make_unique<ResponseObject>();
        resp->buffers.emplace_back();
        resp->buffers.emplace_back(text.begin(), text.end());

        std::ostringstream oss;
        oss << "{"
            << "\"ok\":true,"
            << "\"status\":\"complete\","
            << "\"op\":\"bngl_to_export\","
            << "\"abi_version\":" << BNG_HOST_ABI_VERSION << ","
            << "\"format\":" << jsonString(format) << ",";
        if (isArchive) {
            oss << "\"files\":[";
            for (std::size_t i = 0; i < archiveFiles.size(); ++i) {
                if (i > 0) oss << ",";
                oss << "{"
                    << "\"path\":" << jsonString(archiveFiles[i].location) << ","
                    << "\"mime_type\":" << jsonString(archiveFiles[i].format) << ","
                    << "\"content\":" << jsonString(archiveFiles[i].content)
                    << "}";
            }
            oss << "],";
        } else {
            oss << "\"text\":" << jsonString(text) << ",";
        }
        oss << "\"buffers\":[{"
            << "\"index\":1,\"name\":\"text\",\"role\":\"text\",\"dtype\":\"utf8\","
            << "\"layout\":\"contiguous\",\"rows\":1,\"cols\":1,\"headers\":["
            << jsonString(format) << "]}],"
            << "\"warnings\":[],"
            << "\"diagnostics\":[],"
            << "\"provenance\":";
        appendProvenanceJson(oss, prov);
        oss << "}";

        const std::string metaJson = oss.str();
        resp->buffers[0].assign(metaJson.begin(), metaJson.end());
        return resp;
    } catch (const std::exception& ex) {
        const std::string msg = ex.what();
        if (msg.find("HOST_FS_UNSUPPORTED") != std::string::npos) {
            return makeJsonResponse(buildErrorJson(
                "bngl_to_export", "unsupported", "capability", "HOST_FS_UNSUPPORTED", msg, prov));
        }
        return makeJsonResponse(buildErrorJson(
            "bngl_to_export", "failed", "interchange", "EXPORT_ERROR", msg, prov));
    }
}

std::unique_ptr<ResponseObject> handleAnalyze(const JsonValue& req) {
    Provenance prov;
    std::string analysis;
    if (!getOptionalString(req, "analysis", analysis) || analysis.empty()) {
        return makeJsonResponse(buildErrorJson(
            "analyze", "failed", "transport", "MISSING_ANALYSIS",
            "analyze requires string 'analysis'", prov));
    }
    analysis = lowercaseCopy(analysis);

    std::string bnglSource;
    const bool hasBngl = getOptionalString(req, "bngl_source", bnglSource) && !bnglSource.empty();
    const JsonValue* optsObj = getField(req, "options");
    bng::actions::InMemoryExecutionOptions execOpts;
    execOpts.failClosedOnHostFs = true;

    const auto requireBngl = [&](bool ensureNet) -> PreparedModel {
        if (!hasBngl) {
            throw std::runtime_error(
                "MISSING_BNGL_SOURCE: analysis '" + analysis + "' requires 'bngl_source'");
        }
        return parseAndApplyOverrides(bnglSource, req, ensureNet, execOpts);
    };

    try {
        std::string resultJson;

        if (analysis == "crnt") {
            auto pm = requireBngl(true);
            bng::analysis::CrntOptions opts;
            if (optsObj && optsObj->isObject()) {
                getOptionalBool(*optsObj, "include_constant_species", opts.includeConstantSpecies);
                getOptionalNumber(*optsObj, "zero_rate_tol", opts.zeroRateTol);
                getOptionalNumber(*optsObj, "rank_tol", opts.rankTol);
            }
            resultJson = bng::analysis::CrntAnalyzer::analyze(
                             *pm.model, *pm.exec->state().network, opts)
                             .toJSON();
        } else if (analysis == "conservation_laws") {
            auto pm = requireBngl(true);
            bng::analysis::CrntOptions opts;
            if (optsObj && optsObj->isObject()) {
                getOptionalBool(*optsObj, "include_constant_species", opts.includeConstantSpecies);
                getOptionalNumber(*optsObj, "rank_tol", opts.rankTol);
            }
            resultJson = bng::analysis::CrntAnalyzer::analyzeConservationLaws(
                             *pm.model, *pm.exec->state().network, opts)
                             .toJSON();
        } else if (analysis == "stiffness") {
            auto pm = requireBngl(true);
            bng::analysis::StiffnessOptions opts;
            if (optsObj && optsObj->isObject()) {
                getOptionalBool(*optsObj, "evaluate_at_steady_state", opts.evaluateAtSteadyState);
                getOptionalNumber(*optsObj, "steady_state_end", opts.steadyStateEnd);
                getOptionalNumber(*optsObj, "jacobian_step", opts.jacobianStep);
                getOptionalNumber(*optsObj, "conservation_tol", opts.conservationTol);
                getOptionalNumber(*optsObj, "nonzero_eigen_tol", opts.nonzeroEigenTol);
                if (getField(*optsObj, "state")) {
                    opts.state = getOptionalNumberArray(*optsObj, "state");
                }
            }
            resultJson = bng::analysis::BifurcationAnalyzer::analyzeStiffness(
                             *pm.model, *pm.exec->state().network, opts)
                             .toJSON();
        } else if (analysis == "fim") {
            auto pm = requireBngl(true);
            bng::analysis::FimOptions opts;
            opts.odeOptions = parseOdeOptions(
                optsObj && optsObj->isObject() ? getField(*optsObj, "ode_options") : optsObj);
            if (optsObj && optsObj->isObject()) {
                opts.parameterNames = getOptionalStringArray(*optsObj, "parameter_names");
                opts.observableNames = getOptionalStringArray(*optsObj, "observable_names");
                getOptionalNumber(*optsObj, "rel_step", opts.relStep);
                getOptionalNumber(*optsObj, "abs_step", opts.absStep);
                getOptionalNumber(*optsObj, "rank_tol", opts.rankTol);
                getOptionalNumber(*optsObj, "regularization", opts.regularization);
                getOptionalNumber(*optsObj, "nullspace_tol", opts.nullspaceTol);
                getOptionalBool(*optsObj, "log_parameters", opts.logParameters);
                getOptionalBool(*optsObj, "scale_by_observable_values", opts.scaleByObservableValues);
            }
            resultJson = bng::analysis::FimAnalyzer::analyze(
                             *pm.model, *pm.exec->state().network, opts)
                             .toJSON();
        } else if (analysis == "flux") {
            auto pm = requireBngl(true);
            const auto& net = *pm.exec->state().network;
            if (optsObj && optsObj->isObject() && getField(*optsObj, "state")) {
                const auto state = getOptionalNumberArray(*optsObj, "state");
                double t = 0.0;
                getOptionalNumber(*optsObj, "time", t);
                resultJson = bng::analysis::FluxAnalyzer::analyzeAtState(
                                 *pm.model, net, t, state)
                                 .toJSON();
            } else {
                const auto odeOpts = parseOdeOptions(optsObj);
                bng::engine::OdeIntegrator integ(*pm.model, net);
                const auto odeRes = integ.integrate(odeOpts);
                resultJson = bng::analysis::FluxAnalyzer::analyzeTrajectory(
                                 *pm.model, net, odeRes)
                                 .toJSON();
            }
        } else if (analysis == "bifurcation_stability") {
            auto pm = requireBngl(true);
            bng::analysis::BifurcationOptions opts;
            if (!optsObj || !optsObj->isObject() ||
                !getOptionalString(*optsObj, "parameter_name", opts.parameterName) ||
                opts.parameterName.empty()) {
                throw std::runtime_error(
                    "MISSING_OPTION: bifurcation_stability requires 'options.parameter_name'");
            }
            getOptionalNumber(*optsObj, "param_min", opts.paramMin);
            getOptionalNumber(*optsObj, "param_max", opts.paramMax);
            double d = 0.0;
            if (getOptionalNumber(*optsObj, "num_steps", d) && d >= 1.0) {
                opts.numSteps = static_cast<std::size_t>(d);
            }
            getOptionalBool(*optsObj, "bidirectional", opts.bidirectional);
            getOptionalNumber(*optsObj, "steady_state_end", opts.steadyStateEnd);
            getOptionalNumber(*optsObj, "newton_tol", opts.newtonTol);
            if (getOptionalNumber(*optsObj, "max_newton_iter", d) && d >= 1.0) {
                opts.maxNewtonIter = static_cast<int>(d);
            }
            getOptionalNumber(*optsObj, "jacobian_step", opts.jacobianStep);
            getOptionalNumber(*optsObj, "conservation_tol", opts.conservationTol);
            getOptionalNumber(*optsObj, "stability_tol", opts.stabilityTol);
            getOptionalNumber(*optsObj, "hopf_imag_tol", opts.hopfImagTol);
            getOptionalNumber(*optsObj, "hysteresis_jump_tol", opts.hysteresisJumpTol);

            resultJson = bng::analysis::BifurcationAnalyzer::analyze(
                             *pm.model, *pm.exec->state().network, opts)
                             .toJSON();
        } else if (analysis == "rule_blocker") {
            auto pm = requireBngl(true);
            resultJson = bng::engine::RuleBlocker::analyzeBlockedRules(
                             *pm.model, *pm.exec->state().network)
                             .toJSON();
        } else if (analysis == "species_provenance") {
            auto pm = requireBngl(true);
            std::size_t targetIdx = 0;
            if (optsObj && optsObj->isObject()) {
                double d = 0.0;
                if (getOptionalNumber(*optsObj, "species_index", d) && d >= 0.0) {
                    targetIdx = static_cast<std::size_t>(d);
                }
            }
            resultJson = bng::engine::RuleBlocker::traceSpeciesProvenance(
                             *pm.exec->state().network, targetIdx)
                             .toJSON();
        } else if (analysis == "bpsl") {
            if (!optsObj || !optsObj->isObject()) {
                throw std::runtime_error("MISSING_INPUT: bpsl requires 'options.spec', 'options.time', and 'options.observables'");
            }
            std::string spec;
            if (!getOptionalString(*optsObj, "spec", spec) || spec.empty()) {
                throw std::runtime_error("MISSING_INPUT: bpsl requires non-empty 'options.spec'");
            }
            const auto time = getOptionalNumberArray(*optsObj, "time");
            std::unordered_map<std::string, std::vector<double>> observables;
            if (const JsonValue* obsObj = getField(*optsObj, "observables");
                obsObj && obsObj->isObject()) {
                for (const auto& [k, v] : obsObj->objVal) {
                    if (v.isArray()) {
                        std::vector<double> arr;
                        arr.reserve(v.arrVal.size());
                        for (const auto& item : v.arrVal) {
                            if (item.isNumber()) arr.push_back(item.numVal);
                        }
                        observables[k] = std::move(arr);
                    }
                }
            }
            resultJson = bng::analysis::BpslEvaluator::evaluateText(spec, time, observables).toJSON();
        } else if (analysis == "network_metrics") {
            bng::analysis::NetworkMetricsOptions opts;
            if (optsObj && optsObj->isObject()) {
                getOptionalBool(*optsObj, "directed", opts.directed);
                getOptionalBool(*optsObj, "compute_centrality", opts.computeCentrality);
                double d = 0.0;
                if (getOptionalNumber(*optsObj, "max_centrality_nodes", d) && d >= 1.0) {
                    opts.maxCentralityNodes = static_cast<std::size_t>(d);
                }
                getOptionalNumber(*optsObj, "pagerank_damping", opts.pagerankDamping);
                if (getOptionalNumber(*optsObj, "pagerank_max_iter", d) && d >= 1.0) {
                    opts.pagerankMaxIter = static_cast<int>(d);
                }
                getOptionalNumber(*optsObj, "pagerank_tol", opts.pagerankTol);
                if (getOptionalNumber(*optsObj, "top_hubs", d) && d >= 1.0) {
                    opts.topHubs = static_cast<std::size_t>(d);
                }
            }
            if (hasBngl) {
                auto pm = requireBngl(true);
                resultJson = bng::analysis::NetworkMetrics::analyze(
                                 *pm.exec->state().network, opts)
                                 .toJSON();
            } else if (optsObj && optsObj->isObject() && getField(*optsObj, "node_labels") &&
                       getField(*optsObj, "edges")) {
                const auto labels = getOptionalStringArray(*optsObj, "node_labels");
                const JsonValue* edgesVal = getField(*optsObj, "edges");
                std::vector<std::pair<std::size_t, std::size_t>> edges;
                if (edgesVal && edgesVal->isArray()) {
                    for (const auto& pairVal : edgesVal->arrVal) {
                        if (pairVal.isArray() && pairVal.arrVal.size() >= 2 &&
                            pairVal.arrVal[0].isNumber() && pairVal.arrVal[1].isNumber()) {
                            edges.emplace_back(
                                static_cast<std::size_t>(pairVal.arrVal[0].numVal),
                                static_cast<std::size_t>(pairVal.arrVal[1].numVal));
                        }
                    }
                }
                resultJson = bng::analysis::NetworkMetrics::analyzeAdjacency(
                                 labels, edges, opts)
                                 .toJSON();
            } else {
                throw std::runtime_error(
                    "MISSING_INPUT: network_metrics requires 'bngl_source' or 'options.node_labels'+'options.edges'");
            }
        } else if (analysis == "qssa_reduction") {
            auto pm = requireBngl(true);
            bng::analysis::QssaOptions opts;
            if (optsObj && optsObj->isObject()) {
                getOptionalNumber(*optsObj, "t_end", opts.tEnd);
                double d = 0.0;
                if (getOptionalNumber(*optsObj, "n_steps", d) && d >= 2.0) {
                    opts.nSteps = static_cast<std::size_t>(d);
                }
                getOptionalNumber(*optsObj, "min_timescale_gap", opts.minTimescaleGap);
                getOptionalNumber(*optsObj, "max_allowed_relative_error", opts.maxAllowedRelativeError);
            }
            resultJson = bng::analysis::QssaReducer::reduce(
                             *pm.model, *pm.exec->state().network, opts)
                             .toJSON();
        } else if (analysis == "lna") {
            auto pm = requireBngl(true);
            bng::analysis::LnaOptions opts;
            bool wantTimeCourse = false;
            if (optsObj && optsObj->isObject()) {
                getOptionalNumber(*optsObj, "volume", opts.volume);
                getOptionalNumber(*optsObj, "jacobian_step", opts.jacobianStep);
                getOptionalNumber(*optsObj, "conservation_tol", opts.conservationTol);
                getOptionalNumber(*optsObj, "steady_state_end", opts.steadyStateEnd);
                double d = 0.0;
                if (getOptionalNumber(*optsObj, "steady_state_steps", d) && d >= 1.0) {
                    opts.steadyStateSteps = static_cast<std::size_t>(d);
                }
                if (!getOptionalBool(*optsObj, "time_course", wantTimeCourse)) {
                    wantTimeCourse = getField(*optsObj, "t_end") != nullptr ||
                                     getField(*optsObj, "n_steps") != nullptr ||
                                     getField(*optsObj, "time_points") != nullptr;
                }
            }
            if (optsObj && optsObj->isObject() && getField(*optsObj, "state")) {
                const auto state = getOptionalNumberArray(*optsObj, "state");
                double t = 0.0;
                getOptionalNumber(*optsObj, "time", t);
                resultJson = bng::analysis::LnaAnalyzer::analyzeAtState(
                                 *pm.model, *pm.exec->state().network, state, t, opts)
                                 .toJSON();
            } else if (wantTimeCourse) {
                const auto& net = *pm.exec->state().network;
                const auto odeOpts = parseOdeOptions(optsObj);
                bng::engine::OdeIntegrator integ(*pm.model, net);
                const auto odeRes = integ.integrate(odeOpts);
                const auto tc = bng::analysis::LnaAnalyzer::analyzeTimeCourse(
                    *pm.model, net, odeRes, opts);

                std::ostringstream lnaOss;
                lnaOss << "{\"fullDim\": " << tc.fullDim
                       << ", \"reducedDim\": " << tc.reducedDim
                       << ", \"speciesNames\": [";
                for (std::size_t i = 0; i < net.species.size(); ++i) {
                    if (i > 0) lnaOss << ", ";
                    lnaOss << jsonString(net.species.get(i).getSpeciesGraph().toString());
                }
                lnaOss << "], \"timePoints\": [";
                for (std::size_t i = 0; i < tc.timePoints.size(); ++i) {
                    if (i > 0) lnaOss << ", ";
                    lnaOss << bng::io::formatJsonDouble(tc.timePoints[i]);
                }
                const auto appendMat2D = [&](const char* key,
                                             const std::vector<std::vector<double>>& mat) {
                    lnaOss << "], \"" << key << "\": [";
                    for (std::size_t r = 0; r < mat.size(); ++r) {
                        if (r > 0) lnaOss << ", ";
                        lnaOss << "[";
                        for (std::size_t c = 0; c < mat[r].size(); ++c) {
                            if (c > 0) lnaOss << ", ";
                            lnaOss << bng::io::formatJsonDouble(mat[r][c]);
                        }
                        lnaOss << "]";
                    }
                };
                appendMat2D("means", tc.means);
                appendMat2D("variances", tc.variances);
                appendMat2D("fano", tc.fano);
                lnaOss << "]}";
                resultJson = lnaOss.str();
            } else {
                resultJson = bng::analysis::LnaAnalyzer::analyzeSteadyState(
                                 *pm.model, *pm.exec->state().network, opts)
                                 .toJSON();
            }
        } else if (analysis == "first_passage_time") {
            auto pm = requireBngl(true);
            bng::analysis::FirstPassageTimeOptions opts;
            if (optsObj && optsObj->isObject()) {
                getOptionalString(*optsObj, "observable_name", opts.observableName);
                getOptionalNumber(*optsObj, "threshold", opts.threshold);
                getOptionalString(*optsObj, "comparison", opts.comparison);
                getOptionalNumber(*optsObj, "t_max", opts.tMax);
                double d = 0.0;
                if (getOptionalNumber(*optsObj, "num_trajectories", d) && d >= 1.0) {
                    opts.numTrajectories = static_cast<std::size_t>(d);
                }
                if (getOptionalNumber(*optsObj, "seed", d) && d >= 0.0) {
                    opts.seed = static_cast<std::uint64_t>(d);
                }
            }
            resultJson = bng::analysis::FirstPassageTime::analyze(
                             *pm.model, *pm.exec->state().network, opts)
                             .toJSON();
        } else if (analysis == "reaction_information_theory") {
            auto pm = requireBngl(true);
            bng::analysis::ReactionInfoOptions opts;
            if (optsObj && optsObj->isObject()) {
                getOptionalNumber(*optsObj, "t_end", opts.tEnd);
                double d = 0.0;
                if (getOptionalNumber(*optsObj, "num_time_bins", d) && d >= 2.0) {
                    opts.numTimeBins = static_cast<std::size_t>(d);
                }
                if (getOptionalNumber(*optsObj, "seed", d) && d >= 0.0) {
                    opts.seed = static_cast<std::uint64_t>(d);
                }
            }
            resultJson = bng::analysis::FirstPassageTime::analyzeReactionInformation(
                             *pm.model, *pm.exec->state().network, opts)
                             .toJSON();
        } else if (analysis == "nca") {
            bng::analysis::NcaOptions opts;
            if (optsObj && optsObj->isObject()) {
                getOptionalNumber(*optsObj, "dose", opts.dose);
                getOptionalNumber(*optsObj, "interval_tau", opts.intervalTau);
                getOptionalNumber(*optsObj, "mic", opts.mic);
                double d = 0.0;
                if (getOptionalNumber(*optsObj, "min_terminal_points", d) && d >= 2.0) {
                    opts.minTerminalPoints = static_cast<std::size_t>(d);
                }
                getOptionalBool(*optsObj, "linear_up_log_down", opts.linearUpLogDown);
            }
            std::vector<double> times;
            std::vector<double> conc;
            if (optsObj && optsObj->isObject() &&
                getField(*optsObj, "times") && getField(*optsObj, "concentrations")) {
                times = getOptionalNumberArray(*optsObj, "times");
                conc = getOptionalNumberArray(*optsObj, "concentrations");
            } else if (hasBngl) {
                auto pm = requireBngl(true);
                const auto odeOpts = parseOdeOptions(optsObj);
                bng::engine::OdeIntegrator integ(*pm.model, *pm.exec->state().network);
                const auto odeRes = integ.integrate(odeOpts);
                std::string obsName;
                if (optsObj && optsObj->isObject()) {
                    getOptionalString(*optsObj, "observable", obsName);
                }
                std::size_t obsCol = 0;
                const auto& observables = pm.model->getObservables();
                if (observables.empty()) {
                    throw std::runtime_error("Model has no observables for NCA analysis");
                }
                if (!obsName.empty()) {
                    bool found = false;
                    for (std::size_t i = 0; i < observables.size(); ++i) {
                        if (observables[i].getName() == obsName) {
                            obsCol = i;
                            found = true;
                            break;
                        }
                    }
                    if (!found) {
                        throw std::runtime_error("Unknown observable for NCA: '" + obsName + "'");
                    }
                }
                times = odeRes.timePoints;
                conc.reserve(odeRes.observables.size());
                for (const auto& row : odeRes.observables) {
                    conc.push_back(obsCol < row.size() ? row[obsCol] : 0.0);
                }
            } else {
                throw std::runtime_error(
                    "MISSING_INPUT: nca requires 'options.times'+'options.concentrations' or 'bngl_source'");
            }
            resultJson = bng::analysis::NcaAnalyzer::analyze(times, conc, opts).toJSON();
        } else if (analysis == "fit_parameters") {
            auto pm = requireBngl(true);
            if (!optsObj || !optsObj->isObject()) {
                throw std::runtime_error("MISSING_OPTION: fit_parameters requires 'options'");
            }
            const auto paramNames = getOptionalStringArray(*optsObj, "parameter_names");
            const auto obsNames = getOptionalStringArray(*optsObj, "observable_names");
            const auto timePoints = getOptionalNumberArray(*optsObj, "time_points");
            const auto lb = getOptionalNumberArray(*optsObj, "lower_bounds");
            const auto ub = getOptionalNumberArray(*optsObj, "upper_bounds");
            if (paramNames.empty() || obsNames.empty() || timePoints.empty() ||
                lb.size() != paramNames.size() || ub.size() != paramNames.size()) {
                throw std::runtime_error(
                    "INVALID_OPTION: fit_parameters requires matching parameter_names, lower_bounds, upper_bounds, observable_names, time_points");
            }
            const auto obsMat = parseObservedValuesMatrix(*optsObj, timePoints.size(), obsNames.size());
            const auto objFn = bng::analysis::ParameterEstimation::makeBnglSseObjective(
                *pm.model, *pm.exec->state().network, paramNames, obsNames, timePoints, obsMat);

            std::string method = "nelder_mead";
            getOptionalString(*optsObj, "method", method);
            method = lowercaseCopy(method);

            if (method == "differential_evolution" || method == "de") {
                bng::analysis::DifferentialEvolutionOptions deOpts;
                double d = 0.0;
                if (getOptionalNumber(*optsObj, "population_size", d) && d >= 4.0) {
                    deOpts.populationSize = static_cast<std::size_t>(d);
                }
                if (getOptionalNumber(*optsObj, "max_generations", d) && d >= 1.0) {
                    deOpts.maxGenerations = static_cast<std::size_t>(d);
                }
                getOptionalNumber(*optsObj, "mutation_factor", deOpts.mutationFactor);
                getOptionalNumber(*optsObj, "crossover_prob", deOpts.crossoverProb);
                getOptionalNumber(*optsObj, "cost_tol", deOpts.costTol);
                if (getOptionalNumber(*optsObj, "seed", d) && d >= 0.0) {
                    deOpts.seed = static_cast<std::uint64_t>(d);
                }
                resultJson = bng::analysis::ParameterEstimation::differentialEvolution(
                                 objFn, lb, ub, deOpts)
                                 .toJSON();
            } else {
                auto x0 = getOptionalNumberArray(*optsObj, "initial_guess");
                if (x0.empty()) {
                    x0.reserve(paramNames.size());
                    for (std::size_t i = 0; i < paramNames.size(); ++i) {
                        x0.push_back(0.5 * (lb[i] + ub[i]));
                    }
                }
                bng::analysis::NelderMeadOptions nmOpts;
                double d = 0.0;
                if (getOptionalNumber(*optsObj, "max_evaluations", d) && d >= 1.0) {
                    nmOpts.maxEvaluations = static_cast<std::size_t>(d);
                }
                getOptionalNumber(*optsObj, "param_tol", nmOpts.paramTol);
                getOptionalNumber(*optsObj, "cost_tol", nmOpts.costTol);
                getOptionalNumber(*optsObj, "initial_step_fraction", nmOpts.initialStepFraction);
                resultJson = bng::analysis::ParameterEstimation::nelderMead(
                                 objFn, x0, lb, ub, nmOpts)
                                 .toJSON();
            }
        } else if (analysis == "profile_likelihood") {
            auto pm = requireBngl(true);
            if (!optsObj || !optsObj->isObject()) {
                throw std::runtime_error("MISSING_OPTION: profile_likelihood requires 'options'");
            }
            const auto paramNames = getOptionalStringArray(*optsObj, "parameter_names");
            const auto obsNames = getOptionalStringArray(*optsObj, "observable_names");
            const auto timePoints = getOptionalNumberArray(*optsObj, "time_points");
            const auto lb = getOptionalNumberArray(*optsObj, "lower_bounds");
            const auto ub = getOptionalNumberArray(*optsObj, "upper_bounds");
            if (paramNames.empty() || obsNames.empty() || timePoints.empty() ||
                lb.size() != paramNames.size() || ub.size() != paramNames.size()) {
                throw std::runtime_error(
                    "INVALID_OPTION: profile_likelihood requires matching parameter_names, lower_bounds, upper_bounds, observable_names, time_points");
            }
            auto mle = getOptionalNumberArray(*optsObj, "mle_params");
            if (mle.empty()) {
                for (std::size_t i = 0; i < paramNames.size(); ++i) {
                    mle.push_back(pm.model->getParameters().evaluate(paramNames[i]));
                }
            }
            const auto obsMat = parseObservedValuesMatrix(*optsObj, timePoints.size(), obsNames.size());
            const auto objFn = bng::analysis::ParameterEstimation::makeBnglSseObjective(
                *pm.model, *pm.exec->state().network, paramNames, obsNames, timePoints, obsMat);

            bng::analysis::ProfileLikelihoodOptions plOpts;
            double d = 0.0;
            if (getOptionalNumber(*optsObj, "num_grid_points", d) && d >= 2.0) {
                plOpts.numGridPoints = static_cast<std::size_t>(d);
            }
            getOptionalNumber(*optsObj, "confidence_level", plOpts.confidenceLevel);
            if (getOptionalNumber(*optsObj, "max_evaluations", d) && d >= 1.0) {
                plOpts.innerOptimizer.maxEvaluations = static_cast<std::size_t>(d);
            }
            resultJson = bng::analysis::ParameterEstimation::profileLikelihood(
                             objFn, mle, lb, ub, paramNames, plOpts)
                             .toJSON();
        } else if (analysis == "abc_smc") {
            auto pm = requireBngl(true);
            if (!optsObj || !optsObj->isObject()) {
                throw std::runtime_error("MISSING_OPTION: abc_smc requires 'options'");
            }
            const auto paramNames = getOptionalStringArray(*optsObj, "parameter_names");
            const auto obsNames = getOptionalStringArray(*optsObj, "observable_names");
            const auto timePoints = getOptionalNumberArray(*optsObj, "time_points");
            const auto lb = getOptionalNumberArray(*optsObj, "lower_bounds");
            const auto ub = getOptionalNumberArray(*optsObj, "upper_bounds");
            if (paramNames.empty() || obsNames.empty() || timePoints.empty() ||
                lb.size() != paramNames.size() || ub.size() != paramNames.size()) {
                throw std::runtime_error(
                    "INVALID_OPTION: abc_smc requires matching parameter_names, lower_bounds, upper_bounds, observable_names, time_points");
            }
            const auto obsMat = parseObservedValuesMatrix(*optsObj, timePoints.size(), obsNames.size());
            const auto sseFn = bng::analysis::ParameterEstimation::makeBnglSseObjective(
                *pm.model, *pm.exec->state().network, paramNames, obsNames, timePoints, obsMat);

            std::string distMode = "rmse";
            getOptionalString(*optsObj, "distance", distMode);
            distMode = lowercaseCopy(distMode);
            const double denom = static_cast<double>(std::max<std::size_t>(1, timePoints.size() * obsNames.size()));
            const bng::analysis::ObjectiveFn distFn = (distMode == "sse")
                ? sseFn
                : bng::analysis::ObjectiveFn([sseFn, denom](const std::vector<double>& p) {
                      return std::sqrt(sseFn(p) / denom);
                  });

            bng::analysis::AbcSmcOptions abcOpts;
            double d = 0.0;
            if (getOptionalNumber(*optsObj, "num_particles", d) && d >= 10.0) {
                abcOpts.numParticles = static_cast<std::size_t>(d);
            }
            if (getOptionalNumber(*optsObj, "max_populations", d) && d >= 1.0) {
                abcOpts.maxPopulations = static_cast<std::size_t>(d);
            }
            if (getOptionalNumber(*optsObj, "max_evaluations_per_pop", d) && d >= 10.0) {
                abcOpts.maxEvaluationsPerPop = static_cast<std::size_t>(d);
            }
            getOptionalNumber(*optsObj, "target_epsilon", abcOpts.targetEpsilon);
            getOptionalNumber(*optsObj, "quantile_decay", abcOpts.quantileDecay);
            if (getOptionalNumber(*optsObj, "seed", d) && d >= 0.0) {
                abcOpts.seed = static_cast<std::uint64_t>(d);
            }
            resultJson = bng::analysis::ParameterEstimation::abcSmc(
                             distFn, lb, ub, abcOpts)
                             .toJSON();
        } else if (analysis == "sobol_bngl") {
            auto pm = requireBngl(true);
            if (!optsObj || !optsObj->isObject()) {
                throw std::runtime_error("MISSING_INPUT: sobol_bngl requires options");
            }
            const auto paramNames = getOptionalStringArray(*optsObj, "parameter_names");
            const auto lb = getOptionalNumberArray(*optsObj, "lower_bounds");
            const auto ub = getOptionalNumberArray(*optsObj, "upper_bounds");
            std::string obsName;
            getOptionalString(*optsObj, "observable_name", obsName);
            double evalTime = 1.0;
            getOptionalNumber(*optsObj, "eval_time", evalTime);
            bng::analysis::SobolOptions sOpts;
            double d = 0.0;
            if (getOptionalNumber(*optsObj, "base_samples", d) && d >= 4.0) {
                sOpts.baseSamples = static_cast<std::size_t>(d);
            }
            if (getOptionalNumber(*optsObj, "seed", d) && d >= 0.0) {
                sOpts.seed = static_cast<std::uint64_t>(d);
            }
            resultJson = bng::analysis::ParameterEstimation::sobolAnalyzeBngl(
                             *pm.model, *pm.exec->state().network, paramNames, lb, ub, obsName, evalTime, sOpts)
                             .toJSON();
        } else if (analysis == "sobol") {
            auto pm = requireBngl(true);
            if (!optsObj || !optsObj->isObject()) {
                throw std::runtime_error("MISSING_OPTION: sobol requires 'options'");
            }
            const auto paramNames = getOptionalStringArray(*optsObj, "parameter_names");
            const auto lb = getOptionalNumberArray(*optsObj, "lower_bounds");
            const auto ub = getOptionalNumberArray(*optsObj, "upper_bounds");
            if (paramNames.empty() || lb.size() != paramNames.size() || ub.size() != paramNames.size()) {
                throw std::runtime_error(
                    "INVALID_OPTION: sobol requires matching parameter_names, lower_bounds, upper_bounds");
            }
            std::string obsName;
            getOptionalString(*optsObj, "observable", obsName);
            const auto& observables = pm.model->getObservables();
            if (observables.empty()) {
                throw std::runtime_error("Model has no observables for Sobol analysis");
            }
            std::size_t obsCol = 0;
            if (!obsName.empty()) {
                bool found = false;
                for (std::size_t i = 0; i < observables.size(); ++i) {
                    if (observables[i].getName() == obsName) {
                        obsCol = i;
                        found = true;
                        break;
                    }
                }
                if (!found) {
                    throw std::runtime_error("Unknown observable for Sobol: '" + obsName + "'");
                }
            }
            std::string metric = "final";
            getOptionalString(*optsObj, "metric", metric);
            metric = lowercaseCopy(metric);
            const auto odeOpts = parseOdeOptions(optsObj);

            bng::analysis::SobolOptions sobOpts;
            sobOpts.baseSamples = 64;
            double d = 0.0;
            if (getOptionalNumber(*optsObj, "base_samples", d) && d >= 4.0) {
                sobOpts.baseSamples = static_cast<std::size_t>(d);
            }
            if (getOptionalNumber(*optsObj, "num_bootstrap", d) && d >= 10.0) {
                sobOpts.numBootstrap = static_cast<std::size_t>(d);
            }
            getOptionalNumber(*optsObj, "confidence_level", sobOpts.confidenceLevel);
            if (getOptionalNumber(*optsObj, "seed", d) && d >= 0.0) {
                sobOpts.seed = static_cast<std::uint64_t>(d);
            }

            auto& modelRef = *pm.model;
            const auto& netRef = *pm.exec->state().network;
            std::vector<bng::ast::Parameter> origParams;
            origParams.reserve(paramNames.size());
            for (const auto& name : paramNames) {
                origParams.push_back(modelRef.getParameters().get(name));
            }

            const auto scalarFn = [&](const std::vector<double>& theta) -> double {
                for (std::size_t i = 0; i < paramNames.size(); ++i) {
                    modelRef.getParameters().add(
                        bng::ast::Parameter(paramNames[i], bng::ast::Expression::number(theta[i])));
                }
                modelRef.getParameters().evaluateAll();
                modelRef.refreshParameterDependentCompartments();

                bng::engine::GeneratedNetwork netCopy = netRef;
                netCopy.resetSimulationSession();
                const auto& seeds = modelRef.getSeedSpecies();
                for (std::size_t k = 0; k < seeds.size() && k < netCopy.seedSpeciesIndices.size(); ++k) {
                    const double amt = seeds[k].getAmount().evaluate([&](const std::string& nm) {
                        return modelRef.getParameters().evaluate(nm);
                    }, 0.0);
                    netCopy.species.get(netCopy.seedSpeciesIndices[k]).setAmount(amt);
                }
                bng::engine::OdeIntegrator integ(modelRef, netCopy);
                const auto odeRes = integ.integrate(odeOpts);
                if (odeRes.observables.empty()) return 0.0;
                if (metric == "max") {
                    double mval = -std::numeric_limits<double>::infinity();
                    for (const auto& row : odeRes.observables) {
                        if (obsCol < row.size()) mval = std::max(mval, row[obsCol]);
                    }
                    return std::isfinite(mval) ? mval : 0.0;
                }
                if (metric == "auc") {
                    double auc = 0.0;
                    for (std::size_t i = 1; i < odeRes.timePoints.size() && i < odeRes.observables.size(); ++i) {
                        const double dt = odeRes.timePoints[i] - odeRes.timePoints[i - 1];
                        const double y0 = obsCol < odeRes.observables[i - 1].size() ? odeRes.observables[i - 1][obsCol] : 0.0;
                        const double y1 = obsCol < odeRes.observables[i].size() ? odeRes.observables[i][obsCol] : 0.0;
                        auc += 0.5 * (y0 + y1) * dt;
                    }
                    return auc;
                }
                const auto& last = odeRes.observables.back();
                return obsCol < last.size() ? last[obsCol] : 0.0;
            };

            const auto sobRes = bng::analysis::ParameterEstimation::sobolAnalyze(
                scalarFn, lb, ub, paramNames, sobOpts);
            for (const auto& p : origParams) {
                modelRef.getParameters().add(p);
            }
            modelRef.getParameters().evaluateAll();
            modelRef.refreshParameterDependentCompartments();
            resultJson = sobRes.toJSON();
        } else if (analysis == "temporal_it") {
            bng::analysis::TemporalInfoOptions tiOpts;
            if (optsObj && optsObj->isObject()) {
                double d = 0.0;
                if (getOptionalNumber(*optsObj, "num_time_bins", d) && d >= 2.0) {
                    tiOpts.numTimeBins = static_cast<std::size_t>(d);
                }
                if (getOptionalNumber(*optsObj, "state_quantization_levels", d) && d >= 2.0) {
                    tiOpts.stateQuantizationLevels = static_cast<std::size_t>(d);
                }
                if (getOptionalNumber(*optsObj, "lag_steps", d) && d >= 1.0) {
                    tiOpts.lagSteps = static_cast<std::size_t>(d);
                }
            }

            if (optsObj && optsObj->isObject() && getField(*optsObj, "events")) {
                const JsonValue* evArr = getField(*optsObj, "events");
                std::vector<bng::analysis::FiringEvent> events;
                if (evArr && evArr->isArray()) {
                    for (const auto& item : evArr->arrVal) {
                        if (!item.isObject()) continue;
                        double t = 0.0;
                        double ruleIdx = 0.0;
                        if (getOptionalNumber(item, "time", t)) {
                            getOptionalNumber(item, "rule_index", ruleIdx);
                            events.push_back({t, static_cast<std::size_t>(std::max(0.0, ruleIdx))});
                        }
                    }
                }
                const auto chNames = getOptionalStringArray(*optsObj, "channel_names");
                double tStart = 0.0;
                double tEnd = 100.0;
                getOptionalNumber(*optsObj, "t_start", tStart);
                getOptionalNumber(*optsObj, "t_end", tEnd);
                resultJson = bng::analysis::ParameterEstimation::analyzeFiringLog(
                                 events, chNames, tStart, tEnd, tiOpts)
                                 .toJSON();
            } else if (optsObj && optsObj->isObject() && getField(*optsObj, "series")) {
                const JsonValue* ser = getField(*optsObj, "series");
                if (!ser || !ser->isArray() || ser->arrVal.empty() || !ser->arrVal[0].isArray()) {
                    throw std::runtime_error("INVALID_OPTION: options.series must be a non-empty 2D number array");
                }
                const std::size_t nRows = ser->arrVal.size();
                const std::size_t nCols = ser->arrVal[0].arrVal.size();
                bng::analysis::DenseMatrix mat(nRows, nCols, 0.0);
                for (std::size_t r = 0; r < nRows; ++r) {
                    const auto& row = ser->arrVal[r];
                    if (!row.isArray() || row.arrVal.size() != nCols) {
                        throw std::runtime_error("INVALID_OPTION: options.series rows must have uniform length");
                    }
                    for (std::size_t c = 0; c < nCols; ++c) {
                        if (!row.arrVal[c].isNumber() || !std::isfinite(row.arrVal[c].numVal)) {
                            throw std::runtime_error("INVALID_OPTION: options.series entries must be finite numbers");
                        }
                        mat(r, c) = row.arrVal[c].numVal;
                    }
                }
                const auto chNames = getOptionalStringArray(*optsObj, "channel_names");
                resultJson = bng::analysis::ParameterEstimation::analyzeTimeSeriesMatrix(
                                 mat, chNames, tiOpts)
                                 .toJSON();
            } else if (hasBngl) {
                auto pm = requireBngl(true);
                const auto odeOpts = parseOdeOptions(optsObj);
                bng::engine::OdeIntegrator integ(*pm.model, *pm.exec->state().network);
                const auto odeRes = integ.integrate(odeOpts);
                const std::size_t nRows = odeRes.observables.size();
                const std::size_t nCols = nRows > 0 ? odeRes.observables[0].size() : 0;
                bng::analysis::DenseMatrix mat(nRows, nCols, 0.0);
                for (std::size_t r = 0; r < nRows; ++r) {
                    for (std::size_t c = 0; c < nCols && c < odeRes.observables[r].size(); ++c) {
                        mat(r, c) = odeRes.observables[r][c];
                    }
                }
                std::vector<std::string> chNames;
                for (const auto& obs : pm.model->getObservables()) {
                    chNames.push_back(obs.getName());
                }
                resultJson = bng::analysis::ParameterEstimation::analyzeTimeSeriesMatrix(
                                 mat, chNames, tiOpts)
                                 .toJSON();
            } else {
                throw std::runtime_error(
                    "MISSING_INPUT: temporal_it requires 'options.events', 'options.series', or 'bngl_source'");
            }
        } else if (analysis == "residuals") {
            if (!optsObj || !optsObj->isObject()) {
                throw std::runtime_error("MISSING_OPTION: residuals requires 'options'");
            }
            const auto simTimes = getOptionalNumberArray(*optsObj, "sim_times");
            const JsonValue* simObsVal = getField(*optsObj, "sim_observables");
            const JsonValue* expVal = getField(*optsObj, "experimental_data");
            if (simTimes.empty() || !simObsVal || !simObsVal->isObject() || !expVal || !expVal->isArray()) {
                throw std::runtime_error(
                    "INVALID_OPTION: residuals requires options.sim_times, options.sim_observables, and options.experimental_data");
            }
            std::map<std::string, std::vector<double>> simObservables;
            for (const auto& [obsName, arrVal] : simObsVal->objVal) {
                if (!arrVal.isArray()) {
                    throw std::runtime_error(
                        "INVALID_OPTION: sim_observables['" + obsName + "'] must be a number array");
                }
                std::vector<double> series;
                series.reserve(arrVal.arrVal.size());
                for (const auto& num : arrVal.arrVal) {
                    if (!num.isNumber() || !std::isfinite(num.numVal)) {
                        throw std::runtime_error(
                            "INVALID_OPTION: sim_observables entries must be finite numbers");
                    }
                    series.push_back(num.numVal);
                }
                simObservables.emplace(obsName, std::move(series));
            }
            std::vector<bng::analysis::ExperimentalTimePoint> expPoints;
            expPoints.reserve(expVal->arrVal.size());
            for (const auto& ptVal : expVal->arrVal) {
                if (!ptVal.isObject()) {
                    throw std::runtime_error("INVALID_OPTION: experimental_data entries must be objects");
                }
                bng::analysis::ExperimentalTimePoint pt;
                if (!getOptionalNumber(ptVal, "time", pt.time)) {
                    throw std::runtime_error("INVALID_OPTION: experimental_data entry missing numeric 'time'");
                }
                const JsonValue* ptObs = getField(ptVal, "observables");
                if (!ptObs || !ptObs->isObject()) {
                    throw std::runtime_error(
                        "INVALID_OPTION: experimental_data entry missing object 'observables'");
                }
                for (const auto& [k, v] : ptObs->objVal) {
                    if (!v.isNumber() || !std::isfinite(v.numVal)) {
                        throw std::runtime_error(
                            "INVALID_OPTION: experimental_data observable values must be finite numbers");
                    }
                    pt.observables[k] = v.numVal;
                }
                expPoints.push_back(std::move(pt));
            }
            resultJson = bng::analysis::ResidualAnalyzer::analyze(
                             simTimes, simObservables, expPoints)
                             .toJSON();
        } else if (analysis == "posterior_predictive") {
            auto pm = requireBngl(true);
            if (!optsObj || !optsObj->isObject()) {
                throw std::runtime_error("MISSING_OPTION: posterior_predictive requires 'options'");
            }
            const auto paramNames = getOptionalStringArray(*optsObj, "parameter_names");
            const JsonValue* partVal = getField(*optsObj, "particles");
            if (paramNames.empty() || !partVal || !partVal->isArray() || partVal->arrVal.empty()) {
                throw std::runtime_error(
                    "INVALID_OPTION: posterior_predictive requires non-empty parameter_names and particles");
            }
            std::vector<std::vector<double>> particles;
            particles.reserve(partVal->arrVal.size());
            for (const auto& row : partVal->arrVal) {
                if (!row.isArray() || row.arrVal.size() != paramNames.size()) {
                    throw std::runtime_error(
                        "INVALID_OPTION: each particle row must match parameter_names length");
                }
                std::vector<double> vec;
                vec.reserve(paramNames.size());
                for (const auto& num : row.arrVal) {
                    if (!num.isNumber() || !std::isfinite(num.numVal)) {
                        throw std::runtime_error(
                            "INVALID_OPTION: particle entries must be finite numbers");
                    }
                    vec.push_back(num.numVal);
                }
                particles.push_back(std::move(vec));
            }
            const auto weights = getOptionalNumberArray(*optsObj, "weights");
            bng::analysis::PosteriorPredictiveOptions ppcOpts;
            double d = 0.0;
            if (getOptionalNumber(*optsObj, "n_samples", d) && d >= 1.0) {
                ppcOpts.nSamples = static_cast<std::size_t>(d);
            }
            if (getOptionalNumber(*optsObj, "t_end", d) && d > 0.0) {
                ppcOpts.tEnd = d;
            }
            if (getOptionalNumber(*optsObj, "n_steps", d) && d >= 1.0) {
                ppcOpts.nSteps = static_cast<std::size_t>(d);
            }
            const auto levels = getOptionalNumberArray(*optsObj, "credible_levels");
            if (!levels.empty()) {
                ppcOpts.credibleLevels = levels;
            }
            getOptionalString(*optsObj, "method", ppcOpts.method);
            if (getOptionalNumber(*optsObj, "ssa_replicates", d) && d >= 1.0) {
                ppcOpts.ssaReplicates = static_cast<std::size_t>(d);
            }
            ppcOpts.observables = getOptionalStringArray(*optsObj, "observables");
            if (getOptionalNumber(*optsObj, "seed", d) && d >= 0.0) {
                ppcOpts.seed = static_cast<std::uint64_t>(d);
            }
            getOptionalBool(*optsObj, "keep_trajectories", ppcOpts.keepTrajectories);
            resultJson = bng::analysis::ParameterEstimation::posteriorPredictive(
                             *pm.model, *pm.exec->state().network, paramNames, particles, weights, ppcOpts)
                             .toJSON();
        } else if (analysis == "mass_balance") {
            bool checkExpanded = false;
            if (optsObj && optsObj->isObject()) {
                getOptionalBool(*optsObj, "check_expanded_reactions", checkExpanded);
            }
            auto pm = requireBngl(checkExpanded);
            const auto* net = (checkExpanded && pm.exec && pm.exec->state().network.has_value())
                ? &(*pm.exec->state().network)
                : nullptr;
            const auto issues = bng::compile::StaticValidator::checkMassBalance(
                *pm.model,
                net ? &net->species : nullptr,
                net ? &net->reactions : nullptr);
            std::ostringstream mbOss;
            mbOss << "{\"balanced\":" << (issues.empty() ? "true" : "false")
                  << ",\"issue_count\":" << issues.size()
                  << ",\"issues\":[";
            for (std::size_t i = 0; i < issues.size(); ++i) {
                if (i > 0) mbOss << ",";
                mbOss << "{\"ruleName\":" << jsonString(issues[i].ruleName)
                      << ",\"issue\":" << jsonString(issues[i].issue)
                      << ",\"severity\":" << jsonString(issues[i].severity)
                      << ",\"source\":" << jsonString(issues[i].source)
                      << ",\"deltas\":{";
                bool firstDelta = true;
                for (const auto& [mol, delta] : issues[i].deltas) {
                    if (!firstDelta) mbOss << ",";
                    firstDelta = false;
                    mbOss << jsonString(mol) << ":" << delta;
                }
                mbOss << "}}";
            }
            mbOss << "]}";
            resultJson = mbOss.str();
        } else {
            return makeJsonResponse(buildErrorJson(
                "analyze", "unsupported", "capability", "UNSUPPORTED_ANALYSIS",
                "Unsupported analysis kind in bng3_interchange: '" + analysis + "'", prov));
        }

        auto resp = std::make_unique<ResponseObject>();
        resp->buffers.emplace_back();
        resp->buffers.emplace_back(resultJson.begin(), resultJson.end());

        std::ostringstream oss;
        oss << "{"
            << "\"ok\":true,"
            << "\"status\":\"complete\","
            << "\"op\":\"analyze\","
            << "\"abi_version\":" << BNG_HOST_ABI_VERSION << ","
            << "\"analysis\":" << jsonString(analysis) << ","
            << "\"result\":" << resultJson << ","
            << "\"buffers\":[{"
            << "\"index\":1,\"name\":\"result\",\"role\":\"json\",\"dtype\":\"utf8\","
            << "\"layout\":\"contiguous\",\"rows\":1,\"cols\":1,\"headers\":["
            << jsonString(analysis) << "]}],"
            << "\"warnings\":[],"
            << "\"diagnostics\":[],"
            << "\"provenance\":";
        appendProvenanceJson(oss, prov);
        oss << "}";

        const std::string metaJson = oss.str();
        resp->buffers[0].assign(metaJson.begin(), metaJson.end());
        return resp;
    } catch (const std::exception& ex) {
        const std::string msg = ex.what();
        if (msg.find("HOST_FS_UNSUPPORTED") != std::string::npos) {
            return makeJsonResponse(buildErrorJson(
                "analyze", "unsupported", "capability", "HOST_FS_UNSUPPORTED", msg, prov));
        }
        return makeJsonResponse(buildErrorJson(
            "analyze", "failed", "analysis", "ANALYSIS_ERROR", msg, prov));
    }
}

}  // namespace

// ---------------------------------------------------------------------------
// ABI v1 C Exports
// ---------------------------------------------------------------------------

extern "C" {

BNG_HOST_EXPORT uint32_t bng_host_abi(void) {
    return BNG_HOST_ABI_VERSION;
}

BNG_HOST_EXPORT uint32_t bng_host_open(void) {
    auto ctx = std::make_unique<HostContext>();
    auto& reg = registry();
    uint32_t id = 0;
    do {
        id = reg.nextCtx++;
        if (id == 0) id = reg.nextCtx++;
    } while (reg.contexts.find(id) != reg.contexts.end());
    reg.contexts.emplace(id, std::move(ctx));
    return id;
}

BNG_HOST_EXPORT int32_t bng_host_call(uint32_t ctx,
                                      const uint8_t* req_json_utf8,
                                      uint32_t req_bytes,
                                      uint32_t* out_resp_handle) {
    if (!out_resp_handle) return BNG_HOST_ERR_INVALID_ARG;
    *out_resp_handle = 0;

    HostContext* context = findContext(ctx);
    if (!context) return BNG_HOST_ERR_INVALID_CTX;
    if (req_bytes > 0 && !req_json_utf8) return BNG_HOST_ERR_INVALID_ARG;

    Provenance baseProv;
    try {
        std::string_view reqView(
            reinterpret_cast<const char*>(req_json_utf8), req_bytes);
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
        if (!getOptionalString(parsed, "op", op) || op.empty()) {
            auto resp = makeJsonResponse(buildErrorJson(
                "", "failed", "transport", "MISSING_OP",
                "Request JSON must include non-empty string 'op'", baseProv));
            *out_resp_handle = storeResponse(*context, std::move(resp));
            return BNG_HOST_OK;
        }

        std::unique_ptr<ResponseObject> resp;
        if (op == "hello") {
            resp = handleHello();
        } else if (op == "sbml_to_bngl") {
            resp = handleSbmlToBngl(parsed);
        } else if (op == "bngl_to_export") {
            resp = handleBnglToExport(parsed);
        } else if (op == "analyze") {
            resp = handleAnalyze(parsed);
        } else {
            resp = makeJsonResponse(buildErrorJson(
                op, "unsupported", "capability", "UNSUPPORTED_OP",
                "Unsupported op in bng3_interchange: '" + op + "'", baseProv));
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
    if (context->responses.erase(handle) > 0) return BNG_HOST_OK;
    return BNG_HOST_ERR_INVALID_HANDLE;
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
