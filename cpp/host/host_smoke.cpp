#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <exception>
#include <iomanip>
#include <limits>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

#include "compile/Document.hpp"
#include "engine/NetworkGenerator.hpp"
#include "engine/OdeIntegrator.hpp"
#include "parser/BNGAstVisitor.hpp"

#ifdef __EMSCRIPTEN__
#include <emscripten/emscripten.h>
#define BNG_HOST_EXPORT EMSCRIPTEN_KEEPALIVE
#else
#define BNG_HOST_EXPORT
#endif

extern "C" {

// Narrow versioned C ABI (B0 pre-1.0 smoke: major=0, minor=1).
static constexpr uint32_t kBngHostAbiVersion = 0x00000001u;

static constexpr int32_t kBngHostOk = 0;
static constexpr int32_t kBngHostErrInvalidCtx = -1;
static constexpr int32_t kBngHostErrInvalidHandle = -2;
static constexpr int32_t kBngHostErrInvalidArg = -3;
static constexpr int32_t kBngHostErrInvalidBuffer = -4;
static constexpr int32_t kBngHostErrOutOfRange = -5;
static constexpr int32_t kBngHostErrInternal = -6;

BNG_HOST_EXPORT uint32_t bng_host_abi(void);
BNG_HOST_EXPORT uint32_t bng_host_open(void);
BNG_HOST_EXPORT int32_t bng_host_call(uint32_t ctx, const uint8_t* req,
                                      uint32_t len, uint32_t* response);
BNG_HOST_EXPORT int32_t bng_host_buffer_size(uint32_t ctx, uint32_t response,
                                             uint32_t buffer,
                                             uint32_t* out_size);
BNG_HOST_EXPORT int32_t bng_host_copy(uint32_t ctx, uint32_t response,
                                      uint32_t buffer, uint32_t offset,
                                      uint8_t* dst, uint32_t n);
BNG_HOST_EXPORT int32_t bng_host_release(uint32_t ctx, uint32_t handle);
BNG_HOST_EXPORT void bng_host_close(uint32_t ctx);
BNG_HOST_EXPORT void* bng_host_alloc(uint32_t n);
BNG_HOST_EXPORT void bng_host_free(void* p);

}  // extern "C"

namespace {

// ---------------------------------------------------------------------------
// Minimal self-contained JSON helpers for B0 smoke (no external JSON dep yet)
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
        // Never stringify NaN/Inf as 0 or valid JSON number.
        return "null";
    }
    std::ostringstream oss;
    oss << std::setprecision(17) << v;
    return oss.str();
}

// Very small flat JSON object parser sufficient for B0 smoke requests.
// Supports string, number, bool, and null values at top-level keys.
struct JsonValue {
    enum class Kind { Null, Bool, Number, String };
    Kind kind = Kind::Null;
    bool boolVal = false;
    double numVal = 0.0;
    std::string strVal;
};

struct FlatJsonObject {
    std::unordered_map<std::string, JsonValue> fields;
};

class MiniJsonParser {
public:
    explicit MiniJsonParser(std::string_view s) : s_(s) {}

    bool parseObject(FlatJsonObject& out, std::string& err) {
        skipWs();
        if (!consume('{')) {
            err = "Expected '{' at start of JSON request";
            return false;
        }
        skipWs();
        if (peek() == '}') {
            ++pos_;
            skipWs();
            if (pos_ != s_.size()) {
                err = "Trailing bytes after JSON object";
                return false;
            }
            return true;
        }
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
            if (!parseValue(val, err)) return false;
            out.fields[std::move(key)] = std::move(val);
            skipWs();
            if (consume(',')) {
                continue;
            }
            if (consume('}')) {
                break;
            }
            err = "Expected ',' or '}' in JSON object";
            return false;
        }
        skipWs();
        if (pos_ != s_.size()) {
            err = "Trailing bytes after JSON object";
            return false;
        }
        return true;
    }

private:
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

    bool parseValue(JsonValue& out, std::string& err) {
        char c = peek();
        if (c == '"') {
            out.kind = JsonValue::Kind::String;
            return parseString(out.strVal, err);
        }
        if (s_.substr(pos_, 4) == "true") {
            pos_ += 4;
            out.kind = JsonValue::Kind::Bool;
            out.boolVal = true;
            return true;
        }
        if (s_.substr(pos_, 5) == "false") {
            pos_ += 5;
            out.kind = JsonValue::Kind::Bool;
            out.boolVal = false;
            return true;
        }
        if (s_.substr(pos_, 4) == "null") {
            pos_ += 4;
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
// Handle / Context bookkeeping with generation tracking
// ---------------------------------------------------------------------------

struct ResponseObject {
    // Buffer 0: UTF-8 JSON metadata
    // Buffer 1: timePoints (f64[sampleCount])
    // Buffer 2: concentrations column-major (f64[speciesCount * sampleCount])
    // Buffer 3: observables column-major (f64[observableCount * sampleCount])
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

std::string buildErrorJson(const std::string& status,
                           const std::string& stage,
                           const std::string& errorCode,
                           const std::string& message) {
    std::ostringstream oss;
    oss << "{"
        << "\"status\":" << jsonString(status) << ","
        << "\"stage\":" << jsonString(stage) << ","
        << "\"errorCode\":" << jsonString(errorCode) << ","
        << "\"message\":" << jsonString(message) << ","
        << "\"profile\":\"hosted-finite-b0\""
        << "}";
    return oss.str();
}

std::vector<uint8_t> packDoublesLE(const std::vector<double>& values) {
    // Checked size arithmetic before allocation.
    if (values.size() > (std::numeric_limits<std::size_t>::max() / sizeof(double))) {
        throw std::overflow_error("Buffer size overflow");
    }
    std::vector<uint8_t> bytes(values.size() * sizeof(double));
    if (!values.empty()) {
        std::memcpy(bytes.data(), values.data(), bytes.size());
    }
    return bytes;
}

bool allFinite(const std::vector<double>& v) {
    for (double x : v) {
        if (!std::isfinite(x)) return false;
    }
    return true;
}

bool getOptionalString(const FlatJsonObject& obj, const std::string& key, std::string& out) {
    auto it = obj.fields.find(key);
    if (it == obj.fields.end()) return false;
    if (it->second.kind != JsonValue::Kind::String) return false;
    out = it->second.strVal;
    return true;
}

bool getOptionalNumber(const FlatJsonObject& obj, const std::string& key, double& out) {
    auto it = obj.fields.find(key);
    if (it == obj.fields.end()) return false;
    if (it->second.kind != JsonValue::Kind::Number) return false;
    out = it->second.numVal;
    return true;
}

bool getOptionalBool(const FlatJsonObject& obj, const std::string& key, bool& out) {
    auto it = obj.fields.find(key);
    if (it == obj.fields.end()) return false;
    if (it->second.kind != JsonValue::Kind::Bool) return false;
    out = it->second.boolVal;
    return true;
}

std::unique_ptr<ResponseObject> handleHello() {
    std::ostringstream oss;
    oss << "{"
        << "\"status\":\"complete\","
        << "\"op\":\"hello\","
        << "\"abi\":" << kBngHostAbiVersion << ","
        << "\"bng3Version\":" << jsonString(BNG3_VERSION_STRING) << ","
        << "\"profile\":\"hosted-finite-b0\","
#ifdef __EMSCRIPTEN__
        << "\"target\":\"wasm32-emscripten\","
#else
        << "\"target\":\"native\","
#endif
        << "\"supportedMethods\":[\"cvode\"],"
        << "\"excludedCapabilities\":[\"nfsim\",\"nfnext\",\"ida_dae\",\"batch_ssa\",\"gpu\",\"host_filesystem_io\",\"pthreads\"]"
        << "}";
    return makeJsonResponse(oss.str());
}

std::unique_ptr<ResponseObject> handleSmokeRun(const FlatJsonObject& req) {
    std::string source;
    if (!getOptionalString(req, "source", source) || source.empty()) {
        return makeJsonResponse(buildErrorJson(
            "failed", "transport", "MISSING_SOURCE",
            "Request field 'source' must be a non-empty BNGL string"));
    }

    std::string sourceName = "inline.bngl";
    getOptionalString(req, "sourceName", sourceName);

    std::string method = "cvode";
    getOptionalString(req, "method", method);
    if (method != "cvode") {
        return makeJsonResponse(buildErrorJson(
            "unsupported", "capability", "UNSUPPORTED_METHOD",
            "Hosted B0 smoke profile only supports method='cvode'; requested '" + method + "'"));
    }

    bool saveProgress = false;
    bool printNet = false;
    std::string netfile;
    getOptionalBool(req, "saveProgress", saveProgress);
    getOptionalBool(req, "printNet", printNet);
    getOptionalString(req, "netfile", netfile);
    if (saveProgress || printNet || !netfile.empty()) {
        return makeJsonResponse(buildErrorJson(
            "unsupported", "capability", "UNSUPPORTED_HOST_IO",
            "Host filesystem I/O options (saveProgress, printNet, netfile) are unsupported in hosted profile"));
    }

    double batchSizeNum = 0.0;
    if (getOptionalNumber(req, "batchSize", batchSizeNum) && batchSizeNum > 0.0) {
        return makeJsonResponse(buildErrorJson(
            "unsupported", "capability", "UNSUPPORTED_BATCH",
            "Batched SSA is unsupported in single-threaded hosted profile"));
    }

    double tStart = 0.0;
    double tEnd = 1.0;
    double nStepsNum = 10.0;
    double rtol = 1e-9;
    double atol = 1e-12;
    double maxIterNum = 32.0;

    getOptionalNumber(req, "tStart", tStart);
    getOptionalNumber(req, "tEnd", tEnd);
    getOptionalNumber(req, "nSteps", nStepsNum);
    getOptionalNumber(req, "rtol", rtol);
    getOptionalNumber(req, "atol", atol);
    getOptionalNumber(req, "maxIter", maxIterNum);

    if (!std::isfinite(tStart) || !std::isfinite(tEnd) || tEnd < tStart ||
        !std::isfinite(rtol) || rtol <= 0.0 ||
        !std::isfinite(atol) || atol <= 0.0 ||
        !std::isfinite(nStepsNum) || nStepsNum < 1.0 || nStepsNum > 1000000.0 ||
        !std::isfinite(maxIterNum) || maxIterNum < 1.0 || maxIterNum > 10000.0) {
        return makeJsonResponse(buildErrorJson(
            "failed", "capability", "INVALID_NUMERIC_OPTION",
            "Simulation numeric options must be finite and within valid bounds"));
    }

    // 1. Parse BNGL source via canonical single parse pipeline.
    std::unique_ptr<bng::ast::Model> model;
    try {
        model = bng::parser::parseModelSource(source, sourceName);
    } catch (const std::exception& ex) {
        return makeJsonResponse(buildErrorJson(
            "failed", "parse", "PARSE_ERROR", ex.what()));
    }
    if (!model) {
        return makeJsonResponse(buildErrorJson(
            "failed", "parse", "PARSE_ERROR", "parseModelSource returned null model"));
    }

    // 2. Compile Document.
    std::unique_ptr<bng::compile::Document> doc;
    try {
        doc = std::make_unique<bng::compile::Document>(*model);
    } catch (const std::exception& ex) {
        return makeJsonResponse(buildErrorJson(
            "failed", "compile", "COMPILE_ERROR", ex.what()));
    }
    if (!doc->valid()) {
        std::ostringstream msg;
        msg << "Compiled document has errors:";
        for (const auto& d : doc->diagnostics()) {
            msg << " [" << static_cast<int>(d.code) << "] " << d.message << ";";
        }
        return makeJsonResponse(buildErrorJson(
            "failed", "compile", "COMPILE_INVALID", msg.str()));
    }

    // 3. Closed native network generation.
    bng::engine::GeneratedNetwork network;
    try {
        bng::engine::NetworkGenerator generator(*doc);
        network = generator.generateNative(static_cast<std::size_t>(maxIterNum));
    } catch (const std::exception& ex) {
        return makeJsonResponse(buildErrorJson(
            "failed", "expansion", "EXPANSION_ERROR", ex.what()));
    }

    if (!network.generationConverged) {
        return makeJsonResponse(buildErrorJson(
            "limit", "expansion", "EXPANSION_NOT_CONVERGED",
            "Network generation reached maxIter without closing"));
    }

    // 4. Finite CVODE integration.
    bng::engine::OdeOptions opts;
    opts.method = "cvode";
    opts.tStart = tStart;
    opts.tEnd = tEnd;
    opts.nSteps = static_cast<std::size_t>(nStepsNum);
    opts.rtol = rtol;
    opts.atol = atol;
    opts.printCDAT = false;
    opts.printFunctions = false;

    bng::engine::OdeResult result;
    try {
        bng::engine::OdeIntegrator integrator(*model, network);
        result = integrator.integrate(opts);
    } catch (const std::exception& ex) {
        return makeJsonResponse(buildErrorJson(
            "failed", "simulation", "SIMULATION_ERROR", ex.what()));
    }

    const std::size_t sampleCount = result.timePoints.size();
    const std::size_t speciesCount = network.species.size();
    const std::size_t reactionCount = network.reactions.size();
    const std::size_t observableCount = model->getObservables().size();

    if (sampleCount == 0 || !allFinite(result.timePoints)) {
        return makeJsonResponse(buildErrorJson(
            "failed", "simulation", "NONFINITE_RESULT",
            "Simulation produced empty or non-finite time points"));
    }

    // Validate dimensions and finiteness; pack column-major f64 buffers.
    std::vector<double> speciesCols(speciesCount * sampleCount, 0.0);
    std::vector<double> obsCols(observableCount * sampleCount, 0.0);
    for (std::size_t t = 0; t < sampleCount; ++t) {
        if (t >= result.concentrations.size() ||
            result.concentrations[t].size() != speciesCount) {
            return makeJsonResponse(buildErrorJson(
                "failed", "transport", "SHAPE_MISMATCH",
                "Species concentration row shape mismatch"));
        }
        for (std::size_t s = 0; s < speciesCount; ++s) {
            double v = result.concentrations[t][s];
            if (!std::isfinite(v)) {
                return makeJsonResponse(buildErrorJson(
                    "failed", "simulation", "NONFINITE_RESULT",
                    "Simulation produced non-finite species concentration"));
            }
            speciesCols[s * sampleCount + t] = v;
        }
        if (observableCount > 0) {
            if (t >= result.observables.size() ||
                result.observables[t].size() != observableCount) {
                return makeJsonResponse(buildErrorJson(
                    "failed", "transport", "SHAPE_MISMATCH",
                    "Observable row shape mismatch"));
            }
            for (std::size_t o = 0; o < observableCount; ++o) {
                double v = result.observables[t][o];
                if (!std::isfinite(v)) {
                    return makeJsonResponse(buildErrorJson(
                        "failed", "simulation", "NONFINITE_RESULT",
                        "Simulation produced non-finite observable value"));
                }
                obsCols[o * sampleCount + t] = v;
            }
        }
    }

    const double finalTime = result.timePoints.back();
    const bool reachedRequestedEnd =
        std::abs(finalTime - tEnd) <= 1e-9 * std::max(1.0, std::abs(tEnd));

    std::ostringstream oss;
    oss << "{"
        << "\"status\":\"complete\","
        << "\"op\":\"smoke_run\","
        << "\"profile\":\"hosted-finite-b0\","
        << "\"method\":\"cvode\","
        << "\"layout\":\"column_major_f64_le\","
        << "\"generationConverged\":" << (network.generationConverged ? "true" : "false") << ","
        << "\"generationPrunedSpecies\":" << (network.generationPrunedSpecies ? "true" : "false") << ","
        << "\"speciesCount\":" << speciesCount << ","
        << "\"reactionCount\":" << reactionCount << ","
        << "\"observableCount\":" << observableCount << ","
        << "\"sampleCount\":" << sampleCount << ","
        << "\"finalTime\":" << jsonDouble(finalTime) << ","
        << "\"reachedRequestedEnd\":" << (reachedRequestedEnd ? "true" : "false") << ","
        << "\"speciesNames\":[";
    for (std::size_t s = 0; s < speciesCount; ++s) {
        if (s > 0) oss << ",";
        oss << jsonString(network.species.get(s).getSpeciesGraph().toString());
    }
    oss << "],\"observableNames\":[";
    for (std::size_t o = 0; o < observableCount; ++o) {
        if (o > 0) oss << ",";
        oss << jsonString(model->getObservables()[o].getName());
    }
    oss << "]}";

    auto resp = makeJsonResponse(oss.str());
    resp->buffers.push_back(packDoublesLE(result.timePoints));
    resp->buffers.push_back(packDoublesLE(speciesCols));
    resp->buffers.push_back(packDoublesLE(obsCols));
    return resp;
}

}  // namespace

extern "C" {

BNG_HOST_EXPORT uint32_t bng_host_abi(void) {
    return kBngHostAbiVersion;
}

BNG_HOST_EXPORT uint32_t bng_host_open(void) {
    auto& reg = registry();
    uint32_t id = reg.nextCtxId++;
    if (id == 0) id = reg.nextCtxId++;
    reg.contexts.emplace(id, std::make_unique<HostContext>());
    return id;
}

BNG_HOST_EXPORT int32_t bng_host_call(uint32_t ctx, const uint8_t* req,
                                      uint32_t len, uint32_t* response) {
    if (!response) return kBngHostErrInvalidArg;
    *response = 0;
    HostContext* context = findContext(ctx);
    if (!context) return kBngHostErrInvalidCtx;
    if (!req || len == 0) return kBngHostErrInvalidArg;

    try {
        std::string_view reqView(reinterpret_cast<const char*>(req), len);
        FlatJsonObject parsed;
        std::string parseErr;
        MiniJsonParser parser(reqView);
        if (!parser.parseObject(parsed, parseErr)) {
            auto resp = makeJsonResponse(buildErrorJson(
                "failed", "transport", "INVALID_JSON", parseErr));
            *response = storeResponse(*context, std::move(resp));
            return kBngHostOk;
        }

        std::string op;
        if (!getOptionalString(parsed, "op", op)) {
            auto resp = makeJsonResponse(buildErrorJson(
                "failed", "transport", "MISSING_OP",
                "JSON request must contain string field 'op'"));
            *response = storeResponse(*context, std::move(resp));
            return kBngHostOk;
        }

        std::unique_ptr<ResponseObject> resp;
        if (op == "hello") {
            resp = handleHello();
        } else if (op == "smoke_run") {
            resp = handleSmokeRun(parsed);
        } else {
            resp = makeJsonResponse(buildErrorJson(
                "unsupported", "capability", "UNSUPPORTED_OP",
                "Unsupported B0 smoke op: '" + op + "'"));
        }

        *response = storeResponse(*context, std::move(resp));
        return kBngHostOk;
    } catch (const std::exception& ex) {
        auto resp = makeJsonResponse(buildErrorJson(
            "failed", "transport", "INTERNAL_EXCEPTION", ex.what()));
        *response = storeResponse(*context, std::move(resp));
        return kBngHostOk;
    } catch (...) {
        return kBngHostErrInternal;
    }
}

BNG_HOST_EXPORT int32_t bng_host_buffer_size(uint32_t ctx, uint32_t response,
                                             uint32_t buffer,
                                             uint32_t* out_size) {
    if (!out_size) return kBngHostErrInvalidArg;
    *out_size = 0;
    HostContext* context = findContext(ctx);
    if (!context) return kBngHostErrInvalidCtx;
    auto it = context->responses.find(response);
    if (it == context->responses.end()) return kBngHostErrInvalidHandle;
    const auto& bufs = it->second->buffers;
    if (buffer >= bufs.size()) return kBngHostErrInvalidBuffer;
    if (bufs[buffer].size() > std::numeric_limits<uint32_t>::max()) {
        return kBngHostErrOutOfRange;
    }
    *out_size = static_cast<uint32_t>(bufs[buffer].size());
    return kBngHostOk;
}

BNG_HOST_EXPORT int32_t bng_host_copy(uint32_t ctx, uint32_t response,
                                      uint32_t buffer, uint32_t offset,
                                      uint8_t* dst, uint32_t n) {
    HostContext* context = findContext(ctx);
    if (!context) return kBngHostErrInvalidCtx;
    auto it = context->responses.find(response);
    if (it == context->responses.end()) return kBngHostErrInvalidHandle;
    const auto& bufs = it->second->buffers;
    if (buffer >= bufs.size()) return kBngHostErrInvalidBuffer;
    const auto& src = bufs[buffer];
    const uint64_t end = static_cast<uint64_t>(offset) + static_cast<uint64_t>(n);
    if (end > src.size()) return kBngHostErrOutOfRange;
    if (n > 0) {
        if (!dst) return kBngHostErrInvalidArg;
        std::memcpy(dst, src.data() + offset, n);
    }
    return kBngHostOk;
}

BNG_HOST_EXPORT int32_t bng_host_release(uint32_t ctx, uint32_t handle) {
    HostContext* context = findContext(ctx);
    if (!context) return kBngHostErrInvalidCtx;
    auto it = context->responses.find(handle);
    if (it == context->responses.end()) return kBngHostErrInvalidHandle;
    context->responses.erase(it);
    return kBngHostOk;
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
