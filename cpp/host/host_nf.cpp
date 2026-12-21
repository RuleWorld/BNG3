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
#include "host_json.hpp"

#include "ast/Expression.hpp"
#include "ast/Model.hpp"
#include "compile/Capabilities.hpp"
#include "compile/Document.hpp"
#include "nfnext/from_bng.hpp"
#include "parser/ParseBngl.hpp"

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

using bng::host::HostBuffer;
using bng::host::JsonParser;
using bng::host::JsonValue;
using bng::host::JsonWriter;
using bng::host::getField;
using bng::host::getOptionalBool;
using bng::host::getOptionalNumber;
using bng::host::getOptionalString;
using bng::host::jsonDouble;
using bng::host::jsonDoubleStr;
using bng::host::jsonNullableDouble;
using bng::host::jsonNullableString;
using bng::host::jsonNullableU32;
using bng::host::jsonString;

// ---------------------------------------------------------------------------
// Handle / Context bookkeeping
// ---------------------------------------------------------------------------

struct ResponseObject {
    std::vector<HostBuffer> buffers;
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

std::unique_ptr<ResponseObject> makeJsonResponse(std::string json) {
    auto resp = std::make_unique<ResponseObject>();
    resp->buffers.push_back(HostBuffer::fromString(std::move(json)));
    return resp;
}

std::unique_ptr<ResponseObject> makeStaticJsonResponse(std::string_view json) {
    auto resp = std::make_unique<ResponseObject>();
    resp->buffers.push_back(HostBuffer::fromStatic(json));
    return resp;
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

void appendProvenanceJson(JsonWriter& oss, const Provenance& p) {
    oss << "{"
        << "\"network_free\":" << (p.networkFree ? "true" : "false") << ","
        << "\"engine_core\":" << jsonString(p.engineCore) << ","
        << "\"xml_bypassed\":" << (p.xmlBypassed ? "true" : "false") << ","
        << "\"fallback_used\":" << (p.fallbackUsed ? "true" : "false") << ","
        << "\"truncated\":" << (p.truncated ? "true" : "false") << ","
        << "\"truncation_reason\":"
        << jsonNullableString(p.truncationReason) << ","
        << "\"last_valid_time\":"
        << jsonNullableDouble(p.hasLastValidTime, p.lastValidTime) << ","
        << "\"phases_executed\":" << p.phasesExecuted << ","
        << "\"phases_requested\":" << p.phasesRequested << ","
        << "\"bng3_commit\":" << jsonString(BNG3_GIT_COMMIT) << ","
        << "\"abi_version\":" << BNG_HOST_ABI_VERSION << ","
        << "\"module\":" << jsonString(kModuleName) << ","
        << "\"solver\":" << jsonString(p.solver) << ","
        << "\"seed\":" << jsonNullableU32(p.hasSeed, p.seed)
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

void appendDiagnosticsJson(JsonWriter& oss,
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
    JsonWriter oss;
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

BNG_HOST_NOINLINE std::unique_ptr<ResponseObject> handleHello() {
    static const std::string cachedHello = []() {
        Provenance prov;
        prov.networkFree = true;
        prov.engineCore = "nfcore";
        prov.xmlBypassed = true;
        prov.fallbackUsed = false;
        prov.solver = "nfcore";

        JsonWriter oss(512);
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
            << "\"capabilities\":[\"hello\",\"nf_run\",\"nfnext\"],"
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
        return oss.takeString();
    }();
    return makeStaticJsonResponse(cachedHello);
}

BNG_HOST_NOINLINE std::unique_ptr<ResponseObject> handleNfRun(const JsonValue& req) {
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
        if (engine != "nfcore" && engine != "nfnext" && engine != "auto") {
            return makeJsonResponse(buildErrorJson(
                "nf_run", "failed", "capability", "INVALID_ENGINE",
                "Unsupported NFsim engine '" + engine + "'; expected 'nfcore', 'nfnext', or 'auto'",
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
        (!stopIfVal->isString() || !stopIfVal->asString().empty())) {
        return makeJsonResponse(buildErrorJson(
            "nf_run", "unsupported", "capability", "UNSUPPORTED_OPTION",
            "stop_if is not supported on network-free (NFsim) simulation",
            prov));
    }

    if (const JsonValue* sampleTimesVal = getField(req, "sample_times");
        sampleTimesVal && !sampleTimesVal->isNull() &&
        (!sampleTimesVal->isArray() || !sampleTimesVal->asArray().empty())) {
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
            for (const auto& [name, val] : paramOverrides->asObject()) {
                if (!val.isNumber() || !std::isfinite(val.asNumber())) {
                    return makeJsonResponse(buildErrorJson(
                        "nf_run", "failed", "capability", "INVALID_NUMERIC_OPTION",
                        "Non-finite or non-numeric parameter override for '" + name + "'",
                        prov));
                }
                plist.add(bng::ast::Parameter(name, bng::ast::Expression::number(val.asNumber())));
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
        for (const auto& [name, val] : compOverrides->asObject()) {
            if (!val.isNumber() || !std::isfinite(val.asNumber()) || val.asNumber() <= 0.0) {
                return makeJsonResponse(buildErrorJson(
                    "nf_run", "failed", "capability", "INVALID_NUMERIC_OPTION",
                    "Compartment override for '" + name + "' must be positive finite number",
                    prov));
            }
            bool found = false;
            for (auto& comp : model->getCompartments()) {
                if (comp.getName() == name) {
                    comp.setVolume(val.asNumber());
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
        for (const auto& [pattern, val] : spOverrides->asObject()) {
            if (!val.isNumber() || !std::isfinite(val.asNumber()) || val.asNumber() < 0.0) {
                return makeJsonResponse(buildErrorJson(
                    "nf_run", "failed", "capability", "INVALID_NUMERIC_OPTION",
                    "Species override for '" + pattern + "' must be non-negative finite number",
                    prov));
            }
            seedAmountOverrides[pattern] = val.asNumber();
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

    // 3b. Execute via NFnext when engine == "nfnext" (explicit, no fallback)
    //     or when engine == "auto" and the model lowers cleanly to NFnext.
    const auto tryRunNfnext = [&](bool allowFallback) -> std::unique_ptr<ResponseObject> {
        if (hasUtl && utl >= 0) {
            if (allowFallback) return nullptr;
            return makeJsonResponse(buildErrorJson(
                "nf_run", "unsupported", "capability", "UNSUPPORTED_OPTION",
                "utl (universal traversal limit) is only supported on engine='nfcore'",
                prov, diags));
        }
        if (!seedAmountOverrides.empty()) {
            if (allowFallback) return nullptr;
            return makeJsonResponse(buildErrorJson(
                "nf_run", "unsupported", "capability", "UNSUPPORTED_OPTION",
                "species_overrides is not yet supported on engine='nfnext'; use engine='nfcore'",
                prov, diags));
        }
        if (allowFallback) {
            const auto lowered = nfnext::lowerFromBioNetGen(doc->model());
            if (!lowered.ok()) return nullptr;
        }

        Provenance nfnextProv = prov;
        nfnextProv.engineCore = "nfnext";
        nfnextProv.solver = "nfnext";
        nfnextProv.fallbackUsed = false;

        const double timeOffset = (tStart < 0.0) ? -tStart : 0.0;
        const double span = tEnd - tStart;
        const double stepCount = static_cast<double>(nSteps);
        const double dt = span / stepCount;
        if (!std::isfinite(dt)) {
            return makeJsonResponse(buildErrorJson(
                "nf_run", "failed", "capability", "INVALID_NUMERIC_OPTION",
                "t_end - t_start step size must be finite", nfnextProv, diags));
        }
        const double maxAbsTime = std::max(std::abs(tStart), std::abs(tEnd));
        const double timeSpacing = maxAbsTime - std::nextafter(maxAbsTime, 0.0);
        const bool useIndexedGrid = dt <= timeSpacing;

        std::vector<double> origTimes;
        std::vector<double> shiftedTimes;
        origTimes.reserve(nSteps + 1);
        shiftedTimes.reserve(nSteps + 1);
        double checkpoint = tStart;
        origTimes.push_back(tStart);
        shiftedTimes.push_back(tStart + timeOffset);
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
            origTimes.push_back(checkpoint);
            shiftedTimes.push_back(checkpoint + timeOffset);
        }

        nfnext::BngExecutionRequest nfReq;
        nfReq.sample_times = std::move(shiftedTimes);
        nfReq.start_time = tStart + timeOffset;
        nfReq.seed = hasSeed ? nfnextProv.seed : 0;
        nfReq.max_events = maxEvents;
        nfReq.max_particles = (hasGml && gml >= 0) ? static_cast<std::size_t>(gml) : 0;
        nfReq.equilibrate = equil;

        nfnext::BngExecutionResult nfRes;
        try {
            nfRes = nfnext::executeFromBioNetGen(doc->model(), nfReq);
        } catch (const std::exception& ex) {
            const std::string msg = ex.what();
            const bool isUnsupported =
                msg.find("NFnext execution unsupported:") != std::string::npos;
            if (allowFallback && isUnsupported) {
                return nullptr;
            }
            return makeJsonResponse(buildErrorJson(
                "nf_run",
                isUnsupported ? "unsupported" : "failed",
                isUnsupported ? "capability" : "simulation",
                isUnsupported ? "NFNEXT_UNSUPPORTED" : "NFNEXT_SIMULATION_ERROR",
                msg,
                nfnextProv,
                diags));
        }

        nfnextProv.phasesExecuted = 1;
        const std::size_t sampleCount = nfRes.rows.size();
        const std::size_t observableCount =
            nfRes.columns.size() > 1 ? (nfRes.columns.size() - 1) : 0;
        std::vector<std::string> obsNames;
        obsNames.reserve(observableCount);
        for (std::size_t c = 1; c < nfRes.columns.size(); ++c) {
            obsNames.push_back(nfRes.columns[c]);
        }
        std::vector<double> timePoints(sampleCount, 0.0);
        std::vector<double> obsCols(observableCount * sampleCount, 0.0);
        for (std::size_t t = 0; t < sampleCount; ++t) {
            timePoints[t] = (timeOffset != 0.0 && t < origTimes.size())
                ? origTimes[t]
                : nfRes.rows[t][0];
            for (std::size_t o = 0; o < observableCount; ++o) {
                const double v = nfRes.rows[t][o + 1];
                if (!std::isfinite(v)) {
                    return makeJsonResponse(buildErrorJson(
                        "nf_run", "failed", "simulation", "NONFINITE_RESULT",
                        "NFnext produced non-finite observable value", nfnextProv, diags));
                }
                obsCols[o * sampleCount + t] = v;
            }
        }
        const double finalTime = timePoints.empty() ? tStart : timePoints.back();
        nfnextProv.hasLastValidTime = true;
        nfnextProv.lastValidTime = finalTime;
        const bool reachedRequestedEnd =
            std::abs(finalTime - tEnd) <= 1e-9 * std::max(1.0, std::abs(tEnd));

        JsonWriter oss(1024);
        oss << "{"
            << "\"ok\":true,"
            << "\"status\":\"complete\","
            << "\"op\":\"nf_run\","
            << "\"abi_version\":" << BNG_HOST_ABI_VERSION << ","
            << "\"sample_count\":" << sampleCount << ","
            << "\"observable_count\":" << observableCount << ","
            << "\"species_count\":0,"
            << "\"final_time\":" << jsonDouble(finalTime) << ","
            << "\"reached_requested_end\":" << (reachedRequestedEnd ? "true" : "false") << ","
            << "\"event_count\":" << nfRes.event_count << ","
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
            oss << jsonDouble(sampleCount > 0 ? obsCols[o * sampleCount + (sampleCount - 1)] : 0.0);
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
        oss << "]}],\"warnings\":[],\"diagnostics\":";
        appendDiagnosticsJson(oss, diags);
        oss << ",\"provenance\":";
        appendProvenanceJson(oss, nfnextProv);
        oss << "}";

        auto resp = makeJsonResponse(oss.takeString());
        resp->buffers.push_back(HostBuffer::fromDoublesLE(std::move(timePoints)));
        resp->buffers.push_back(HostBuffer::fromDoublesLE(std::move(obsCols)));
        return resp;
    };

    if (engine == "nfnext") {
        return tryRunNfnext(/*allowFallback=*/false);
    }
    if (engine == "auto") {
        if (auto nfnextResp = tryRunNfnext(/*allowFallback=*/true)) {
            return nfnextResp;
        }
        prov.fallbackUsed = true;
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
                    jsonDoubleStr(prov.lastValidTime));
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

    JsonWriter oss(1024);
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

    auto resp = makeJsonResponse(oss.takeString());
    resp->buffers.push_back(HostBuffer::fromDoublesLE(std::move(timePoints)));
    resp->buffers.push_back(HostBuffer::fromDoublesLE(std::move(obsCols)));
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
