#include "SbmlReader.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <functional>
#include <iomanip>
#include <initializer_list>
#include <limits>
#include <map>
#include <optional>
#include <queue>
#include <set>
#include <sstream>
#include <stdexcept>
#include <string>
#include <string_view>
#include <unordered_map>
#include <unordered_set>
#include <vector>

#include "atomizer/atomizer.hpp"
#include "atomizer/ir.hpp"
#include "atomizer/math_expr.hpp"
#include "atomizer/mathml.hpp"
#include "atomizer/units.hpp"
#include "atomizer/writer_math.hpp"
#include "atomizer/xml_dom.hpp"
#include "compile/RuleUnitConversion.hpp"
#include "compile/TotalRate.hpp"
#include "nfsim/NFinput/TinyXML/tinyxml.h"

namespace bng::io {

namespace {

constexpr int kMaxMathDepth = 256;
constexpr int kMaxStoichiometry = 10000;

std::string trim(std::string_view value) {
    while (!value.empty() && std::isspace(static_cast<unsigned char>(value.front())) != 0) {
        value.remove_prefix(1);
    }
    while (!value.empty() && std::isspace(static_cast<unsigned char>(value.back())) != 0) {
        value.remove_suffix(1);
    }
    return std::string(value);
}

std::string formatDouble(double value) {
    if (value == 0.0) {
        return "0";
    }
    std::ostringstream oss;
    oss << std::setprecision(17) << value;
    return oss.str();
}

bool parseIntegralDouble(const std::string& text, int& out) {
    const std::string t = trim(text);
    if (t.empty()) {
        return false;
    }
    try {
        std::size_t consumed = 0;
        const double val = std::stod(t, &consumed);
        if (consumed != t.size() || !std::isfinite(val)) {
            return false;
        }
        const double rounded = std::round(val);
        if (std::abs(val - rounded) > 1e-12) {
            return false;
        }
        if (rounded < static_cast<double>(std::numeric_limits<int>::min()) ||
            rounded > static_cast<double>(std::numeric_limits<int>::max())) {
            return false;
        }
        out = static_cast<int>(rounded);
        return true;
    } catch (...) {
        return false;
    }
}

void validateSbmlSId(const std::string& id, const char* role) {
    if (!bng::atomizer::is_valid_sid(id)) {
        throw std::runtime_error(
            std::string("SBML ") + role + " contains invalid SId '" + id + "'");
    }
}

bool isReservedBnglIdentifier(const std::string& id) {
    static const std::unordered_set<std::string> kReserved = {
        "time", "t", "TIME", "true", "false",
        "Sat", "MM", "Hill", "Arrhenius", "mratio", "TFUN", "tfun", "FunctionProduct",
        "priority", "delay", "rateOf",
        "if", "exp", "ln", "log", "log10", "log2", "sqrt", "rint", "abs",
        "floor", "ceiling", "factorial", "quotient", "rem",
        "sin", "cos", "tan", "asin", "acos", "atan",
        "sinh", "cosh", "tanh", "asinh", "acosh", "atanh",
        "_pi", "_PI", "_e", "min", "max", "sum", "avg",
    };
    return kReserved.count(id) != 0;
}

std::string sanitizeName(const std::string& name) {
    std::string result;
    for (const unsigned char c : name) {
        if (c == '(' || c == ')') {
            result += "__";
        } else if (std::isalnum(c) != 0 || c == '_') {
            result += static_cast<char>(c);
        } else if (c == '-' || std::isspace(c) != 0) {
            result += '_';
        }
    }
    if (result.empty()) {
        result = "species";
    }
    if (std::isdigit(static_cast<unsigned char>(result.front())) != 0) {
        result.insert(0, "s");
    }
    return result;
}

bool looksLikeBnglPattern(const std::string& rawName) {
    const auto name = trim(rawName);
    if (name.empty() || name.back() != ')' || name.find('(') == std::string::npos) {
        return false;
    }
    int depth = 0;
    bool sawMolecule = false;
    for (const unsigned char c : name) {
        if (c == '(') {
            ++depth;
            sawMolecule = true;
        } else if (c == ')') {
            if (depth == 0) {
                return false;
            }
            --depth;
        } else if (std::isalnum(c) != 0 || c == '_' || c == '@' || c == ':' ||
                   c == '$' || c == '~' || c == '!' || c == ',' || c == '.' ||
                   c == '-') {
            continue;
        } else {
            return false;
        }
    }
    return sawMolecule && depth == 0;
}

std::string sbmlUnitKind(const std::string& kind) {
    static const std::unordered_set<std::string> kValidKinds = {
        "ampere", "avogadro", "becquerel", "candela", "coulomb",
        "dimensionless", "farad", "gram", "gray", "henry", "hertz",
        "item", "joule", "katal", "kelvin", "kilogram", "litre", "liter",
        "lumen", "lux", "metre", "meter", "mole", "newton", "ohm",
        "pascal", "radian", "second", "siemens", "sievert", "steradian",
        "tesla", "volt", "watt", "weber", "Celsius",
    };
    if (kValidKinds.count(kind) != 0) {
        if (kind == "liter") return "litre";
        if (kind == "meter") return "metre";
        return kind;
    }
    return {};
}

std::string formatUnitDefinition(const std::vector<bng::atomizer::SBMLUnit>& units) {
    if (units.empty()) {
        return {};
    }
    std::ostringstream expression;
    bool first = true;
    for (const auto& u : units) {
        const auto kind = sbmlUnitKind(u.kind);
        if (kind.empty()) {
            throw std::runtime_error(
                "SBML unit definition uses unsupported base unit '" + u.kind + "'");
        }
        const int exponent = static_cast<int>(std::round(u.exponent));
        if (std::abs(u.exponent - static_cast<double>(exponent)) > 1e-12) {
            throw std::runtime_error("SBML unit exponent must be an integer");
        }
        if (exponent == 0) {
            continue;
        }
        double effectiveMultiplier = 0.0;
        const double scaleFactor = std::pow(10.0, static_cast<double>(u.scale));
        const double scaled = u.multiplier * scaleFactor;
        if (std::isnormal(scaleFactor) && std::isnormal(scaled)) {
            effectiveMultiplier = std::pow(scaled, static_cast<double>(exponent));
        }
        if (!std::isfinite(effectiveMultiplier) || effectiveMultiplier <= 0.0) {
            const double log10Effective =
                (std::log10(u.multiplier) + static_cast<double>(u.scale)) *
                static_cast<double>(exponent);
            effectiveMultiplier = std::pow(10.0, log10Effective);
        }
        if (!std::isfinite(effectiveMultiplier) || effectiveMultiplier <= 0.0) {
            throw std::runtime_error("SBML unit multiplier^exponent must be positive and finite");
        }
        if (!first) {
            expression << '*';
        }
        first = false;
        if (std::abs(effectiveMultiplier - 1.0) > 1e-15) {
            expression << std::setprecision(17) << effectiveMultiplier << '*';
        }
        expression << kind;
        if (exponent != 1) {
            expression << '^' << exponent;
        }
    }
    return first ? "1" : expression.str();
}

std::string stripCommaSpaces(std::string s) {
    std::string out;
    out.reserve(s.size());
    for (std::size_t i = 0; i < s.size(); ++i) {
        if (s[i] == ',' && i + 1 < s.size() && s[i + 1] == ' ') {
            out.push_back(',');
            ++i;
        } else {
            out.push_back(s[i]);
        }
    }
    return out;
}

void validateMathTree(const TiXmlElement* elem, int depth) {
    if (depth > kMaxMathDepth) {
        throw std::runtime_error(
            "SBML MathML nesting depth exceeds maximum supported limit (" +
            std::to_string(kMaxMathDepth) + ")");
    }
    if (elem == nullptr) {
        return;
    }
    const std::string tag = std::string(bng::atomizer::local_name(elem));
    if (tag == "apply") {
        const TiXmlElement* opElem = elem->FirstChildElement();
        if (opElem != nullptr) {
            const std::string opTag = std::string(bng::atomizer::local_name(opElem));
            if (opTag == "neq" || opTag == "rem") {
                std::size_t argCount = 0;
                for (const TiXmlElement* arg = opElem->NextSiblingElement(); arg != nullptr;
                     arg = arg->NextSiblingElement()) {
                    ++argCount;
                }
                if (argCount != 2) {
                    throw std::runtime_error(
                        "MathML operator '" + opTag + "' requires exactly 2 arguments");
                }
            }
        }
    } else if (tag == "ci") {
        const std::string id = trim(bng::atomizer::text_content(elem));
        if (id.empty()) {
            throw std::runtime_error("empty MathML <ci> element");
        }
        validateSbmlSId(id, "MathML <ci>");
    } else if (tag == "csymbol") {
        // SBML Level 3 Version 2 Core Sec. 3.4.6 ("Use of csymbol elements
        // in MathML expressions in SBML") defines value-bearing and
        // operator csymbols via definitionURL.
        const std::string defUrl = bng::atomizer::attribute(elem, "definitionURL");
        const std::string text = trim(bng::atomizer::text_content(elem));
        const std::string kind = bng::atomizer::csymbol_kind(elem);
        if (kind.empty()) {
            if (!(defUrl.empty() && (text == "time" || text == "delay" || text == "rateOf"))) {
                throw std::runtime_error(
                    "unsupported MathML csymbol: " + (!defUrl.empty() ? defUrl : text));
            }
        }
    }
    for (const TiXmlElement* ch = elem->FirstChildElement(); ch != nullptr;
         ch = ch->NextSiblingElement()) {
        validateMathTree(ch, depth + 1);
    }
}

struct RawXmlMetadata {
    std::unordered_map<std::string, std::string> rawSpeciesUnits;
    std::unordered_map<std::string, std::string> rawAssignRuleFormulas;
};

bool hasTotalRateAnnotationXml(const std::string& annotationXml) {
    if (annotationXml.empty()) {
        return false;
    }
    bng::atomizer::XmlDocument doc;
    std::string err;
    if (!doc.parse("<root>" + annotationXml + "</root>", err) || doc.root() == nullptr) {
        return false;
    }
    for (const TiXmlElement* ann = doc.root()->FirstChildElement(); ann != nullptr;
         ann = ann->NextSiblingElement()) {
        for (const TiXmlElement* ch = ann->FirstChildElement(); ch != nullptr;
             ch = ch->NextSiblingElement()) {
            const std::string qname = ch->ValueStr();
            if (bng::compile::isTotalRateMarkerName(qname) ||
                qname == "bng:absoluteFlux" || qname == "absoluteFlux") {
                return true;
            }
        }
    }
    return false;
}

RawXmlMetadata validateAndScanRawXml(const std::string& xml) {
    RawXmlMetadata meta;
    if (trim(xml).empty()) {
        throw std::runtime_error("Failed to parse SBML: empty XML document");
    }
    bng::atomizer::XmlDocument doc;
    std::string parseErr;
    if (!doc.parse(xml, parseErr)) {
        throw std::runtime_error("Failed to parse SBML: " + parseErr);
    }
    const TiXmlElement* root = doc.root();
    if (root == nullptr) {
        throw std::runtime_error("Failed to parse SBML: missing root element");
    }
    const TiXmlElement* model = bng::atomizer::first_child(root, "model");
    if (model == nullptr) {
        throw std::runtime_error("SBML document has no model");
    }

    if (const TiXmlElement* unitDefs = bng::atomizer::first_child(model, "listOfUnitDefinitions")) {
        for (const TiXmlElement* def : bng::atomizer::children(unitDefs, "unitDefinition")) {
            const std::string id = bng::atomizer::attribute(def, "id");
            if (id.empty()) continue;
            validateSbmlSId(id, "unitDefinition id");
            const TiXmlElement* ulist = bng::atomizer::first_child(def, "listOfUnits");
            if (ulist == nullptr) {
                throw std::runtime_error("SBML unit definition '" + id + "' is empty");
            }
            int nonZeroTerms = 0;
            for (const TiXmlElement* u : bng::atomizer::children(ulist, "unit")) {
                const std::string kind = sbmlUnitKind(bng::atomizer::attribute(u, "kind"));
                if (kind.empty()) {
                    throw std::runtime_error(
                        "SBML unit definition uses unsupported base unit '" +
                        bng::atomizer::attribute(u, "kind") + "'");
                }
                int expVal = 0;
                if (!parseIntegralDouble(bng::atomizer::attribute(u, "exponent", {}, "1"), expVal)) {
                    throw std::runtime_error("SBML unit exponent must be an integer");
                }
                const std::string multText = trim(bng::atomizer::attribute(u, "multiplier", {}, "1"));
                const std::string scaleText = trim(bng::atomizer::attribute(u, "scale", {}, "0"));
                double mult = 1.0;
                try {
                    std::size_t mc = 0;
                    mult = std::stod(multText, &mc);
                    if (mc != multText.size()) {
                        throw std::runtime_error("trailing");
                    }
                    std::size_t sc = 0;
                    (void)std::stoi(scaleText, &sc);
                    if (sc != scaleText.size()) {
                        throw std::runtime_error("trailing");
                    }
                } catch (...) {
                    throw std::runtime_error("SBML unit multiplier/scale is invalid");
                }
                if (!std::isfinite(mult) || mult <= 0.0) {
                    throw std::runtime_error("SBML unit multiplier/scale must be positive and finite");
                }
                if (expVal != 0) ++nonZeroTerms;
            }
            if (nonZeroTerms == 0 && bng::atomizer::children(ulist, "unit").empty()) {
                throw std::runtime_error("SBML unit definition '" + id + "' is empty");
            }
        }
    }

    if (const TiXmlElement* comps = bng::atomizer::first_child(model, "listOfCompartments")) {
        for (const TiXmlElement* c : bng::atomizer::children(comps, "compartment")) {
            const std::string id = bng::atomizer::attribute(c, "id");
            if (id.empty()) {
                throw std::runtime_error("SBML compartment is missing required 'id' attribute");
            }
            validateSbmlSId(id, "compartment id");
            const std::string sizeText = trim(bng::atomizer::attribute(c, "size", {}, "1"));
            const std::string dimText = trim(bng::atomizer::attribute(c, "spatialDimensions", {}, "3"));
            std::size_t sc = 0;
            double size = 0.0;
            try {
                size = std::stod(sizeText, &sc);
            } catch (...) {
                sc = 0;
            }
            int dim = 0;
            if (sc != sizeText.size() || !std::isfinite(size) || size <= 0.0 ||
                !parseIntegralDouble(dimText, dim) || dim < 0) {
                throw std::runtime_error(
                    "SBML compartment '" + id +
                    "' size must be finite and positive and spatialDimensions non-negative");
            }
        }
    }

    if (const TiXmlElement* sps = bng::atomizer::first_child(model, "listOfSpecies")) {
        for (const TiXmlElement* sp : bng::atomizer::children(sps, "species")) {
            const std::string id = bng::atomizer::attribute(sp, "id");
            if (!id.empty()) {
                validateSbmlSId(id, "species id");
                std::string spUnit = bng::atomizer::attribute(sp, "substanceUnits");
                if (spUnit.empty()) {
                    spUnit = bng::atomizer::attribute(sp, "units");
                }
                if (!spUnit.empty()) {
                    meta.rawSpeciesUnits[id] = spUnit;
                }
            }
        }
    }

    if (const TiXmlElement* ps = bng::atomizer::first_child(model, "listOfParameters")) {
        for (const TiXmlElement* p : bng::atomizer::children(ps, "parameter")) {
            const std::string id = bng::atomizer::attribute(p, "id");
            if (id.empty()) continue;
            validateSbmlSId(id, "parameter id");
            const std::string valText = trim(bng::atomizer::attribute(p, "value"));
            if (!valText.empty()) {
                try {
                    std::size_t consumed = 0;
                    (void)std::stod(valText, &consumed);
                    if (consumed != valText.size()) {
                        throw std::runtime_error("trailing");
                    }
                } catch (...) {
                    throw std::runtime_error(
                        "SBML parameter '" + id + "' has invalid numeric value: " + valText);
                }
            }
        }
    }

    if (const TiXmlElement* rs = bng::atomizer::first_child(model, "listOfRules")) {
        for (const TiXmlElement* r = rs->FirstChildElement(); r != nullptr;
             r = r->NextSiblingElement()) {
            const std::string var = bng::atomizer::attribute(r, "variable");
            if (!var.empty()) {
                validateSbmlSId(var, "rule variable");
            }
            if (const TiXmlElement* m = bng::atomizer::first_child(r, "math")) {
                validateMathTree(m, 0);
                if (bng::atomizer::local_name(r) == "assignmentRule" && !var.empty()) {
                    meta.rawAssignRuleFormulas[var] =
                        stripCommaSpaces(bng::atomizer::mathml_to_formula(m, false));
                }
            }
        }
    }

    if (const TiXmlElement* ias = bng::atomizer::first_child(model, "listOfInitialAssignments")) {
        for (const TiXmlElement* ia : bng::atomizer::children(ias, "initialAssignment")) {
            const std::string sym = bng::atomizer::attribute(ia, "symbol");
            if (!sym.empty()) {
                validateSbmlSId(sym, "initialAssignment symbol");
            }
            if (const TiXmlElement* m = bng::atomizer::first_child(ia, "math")) {
                validateMathTree(m, 0);
            }
        }
    }

    if (const TiXmlElement* fns = bng::atomizer::first_child(model, "listOfFunctionDefinitions")) {
        for (const TiXmlElement* fn : bng::atomizer::children(fns, "functionDefinition")) {
            const std::string id = bng::atomizer::attribute(fn, "id");
            if (!id.empty()) {
                validateSbmlSId(id, "functionDefinition id");
            }
            if (const TiXmlElement* m = bng::atomizer::first_child(fn, "math")) {
                validateMathTree(m, 0);
            }
        }
    }

    if (const TiXmlElement* rxns = bng::atomizer::first_child(model, "listOfReactions")) {
        for (const TiXmlElement* rxn = rxns->FirstChildElement(); rxn != nullptr;
             rxn = rxn->NextSiblingElement()) {
            const auto tag = bng::atomizer::local_name(rxn);
            if (tag != "reaction" && tag != "intraSpeciesReaction") continue;
            const std::string rid = bng::atomizer::attribute(rxn, "id");
            if (!rid.empty()) {
                validateSbmlSId(rid, "reaction id");
            }
            for (const char* listTag : {"listOfReactants", "listOfProducts"}) {
                if (const TiXmlElement* rlist = bng::atomizer::first_child(rxn, listTag)) {
                    for (const TiXmlElement* ref : bng::atomizer::children(rlist, "speciesReference")) {
                        const std::string refId = bng::atomizer::attribute(ref, "id");
                        if (!refId.empty()) {
                            validateSbmlSId(refId, "speciesReference id");
                        }
                        if (bng::atomizer::first_child(ref, "stoichiometryMath") == nullptr) {
                            const std::string stoichText = trim(bng::atomizer::attribute(ref, "stoichiometry"));
                            if (!stoichText.empty()) {
                                double val = 0.0;
                                std::size_t consumed = 0;
                                try {
                                    val = std::stod(stoichText, &consumed);
                                } catch (...) {
                                    consumed = 0;
                                }
                                if (consumed != stoichText.size() || !std::isfinite(val) ||
                                    val < 1.0 || std::floor(val) != val ||
                                    val > static_cast<double>(std::numeric_limits<int>::max())) {
                                    throw std::runtime_error(
                                        "SBML stoichiometry must be a finite positive integer: " + stoichText);
                                }
                                if (static_cast<int>(val) > kMaxStoichiometry) {
                                    throw std::runtime_error(
                                        "SBML stoichiometry exceeds maximum supported repetition limit (" +
                                        std::to_string(kMaxStoichiometry) + "): " + stoichText);
                                }
                            }
                        }
                    }
                }
            }
            if (const TiXmlElement* kl = bng::atomizer::first_child(rxn, "kineticLaw")) {
                for (const char* ltag : {"listOfLocalParameters", "listOfParameters"}) {
                    if (const TiXmlElement* lps = bng::atomizer::first_child(kl, ltag)) {
                        for (const TiXmlElement* lp = lps->FirstChildElement(); lp != nullptr;
                             lp = lp->NextSiblingElement()) {
                            const std::string lpId = bng::atomizer::attribute(lp, "id");
                            const std::string lpVal = trim(bng::atomizer::attribute(lp, "value"));
                            if (lpId.empty()) {
                                throw std::runtime_error("SBML localParameter is missing required 'id' attribute");
                            }
                            validateSbmlSId(lpId, "localParameter");
                            if (lpVal.empty()) {
                                throw std::runtime_error(
                                    "SBML local parameter '" + lpId + "' is missing required 'value' attribute");
                            }
                            double num = 0.0;
                            try {
                                std::size_t consumed = 0;
                                num = std::stod(lpVal, &consumed);
                                if (consumed != lpVal.size() || !std::isfinite(num)) {
                                    throw std::runtime_error("non-finite");
                                }
                            } catch (...) {
                                throw std::runtime_error(
                                    "SBML local parameter '" + lpId + "' has invalid numeric value: " + lpVal);
                            }
                        }
                    }
                }
                if (const TiXmlElement* m = bng::atomizer::first_child(kl, "math")) {
                    validateMathTree(m, 0);
                }
            }
        }
    }

    if (const TiXmlElement* evs = bng::atomizer::first_child(model, "listOfEvents")) {
        for (const TiXmlElement* ev : bng::atomizer::children(evs, "event")) {
            if (const TiXmlElement* trig = bng::atomizer::first_child(ev, "trigger")) {
                if (const TiXmlElement* m = bng::atomizer::first_child(trig, "math")) {
                    validateMathTree(m, 0);
                }
            }
            if (const TiXmlElement* del = bng::atomizer::first_child(ev, "delay")) {
                if (const TiXmlElement* m = bng::atomizer::first_child(del, "math")) {
                    validateMathTree(m, 0);
                }
            }
            if (const TiXmlElement* pri = bng::atomizer::first_child(ev, "priority")) {
                if (const TiXmlElement* m = bng::atomizer::first_child(pri, "math")) {
                    validateMathTree(m, 0);
                }
            }
            if (const TiXmlElement* eal = bng::atomizer::first_child(ev, "listOfEventAssignments")) {
                for (const TiXmlElement* ea : bng::atomizer::children(eal, "eventAssignment")) {
                    if (const TiXmlElement* m = bng::atomizer::first_child(ea, "math")) {
                        validateMathTree(m, 0);
                    }
                }
            }
        }
    }

    return meta;
}

// ---------------------------------------------------------------------------
// BNG2 Structured SBML Dialect (Alpha / Beta / Alpha_Beta / Alpha-P / (Beta)2)
// ---------------------------------------------------------------------------

struct StructuredSpeciesName {
    std::vector<std::string> molecules;
    std::string state;
};

struct StructuredMoleculeType {
    std::set<std::string> sites;
    std::set<std::string> states;
};

bool isMoleculeName(const std::string& name) {
    if (name.empty() || std::isalpha(static_cast<unsigned char>(name.front())) == 0) {
        return false;
    }
    return std::all_of(name.begin() + 1, name.end(), [](unsigned char c) {
        return std::isalnum(c) != 0;
    });
}

std::string lowerAscii(std::string s) {
    for (char& c : s) {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    return s;
}

bool parseStructuredSpeciesName(const std::string& rawName, StructuredSpeciesName& parsed) {
    const auto name = trim(rawName);
    if (name.empty()) {
        return false;
    }
    if (name.front() == '(') {
        const auto close = name.find(')');
        if (close == std::string::npos || close <= 1 || close + 1 >= name.size() ||
            !isMoleculeName(name.substr(1, close - 1))) {
            return false;
        }
        const auto countText = name.substr(close + 1);
        if (!std::all_of(countText.begin(), countText.end(), [](unsigned char c) {
                return std::isdigit(c) != 0;
            })) {
            return false;
        }
        const auto count = std::stoul(countText);
        if (count < 2 || count > 64) {
            return false;
        }
        parsed.molecules.assign(count, name.substr(1, close - 1));
        return true;
    }

    std::istringstream ss(name);
    std::string part;
    while (std::getline(ss, part, '_')) {
        if (part.empty()) {
            return false;
        }
        const auto dash = part.find('-');
        if (dash != std::string::npos) {
            if (!parsed.molecules.empty() || !parsed.state.empty() || dash == 0 ||
                dash + 1 >= part.size() ||
                !isMoleculeName(part.substr(0, dash)) ||
                !isMoleculeName(part.substr(dash + 1))) {
                return false;
            }
            parsed.molecules.push_back(part.substr(0, dash));
            parsed.state = "_" + sanitizeName(part.substr(dash + 1));
        } else {
            if (!isMoleculeName(part)) {
                return false;
            }
            parsed.molecules.push_back(part);
        }
    }
    return !parsed.molecules.empty();
}

bool isStructuredBng2Dialect(const bng::atomizer::SBMLModel& ir,
                             std::map<std::string, StructuredSpeciesName>& parsedNames) {
    if (ir.species.empty() || ir.reactions.empty() || !ir.events.empty()) {
        return false;
    }
    for (const auto& r : ir.rules) {
        if (r.type != "assignment") {
            return false;
        }
    }
    std::set<std::string> names;
    for (const auto& [id, sp] : ir.species) {
        const std::string spName = sp.name.empty() ? id : sp.name;
        StructuredSpeciesName parsed;
        if (!names.insert(spName).second || !parseStructuredSpeciesName(spName, parsed)) {
            return false;
        }
        parsedNames.emplace(id, std::move(parsed));
    }
    for (const auto& [_, rxn] : ir.reactions) {
        if (rxn.reversible || rxn.fast || !rxn.kinetic_law.has_value()) {
            return false;
        }
        for (const auto& ref : rxn.reactants) {
            if (ref.variable_stoichiometry || !ir.species.contains(ref.species)) {
                return false;
            }
        }
        for (const auto& ref : rxn.products) {
            if (ref.variable_stoichiometry || !ir.species.contains(ref.species)) {
                return false;
            }
        }
    }
    return !parsedNames.empty();
}

std::string renderStructuredMolecule(
    const std::string& name,
    const StructuredMoleculeType& type,
    const std::string& state,
    const std::map<std::string, int>& bonds) {
    std::ostringstream result;
    result << name << '(';
    bool first = true;
    if (!type.states.empty()) {
        result << "_p~" << (state.empty() ? "0" : state);
        first = false;
    }
    for (const auto& site : type.sites) {
        if (!first) result << ',';
        first = false;
        result << site;
        const auto found = bonds.find(site);
        if (found != bonds.end()) {
            result << '!' << found->second;
        }
    }
    result << ')';
    return result.str();
}

std::string renderStructuredSpecies(
    const StructuredSpeciesName& parsed,
    const std::map<std::string, StructuredMoleculeType>& moleculeTypes) {
    std::vector<std::string> molecules;
    for (std::size_t i = 0; i < parsed.molecules.size(); ++i) {
        const auto& molName = parsed.molecules[i];
        const auto& mt = moleculeTypes.at(molName);
        std::map<std::string, int> bonds;
        if (parsed.molecules.size() > 1) {
            if (i > 0) bonds[lowerAscii(parsed.molecules[i - 1])] = static_cast<int>(i);
            if (i + 1 < parsed.molecules.size()) bonds[lowerAscii(parsed.molecules[i + 1])] = static_cast<int>(i + 1);
        }
        const std::string state = (parsed.molecules.size() == 1 && !parsed.state.empty())
            ? parsed.state : std::string{};
        molecules.push_back(renderStructuredMolecule(molName, mt, state, bonds));
    }
    std::string out;
    for (std::size_t i = 0; i < molecules.size(); ++i) {
        if (i > 0) out += '.';
        out += molecules[i];
    }
    return out;
}

// ---------------------------------------------------------------------------
// Math AST Helpers for Mass-Action Stripping & Linear Observables
// ---------------------------------------------------------------------------

bool tryAccumulateLinearSpecies(
    const bng::atomizer::MathExprPtr& expr,
    const std::unordered_map<std::string, int>& speciesIndices,
    const std::unordered_set<std::string>& excludedIds,
    double scale,
    std::map<int, double>& terms) {
    using namespace bng::atomizer;
    if (!expr) return false;
    if (const auto* num = std::get_if<NumberExpr>(&expr->node)) {
        // Additive zero identity (0 + S1) contributes no term
        return num->value == 0.0;
    }
    if (const auto* sym = std::get_if<SymbolExpr>(&expr->node)) {
        if (excludedIds.count(sym->name) != 0) return false;
        const auto it = speciesIndices.find(sym->name);
        if (it == speciesIndices.end()) return false;
        terms[it->second] += scale;
        return true;
    }
    if (const auto* bin = std::get_if<BinOpExpr>(&expr->node)) {
        if (bin->op == BinOpKind::Add) {
            return tryAccumulateLinearSpecies(bin->left, speciesIndices, excludedIds, scale, terms) &&
                   tryAccumulateLinearSpecies(bin->right, speciesIndices, excludedIds, scale, terms);
        }
        if (bin->op == BinOpKind::Mul) {
            if (const auto* lnum = std::get_if<NumberExpr>(&bin->left->node)) {
                return std::isfinite(lnum->value) && lnum->value > 0.0 &&
                       tryAccumulateLinearSpecies(bin->right, speciesIndices, excludedIds, scale * lnum->value, terms);
            }
            if (const auto* rnum = std::get_if<NumberExpr>(&bin->right->node)) {
                return std::isfinite(rnum->value) && rnum->value > 0.0 &&
                       tryAccumulateLinearSpecies(bin->left, speciesIndices, excludedIds, scale * rnum->value, terms);
            }
        }
    }
    return false;
}

bool tryParseLinearSpeciesCombination(
    const std::string& exprText,
    const std::unordered_map<std::string, int>& speciesIndices,
    const std::unordered_set<std::string>& excludedIds,
    std::map<int, int>& intWeights) {
    const auto ast = bng::atomizer::parse_math_expr(exprText);
    if (!ast) return false;
    std::map<int, double> rawTerms;
    if (!tryAccumulateLinearSpecies(ast, speciesIndices, excludedIds, 1.0, rawTerms) ||
        rawTerms.empty()) {
        return false;
    }
    for (const auto& [spIdx, weight] : rawTerms) {
        if (!std::isfinite(weight) || weight < 1.0 ||
            weight > static_cast<double>(std::numeric_limits<int>::max()) ||
            std::abs(weight - std::round(weight)) > 1e-9) {
            return false;
        }
        intWeights[spIdx] = static_cast<int>(std::round(weight));
    }
    return true;
}

bng::atomizer::MathExprPtr stripOneFactor(const bng::atomizer::MathExprPtr& expr,
                                          const std::string& target,
                                          bool& stripped) {
    using namespace bng::atomizer;
    if (!expr) return expr;
    if (const auto* sym = std::get_if<SymbolExpr>(&expr->node)) {
        if (sym->name == target) {
            stripped = true;
            return make_number(1.0, "1", true);
        }
        return expr;
    }
    if (const auto* bin = std::get_if<BinOpExpr>(&expr->node)) {
        if (bin->op == BinOpKind::Mul) {
            bool leftHit = false;
            auto newLeft = stripOneFactor(bin->left, target, leftHit);
            if (leftHit) {
                stripped = true;
                if (const auto* ln = std::get_if<NumberExpr>(&newLeft->node); ln && ln->value == 1.0) {
                    return bin->right;
                }
                return make_binop(BinOpKind::Mul, newLeft, bin->right);
            }
            bool rightHit = false;
            auto newRight = stripOneFactor(bin->right, target, rightHit);
            if (rightHit) {
                stripped = true;
                if (const auto* rn = std::get_if<NumberExpr>(&newRight->node); rn && rn->value == 1.0) {
                    return bin->left;
                }
                return make_binop(BinOpKind::Mul, bin->left, newRight);
            }
        } else if (bin->op == BinOpKind::Div) {
            bool leftHit = false;
            auto newLeft = stripOneFactor(bin->left, target, leftHit);
            if (leftHit) {
                stripped = true;
                return make_binop(BinOpKind::Div, newLeft, bin->right);
            }
        } else if (bin->op == BinOpKind::Pow) {
            if (const auto* lsym = std::get_if<SymbolExpr>(&bin->left->node);
                lsym && lsym->name == target) {
                if (const auto* rnum = std::get_if<NumberExpr>(&bin->right->node)) {
                    int expInt = 0;
                    if (std::abs(rnum->value - std::round(rnum->value)) < 1e-12 &&
                        rnum->value >= 1.0 && rnum->value <= 64.0) {
                        expInt = static_cast<int>(std::round(rnum->value));
                        stripped = true;
                        if (expInt == 1) return make_number(1.0, "1", true);
                        if (expInt == 2) return make_symbol(target);
                        return make_binop(BinOpKind::Pow, make_symbol(target),
                                          make_number(static_cast<double>(expInt - 1),
                                                      std::to_string(expInt - 1), true));
                    }
                }
            }
        }
    }
    return expr;
}

std::string renderCompactMathExpr(const bng::atomizer::MathExprPtr& expr) {
    bng::atomizer::UnparseOptions opts;
    opts.caret_power = true;
    opts.unwrap_bng_prefix = true;
    opts.c_logical_ops = true;
    opts.normalize_numbers = false;
    std::string out = bng::atomizer::unparse_math_expr(expr, opts);
    // Compact spaces around binary ops/commas where safe
    std::string compact;
    compact.reserve(out.size());
    for (std::size_t i = 0; i < out.size(); ++i) {
        if (out[i] == ' ' && i > 0 && i + 1 < out.size()) {
            char prev = out[i - 1];
            char next = out[i + 1];
            if (prev == ',' || prev == '(' || next == ')' ||
                std::string_view("+-*/^<>=!&|").find(prev) != std::string_view::npos ||
                std::string_view("+-*/^<>=!&|").find(next) != std::string_view::npos) {
                continue;
            }
        }
        compact.push_back(out[i]);
    }
    return compact;
}

bool tryStripReactantFactorsAst(const std::string& rawExpr,
                                const std::vector<std::string>& reactantIds,
                                std::string& outStripped) {
    auto wrapIfAddSub = [](const bng::atomizer::MathExprPtr& node, std::string rendered) {
        if (node) {
            if (const auto* bin = std::get_if<bng::atomizer::BinOpExpr>(&node->node)) {
                if ((bin->op == bng::atomizer::BinOpKind::Add ||
                     bin->op == bng::atomizer::BinOpKind::Sub) &&
                    (rendered.empty() || rendered.front() != '(' || rendered.back() != ')')) {
                    return "(" + rendered + ")";
                }
            }
        }
        return rendered;
    };
    if (reactantIds.empty()) {
        if (auto ast = bng::atomizer::parse_math_expr(rawExpr)) {
            outStripped = wrapIfAddSub(ast, renderCompactMathExpr(ast));
        } else {
            outStripped = rawExpr;
        }
        return true;
    }
    auto ast = bng::atomizer::parse_math_expr(rawExpr);
    if (!ast) {
        return false;
    }
    for (const auto& rId : reactantIds) {
        bool hit = false;
        ast = stripOneFactor(ast, rId, hit);
        if (!hit) {
            return false;
        }
    }
    outStripped = wrapIfAddSub(ast, renderCompactMathExpr(ast));
    return true;
}

std::string substituteIdentifiersAst(
    const std::string& exprText,
    const std::unordered_map<std::string, std::string>& subs) {
    if (subs.empty() || exprText.empty()) {
        return exprText;
    }
    auto ast = bng::atomizer::parse_math_expr(exprText);
    if (!ast) {
        return exprText;
    }
    std::unordered_map<std::string, bng::atomizer::MathExprPtr> repl;
    for (const auto& [k, v] : subs) {
        if (auto subAst = bng::atomizer::parse_math_expr(v)) {
            repl.emplace(k, std::move(subAst));
        } else {
            repl.emplace(k, bng::atomizer::make_symbol(v));
        }
    }
    auto transformed = bng::atomizer::substitute_symbols(ast, repl);
    return renderCompactMathExpr(transformed);
}

std::string indexList(const std::vector<int>& indices) {
    if (indices.empty()) {
        return "0";
    }
    std::ostringstream oss;
    for (std::size_t i = 0; i < indices.size(); ++i) {
        if (i != 0) oss << ',';
        oss << indices[i];
    }
    return oss.str();
}

NetReader::ParseResult parseSbmlImpl(
    const std::string& xml,
    bool atomize,
    bool rejectUnsupportedFeatures,
    bool lowerRateRulesToReactions,
    const std::optional<std::string>& sourcePath) {
    NetReader::ParseResult result;
    result.fromSbml = true;

    try {
        const RawXmlMetadata rawMeta = validateAndScanRawXml(xml);

        bng::atomizer::ParseOptions parseOpts;
        parseOpts.source_path = sourcePath;
        parseOpts.native_dae_runtime = false;
        bng::atomizer::SBMLModel ir = bng::atomizer::parse_sbml_ir(xml, parseOpts);
        result.sbmlDocumentStructure = {ir.species.size(), ir.reactions.size()};

        // Check compartment assignmentRule refusal (A12-05 contract)
        for (const auto& rule : ir.rules) {
            if (rule.type == "assignment" && rule.variable.has_value() &&
                ir.compartments.contains(*rule.variable)) {
                throw std::runtime_error(
                    "SBML assignmentRule targeting compartment '" + *rule.variable +
                    "' is not supported by native SbmlReader; "
                    "use bionetgen.from_sbml() for full SBML import");
            }
        }

        // Check unsupported packages / fastReaction / flattening drops
        for (const auto& w : ir.import_warnings) {
            if (w.category.rfind("package:", 0) == 0 && w.severity == "dropped") {
                const std::string pkg = w.category.substr(8);
                if (rejectUnsupportedFeatures || pkg != "distrib") {
                    throw std::runtime_error(
                        "SBML package '" + pkg +
                        "' is not supported by native SbmlReader; "
                        "use bionetgen.from_sbml() for full SBML import");
                }
            }
            if ((w.category == "compFlattening" || w.category == "arraysFlattening" ||
                 w.category == "constraint") && w.severity == "dropped") {
                if (rejectUnsupportedFeatures) {
                    throw std::runtime_error(w.message);
                }
            }
            if (w.category == "fastReaction" &&
                (w.severity == "dropped" || w.severity == "approximated")) {
                throw std::runtime_error(
                    "SBML fast reaction cannot be lowered by native SbmlReader: " + w.message);
            }
        }

        // Reserved identifier renames
        std::unordered_set<std::string> allDeclaredIds;
        std::vector<std::string> reservedIdsToRename;
        std::unordered_set<std::string> seenReservedIds;
        const auto registerId = [&](const std::string& id, bool canCollide) {
            if (id.empty()) return;
            allDeclaredIds.insert(id);
            if (canCollide && isReservedBnglIdentifier(id) &&
                seenReservedIds.insert(id).second) {
                reservedIdsToRename.push_back(id);
            }
        };
        for (const auto& [cid, _] : ir.compartments) registerId(cid, false);
        for (const auto& [sid, _] : ir.species) registerId(sid, true);
        for (const auto& [pid, _] : ir.parameters) registerId(pid, true);
        for (const auto& r : ir.rules) if (r.variable) registerId(*r.variable, true);
        for (const auto& [rid, rxn] : ir.reactions) {
            registerId(rid, false);
            for (const auto& sr : rxn.reactants) if (sr.id) registerId(*sr.id, true);
            for (const auto& sr : rxn.products) if (sr.id) registerId(*sr.id, true);
        }

        std::unordered_map<std::string, std::string> reservedIdRenames;
        for (const auto& rid : reservedIdsToRename) {
            std::string cand = "__sbml_id_" + rid;
            for (int suffix = 1; allDeclaredIds.count(cand) != 0; ++suffix) {
                cand = "__sbml_id_" + rid + "_" + std::to_string(suffix);
            }
            allDeclaredIds.insert(cand);
            reservedIdRenames[rid] = cand;
        }
        const auto emitId = [&](const std::string& rawId) -> std::string {
            const auto it = reservedIdRenames.find(rawId);
            return it != reservedIdRenames.end() ? it->second : rawId;
        };

        // Units
        for (const auto& [defId, units] : ir.unit_definitions) {
            const std::string expr = formatUnitDefinition(units);
            if (!expr.empty()) {
                result.unitDefinitions[defId] = expr;
            }
        }
        if (!ir.time_units.empty()) result.unitDefaults["timeUnits"] = ir.time_units;
        if (!ir.substance_units.empty()) result.unitDefaults["substanceUnits"] = ir.substance_units;
        if (!ir.volume_units.empty()) result.unitDefaults["volumeUnits"] = ir.volume_units;
        if (!ir.area_units.empty()) result.unitDefaults["areaUnits"] = ir.area_units;
        if (!ir.length_units.empty()) result.unitDefaults["lengthUnits"] = ir.length_units;
        if (!ir.extent_units.empty()) result.unitDefaults["extentUnits"] = ir.extent_units;

        if (ir.level == 2) {
            for (const auto& [id, role] : std::map<std::string, std::string>{
                     {"time", "timeUnits"}, {"substance", "substanceUnits"},
                     {"volume", "volumeUnits"}, {"area", "areaUnits"},
                     {"length", "lengthUnits"}}) {
                if (result.unitDefaults.count(role) == 0 &&
                    result.unitDefinitions.count(id) != 0) {
                    result.unitDefaults[role] = id;
                }
            }
        }

        bool sawSubstantiveUnit = false;
        for (const auto& [defId, expr] : result.unitDefinitions) {
            if (defId != "substance" || expr != "item") {
                sawSubstantiveUnit = true;
                break;
            }
        }
        if (!sawSubstantiveUnit) {
            for (const auto& [role, unit] : result.unitDefaults) {
                if (role != "substanceUnits" || (unit != "substance" && unit != "item")) {
                    sawSubstantiveUnit = true;
                    break;
                }
            }
        }
        for (const auto& [cid, comp] : ir.compartments) {
            result.compartments.push_back(cid);
            result.compartmentSizes[cid] = comp.size;
            result.compartmentDimensions[cid] = static_cast<int>(std::round(comp.spatial_dimensions));
            result.parsedCompartments.emplace_back(
                cid, static_cast<int>(std::round(comp.spatial_dimensions)), comp.size);
            if (!comp.units.empty()) {
                result.compartmentUnits[cid] = comp.units;
                sawSubstantiveUnit = true;
            }
        }
        for (const auto& [pid, param] : ir.parameters) {
            const std::string emitted = emitId(pid);
            result.parameters[emitted] = param.value_set ? param.value : 0.0;
            if (!param.units.empty()) {
                result.parameterUnits[emitted] = param.units;
                sawSubstantiveUnit = true;
            }
        }
        for (const auto& [sid, sp] : ir.species) {
            std::string u = sp.substance_units;
            if (u.empty()) {
                if (auto it = rawMeta.rawSpeciesUnits.find(sid); it != rawMeta.rawSpeciesUnits.end()) {
                    u = it->second;
                }
            }
            if (!u.empty()) sawSubstantiveUnit = true;
        }
        if (ir.level == 2 && sawSubstantiveUnit &&
            result.unitDefaults.count("volumeUnits") == 0) {
            result.unitDefaults["volumeUnits"] = "litre";
        }

        // Dynamic rateRule / event targets
        std::unordered_set<std::string> rateRuleTargets;
        for (const auto& r : ir.rules) {
            if (r.type == "rate" && r.variable.has_value() && !r.variable->empty()) {
                rateRuleTargets.insert(*r.variable);
            }
        }
        std::unordered_set<std::string> eventTargets;
        for (const auto& ev : ir.events) {
            for (const auto& ea : ev.assignments) {
                if (!ea.variable.empty()) {
                    eventTargets.insert(ea.variable);
                }
            }
        }

        // Evaluate remaining initialAssignments on species/parameters using atomizer math evaluator
        std::unordered_map<std::string, double> initEnv;
        for (const auto& [cid, comp] : ir.compartments) {
            initEnv[cid] = comp.size;
        }
        for (const auto& [pid, val] : result.parameters) {
            initEnv[pid] = val;
        }
        for (const auto& [sid, sp] : ir.species) {
            const bool hasConc = sp.initial_concentration_set.value_or(false) &&
                                 !sp.initial_amount_set.value_or(false);
            initEnv[sid] = hasConc ? sp.initial_concentration : sp.initial_amount;
        }

        // Build species list in exact SBML order
        std::unordered_map<std::string, int> speciesIndices;
        std::unordered_map<std::string, std::string> speciesCompartments;
        std::unordered_map<std::string, double> speciesConcDivisors;
        std::unordered_map<std::string, bool> speciesHasOnlySubstanceMap;
        std::set<std::string> usedNames;

        int spIndex = 0;
        for (const auto& [sid, sp] : ir.species) {
            ++spIndex;
            speciesIndices[sid] = spIndex;
            const std::string rawName = sp.name.empty() ? sid : sp.name;
            const bool rawIsPattern = looksLikeBnglPattern(rawName);
            const std::string standardized = rawIsPattern ? trim(rawName) : sanitizeName(rawName);
            std::string body = rawIsPattern ? standardized : (standardized + "()");
            std::string uniqueKey = sp.compartment + "::" + body;
            if (!usedNames.insert(uniqueKey).second) {
                std::string base = sanitizeName(rawName) + "_" + sanitizeName(sid);
                if (base.empty()) base = "S_" + sanitizeName(sid);
                body = base + "()";
                uniqueKey = sp.compartment + "::" + body;
                std::size_t suffix = 2;
                while (!usedNames.insert(uniqueKey).second) {
                    body = base + "_" + std::to_string(suffix++) + "()";
                    uniqueKey = sp.compartment + "::" + body;
                }
            }
            std::string pattern;
            if (!sp.compartment.empty()) {
                pattern = "@" + sp.compartment + "::";
                speciesCompartments[sid] = sp.compartment;
            }
            const bool isDynamicBoundary = !sp.constant && sp.boundary_condition &&
                (rateRuleTargets.count(sid) != 0 || eventTargets.count(sid) != 0);
            if (sp.constant || (sp.boundary_condition && !isDynamicBoundary)) {
                pattern += '$';
            }
            pattern += body;

            std::string spUnit = sp.substance_units;
            if (spUnit.empty()) {
                if (auto it = rawMeta.rawSpeciesUnits.find(sid); it != rawMeta.rawSpeciesUnits.end()) {
                    spUnit = it->second;
                }
            }
            const bool initConc = sp.initial_concentration_set.value_or(false) &&
                                  !sp.initial_amount_set.value_or(false);
            const bool unitlessModel = spUnit.empty() && result.unitDefaults.empty();
            double compSize = 1.0;
            if (!sp.compartment.empty()) {
                if (auto cit = result.compartmentSizes.find(sp.compartment);
                    cit != result.compartmentSizes.end()) {
                    compSize = cit->second;
                }
            }
            double val = initConc ? sp.initial_concentration : sp.initial_amount;
            bool recordAsConc = initConc;
            if (initConc && unitlessModel) {
                val = sp.initial_concentration * compSize;
                recordAsConc = false;
            }
            speciesHasOnlySubstanceMap[sid] = sp.has_only_substance_units;
            if (!sp.has_only_substance_units && !sp.compartment.empty() &&
                std::abs(compSize - 1.0) > 1e-15) {
                speciesConcDivisors[sid] = compSize;
            }
            result.species.emplace_back(pattern, formatDouble(val));
            result.speciesUnits.push_back(spUnit);
            result.speciesInitialConcentrations.push_back(recordAsConc);
        }

        // Resolve remaining species/parameter initialAssignments
        for (const auto& ia : ir.initial_assignments) {
            if (ia.symbol.empty() || ia.math.empty()) {
                result.hasInitialAssignments = true;
                continue;
            }
            const std::string inlined =
                bng::atomizer::inline_sbml_functions(ia.math, ir.function_definitions);
            const auto valOpt = bng::atomizer::evaluate_static_arithmetic(
                inlined, initEnv, &ir.function_definitions);
            if (!valOpt.has_value() || !std::isfinite(*valOpt)) {
                result.hasInitialAssignments = true;
                continue;
            }
            const double val = *valOpt;
            initEnv[ia.symbol] = val;
            if (const auto spIt = speciesIndices.find(ia.symbol); spIt != speciesIndices.end()) {
                const std::size_t idx0 = static_cast<std::size_t>(spIt->second - 1);
                const bool hasOnlySub = speciesHasOnlySubstanceMap[ia.symbol];
                const auto compIt = speciesCompartments.find(ia.symbol);
                const double compSize = (compIt != speciesCompartments.end())
                    ? result.compartmentSizes.at(compIt->second) : 1.0;
                const bool unitlessModel =
                    result.speciesUnits[idx0].empty() && result.unitDefaults.empty();
                const bool usesConc = !hasOnlySub && compIt != speciesCompartments.end();
                if (usesConc && unitlessModel) {
                    result.species[idx0].second = formatDouble(val * compSize);
                    result.speciesInitialConcentrations[idx0] = false;
                } else if (usesConc) {
                    result.species[idx0].second = formatDouble(val);
                    result.speciesInitialConcentrations[idx0] = true;
                } else {
                    result.species[idx0].second = formatDouble(val);
                    result.speciesInitialConcentrations[idx0] = false;
                }
            } else if (result.parameters.count(emitId(ia.symbol)) != 0) {
                result.parameters[emitId(ia.symbol)] = val;
                result.parameterExpressions.erase(emitId(ia.symbol));
            }
        }

        // Check if atomize=true requested
        std::map<std::string, StructuredSpeciesName> structuredNames;
        bool useStructuredDialect = false;
        if (atomize) {
            if (ir.species.empty() && ir.reactions.empty()) {
                throw std::runtime_error(
                    "SBML atomize=true requires at least one species in the model");
            }
            useStructuredDialect = isStructuredBng2Dialect(ir, structuredNames);
        }

        // Run full bng::atomizer::atomize_sbml when needed (general atomization OR
        // verifying unlowered-construct lowering status for parse / parseString)
        std::optional<bng::atomizer::AtomizerResult> atomizerRes;
        const bool hasDelayHint = xml.find("delay") != std::string::npos;
        const bool needAtomizerCheck =
            (atomize && !useStructuredDialect) ||
            rejectUnsupportedFeatures ||
            !ir.events.empty() ||
            !ir.rules.empty() ||
            !ir.initial_assignments.empty() ||
            !ir.import_warnings.empty() ||
            hasDelayHint;
        if (needAtomizerCheck) {
            bng::atomizer::AtomizerOptions atomOpts = bng::atomizer::default_atomizer_options();
            atomOpts.atomize = atomize;
            atomOpts.quiet_mode = true;
            atomOpts.source_path = sourcePath;
            atomOpts.native_dae_runtime = false;
            atomizerRes = bng::atomizer::atomize_sbml(xml, atomOpts);
            for (const auto& pkg : atomizerRes->unsupported_packages) {
                if (rejectUnsupportedFeatures || pkg != "distrib") {
                    throw std::runtime_error(
                        "SBML package '" + pkg +
                        "' is not supported by native SbmlReader; "
                        "use bionetgen.from_sbml() for full SBML import");
                }
            }
            for (const auto& w : atomizerRes->import_warnings) {
                if (w.category.rfind("package:", 0) == 0 && w.severity == "dropped") {
                    const std::string pkg = w.category.substr(8);
                    if (rejectUnsupportedFeatures || pkg != "distrib") {
                        throw std::runtime_error(
                            "SBML package '" + pkg +
                            "' is not supported by native SbmlReader; "
                            "use bionetgen.from_sbml() for full SBML import");
                    }
                }
                if (w.category == "algebraicRule" && w.severity == "dropped") {
                    throw std::runtime_error(
                        "SBML algebraicRule is not supported by native SbmlReader; "
                        "use bionetgen.from_sbml() for full SBML import");
                }
                if (w.category == "delay" && w.severity == "dropped") {
                    result.hasDelays = true;
                }
                if (w.category == "event" && w.severity == "dropped") {
                    result.hasUnsupportedEvents = true;
                }
                if (w.category == "initialAssignment" && w.severity == "dropped") {
                    result.hasInitialAssignments = true;
                }
            }
        }

        // Assignment rules -> observables (groups) or functions
        std::unordered_set<std::string> assignmentRuleSpecies;
        std::unordered_set<std::string> assignmentRuleVariables;
        std::unordered_map<std::string, std::string> linearRuleSubs;
        std::unordered_map<std::string, std::string> scaledLinearRuleSubs;
        std::unordered_set<std::string> excludedLinearIds;
        for (const auto& [cid, _] : result.compartmentSizes) excludedLinearIds.insert(cid);
        for (const auto& [pid, _] : result.parameters) excludedLinearIds.insert(pid);

        int groupIndex = 0;
        int nextFnIdx = 1;
        std::set<std::string> emittedGroupNames;
        std::vector<std::pair<std::string, int>> referencedSpeciesGroups;

        struct PendingAssignRule {
            std::string var;
            std::string exprText;
            std::set<std::string> symbols;
        };
        std::vector<PendingAssignRule> pendingAssignRules;
        std::unordered_map<std::string, std::size_t> assignRuleIdxByVar;
        for (const auto& rule : ir.rules) {
            if (rule.type != "assignment" || !rule.variable.has_value() || rule.variable->empty()) {
                continue;
            }
            const std::string& var = *rule.variable;
            assignmentRuleVariables.insert(var);
            if (speciesIndices.count(var) != 0) {
                assignmentRuleSpecies.insert(var);
            }
            std::string exprText = rule.math;
            if (!rejectUnsupportedFeatures) {
                if (auto rawIt = rawMeta.rawAssignRuleFormulas.find(var);
                    rawIt != rawMeta.rawAssignRuleFormulas.end()) {
                    if (rawIt->second.find("delay(") != std::string::npos ||
                        rawIt->second.find("rateOf(") != std::string::npos ||
                        rawIt->second.find("distrib_") != std::string::npos) {
                        exprText = rawIt->second;
                    }
                }
            }
            exprText = bng::atomizer::inline_sbml_functions(exprText, ir.function_definitions);
            std::set<std::string> syms;
            if (auto ast = bng::atomizer::parse_math_expr(exprText)) {
                syms = bng::atomizer::collect_symbols(ast);
            }
            const std::size_t idx = pendingAssignRules.size();
            assignRuleIdxByVar.emplace(var, idx);
            pendingAssignRules.push_back(PendingAssignRule{var, std::move(exprText), std::move(syms)});
        }

        // Kahn topological sort with min-heap tie-break by original XML order
        std::vector<std::vector<std::size_t>> ruleDependents(pendingAssignRules.size());
        std::vector<std::size_t> ruleInDegree(pendingAssignRules.size(), 0);
        for (std::size_t i = 0; i < pendingAssignRules.size(); ++i) {
            std::unordered_set<std::size_t> seenDeps;
            for (const auto& sym : pendingAssignRules[i].symbols) {
                if (sym == pendingAssignRules[i].var) continue;
                const auto depIt = assignRuleIdxByVar.find(sym);
                if (depIt == assignRuleIdxByVar.end() || depIt->second == i) continue;
                if (seenDeps.insert(depIt->second).second) {
                    ruleDependents[depIt->second].push_back(i);
                    ++ruleInDegree[i];
                }
            }
        }
        std::priority_queue<std::size_t, std::vector<std::size_t>, std::greater<std::size_t>> readyRules;
        for (std::size_t i = 0; i < pendingAssignRules.size(); ++i) {
            if (ruleInDegree[i] == 0) readyRules.push(i);
        }
        std::vector<std::size_t> orderedAssignRuleIndices;
        orderedAssignRuleIndices.reserve(pendingAssignRules.size());
        std::vector<bool> scheduledRules(pendingAssignRules.size(), false);
        while (!readyRules.empty()) {
            const std::size_t u = readyRules.top();
            readyRules.pop();
            orderedAssignRuleIndices.push_back(u);
            scheduledRules[u] = true;
            for (const std::size_t v : ruleDependents[u]) {
                if (--ruleInDegree[v] == 0) readyRules.push(v);
            }
        }
        for (std::size_t i = 0; i < pendingAssignRules.size(); ++i) {
            if (!scheduledRules[i]) orderedAssignRuleIndices.push_back(i);
        }

        for (const std::size_t rIdx : orderedAssignRuleIndices) {
            const std::string& var = pendingAssignRules[rIdx].var;
            const std::string& exprText = pendingAssignRules[rIdx].exprText;
            const auto& syms = pendingAssignRules[rIdx].symbols;
            const bool referencesAssignmentRuleSpecies =
                assignmentRuleSpecies.count(var) != 0 ||
                std::any_of(syms.begin(), syms.end(), [&](const std::string& s) {
                    return assignmentRuleSpecies.count(s) != 0;
                });

            std::map<int, int> linearWeights;
            if (!referencesAssignmentRuleSpecies &&
                tryParseLinearSpeciesCombination(exprText, speciesIndices, excludedLinearIds, linearWeights)) {
                std::ostringstream gline;
                const std::string gname = emitId(var);
                result.parameters.erase(gname);
                result.parameterExpressions.erase(gname);
                emittedGroupNames.insert(gname);
                ++groupIndex;
                gline << groupIndex << ' ' << gname << ' ';
                bool first = true;
                bool referencesScaledSpecies = false;
                for (const auto& [spIdx, w] : linearWeights) {
                    if (!first) gline << ',';
                    first = false;
                    if (w > 1) gline << w << '*';
                    gline << spIdx;
                }
                result.rawGroupLines.push_back(gline.str());

                std::unordered_map<int, std::string> idxToSid;
                for (const auto& [sid, idx] : speciesIndices) {
                    idxToSid[idx] = sid;
                }
                for (const auto& [spIdx, _] : linearWeights) {
                    const auto sidIt = idxToSid.find(spIdx);
                    if (sidIt != idxToSid.end() &&
                        speciesConcDivisors.find(sidIt->second) != speciesConcDivisors.end()) {
                        referencesScaledSpecies = true;
                        break;
                    }
                }

                if (referencesScaledSpecies) {
                    std::unordered_map<std::string, std::string> ruleSubs = reservedIdRenames;
                    for (const auto& [spIdx, _] : linearWeights) {
                        const auto sidIt = idxToSid.find(spIdx);
                        if (sidIt == idxToSid.end()) continue;
                        const std::string& sid = sidIt->second;
                        std::string gid = emitId(sid);
                        if (result.parameters.count(gid) != 0 || gid == gname) {
                            gid = "__sbml_sp_" + gid;
                        }
                        if (emittedGroupNames.insert(gid).second) {
                            ++groupIndex;
                            std::ostringstream sgline;
                            sgline << groupIndex << ' ' << gid << ' ' << spIdx;
                            result.rawGroupLines.push_back(sgline.str());
                        }
                        if (const auto divIt = speciesConcDivisors.find(sid);
                            divIt != speciesConcDivisors.end()) {
                            ruleSubs[sid] = "(" + gid + "/" + formatDouble(divIt->second) + ")";
                        } else if (gid != sid) {
                            ruleSubs[sid] = gid;
                        }
                    }
                    std::string scaledExpr = substituteIdentifiersAst(exprText, ruleSubs);
                    scaledExpr = bng::atomizer::convert_math_expression(scaledExpr);
                    const std::string fnName = "__sbml_rule_" + gname;
                    result.functions.emplace_back(fnName, scaledExpr);
                    result.rawFunctionLines.push_back(
                        std::to_string(nextFnIdx++) + " " + fnName + "() " + scaledExpr);
                    linearRuleSubs[var] = fnName + "()";
                    linearRuleSubs[gname] = fnName + "()";
                    scaledLinearRuleSubs[var] = fnName + "()";
                    scaledLinearRuleSubs[gname] = fnName + "()";
                } else if (linearWeights.size() == 1 && linearWeights.begin()->second == 1) {
                    const int targetIdx = linearWeights.begin()->first;
                    const auto sidIt = idxToSid.find(targetIdx);
                    if (sidIt != idxToSid.end() && !sidIt->second.empty()) {
                        std::string rep = emitId(sidIt->second);
                        if (result.parameters.count(rep) != 0) rep = "__sbml_sp_" + rep;
                        linearRuleSubs[var] = rep;
                    }
                }
                continue;
            }

            // Substitute species/compartments/renames for function body
            std::unordered_map<std::string, std::string> fnSubs = reservedIdRenames;
            for (const auto& [rName, rSub] : scaledLinearRuleSubs) {
                if (fnSubs.count(rName) == 0) fnSubs[rName] = rSub;
            }
            for (const auto& [cid, csz] : result.compartmentSizes) {
                if (speciesIndices.count(cid) == 0 && result.parameters.count(emitId(cid)) == 0) {
                    fnSubs[cid] = formatDouble(csz);
                }
            }
            for (const auto& [sid, spIdx] : speciesIndices) {
                if (exprText.find(sid) != std::string::npos) {
                    std::string gid = emitId(sid);
                    if (result.parameters.count(gid) != 0) gid = "__sbml_sp_" + gid;
                    if (auto ast = bng::atomizer::parse_math_expr(exprText)) {
                        if (bng::atomizer::collect_symbols(ast).count(sid) != 0) {
                            referencedSpeciesGroups.emplace_back(gid, spIdx);
                            if (const auto divIt = speciesConcDivisors.find(sid);
                                divIt != speciesConcDivisors.end()) {
                                fnSubs[sid] = "(" + gid + "/" + formatDouble(divIt->second) + ")";
                            } else if (gid != sid) {
                                fnSubs[sid] = gid;
                            }
                        }
                    }
                }
            }
            std::string fnBody = substituteIdentifiersAst(exprText, fnSubs);
            if (fnBody.find("delay(") == std::string::npos &&
                fnBody.find("rateOf(") == std::string::npos &&
                fnBody.find("distrib_") == std::string::npos) {
                fnBody = bng::atomizer::convert_math_expression(fnBody);
            }
            const std::string fnName = emitId(var);
            result.parameters.erase(fnName);
            result.parameterExpressions.erase(fnName);
            result.functions.emplace_back(fnName, fnBody);
            result.rawFunctionLines.push_back(
                std::to_string(nextFnIdx++) + " " + fnName + "() " + fnBody);
        }

        // Structured BNG2 dialect species override
        std::map<std::string, std::string> structuredGroupNames;
        if (useStructuredDialect) {
            std::map<std::string, StructuredMoleculeType> moleculeTypes;
            for (const auto& [id, parsed] : structuredNames) {
                for (const auto& mol : parsed.molecules) moleculeTypes[mol];
                if (!parsed.state.empty()) {
                    moleculeTypes[parsed.molecules.front()].states.insert("0");
                    moleculeTypes[parsed.molecules.front()].states.insert(parsed.state);
                }
                for (std::size_t i = 1; i < parsed.molecules.size(); ++i) {
                    const auto& l = parsed.molecules[i - 1];
                    const auto& r = parsed.molecules[i];
                    moleculeTypes[l].sites.insert(lowerAscii(r));
                    moleculeTypes[r].sites.insert(lowerAscii(l));
                }
            }
            std::vector<std::pair<std::string, std::string>> newSpecies;
            for (const auto& [id, sp] : ir.species) {
                const std::size_t idx0 = static_cast<std::size_t>(speciesIndices.at(id) - 1);
                std::string pattern;
                if (!sp.compartment.empty()) pattern = "@" + sp.compartment + "::";
                if (sp.constant || sp.boundary_condition) pattern += '$';
                pattern += renderStructuredSpecies(structuredNames.at(id), moleculeTypes);
                newSpecies.emplace_back(std::move(pattern), result.species[idx0].second);
                std::string gname = sanitizeName(sp.name.empty() ? id : sp.name);
                if (!sp.compartment.empty()) gname += "_" + sanitizeName(sp.compartment);
                structuredGroupNames[id] = gname;
            }
            result.species = std::move(newSpecies);
        } else if (atomize && atomizerRes.has_value() && atomizerRes->success &&
                   atomizerRes->sct.has_value()) {
            // Update species patterns from full modern atomizer when not structured BNG2 dialect
            const auto& sct = *atomizerRes->sct;
            for (const auto& [sid, sp] : ir.species) {
                const auto spIt = speciesIndices.find(sid);
                const auto sctIt = sct.entries.find(sid);
                if (spIt != speciesIndices.end() && sctIt != sct.entries.end() &&
                    !sctIt->second.structure.empty()) {
                    const std::size_t idx0 = static_cast<std::size_t>(spIt->second - 1);
                    std::string pat;
                    if (!sp.compartment.empty()) pat = "@" + sp.compartment + "::";
                    if (sp.constant || (sp.boundary_condition &&
                        rateRuleTargets.count(sid) == 0 && eventTargets.count(sid) == 0)) {
                        pat += '$';
                    }
                    pat += sctIt->second.structure;
                    result.species[idx0].first = std::move(pat);
                }
            }
        }

        // Reactions
        int rxnIndex = 0;
        int generatedFnIdx = 1;
        const auto isDynamicStoichRef = [&](const bng::atomizer::SBMLSpeciesReference& ref) {
            if (!ref.stoichiometry_math.empty()) return true;
            if (ref.id.has_value() && !ref.id->empty()) {
                const std::string& refId = *ref.id;
                if (assignmentRuleVariables.count(refId) != 0 ||
                    rateRuleTargets.count(refId) != 0 ||
                    eventTargets.count(refId) != 0) {
                    return true;
                }
            }
            return false;
        };
        for (const auto& [rid, rxn] : ir.reactions) {
            bool hasDynamicStoich = false;
            for (const auto& ref : rxn.reactants) {
                if (isDynamicStoichRef(ref)) {
                    hasDynamicStoich = true;
                    break;
                }
            }
            if (!hasDynamicStoich) {
                for (const auto& ref : rxn.products) {
                    if (isDynamicStoichRef(ref)) {
                        hasDynamicStoich = true;
                        break;
                    }
                }
            }

            std::vector<int> reactantIndices;
            std::vector<std::string> reactantIds;
            std::vector<int> productIndices;
            std::vector<std::string> productIds;

            const auto collectRefs = [&](const std::vector<bng::atomizer::SBMLSpeciesReference>& refs,
                                         std::vector<int>& indices,
                                         std::vector<std::string>& ids) {
                for (const auto& ref : refs) {
                    const auto found = speciesIndices.find(ref.species);
                    if (found == speciesIndices.end()) {
                        throw std::runtime_error("SBML reaction references unknown species '" + ref.species + "'");
                    }
                    int count = 1;
                    if (!ref.variable_stoichiometry && !isDynamicStoichRef(ref)) {
                        const double rounded = std::round(ref.stoichiometry);
                        if (!std::isfinite(ref.stoichiometry) || ref.stoichiometry < 1.0 ||
                            std::abs(ref.stoichiometry - rounded) > 1e-9) {
                            throw std::runtime_error(
                                "SBML stoichiometry must be a finite positive integer");
                        }
                        count = static_cast<int>(rounded);
                        if (count > kMaxStoichiometry) {
                            throw std::runtime_error(
                                "SBML stoichiometry exceeds maximum supported repetition limit (" +
                                std::to_string(kMaxStoichiometry) + ")");
                        }
                    }
                    for (int c = 0; c < count; ++c) {
                        indices.push_back(found->second);
                        ids.push_back(ref.species);
                    }
                }
            };
            collectRefs(rxn.reactants, reactantIndices, reactantIds);
            collectRefs(rxn.products, productIndices, productIds);

            if (!rxn.kinetic_law.has_value() || rxn.kinetic_law->math.empty()) {
                throw std::runtime_error("reaction '" + rid + "' has no kinetic law");
            }

            bool absoluteFlux = hasDynamicStoich || hasTotalRateAnnotationXml(rxn.annotation_xml);
            if (!absoluteFlux) {
                for (const auto& rId : reactantIds) {
                    if (assignmentRuleSpecies.count(rId) != 0) {
                        absoluteFlux = true;
                        break;
                    }
                }
            }

            std::unordered_map<std::string, std::string> idSubs = reservedIdRenames;
            std::unordered_set<std::string> localParamNames;
            for (const auto& lp : rxn.kinetic_law->local_parameters) {
                localParamNames.insert(lp.id);
                const std::string valStr = formatDouble(lp.value);
                idSubs[lp.id] = lp.value < 0.0 ? ("(" + valStr + ")") : valStr;
            }
            for (const auto& [cid, csz] : result.compartmentSizes) {
                if (idSubs.count(cid) == 0 && speciesIndices.count(cid) == 0 &&
                    assignmentRuleVariables.count(cid) == 0 &&
                    result.parameters.count(emitId(cid)) == 0) {
                    idSubs[cid] = formatDouble(csz);
                }
            }
            for (const auto& [rName, rSub] : linearRuleSubs) {
                if (idSubs.count(rName) == 0) idSubs[rName] = rSub;
            }
            for (const auto& asp : assignmentRuleSpecies) {
                if (idSubs.count(asp) == 0) idSubs[asp] = emitId(asp) + "()";
            }

            std::string expandedLaw = bng::atomizer::inline_sbml_functions(
                rxn.kinetic_law->math, ir.function_definitions);
            expandedLaw = bng::atomizer::convert_math_expression(expandedLaw);
            expandedLaw = substituteIdentifiersAst(expandedLaw, idSubs);

            std::string strippedRate;
            if (!absoluteFlux) {
                std::vector<std::string> stripIds;
                stripIds.reserve(reactantIds.size());
                for (const auto& rId : reactantIds) {
                    stripIds.push_back(localParamNames.count(rId) == 0 ? emitId(rId) : rId);
                }
                if (!tryStripReactantFactorsAst(expandedLaw, stripIds, strippedRate)) {
                    absoluteFlux = true;
                }
            }

            std::string finalRate = absoluteFlux ? expandedLaw : strippedRate;
            const auto applySpeciesSubs = [&](std::string expr) {
                if (auto ast = bng::atomizer::parse_math_expr(expr)) {
                    const auto usedSyms = bng::atomizer::collect_symbols(ast);
                    std::unordered_map<std::string, std::string> postSubs;
                    for (const auto& [sid, spIdx] : speciesIndices) {
                        if (assignmentRuleSpecies.count(sid) != 0) continue;
                        const std::string emittedSp = emitId(sid);
                        if (usedSyms.count(emittedSp) == 0 && usedSyms.count(sid) == 0) continue;
                        std::string gid = emittedSp;
                        if (result.parameters.count(gid) != 0) gid = "__sbml_sp_" + gid;
                        referencedSpeciesGroups.emplace_back(gid, spIdx);
                        if (const auto divIt = speciesConcDivisors.find(sid);
                            divIt != speciesConcDivisors.end()) {
                            postSubs[emittedSp] = "(" + gid + "/" + formatDouble(divIt->second) + ")";
                            postSubs[sid] = postSubs[emittedSp];
                        } else if (gid != emittedSp) {
                            postSubs[emittedSp] = gid;
                        }
                    }
                    if (!postSubs.empty()) {
                        expr = substituteIdentifiersAst(expr, postSubs);
                    }
                }
                return expr;
            };
            finalRate = applySpeciesSubs(std::move(finalRate));

            if (hasDynamicStoich) {
                const auto resolveStoichExpr = [&](const bng::atomizer::SBMLSpeciesReference& ref) {
                    if (!ref.stoichiometry_math.empty()) {
                        std::string sExpr = bng::atomizer::inline_sbml_functions(
                            ref.stoichiometry_math, ir.function_definitions);
                        sExpr = bng::atomizer::convert_math_expression(sExpr);
                        sExpr = substituteIdentifiersAst(sExpr, idSubs);
                        return applySpeciesSubs(std::move(sExpr));
                    }
                    if (isDynamicStoichRef(ref) && ref.id.has_value() && !ref.id->empty()) {
                        const std::string& refId = *ref.id;
                        if (const auto lIt = linearRuleSubs.find(refId); lIt != linearRuleSubs.end()) {
                            return lIt->second;
                        }
                        if (assignmentRuleVariables.count(refId) != 0) {
                            return emitId(refId) + "()";
                        }
                        return emitId(refId);
                    }
                    return formatDouble(ref.stoichiometry);
                };
                const std::string& rxnId = rid;
                const auto emitPerSpecies = [&](int reactantSp, int productSp, const std::string& stoichExpr) {
                    ++rxnIndex;
                    result.absoluteFluxReactionIndices.insert(static_cast<std::size_t>(rxnIndex));
                    const std::string rate = (stoichExpr == "1")
                        ? finalRate
                        : "((" + stoichExpr + ")*(" + finalRate + "))";
                    std::ostringstream rline;
                    rline << rxnIndex << ' ' << reactantSp << ' ' << productSp << ' ' << rate;
                    if (!rxnId.empty()) rline << " #" << rxnId;
                    result.reactions.push_back(rline.str());
                };
                for (const auto& ref : rxn.reactants) {
                    emitPerSpecies(speciesIndices.at(ref.species), 0, resolveStoichExpr(ref));
                }
                for (const auto& ref : rxn.products) {
                    emitPerSpecies(0, speciesIndices.at(ref.species), resolveStoichExpr(ref));
                }
                continue;
            }

            ++rxnIndex;
            if (absoluteFlux) {
                result.absoluteFluxReactionIndices.insert(static_cast<std::size_t>(rxnIndex));
            } else {
                double totalDivisor = 1.0;
                for (const auto& rId : reactantIds) {
                    if (const auto it = speciesConcDivisors.find(rId); it != speciesConcDivisors.end()) {
                        totalDivisor *= it->second;
                    }
                }
                if (!result.compartmentSizes.empty()) {
                    double bngUnitFactor = 1.0;
                    if (!reactantIds.empty()) {
                        std::vector<compile::ReactantCompartment> reactantComps;
                        for (const auto& rId : reactantIds) {
                            const auto compIt = speciesCompartments.find(rId);
                            if (compIt == speciesCompartments.end()) continue;
                            reactantComps.push_back({
                                result.compartmentDimensions.at(compIt->second),
                                result.compartmentSizes.at(compIt->second)});
                        }
                        if (const auto uf = compile::reactantUnitConversionFactor(reactantComps);
                            uf.has_value()) {
                            bngUnitFactor = *uf;
                        }
                    } else if (!productIds.empty()) {
                        std::string prodComp;
                        bool allSame = true;
                        for (const auto& pId : productIds) {
                            const auto compIt = speciesCompartments.find(pId);
                            if (compIt == speciesCompartments.end() || compIt->second.empty()) {
                                allSame = false;
                                break;
                            }
                            if (prodComp.empty()) prodComp = compIt->second;
                            else if (prodComp != compIt->second) { allSame = false; break; }
                        }
                        if (allSame && !prodComp.empty()) {
                            bngUnitFactor = result.compartmentSizes.at(prodComp);
                        }
                    }
                    totalDivisor *= bngUnitFactor;
                }
                if (std::abs(totalDivisor - 1.0) > 1e-15) {
                    finalRate = "(" + finalRate + ")/" + formatDouble(totalDivisor);
                }
            }

            if (useStructuredDialect) {
                std::map<int, int> counts;
                for (int idx : reactantIndices) ++counts[idx];
                if (counts.size() < reactantIndices.size()) {
                    if (reactantIndices.size() != 2 || counts.size() != 1 || finalRate.empty()) {
                        throw std::runtime_error(
                            "SBML atomize=true supports only binary duplicate-reactant symmetry factors");
                    }
                    const std::string fnName = "functionRate" + std::to_string(generatedFnIdx++);
                    const bool simpleRate = std::all_of(finalRate.begin(), finalRate.end(), [](unsigned char ch) {
                        return std::isalnum(ch) != 0 || ch == '_' || ch == '.';
                    });
                    const std::string doubled = simpleRate ? (finalRate + "*2") : ("(" + finalRate + ")*2");
                    result.functions.emplace_back(fnName, doubled);
                    result.rawFunctionLines.push_back(
                        std::to_string(nextFnIdx++) + " " + fnName + "() " + doubled);
                    finalRate = "0.5*" + fnName;
                }
            }

            std::ostringstream rline;
            rline << rxnIndex << ' ' << indexList(reactantIndices) << ' '
                  << indexList(productIndices) << ' ' << finalRate;
            if (!rid.empty()) rline << " #" << rid;
            result.reactions.push_back(rline.str());
        }

        // Synthetic reactions for rateRules when lowerRateRulesToReactions == true
        bool hasAnyRateRule = false;
        for (const auto& rule : ir.rules) {
            if (rule.type != "rate" || !rule.variable.has_value() || rule.variable->empty()) {
                continue;
            }
            hasAnyRateRule = true;
            if (!lowerRateRulesToReactions) {
                continue;
            }
            const auto spIt = speciesIndices.find(*rule.variable);
            if (spIt == speciesIndices.end()) {
                result.hasRateRules = true;
                continue;
            }
            std::unordered_map<std::string, std::string> rrSubs = reservedIdRenames;
            for (const auto& [cid, csz] : result.compartmentSizes) {
                if (speciesIndices.count(cid) == 0 && result.parameters.count(emitId(cid)) == 0) {
                    rrSubs[cid] = formatDouble(csz);
                }
            }
            for (const auto& [sid, sIdx] : speciesIndices) {
                std::string gid = emitId(sid);
                if (result.parameters.count(gid) != 0) gid = "__sbml_sp_" + gid;
                if (auto ast = bng::atomizer::parse_math_expr(rule.math)) {
                    if (bng::atomizer::collect_symbols(ast).count(sid) != 0) {
                        referencedSpeciesGroups.emplace_back(gid, sIdx);
                        if (const auto divIt = speciesConcDivisors.find(sid);
                            divIt != speciesConcDivisors.end()) {
                            rrSubs[sid] = "(" + gid + "/" + formatDouble(divIt->second) + ")";
                        } else if (gid != sid) {
                            rrSubs[sid] = gid;
                        }
                    }
                }
            }
            std::string rateExpr = bng::atomizer::inline_sbml_functions(rule.math, ir.function_definitions);
            rateExpr = bng::atomizer::convert_math_expression(rateExpr);
            rateExpr = substituteIdentifiersAst(rateExpr, rrSubs);
            const auto spObjIt = ir.species.find(*rule.variable);
            if (spObjIt != ir.species.end() && !spObjIt->second.has_only_substance_units &&
                !spObjIt->second.compartment.empty()) {
                const double csz = result.compartmentSizes.at(spObjIt->second.compartment);
                if (std::abs(csz - 1.0) > 1e-15) {
                    rateExpr = "((" + formatDouble(csz) + ")*(" + rateExpr + "))";
                }
            }
            ++rxnIndex;
            result.absoluteFluxReactionIndices.insert(static_cast<std::size_t>(rxnIndex));
            std::ostringstream rline;
            rline << rxnIndex << " 0 " << spIt->second << ' ' << rateExpr << " #rateRule_" << *rule.variable;
            result.reactions.push_back(rline.str());
        }
        result.hasRateRules = lowerRateRulesToReactions ? false : hasAnyRateRule;

        // Groups
        if (useStructuredDialect) {
            result.rawGroupLines.clear();
            int sgIdx = 0;
            std::set<std::string> emittedStructGroups;
            for (const auto& [sid, _] : ir.species) {
                ++sgIdx;
                const std::string& gname = structuredGroupNames.at(sid);
                emittedStructGroups.insert(gname);
                result.rawGroupLines.push_back(
                    std::to_string(sgIdx) + " " + gname + " " + std::to_string(speciesIndices.at(sid)));
            }
            for (const auto& [gname, spIdx] : referencedSpeciesGroups) {
                if (emittedStructGroups.insert(gname).second) {
                    ++sgIdx;
                    result.rawGroupLines.push_back(
                        std::to_string(sgIdx) + " " + gname + " " + std::to_string(spIdx));
                }
            }
        } else {
            for (const auto& [gname, spIdx] : referencedSpeciesGroups) {
                if (assignmentRuleSpecies.count(gname) == 0 &&
                    emittedGroupNames.insert(gname).second) {
                    ++groupIndex;
                    result.rawGroupLines.push_back(
                        std::to_string(groupIndex) + " " + gname + " " + std::to_string(spIdx));
                }
            }
        }

        // Events
        for (const auto& ev : ir.events) {
            NetReader::ParseResult::ParsedEvent parsedEv;
            parsedEv.id = ev.id;
            parsedEv.initialValue = ev.trigger_initial_value.value_or(false);
            parsedEv.persistent = ev.trigger_persistent.value_or(true);
            parsedEv.useValuesFromTriggerTime = ev.use_values_from_trigger_time;

            std::unordered_map<std::string, std::string> evSubs = reservedIdRenames;
            for (const auto& [cid, csz] : result.compartmentSizes) {
                if (speciesIndices.count(cid) == 0 && result.parameters.count(emitId(cid)) == 0) {
                    evSubs[cid] = formatDouble(csz);
                }
            }
            for (const auto& [sid, spIdx] : speciesIndices) {
                std::string gid = emitId(sid);
                if (result.parameters.count(gid) != 0) gid = "__sbml_sp_" + gid;
                if (const auto divIt = speciesConcDivisors.find(sid);
                    divIt != speciesConcDivisors.end()) {
                    evSubs[sid] = "(" + gid + "/" + formatDouble(divIt->second) + ")";
                } else if (gid != sid) {
                    evSubs[sid] = gid;
                }
                referencedSpeciesGroups.emplace_back(gid, spIdx);
            }

            if (!ev.trigger.empty()) {
                std::string trig = bng::atomizer::inline_sbml_functions(ev.trigger, ir.function_definitions);
                trig = bng::atomizer::convert_math_expression(trig);
                parsedEv.trigger = substituteIdentifiersAst(trig, evSubs);
            }
            if (ev.delay.has_value() && !ev.delay->empty()) {
                std::string dStr = bng::atomizer::inline_sbml_functions(*ev.delay, ir.function_definitions);
                dStr = bng::atomizer::convert_math_expression(dStr);
                dStr = substituteIdentifiersAst(dStr, evSubs);
                const auto dVal = bng::atomizer::evaluate_static_arithmetic(dStr, initEnv, &ir.function_definitions);
                if (!dVal.has_value() || *dVal != 0.0) {
                    parsedEv.delay = dStr;
                }
            }
            if (ev.priority.has_value() && !ev.priority->empty()) {
                std::string pStr = bng::atomizer::inline_sbml_functions(*ev.priority, ir.function_definitions);
                pStr = bng::atomizer::convert_math_expression(pStr);
                parsedEv.priority = substituteIdentifiersAst(pStr, evSubs);
            }
            for (const auto& ea : ev.assignments) {
                std::string rhs = bng::atomizer::inline_sbml_functions(ea.math, ir.function_definitions);
                rhs = bng::atomizer::convert_math_expression(rhs);
                rhs = substituteIdentifiersAst(rhs, evSubs);
                if (const auto spIt = speciesIndices.find(ea.variable); spIt != speciesIndices.end()) {
                    std::string gid = emitId(ea.variable);
                    if (result.parameters.count(gid) != 0) gid = "__sbml_sp_" + gid;
                    if (const auto divIt = speciesConcDivisors.find(ea.variable);
                        divIt != speciesConcDivisors.end()) {
                        rhs = "((" + formatDouble(divIt->second) + ")*(" + rhs + "))";
                    }
                    parsedEv.assignments.emplace_back(gid, std::move(rhs));
                } else {
                    parsedEv.assignments.emplace_back(emitId(ea.variable), std::move(rhs));
                }
            }
            result.events.push_back(std::move(parsedEv));
        }

        // networkFromParsedData() cannot import parseResult.events directly, so
        // hasEvents must remain true whenever events are present so ActionDispatch
        // routes event-bearing SBML files through bng::atomizer::atomize_sbml.
        if (atomizerRes.has_value() && atomizerRes->success) {
            result.hasFunctionDefinitions = false;
        }
        result.hasEvents = !result.events.empty() || result.hasUnsupportedEvents;

        if (rejectUnsupportedFeatures) {
            if (result.hasRateRules) {
                throw std::runtime_error(
                    "SBML rateRule is not supported by native SbmlReader; "
                    "use bionetgen.from_sbml() for full SBML import");
            }
            if (result.hasInitialAssignments) {
                throw std::runtime_error(
                    "SBML initialAssignment is not supported by native SbmlReader; "
                    "use bionetgen.from_sbml() for full SBML import");
            }
            if (result.hasUnsupportedEvents) {
                throw std::runtime_error(
                    "SBML events are not supported by native SbmlReader; "
                    "use bionetgen.from_sbml() for full SBML import");
            }
            if (result.hasFunctionDefinitions) {
                throw std::runtime_error(
                    "SBML functionDefinition is not supported by native SbmlReader; "
                    "use bionetgen.from_sbml() for full SBML import");
            }
            if (result.hasDelays) {
                throw std::runtime_error(
                    "SBML delays are not supported by native SbmlReader; "
                    "use bionetgen.from_sbml() for full SBML import");
            }
        }

        result.success = true;
    } catch (const std::exception& error) {
        result.error = error.what();
    }
    return result;
}

}  // namespace

NetReader::ParseResult SbmlReader::parse(
    const std::filesystem::path& filepath, bool atomize) {
#ifdef BNG3_HOSTED_PROFILE
    (void)filepath;
    (void)atomize;
    NetReader::ParseResult result;
    result.fromSbml = true;
    result.error = "HOST_FS_UNSUPPORTED: SbmlReader::parse(path) is disabled in hosted profile; use parseString()";
    return result;
#else
    std::ifstream in(filepath, std::ios::binary);
    if (!in) {
        NetReader::ParseResult result;
        result.fromSbml = true;
        result.error = "Failed to parse SBML: cannot open file " + filepath.string();
        return result;
    }
    std::string xml((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    return parseSbmlImpl(
        xml, atomize, /*rejectUnsupportedFeatures=*/false,
        /*lowerRateRulesToReactions=*/false, filepath.string());
#endif
}

NetReader::ParseResult SbmlReader::parseString(
    const std::string& xml, bool atomize, bool rejectUnsupportedFeatures) {
    return parseSbmlImpl(
        xml, atomize, rejectUnsupportedFeatures,
        /*lowerRateRulesToReactions=*/true, std::nullopt);
}

std::string SbmlReader::toBnglString(const NetReader::ParseResult& parsed) {
    if (!parsed.success) {
        return {};
    }
    std::ostringstream out;
    out << "begin model\n";

    if (!parsed.parameters.empty() || !parsed.parameterExpressions.empty()) {
        out << "begin parameters\n";
        for (const auto& [name, val] : parsed.parameters) {
            const auto exprIt = parsed.parameterExpressions.find(name);
            if (exprIt != parsed.parameterExpressions.end() && !exprIt->second.empty()) {
                out << "  " << name << " " << exprIt->second << "\n";
            } else {
                out << "  " << name << " " << std::setprecision(17) << val << "\n";
            }
        }
        out << "end parameters\n";
    }

    if (!parsed.compartments.empty()) {
        out << "begin compartments\n";
        for (const auto& compId : parsed.compartments) {
            const int dim = parsed.compartmentDimensions.count(compId)
                ? parsed.compartmentDimensions.at(compId) : 3;
            const double size = parsed.compartmentSizes.count(compId)
                ? parsed.compartmentSizes.at(compId) : 1.0;
            out << "  " << compId << " " << dim << " " << std::setprecision(17) << size << "\n";
        }
        out << "end compartments\n";
    }

    if (!parsed.rawMoleculeTypeLines.empty()) {
        out << "begin molecule types\n";
        for (const auto& line : parsed.rawMoleculeTypeLines) {
            out << "  " << line << "\n";
        }
        out << "end molecule types\n";
    } else if (!parsed.species.empty()) {
        std::set<std::string> molDefs;
        for (const auto& [pat, amt] : parsed.species) {
            (void)amt;
            std::string body = pat;
            const auto colonPos = body.find("::");
            if (colonPos != std::string::npos) body = body.substr(colonPos + 2);
            if (!body.empty() && body.front() == '$') body.erase(body.begin());
            const auto lparen = body.find('(');
            if (lparen != std::string::npos) {
                const auto name = body.substr(0, lparen);
                if (!name.empty()) molDefs.insert(name + "()");
            }
        }
        if (!molDefs.empty()) {
            out << "begin molecule types\n";
            for (const auto& m : molDefs) out << "  " << m << "\n";
            out << "end molecule types\n";
        }
    }

    if (!parsed.species.empty()) {
        out << "begin seed species\n";
        for (const auto& [pat, amt] : parsed.species) {
            out << "  " << pat << " " << amt << "\n";
        }
        out << "end seed species\n";
    }

    if (!parsed.rawGroupLines.empty() || !parsed.observables.empty()) {
        out << "begin observables\n";
        for (const auto& [obsName, obsPats] : parsed.observables) {
            out << "  Molecules " << obsName;
            for (const auto& p : obsPats) out << " " << p;
            out << "\n";
        }
        if (parsed.observables.empty()) {
            for (const auto& line : parsed.rawGroupLines) {
                std::istringstream iss(line);
                int idx = 0;
                std::string gname;
                std::string specList;
                if (iss >> idx >> gname >> specList) {
                    const auto commaPos = specList.find(',');
                    const std::string firstItem =
                        commaPos == std::string::npos ? specList : specList.substr(0, commaPos);
                    const auto starPos = firstItem.find('*');
                    const std::string spIdxStr =
                        starPos == std::string::npos ? firstItem : firstItem.substr(starPos + 1);
                    try {
                        const std::size_t spIdx = static_cast<std::size_t>(std::stoul(spIdxStr));
                        if (spIdx >= 1 && spIdx <= parsed.species.size()) {
                            std::string pat = parsed.species[spIdx - 1].first;
                            const auto colonPos = pat.find("::");
                            if (colonPos != std::string::npos) pat = pat.substr(colonPos + 2);
                            if (!pat.empty() && pat.front() == '$') pat.erase(pat.begin());
                            out << "  Molecules " << gname << " " << pat << "\n";
                        }
                    } catch (...) {
                    }
                }
            }
        }
        out << "end observables\n";
    }

    if (!parsed.functions.empty() || !parsed.rawFunctionLines.empty()) {
        out << "begin functions\n";
        for (const auto& [fnName, fnExpr] : parsed.functions) {
            out << "  " << fnName << "() = " << fnExpr << "\n";
        }
        out << "end functions\n";
    }

    if (!parsed.rawReactionRuleLines.empty() || !parsed.reactions.empty()) {
        out << "begin reaction rules\n";
        if (!parsed.rawReactionRuleLines.empty()) {
            for (const auto& line : parsed.rawReactionRuleLines) {
                out << "  " << line << "\n";
            }
        } else {
            const auto formatSide = [&](const std::string& idxCSV) -> std::string {
                if (idxCSV.empty() || idxCSV == "0") return "0";
                std::vector<std::string> parts;
                std::istringstream ss(idxCSV);
                std::string tok;
                while (std::getline(ss, tok, ',')) {
                    try {
                        const std::size_t spIdx = static_cast<std::size_t>(std::stoul(tok));
                        if (spIdx >= 1 && spIdx <= parsed.species.size()) {
                            std::string pat = parsed.species[spIdx - 1].first;
                            const auto colonPos = pat.find("::");
                            if (colonPos != std::string::npos) pat = pat.substr(colonPos + 2);
                            if (!pat.empty() && pat.front() == '$') pat.erase(pat.begin());
                            parts.push_back(pat);
                        }
                    } catch (...) {
                    }
                }
                if (parts.empty()) return "0";
                std::string res = parts[0];
                for (std::size_t i = 1; i < parts.size(); ++i) res += " + " + parts[i];
                return res;
            };
            for (const auto& line : parsed.reactions) {
                std::string codePart = line;
                const auto hashPos = line.find('#');
                if (hashPos != std::string::npos) codePart = trim(line.substr(0, hashPos));
                std::istringstream iss(codePart);
                std::size_t rxnIdx = 0;
                std::string rSide, pSide, rateExpr;
                if (iss >> rxnIdx >> rSide >> pSide) {
                    std::getline(iss, rateExpr);
                    rateExpr = trim(rateExpr);
                    out << "  " << formatSide(rSide) << " -> " << formatSide(pSide)
                        << " " << rateExpr;
                    if (parsed.absoluteFluxReactionIndices.count(rxnIdx) != 0 &&
                        rSide != "0") {
                        out << " TotalRate";
                    }
                    out << "\n";
                }
            }
        }
        out << "end reaction rules\n";
    }

    if (!parsed.events.empty()) {
        out << "begin bng3_events version 1\n";
        for (const auto& ev : parsed.events) {
            out << "  event \"" << ev.id << "\"\n";
            out << "    trigger: " << ev.trigger << "\n";
            out << "    initial_value: " << (ev.initialValue ? "true" : "false") << "\n";
            out << "    persistent: " << (ev.persistent ? "true" : "false") << "\n";
            out << "    use_values_from_trigger_time: "
                << (ev.useValuesFromTriggerTime ? "true" : "false") << "\n";
            if (ev.delay.has_value()) {
                out << "    delay: " << *ev.delay << "\n";
            }
            if (ev.priority.has_value()) {
                out << "    priority: " << *ev.priority << "\n";
            }
            for (const auto& [target, expr] : ev.assignments) {
                out << "    assignment: " << target << " = " << expr << "\n";
            }
            out << "  end event\n";
        }
        out << "end bng3_events\n";
    }

    out << "end model\n";
    return out.str();
}

}  // namespace bng::io
