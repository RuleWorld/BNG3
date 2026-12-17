#include "SbmlReader.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <iomanip>
#include <initializer_list>
#include <map>
#include <limits>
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

#include "nfsim/NFinput/TinyXML/tinyxml.h"
#include "compile/RuleUnitConversion.hpp"
#include "compile/TotalRate.hpp"

namespace bng::io {

namespace {

std::string trim(const std::string& value) {
    auto first = std::find_if_not(value.begin(), value.end(), [](unsigned char c) {
        return std::isspace(c) != 0;
    });
    auto last = std::find_if_not(value.rbegin(), value.rend(), [](unsigned char c) {
        return std::isspace(c) != 0;
    }).base();
    if (first >= last) {
        return {};
    }
    return std::string(first, last);
}

std::string attribute(const TiXmlElement* element, const char* name,
                      const std::string& fallback = {}) {
    if (element == nullptr || element->Attribute(name) == nullptr) {
        return fallback;
    }
    return element->Attribute(name);
}

std::string elementText(const TiXmlElement* element) {
    return element == nullptr || element->GetText() == nullptr
        ? std::string{}
        : trim(element->GetText());
}

std::string localName(const char* raw) {
    if (raw == nullptr) return {};
    std::string_view sv(raw);
    const auto colon = sv.rfind(':');
    if (colon != std::string_view::npos) {
        sv.remove_prefix(colon + 1);
    }
    return std::string(sv);
}

const TiXmlElement* firstChildLocal(const TiXmlElement* parent, std::string_view name) {
    if (parent == nullptr) return nullptr;
    for (const TiXmlElement* child = parent->FirstChildElement(); child != nullptr;
         child = child->NextSiblingElement()) {
        if (localName(child->Value()) == name) {
            return child;
        }
    }
    return nullptr;
}

const TiXmlElement* nextSiblingLocal(const TiXmlElement* element, std::string_view name) {
    if (element == nullptr) return nullptr;
    for (const TiXmlElement* sib = element->NextSiblingElement(); sib != nullptr;
         sib = sib->NextSiblingElement()) {
        if (localName(sib->Value()) == name) {
            return sib;
        }
    }
    return nullptr;
}

bool parseIntegralDouble(const std::string& text, int& out) {
    const std::string trimmed = trim(text);
    if (trimmed.empty()) return false;
    try {
        std::size_t consumed = 0;
        const double val = std::stod(trimmed, &consumed);
        if (consumed != trimmed.size() || !std::isfinite(val)) return false;
        const double rounded = std::round(val);
        if (std::abs(val - rounded) > 1e-12) return false;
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

bool isValidSbmlSId(const std::string& id) {
    if (id.empty()) return false;
    const unsigned char first = static_cast<unsigned char>(id.front());
    if (std::isalpha(first) == 0 && first != '_') return false;
    for (std::size_t i = 1; i < id.size(); ++i) {
        const unsigned char c = static_cast<unsigned char>(id[i]);
        if (std::isalnum(c) == 0 && c != '_') return false;
    }
    return true;
}

void validateSbmlSId(const std::string& id, const char* role) {
    if (!isValidSbmlSId(id)) {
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

std::string sanitizeName(std::string name) {
    std::string result;
    for (const unsigned char c : name) {
        if (c == '(' || c == ')') {
            // Historical BNG2 flat-SBML conversion reserves two underscores
            // for each pattern delimiter: A() -> A____.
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

std::string unitDefinitionExpression(const TiXmlElement* definition) {
    const auto* list = firstChildLocal(definition, "listOfUnits");
    if (list == nullptr) return {};

    std::ostringstream expression;
    bool first = true;
    for (const auto* unit = firstChildLocal(list, "unit"); unit != nullptr;
         unit = nextSiblingLocal(unit, "unit")) {
        const auto kind = sbmlUnitKind(attribute(unit, "kind"));
        if (kind.empty()) throw std::runtime_error(
            "SBML unit definition uses unsupported base unit '" + attribute(unit, "kind") + "'");
        const auto exponentText = attribute(unit, "exponent", "1");
        int exponent = 0;
        if (!parseIntegralDouble(exponentText, exponent)) {
            throw std::runtime_error("SBML unit exponent must be an integer");
        }
        if (exponent == 0) continue;

        double multiplier = 1.0;
        int scale = 0;
        try {
            const std::string multText = trim(attribute(unit, "multiplier", "1"));
            const std::string scaleText = trim(attribute(unit, "scale", "0"));
            std::size_t multConsumed = 0;
            multiplier = std::stod(multText, &multConsumed);
            if (multConsumed != multText.size()) {
                throw std::runtime_error("trailing characters in multiplier");
            }
            std::size_t scaleConsumed = 0;
            scale = std::stoi(scaleText, &scaleConsumed);
            if (scaleConsumed != scaleText.size()) {
                throw std::runtime_error("trailing characters in scale");
            }
        } catch (...) {
            throw std::runtime_error("SBML unit multiplier/scale is invalid");
        }
        if (!std::isfinite(multiplier) || multiplier <= 0.0) {
            throw std::runtime_error("SBML unit multiplier/scale must be positive and finite");
        }
        // Per SBML spec, (multiplier * 10^scale * kind)^exponent raises
        // the combined multiplier*10^scale factor to `exponent`. Avoid premature
        // intermediate overflow/underflow of 10^scale before multiplying by
        // `multiplier` or raising to `exponent`.
        double effectiveMultiplier = 0.0;
        const double scaleFactor = std::pow(10.0, static_cast<double>(scale));
        const double scaled = multiplier * scaleFactor;
        if (std::isnormal(scaleFactor) && std::isnormal(scaled)) {
            effectiveMultiplier = std::pow(scaled, static_cast<double>(exponent));
        }
        if (!std::isfinite(effectiveMultiplier) || effectiveMultiplier <= 0.0) {
            const double log10Effective =
                (std::log10(multiplier) + static_cast<double>(scale)) *
                static_cast<double>(exponent);
            effectiveMultiplier = std::pow(10.0, log10Effective);
        }
        if (!std::isfinite(effectiveMultiplier) || effectiveMultiplier <= 0.0) {
            throw std::runtime_error("SBML unit multiplier^exponent must be positive and finite");
        }

        if (!first) expression << '*';
        first = false;
        if (std::abs(effectiveMultiplier - 1.0) > 1e-15) {
            expression << std::setprecision(17) << effectiveMultiplier << '*';
        }
        expression << kind;
        if (exponent != 1) expression << '^' << exponent;
    }
    return first ? "1" : expression.str();
}

bool parseBool(const std::string& value) {
    std::string lower;
    lower.reserve(value.size());
    for (const unsigned char c : value) {
        lower += static_cast<char>(std::tolower(c));
    }
    return lower == "1" || lower == "true" || lower == "yes";
}

constexpr int kMaxMathDepth = 256;

struct SbmlFunctionDef {
    std::vector<std::string> args;
    const TiXmlElement* body = nullptr;
};

thread_local const std::unordered_map<std::string, SbmlFunctionDef>* gSbmlFunctionDefs = nullptr;

struct ScopedSbmlFunctionDefs {
    const std::unordered_map<std::string, SbmlFunctionDef>* prev = nullptr;
    explicit ScopedSbmlFunctionDefs(
        const std::unordered_map<std::string, SbmlFunctionDef>* defs)
        : prev(gSbmlFunctionDefs) {
        gSbmlFunctionDefs = defs;
    }
    ~ScopedSbmlFunctionDefs() {
        gSbmlFunctionDefs = prev;
    }
};
constexpr int kMaxStoichiometry = 10000;

std::string mathExpression(
    const TiXmlElement* element, int depth = 0,
    const std::unordered_map<std::string, std::string>* idSubstitutions = nullptr);

std::unordered_map<std::string, std::string> collectLocalParameters(
    const TiXmlElement* kineticLaw) {
    std::unordered_map<std::string, std::string> localParams;
    if (kineticLaw == nullptr) {
        return localParams;
    }
    const auto readList = [&](const char* listTag, const char* itemTag) {
        const auto* list = firstChildLocal(kineticLaw, listTag);
        if (list == nullptr) return;
        for (const auto* param = firstChildLocal(list, itemTag); param != nullptr;
             param = nextSiblingLocal(param, itemTag)) {
            const auto id = attribute(param, "id");
            const auto valueText = attribute(param, "value");
            if (id.empty()) {
                throw std::runtime_error(
                    std::string("SBML ") + itemTag + " is missing required 'id' attribute");
            }
            validateSbmlSId(id, itemTag);
            if (valueText.empty()) {
                throw std::runtime_error(
                    "SBML local parameter '" + id + "' is missing required 'value' attribute");
            }
            double val = 0.0;
            try {
                std::size_t consumed = 0;
                val = std::stod(valueText, &consumed);
                if (consumed != valueText.size() || !std::isfinite(val)) {
                    throw std::runtime_error("not finite");
                }
            } catch (...) {
                throw std::runtime_error(
                    "SBML local parameter '" + id + "' has invalid numeric value: " + valueText);
            }
            std::ostringstream oss;
            oss << std::setprecision(17) << val;
            localParams[id] = val < 0.0 ? "(" + oss.str() + ")" : oss.str();
        }
    };
    readList("listOfLocalParameters", "localParameter");
    readList("listOfParameters", "parameter");
    return localParams;
}

std::vector<const TiXmlElement*> childElements(const TiXmlElement* element) {
    std::vector<const TiXmlElement*> children;
    if (element == nullptr) {
        return children;
    }
    for (auto* child = element->FirstChildElement(); child != nullptr;
         child = child->NextSiblingElement()) {
        children.push_back(child);
    }
    return children;
}

std::string join(const std::vector<std::string>& values, const std::string& op) {
    std::ostringstream result;
    for (std::size_t i = 0; i < values.size(); ++i) {
        if (i != 0) {
            result << op;
        }
        result << values[i];
    }
    return result.str();
}

std::string stripOuterParens(std::string text);

std::string lowerRealRoot(const std::string& degree, const std::string& radicand) {
    const std::string stripped = stripOuterParens(degree);
    bool isLiteral = false;
    double literalValue = 0.0;
    if (!stripped.empty()) {
        try {
            std::size_t consumed = 0;
            const double parsed = std::stod(stripped, &consumed);
            if (consumed == stripped.size() && std::isfinite(parsed)) {
                isLiteral = true;
                literalValue = parsed;
            }
        } catch (...) {
            isLiteral = false;
        }
    }
    if (isLiteral) {
        if (literalValue == 0.0) {
            return "(0/0)";
        }
        if (literalValue == 2.0) {
            return "sqrt(" + radicand + ")";
        }
        if (std::floor(literalValue) == literalValue &&
            std::abs(literalValue) < 9007199254740992.0 &&
            std::fmod(std::abs(literalValue), 2.0) == 1.0) {
            return "if((" + radicand + ")<0,-((abs(" + radicand + "))^(1/(" +
                   degree + "))),((abs(" + radicand + "))^(1/(" + degree + "))))";
        }
        return "((" + radicand + ")^(1/(" + degree + ")))";
    }
    return "if((" + degree + ")==0,(0/0),if((" + radicand +
           ")<0,if((floor(" + degree + ")==(" + degree +
           "))&&((abs(" + degree + ")-2*floor(abs(" + degree +
           ")/2))==1),-((abs(" + radicand + "))^(1/(" + degree +
           "))),((" + radicand + ")^(1/(" + degree + ")))),((" +
           radicand + ")^(1/(" + degree + ")))))";
}

std::string mathExpression(
    const TiXmlElement* element, int depth,
    const std::unordered_map<std::string, std::string>* idSubstitutions) {
    if (depth > kMaxMathDepth) {
        throw std::runtime_error(
            "SBML MathML nesting depth exceeds maximum supported limit (" +
            std::to_string(kMaxMathDepth) + ")");
    }
    if (element == nullptr) {
        throw std::runtime_error("empty MathML expression");
    }
    const std::string tag = localName(element->Value());
    if (tag == "math") {
        const auto* child = element->FirstChildElement();
        if (child == nullptr) {
            throw std::runtime_error("empty MathML <math> expression");
        }
        return mathExpression(child, depth + 1, idSubstitutions);
    }
    if (tag == "cn") {
        const auto type = attribute(element, "type");
        if (type == "e-notation" || type == "rational") {
            std::vector<std::string> parts;
            std::string current;
            for (const TiXmlNode* child = element->FirstChild(); child != nullptr;
                 child = child->NextSibling()) {
                if (child->ToText() != nullptr) {
                    current += child->Value();
                } else if (child->ToElement() != nullptr &&
                           localName(child->Value()) == "sep") {
                    parts.push_back(trim(current));
                    current.clear();
                }
            }
            parts.push_back(trim(current));
            if (parts.size() != 2 || parts[0].empty() || parts[1].empty()) {
                throw std::runtime_error("malformed MathML <cn type=\"" + type + "\">");
            }
            if (type == "e-notation") {
                return parts[0] + "e" + parts[1];
            }
            return "(" + parts[0] + "/" + parts[1] + ")";
        }
        const auto text = elementText(element);
        if (text.empty()) {
            throw std::runtime_error("empty MathML <cn> element");
        }
        return text;
    }
    if (tag == "ci") {
        const auto text = elementText(element);
        if (text.empty()) {
            throw std::runtime_error("empty MathML <ci> element");
        }
        validateSbmlSId(text, "MathML <ci>");
        if (idSubstitutions != nullptr) {
            if (const auto found = idSubstitutions->find(text);
                found != idSubstitutions->end()) {
                return found->second;
            }
        }
        return text;
    }
    if (tag == "csymbol") {
        // SBML Level 3 Core Sec. 3.4.6 defines value-bearing csymbols via
        // definitionURL; the element text is purely decorative and may be
        // empty or collide with a model parameter or species ID.
        const std::string definitionUrl = attribute(element, "definitionURL");
        const std::string text = elementText(element);
        if (definitionUrl == "http://www.sbml.org/sbml/symbols/time" ||
            (definitionUrl.empty() && text == "time")) {
            return "time";
        }
        if (definitionUrl == "http://www.sbml.org/sbml/symbols/avogadro") {
            return "6.02214179e23";
        }
        throw std::runtime_error(
            "unsupported MathML csymbol: " +
            (!definitionUrl.empty() ? definitionUrl : text));
    }
    if (tag == "pi") {
        return "3.1415926535897932";
    }
    if (tag == "exponentiale") {
        return "2.7182818284590451";
    }
    if (tag == "true") {
        return "1";
    }
    if (tag == "false") {
        return "0";
    }
    if (tag == "notanumber") {
        return "(0/0)";
    }
    if (tag == "infinity") {
        return "(1/0)";
    }
    if (tag == "piecewise") {
        std::string result = "piecewise_undefined()";
        std::vector<std::pair<std::string, std::string>> pieces;
        for (const auto* part = element->FirstChildElement(); part != nullptr;
             part = part->NextSiblingElement()) {
            const std::string partTag = localName(part->Value());
            if (partTag == "otherwise") {
                const auto* otherwiseChild = part->FirstChildElement();
                if (otherwiseChild == nullptr) {
                    throw std::runtime_error("malformed MathML <otherwise> expression");
                }
                result = mathExpression(otherwiseChild, depth + 1, idSubstitutions);
                if (result.empty()) {
                    throw std::runtime_error("malformed MathML <otherwise> expression");
                }
                continue;
            }
            if (partTag != "piece") {
                throw std::runtime_error(
                    "unsupported MathML element in <piecewise>: " + partTag);
            }
            const auto children = childElements(part);
            if (children.size() != 2) {
                throw std::runtime_error("malformed MathML piecewise expression");
            }
            const auto value = mathExpression(children[0], depth + 1, idSubstitutions);
            const auto condition = mathExpression(children[1], depth + 1, idSubstitutions);
            if (value.empty() || condition.empty()) {
                throw std::runtime_error("malformed MathML <piece> expression");
            }
            pieces.emplace_back(condition, value);
        }
        for (auto part = pieces.rbegin(); part != pieces.rend(); ++part) {
            result = "if(" + part->first + "," + part->second + "," + result + ")";
        }
        return result;
    }
    if (tag != "apply") {
        throw std::runtime_error("unsupported MathML element: " + tag);
    }

    const auto children = childElements(element);
    if (children.empty()) {
        throw std::runtime_error("empty MathML <apply> expression");
    }
    const std::string op = localName(children.front()->Value());
    if (op == "root") {
        if (children.size() == 3 && localName(children[1]->Value()) == "degree") {
            const auto degree = mathExpression(children[1]->FirstChildElement(), depth + 1, idSubstitutions);
            const auto radicand = mathExpression(children[2], depth + 1, idSubstitutions);
            if (degree.empty() || radicand.empty()) {
                throw std::runtime_error("malformed MathML <root> with <degree>");
            }
            return lowerRealRoot(degree, radicand);
        }
        if (children.size() == 2) {
            const auto radicand = mathExpression(children[1], depth + 1, idSubstitutions);
            return "sqrt(" + radicand + ")";
        }
        throw std::runtime_error("malformed MathML <root> expression");
    }
    if (op == "log") {
        if (children.size() == 3 && localName(children[1]->Value()) == "logbase") {
            const auto base = mathExpression(children[1]->FirstChildElement(), depth + 1, idSubstitutions);
            const auto arg = mathExpression(children[2], depth + 1, idSubstitutions);
            if (base.empty() || arg.empty()) {
                throw std::runtime_error("malformed MathML <log> with <logbase>");
            }
            if (base == "10") return "log10(" + arg + ")";
            if (base == "2") return "log2(" + arg + ")";
            return "(ln(" + arg + ")/ln(" + base + "))";
        }
        if (children.size() == 2) {
            const auto arg = mathExpression(children[1], depth + 1, idSubstitutions);
            return "log10(" + arg + ")";
        }
        throw std::runtime_error("malformed MathML <log> expression");
    }
    std::vector<std::string> args;
    args.reserve(children.size() > 1 ? children.size() - 1 : 0);
    for (std::size_t i = 1; i < children.size(); ++i) {
        const auto value = mathExpression(children[i], depth + 1, idSubstitutions);
        if (value.empty()) {
            throw std::runtime_error(
                "empty operand in MathML <apply> for operator '" + op + "'");
        }
        args.push_back(value);
    }
    const auto parenthesized = [](const std::string& value) {
        return "(" + value + ")";
    };
    if (op == "csymbol") {
        // SBML Level 3 Version 2 Core Sec. 3.4.6 ("Use of csymbol elements
        // in MathML expressions in SBML") defines the delay and rateOf
        // csymbols.  They are operators, not identifiers, so they arrive as
        // the first child of <apply>.
        const std::string definitionUrl =
            attribute(children.front(), "definitionURL");
        const std::string name = elementText(children.front());
        const bool isDelay = definitionUrl == "http://www.sbml.org/sbml/symbols/delay" ||
                             name == "delay";
        const bool isRateOf = definitionUrl == "http://www.sbml.org/sbml/symbols/rateOf" ||
                              name == "rateOf";
        if (isDelay || isRateOf) {
            const std::size_t expected = isDelay ? 2U : 1U;
            if (args.size() != expected) {
                throw std::runtime_error(
                    std::string("SBML ") + (isDelay ? "delay" : "rateOf") +
                    " requires " + std::to_string(expected) + " arguments");
            }
            std::string result = isDelay ? "delay(" : "rateOf(";
            for (std::size_t i = 0; i < args.size(); ++i) {
                if (i != 0) result += ",";
                result += args[i];
            }
            result += ")";
            return result;
        }
        constexpr std::string_view distribPrefix =
            "http://www.sbml.org/sbml/symbols/distrib/";
        if (definitionUrl.rfind(distribPrefix, 0) == 0) {
            const auto distribution = definitionUrl.substr(distribPrefix.size());
            if (name != distribution) {
                throw std::runtime_error(
                    "SBML distrib csymbol name does not match its definition URL");
            }
            const auto hasArity = [&](std::initializer_list<std::size_t> counts) {
                return std::find(counts.begin(), counts.end(), args.size()) !=
                       counts.end();
            };
            bool validArity = false;
            if (distribution == "uniform") {
                validArity = hasArity({2});
            } else if (distribution == "bernoulli") {
                validArity = hasArity({1});
            } else if (distribution == "normal" || distribution == "binomial" ||
                       distribution == "gamma" || distribution == "lognormal") {
                validArity = hasArity({2, 4});
            } else if (distribution == "cauchy" || distribution == "laplace") {
                validArity = hasArity({1, 2, 4});
            } else if (distribution == "chisquare" || distribution == "exponential" ||
                       distribution == "poisson" || distribution == "rayleigh") {
                validArity = hasArity({1, 3});
            }
            if (!validArity) {
                throw std::runtime_error(
                    "unsupported SBML distrib csymbol or argument count: " + distribution);
            }
            return "distrib_" + distribution + "(" + join(args, ",") + ")";
        }
        throw std::runtime_error("unsupported MathML csymbol operator: " + name);
    }
    if (op == "ci") {
        const std::string fnName = trim(elementText(children.front()));
        if (gSbmlFunctionDefs != nullptr) {
            if (const auto fnIt = gSbmlFunctionDefs->find(fnName);
                fnIt != gSbmlFunctionDefs->end() && fnIt->second.body != nullptr) {
                const auto& fn = fnIt->second;
                if (args.size() != fn.args.size()) {
                    throw std::runtime_error(
                        "SBML functionDefinition '" + fnName + "' called with " +
                        std::to_string(args.size()) + " argument(s); expected " +
                        std::to_string(fn.args.size()));
                }
                std::unordered_map<std::string, std::string> fnSubs;
                if (idSubstitutions != nullptr) {
                    fnSubs = *idSubstitutions;
                }
                for (std::size_t i = 0; i < fn.args.size(); ++i) {
                    fnSubs[fn.args[i]] = parenthesized(args[i]);
                }
                return parenthesized(mathExpression(fn.body, depth + 1, &fnSubs));
            }
        }
        throw std::runtime_error("unsupported MathML function call: " + fnName);
    }
    if (op == "plus") {
        if (args.empty()) return "0";
        return args.size() > 1 ? parenthesized(join(args, "+")) : args.front();
    }
    if (op == "times") {
        if (args.empty()) return "1";
        return args.size() > 1 ? parenthesized(join(args, "*")) : args.front();
    }
    if (op == "divide" && args.size() == 2) {
        return parenthesized(args[0] + "/" + args[1]);
    }
    if (op == "power" && args.size() == 2) {
        return parenthesized(args[0] + "^" + args[1]);
    }
    if (op == "minus") {
        if (args.size() == 1) {
            return "(-" + parenthesized(args[0]) + ")";
        }
        if (args.size() == 2) {
            return parenthesized(join(args, "-"));
        }
        throw std::runtime_error(
            "MathML operator 'minus' requires 1 or 2 arguments");
    }
    const std::map<std::string, std::string> strictBinaryOperators = {
        {"rem", "%"}, {"neq", "!="},
    };
    if (const auto found = strictBinaryOperators.find(op);
        found != strictBinaryOperators.end()) {
        if (args.size() != 2) {
            throw std::runtime_error(
                "MathML operator '" + op + "' requires exactly 2 arguments");
        }
        return parenthesized(args[0] + found->second + args[1]);
    }
    // SBML L3 Core / MathML n-ary relations are conjunctions of successive pairs:
    // gt(a, b, c) == ((a > b) && (b > c)), not C-style chained (a > b) > c.
    const std::map<std::string, std::string> naryRelationalOperators = {
        {"eq", "=="}, {"gt", ">"}, {"geq", ">="}, {"lt", "<"}, {"leq", "<="},
    };
    if (const auto found = naryRelationalOperators.find(op);
        found != naryRelationalOperators.end()) {
        if (args.size() < 2) {
            throw std::runtime_error(
                "MathML relational operator '" + op + "' requires at least 2 arguments");
        }
        if (args.size() == 2) {
            return parenthesized(args[0] + found->second + args[1]);
        }
        std::vector<std::string> pairs;
        pairs.reserve(args.size() - 1);
        for (std::size_t i = 0; i + 1 < args.size(); ++i) {
            pairs.push_back(parenthesized(args[i] + found->second + args[i + 1]));
        }
        return parenthesized(join(pairs, "&&"));
    }
    const std::map<std::string, std::string> naryLogicalOperators = {
        {"and", "&&"}, {"or", "||"}, {"xor", "^^"},
    };
    if (const auto found = naryLogicalOperators.find(op);
        found != naryLogicalOperators.end()) {
        if (args.empty()) {
            return op == "and" ? "1" : "0";
        }
        if (args.size() == 1) {
            return args.front();
        }
        return parenthesized(join(args, found->second));
    }
    if (op == "quotient" && args.size() == 2) {
        return "quotient(" + args[0] + "," + args[1] + ")";
    }
    if (op == "not" && args.size() == 1) {
        return "!" + parenthesized(args.front());
    }
    if (args.size() == 1 &&
        (op == "abs" || op == "exp" || op == "ln" || op == "log" ||
         op == "sqrt" || op == "root" || op == "sin" || op == "cos" ||
         op == "tan" || op == "asin" || op == "acos" || op == "atan" ||
         op == "arcsin" || op == "arccos" || op == "arctan" ||
         op == "sinh" || op == "cosh" || op == "tanh" || op == "asinh" ||
         op == "acosh" || op == "atanh" || op == "arcsinh" ||
         op == "arccosh" || op == "arctanh" || op == "floor" ||
         op == "ceiling" || op == "factorial")) {
        const std::map<std::string, std::string> bnglNames = {
            {"root", "sqrt"}, {"arcsin", "asin"}, {"arccos", "acos"},
            {"arctan", "atan"}, {"arcsinh", "asinh"},
            {"arccosh", "acosh"}, {"arctanh", "atanh"},
            {"ceiling", "ceil"},
        };
        const auto found = bnglNames.find(op);
        const auto& bnglName = found == bnglNames.end() ? op : found->second;
        return bnglName + "(" + args.front() + ")";
    }
    throw std::runtime_error("unsupported MathML operator: " + op);
}

std::vector<std::string> splitTopLevel(const std::string& expression, char delimiter) {
    std::vector<std::string> result;
    std::size_t start = 0;
    int depth = 0;
    for (std::size_t i = 0; i < expression.size(); ++i) {
        if (expression[i] == '(') {
            ++depth;
        } else if (expression[i] == ')') {
            --depth;
        } else if (expression[i] == delimiter && depth == 0) {
            result.push_back(trim(expression.substr(start, i - start)));
            start = i + 1;
        }
    }
    result.push_back(trim(expression.substr(start)));
    return result;
}

std::string stripOuterParens(std::string text) {
    text = trim(std::move(text));
    while (text.size() >= 2 && text.front() == '(' && text.back() == ')') {
        int depth = 0;
        bool balanced = true;
        for (std::size_t i = 0; i < text.size(); ++i) {
            if (text[i] == '(') ++depth;
            else if (text[i] == ')') --depth;
            if (depth == 0 && i + 1 < text.size()) {
                balanced = false;
                break;
            }
        }
        if (!balanced || depth != 0) break;
        text = trim(text.substr(1, text.size() - 2));
    }
    return text;
}

bool trySplitPowerFactor(const std::string& candidate,
                          std::string& baseOut,
                          std::size_t& expOut) {
    // Match `base^exp` at top level or `pow(base, exp)`.
    std::string baseStr;
    std::string expStr;
    const auto trimmed = stripOuterParens(candidate);

    int depth = 0;
    std::size_t caretPos = std::string::npos;
    for (std::size_t i = 0; i < trimmed.size(); ++i) {
        if (trimmed[i] == '(') ++depth;
        else if (trimmed[i] == ')') --depth;
        else if (trimmed[i] == '^' && depth == 0) {
            caretPos = i;
            break;
        }
    }
    if (caretPos != std::string::npos) {
        baseStr = stripOuterParens(trimmed.substr(0, caretPos));
        expStr = stripOuterParens(trimmed.substr(caretPos + 1));
    } else if (trimmed.size() > 5 &&
               (trimmed.rfind("pow(", 0) == 0 || trimmed.rfind("POW(", 0) == 0 ||
                trimmed.rfind("Pow(", 0) == 0) &&
               trimmed.back() == ')') {
        const auto args = splitTopLevel(trimmed.substr(4, trimmed.size() - 5), ',');
        if (args.size() != 2) return false;
        baseStr = stripOuterParens(args[0]);
        expStr = stripOuterParens(args[1]);
    } else {
        return false;
    }

    if (baseStr.empty() || expStr.empty()) return false;
    try {
        std::size_t consumed = 0;
        const double expVal = std::stod(expStr, &consumed);
        if (consumed != expStr.size() || !std::isfinite(expVal) ||
            expVal < 1.0 || std::floor(expVal) != expVal || expVal > 1000000.0) {
            return false;
        }
        baseOut = std::move(baseStr);
        expOut = static_cast<std::size_t>(expVal);
        return true;
    } catch (...) {
        return false;
    }
}

void flattenMultiplicativeFactors(
    const std::string& expr, std::vector<std::string>& out) {
    const auto trimmed = trim(expr);
    const auto unwrapped = stripOuterParens(trimmed);
    const auto parts = splitTopLevel(unwrapped, '*');
    if (parts.size() > 1) {
        for (const auto& part : parts) {
            flattenMultiplicativeFactors(part, out);
        }
    } else if (!trimmed.empty()) {
        out.push_back(trimmed);
    }
}

bool tryStripReactantFactors(
    const std::string& expression,
    const std::vector<std::string>& reactants,
    std::string& strippedOut) {
    std::vector<std::string> factors;
    flattenMultiplicativeFactors(expression, factors);
    std::map<std::string, std::size_t> required;
    for (const auto& reactant : reactants) {
        ++required[reactant];
    }
    for (auto& factor : factors) {
        const auto candidate = stripOuterParens(factor);
        const auto found = required.find(candidate);
        if (found != required.end() && found->second > 0) {
            factor.clear();
            --found->second;
            continue;
        }
        std::string base;
        std::size_t power = 0;
        if (trySplitPowerFactor(candidate, base, power)) {
            const auto baseFound = required.find(base);
            if (baseFound != required.end() && baseFound->second > 0) {
                const std::size_t take = std::min(baseFound->second, power);
                baseFound->second -= take;
                const std::size_t rem = power - take;
                if (rem == 0) {
                    factor.clear();
                } else if (rem == 1) {
                    factor = base;
                } else {
                    factor = "(" + base + "^" + std::to_string(rem) + ")";
                }
            }
        }
    }
    for (const auto& [reactant, count] : required) {
        if (count != 0) {
            return false;
        }
    }
    std::vector<std::string> remaining;
    for (const auto& factor : factors) {
        if (!factor.empty()) {
            remaining.push_back(factor);
        }
    }
    strippedOut = remaining.empty() ? "1" : join(remaining, "*");
    return true;
}

void collectIdentifiers(const TiXmlElement* element, std::vector<std::string>& ids,
                        int depth = 0) {
    if (depth > kMaxMathDepth) {
        throw std::runtime_error(
            "SBML MathML nesting depth exceeds maximum supported limit (" +
            std::to_string(kMaxMathDepth) + ")");
    }
    if (element == nullptr) {
        return;
    }
    if (localName(element->Value()) == "ci") {
        const auto value = elementText(element);
        if (!value.empty()) {
            ids.push_back(value);
        }
    }
    for (auto* child = element->FirstChildElement(); child != nullptr;
         child = child->NextSiblingElement()) {
        collectIdentifiers(child, ids, depth + 1);
    }
}

bool tryExtractPositiveIntCn(const TiXmlElement* element, int& outValue) {
    if (element == nullptr || localName(element->Value()) != "cn") return false;
    const std::string text = mathExpression(element);
    if (text.empty()) return false;
    try {
        std::size_t consumed = 0;
        const double v = std::stod(text, &consumed);
        if (consumed != text.size() || !std::isfinite(v) || v < 1.0 ||
            std::floor(v) != v || v > 1000000.0) {
            return false;
        }
        outValue = static_cast<int>(v);
        return true;
    } catch (...) {
        return false;
    }
}

bool isZeroCn(const TiXmlElement* element) {
    if (element == nullptr || localName(element->Value()) != "cn") return false;
    const std::string text = mathExpression(element);
    if (text.empty()) return false;
    try {
        std::size_t consumed = 0;
        const double v = std::stod(text, &consumed);
        return consumed == text.size() && std::isfinite(v) && v == 0.0;
    } catch (...) {
        return false;
    }
}

// Extract a nonnegative integer linear combination of species (<ci>, k*<ci>,
// and sums thereof, allowing additive 0 identity terms such as BNG2's
// <apply><plus/><cn>0</cn><ci>S1</ci></apply>) from an SBML assignmentRule
// MathML tree. Returns false for any nonlinear, overflowing, or non-species
// expression so arbitrary rules are preserved as functions instead of silently
// collapsed to species counts.
bool tryExtractLinearSpeciesGroup(const TiXmlElement* element,
                                  const std::unordered_map<std::string, int>& speciesIndices,
                                  std::map<int, int>& weights,
                                  int depth = 0) {
    if (depth > kMaxMathDepth) {
        throw std::runtime_error(
            "SBML MathML nesting depth exceeds maximum supported limit (" +
            std::to_string(kMaxMathDepth) + ")");
    }
    if (element == nullptr) return false;
    const auto addWeightChecked = [&](int speciesIdx, int delta) -> bool {
        const std::int64_t next =
            static_cast<std::int64_t>(weights[speciesIdx]) +
            static_cast<std::int64_t>(delta);
        if (next < 0 || next > std::numeric_limits<int>::max()) {
            return false;
        }
        weights[speciesIdx] = static_cast<int>(next);
        return true;
    };
    const std::string tag = localName(element->Value());
    if (tag == "math") {
        return tryExtractLinearSpeciesGroup(
            element->FirstChildElement(), speciesIndices, weights, depth + 1);
    }
    if (tag == "ci") {
        const auto found = speciesIndices.find(elementText(element));
        if (found == speciesIndices.end()) return false;
        return addWeightChecked(found->second, 1);
    }
    if (tag != "apply") return false;
    const auto children = childElements(element);
    if (children.size() < 2) return false;
    const std::string op = localName(children.front()->Value());
    if (op == "plus") {
        for (std::size_t i = 1; i < children.size(); ++i) {
            if (isZeroCn(children[i])) {
                continue;
            }
            if (!tryExtractLinearSpeciesGroup(children[i], speciesIndices, weights, depth + 1)) {
                return false;
            }
        }
        return true;
    }
    if (op == "times" && children.size() == 3) {
        int coeff = 0;
        const TiXmlElement* speciesChild = nullptr;
        if (tryExtractPositiveIntCn(children[1], coeff) &&
            localName(children[2]->Value()) == "ci") {
            speciesChild = children[2];
        } else if (tryExtractPositiveIntCn(children[2], coeff) &&
                   localName(children[1]->Value()) == "ci") {
            speciesChild = children[1];
        } else {
            return false;
        }
        const auto found = speciesIndices.find(elementText(speciesChild));
        if (found == speciesIndices.end()) return false;
        return addWeightChecked(found->second, coeff);
    }
    return false;
}

std::string indexList(const std::vector<int>& indices) {
    if (indices.empty()) {
        return "0";
    }
    std::ostringstream result;
    for (std::size_t i = 0; i < indices.size(); ++i) {
        if (i != 0) {
            result << ',';
        }
        result << indices[i];
    }
    return result.str();
}

std::string weightedList(const std::map<int, int>& entries) {
    std::ostringstream result;
    bool first = true;
    for (const auto& [index, weight] : entries) {
        if (!first) {
            result << ',';
        }
        first = false;
        if (weight != 1) {
            result << weight << '*';
        }
        result << index;
    }
    return result.str();
}

int stoichiometry(const TiXmlElement* reference) {
    const auto text = attribute(reference, "stoichiometry");
    if (text.empty()) {
        return 1;
    }
    std::size_t consumed = 0;
    const double value = std::stod(text, &consumed);
    if (consumed != text.size() || !std::isfinite(value) || value < 1.0 ||
        std::floor(value) != value ||
        value > static_cast<double>(std::numeric_limits<int>::max())) {
        throw std::runtime_error(
            "SBML stoichiometry must be a finite positive integer: " + text);
    }
    const int count = static_cast<int>(value);
    if (count > kMaxStoichiometry) {
        throw std::runtime_error(
            "SBML stoichiometry exceeds maximum supported repetition limit (" +
            std::to_string(kMaxStoichiometry) + "): " + text);
    }
    return count;
}

struct StructuredSpeciesName {
    std::vector<std::string> molecules;
    std::string state;
};

bool isMoleculeName(const std::string& name) {
    if (name.empty() || std::isalpha(static_cast<unsigned char>(name.front())) == 0) {
        return false;
    }
    return std::all_of(name.begin() + 1, name.end(), [](unsigned char c) {
        return std::isalnum(c) != 0;
    });
}

std::string lowerName(std::string name) {
    std::transform(name.begin(), name.end(), name.begin(), [](unsigned char c) {
        return static_cast<char>(std::tolower(c));
    });
    return name;
}

bool parseStructuredSpeciesName(
    const std::string& rawName, StructuredSpeciesName& parsed) {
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

    const auto parts = splitTopLevel(name, '_');
    if (parts.empty()) {
        return false;
    }
    for (const auto& part : parts) {
        if (part.empty()) {
            return false;
        }
        const auto dash = part.find('-');
        if (dash != std::string::npos) {
            if (parts.size() != 1 || !parsed.state.empty() || dash == 0 ||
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

bool isStructuredBng2Sbml(const TiXmlElement* model) {
    // Native atomization is deliberately limited to the BNG2 structured-SBML
    // naming convention.  Unlike the old implementation, admission is based
    // on a complete semantic grammar and reaction shape, not one fixture's
    // model/species IDs.  Inputs outside this grammar belong to the modern
    // Python Playground-derived Atomizer.
    const auto* speciesList = firstChildLocal(model, "listOfSpecies");
    if (speciesList == nullptr) {
        return false;
    }
    std::map<std::string, std::string> idToName;
    std::set<std::string> names;
    std::map<std::string, StructuredSpeciesName> parsedNames;
    for (const auto* species = firstChildLocal(speciesList, "species"); species != nullptr;
         species = nextSiblingLocal(species, "species")) {
        const auto id = attribute(species, "id");
        const auto name = attribute(species, "name", id);
        StructuredSpeciesName parsed;
        if (id.empty() || !idToName.emplace(id, name).second ||
            !names.insert(name).second ||
            !parseStructuredSpeciesName(name, parsed)) {
            return false;
        }
        parsedNames.emplace(name, std::move(parsed));
    }

    std::unordered_set<std::string> assignedRuleVars;
    const auto* rules = firstChildLocal(model, "listOfRules");
    if (rules != nullptr) {
        for (auto* rule = rules->FirstChildElement(); rule != nullptr;
             rule = rule->NextSiblingElement()) {
            if (localName(rule->Value()) != "assignmentRule") {
                return false;
            }
            const auto var = attribute(rule, "variable");
            if (!var.empty()) assignedRuleVars.insert(var);
        }
    }

    const auto* reactions = firstChildLocal(model, "listOfReactions");
    if (reactions == nullptr) {
        return false;
    }
    for (const auto* reaction = firstChildLocal(reactions, "reaction"); reaction != nullptr;
         reaction = nextSiblingLocal(reaction, "reaction")) {
        if (parseBool(attribute(reaction, "reversible")) ||
            parseBool(attribute(reaction, "fast"))) {
            return false;
        }
        bool hasDynamicStoichiometry = false;
        const auto collect = [&](const char* listName, std::vector<std::string>& out) {
            const auto* list = firstChildLocal(reaction, listName);
            if (list == nullptr) {
                return;
            }
            for (const auto* reference = firstChildLocal(list, "speciesReference");
                 reference != nullptr;
                 reference = nextSiblingLocal(reference, "speciesReference")) {
                const auto refId = attribute(reference, "id");
                if (firstChildLocal(reference, "stoichiometryMath") != nullptr ||
                    (!refId.empty() && assignedRuleVars.count(refId) != 0)) {
                    hasDynamicStoichiometry = true;
                    return;
                }
                const auto found = idToName.find(attribute(reference, "species"));
                if (found == idToName.end()) {
                    throw std::runtime_error("structured SBML references unknown species");
                }
                for (int copy = 0; copy < stoichiometry(reference); ++copy) {
                    out.push_back(found->second);
                }
            }
        };
        std::vector<std::string> reactants;
        std::vector<std::string> products;
        collect("listOfReactants", reactants);
        collect("listOfProducts", products);
        if (hasDynamicStoichiometry) {
            return false;
        }
        const auto* kineticLaw = firstChildLocal(reaction, "kineticLaw");
        const auto* math = firstChildLocal(kineticLaw, "math");
        if (math == nullptr) {
            return false;
        }
        try {
            (void)mathExpression(math);
        } catch (const std::exception&) {
            return false;
        }
    }
    return !parsedNames.empty();
}

struct StructuredMoleculeType {
    std::set<std::string> sites;
    std::set<std::string> states;
};

std::string renderStructuredMolecule(
    const std::string& name, const StructuredMoleculeType& type,
    const std::string& state, const std::map<std::string, int>& bonds) {
    std::ostringstream result;
    result << name << '(';
    bool first = true;
    if (!type.states.empty()) {
        result << "_p~" << (state.empty() ? "0" : state);
        first = false;
    }
    for (const auto& site : type.sites) {
        if (!first) {
            result << ',';
        }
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

std::string lowerStructuredSpecies(
    const StructuredSpeciesName& parsed,
    const std::map<std::string, StructuredMoleculeType>& moleculeTypes) {
    std::vector<std::string> molecules;
    for (std::size_t i = 0; i < parsed.molecules.size(); ++i) {
        const auto& moleculeName = parsed.molecules[i];
        const auto type = moleculeTypes.find(moleculeName);
        if (type == moleculeTypes.end()) {
            throw std::runtime_error("structured SBML molecule type inference failed");
        }
        std::map<std::string, int> bonds;
        if (parsed.molecules.size() > 1) {
            if (i > 0) {
                bonds[lowerName(parsed.molecules[i - 1])] = static_cast<int>(i);
            }
            if (i + 1 < parsed.molecules.size()) {
                bonds[lowerName(parsed.molecules[i + 1])] = static_cast<int>(i + 1);
            }
        }
        const auto state = parsed.molecules.size() == 1 && !parsed.state.empty()
            ? parsed.state : std::string{};
        molecules.push_back(renderStructuredMolecule(
            moleculeName, type->second, state, bonds));
    }
    return join(molecules, ".");
}

        std::string formatDouble(double value) {
            if (value == 0.0) return "0";
            std::ostringstream oss;
            oss << std::setprecision(17) << value;
            return oss.str();
        }

        struct AffineFastRate {
            double coeffR = 0.0;
            double coeffP = 0.0;
            double constant = 0.0;
        };

        bool tryExtractLinearFastRate(
            const TiXmlElement* element,
            const std::string& reactantId,
            const std::string& productId,
            const std::unordered_map<std::string, double>& localParamValues,
            const std::unordered_map<std::string, double>& constantParamValues,
            const std::unordered_map<std::string, double>& compartmentSizes,
            const std::unordered_map<std::string, double>& speciesConcDivisors,
            AffineFastRate& out,
            int depth = 0) {
            if (depth > kMaxMathDepth || element == nullptr) return false;
            const std::string tag = localName(element->Value());
            if (tag == "math") {
                return tryExtractLinearFastRate(
                    element->FirstChildElement(), reactantId, productId,
                    localParamValues, constantParamValues, compartmentSizes,
                    speciesConcDivisors, out, depth + 1);
            }
            if (tag == "cn") {
                const std::string text = mathExpression(element);
                if (text.empty()) return false;
                try {
                    if (text.size() >= 3 && text.front() == '(' && text.back() == ')') {
                        const auto slash = text.find('/');
                        if (slash != std::string::npos) {
                            const double num = std::stod(text.substr(1, slash - 1));
                            const double den = std::stod(text.substr(slash + 1, text.size() - slash - 2));
                            if (!std::isfinite(num) || !std::isfinite(den) || den == 0.0) return false;
                            out = {0.0, 0.0, num / den};
                            return std::isfinite(out.constant);
                        }
                    }
                    std::size_t consumed = 0;
                    const double val = std::stod(text, &consumed);
                    if (consumed != text.size() || !std::isfinite(val)) return false;
                    out = {0.0, 0.0, val};
                    return true;
                } catch (...) {
                    return false;
                }
            }
            if (tag == "ci") {
                const std::string id = elementText(element);
                if (const auto it = localParamValues.find(id); it != localParamValues.end()) {
                    out = {0.0, 0.0, it->second};
                    return true;
                }
                if (id == reactantId) {
                    const auto divIt = speciesConcDivisors.find(id);
                    const double invDiv = (divIt != speciesConcDivisors.end()) ? (1.0 / divIt->second) : 1.0;
                    out = {invDiv, 0.0, 0.0};
                    return true;
                }
                if (id == productId) {
                    const auto divIt = speciesConcDivisors.find(id);
                    const double invDiv = (divIt != speciesConcDivisors.end()) ? (1.0 / divIt->second) : 1.0;
                    out = {0.0, invDiv, 0.0};
                    return true;
                }
                if (const auto it = constantParamValues.find(id); it != constantParamValues.end()) {
                    out = {0.0, 0.0, it->second};
                    return true;
                }
                if (const auto it = compartmentSizes.find(id); it != compartmentSizes.end()) {
                    out = {0.0, 0.0, it->second};
                    return true;
                }
                return false;
            }
            if (tag == "pi") {
                out = {0.0, 0.0, 3.14159265358979323846};
                return true;
            }
            if (tag == "exponentiale") {
                out = {0.0, 0.0, 2.71828182845904523536};
                return true;
            }
            if (tag != "apply") return false;
            const auto children = childElements(element);
            if (children.size() < 2) return false;
            const std::string op = localName(children.front()->Value());
            if (op == "plus") {
                AffineFastRate acc{};
                for (std::size_t i = 1; i < children.size(); ++i) {
                    AffineFastRate term{};
                    if (!tryExtractLinearFastRate(
                            children[i], reactantId, productId, localParamValues,
                            constantParamValues, compartmentSizes, speciesConcDivisors,
                            term, depth + 1)) {
                        return false;
                    }
                    acc.coeffR += term.coeffR;
                    acc.coeffP += term.coeffP;
                    acc.constant += term.constant;
                }
                out = acc;
                return std::isfinite(out.coeffR) && std::isfinite(out.coeffP) &&
                       std::isfinite(out.constant);
            }
            if (op == "minus") {
                AffineFastRate first{};
                if (!tryExtractLinearFastRate(
                        children[1], reactantId, productId, localParamValues,
                        constantParamValues, compartmentSizes, speciesConcDivisors,
                        first, depth + 1)) {
                    return false;
                }
                if (children.size() == 2) {
                    out = {-first.coeffR, -first.coeffP, -first.constant};
                    return true;
                }
                if (children.size() == 3) {
                    AffineFastRate second{};
                    if (!tryExtractLinearFastRate(
                            children[2], reactantId, productId, localParamValues,
                            constantParamValues, compartmentSizes, speciesConcDivisors,
                            second, depth + 1)) {
                        return false;
                    }
                    out = {first.coeffR - second.coeffR,
                           first.coeffP - second.coeffP,
                           first.constant - second.constant};
                    return std::isfinite(out.coeffR) && std::isfinite(out.coeffP) &&
                           std::isfinite(out.constant);
                }
                return false;
            }
            if (op == "times") {
                AffineFastRate acc{0.0, 0.0, 1.0};
                for (std::size_t i = 1; i < children.size(); ++i) {
                    AffineFastRate factor{};
                    if (!tryExtractLinearFastRate(
                            children[i], reactantId, productId, localParamValues,
                            constantParamValues, compartmentSizes, speciesConcDivisors,
                            factor, depth + 1)) {
                        return false;
                    }
                    const bool accIsLinear = (acc.coeffR != 0.0 || acc.coeffP != 0.0);
                    const bool factorIsLinear = (factor.coeffR != 0.0 || factor.coeffP != 0.0);
                    if (accIsLinear && factorIsLinear) {
                        return false;
                    }
                    if (factorIsLinear) {
                        acc = {acc.constant * factor.coeffR,
                               acc.constant * factor.coeffP,
                               acc.constant * factor.constant};
                    } else {
                        acc = {acc.coeffR * factor.constant,
                               acc.coeffP * factor.constant,
                               acc.constant * factor.constant};
                    }
                }
                out = acc;
                return std::isfinite(out.coeffR) && std::isfinite(out.coeffP) &&
                       std::isfinite(out.constant);
            }
            if (op == "divide" && children.size() == 3) {
                AffineFastRate num{};
                AffineFastRate den{};
                if (!tryExtractLinearFastRate(
                        children[1], reactantId, productId, localParamValues,
                        constantParamValues, compartmentSizes, speciesConcDivisors,
                        num, depth + 1) ||
                    !tryExtractLinearFastRate(
                        children[2], reactantId, productId, localParamValues,
                        constantParamValues, compartmentSizes, speciesConcDivisors,
                        den, depth + 1)) {
                    return false;
                }
                if (den.coeffR != 0.0 || den.coeffP != 0.0 || den.constant == 0.0) {
                    return false;
                }
                out = {num.coeffR / den.constant,
                       num.coeffP / den.constant,
                       num.constant / den.constant};
                return std::isfinite(out.coeffR) && std::isfinite(out.coeffP) &&
                       std::isfinite(out.constant);
            }
            return false;
        }

        bool mathTreeReferencesIdentifier(const TiXmlElement* element,
                                          const std::string& targetId,
                                          int depth = 0) {
            if (depth > kMaxMathDepth || element == nullptr) return false;
            if (localName(element->Value()) == "ci") {
                return elementText(element) == targetId;
            }
            for (const auto* child = element->FirstChildElement(); child != nullptr;
                 child = child->NextSiblingElement()) {
                if (mathTreeReferencesIdentifier(child, targetId, depth + 1)) {
                    return true;
                }
            }
            return false;
        }

        bool mathTreeHasPotentialSingularityAtZero(const TiXmlElement* element,
                                                   const std::string& zeroId,
                                                   int depth = 0) {
            if (depth > kMaxMathDepth || element == nullptr) return true;
            const std::string tag = localName(element->Value());
            if (tag == "apply") {
                const auto children = childElements(element);
                if (!children.empty()) {
                    const std::string op = localName(children.front()->Value());
                    if (op == "divide" && children.size() == 3 &&
                        mathTreeReferencesIdentifier(children[2], zeroId, depth + 1)) {
                        return true;
                    }
                    if (op == "power" && children.size() == 3 &&
                        mathTreeReferencesIdentifier(children[1], zeroId, depth + 1)) {
                        try {
                            const std::string expText = mathExpression(children[2], depth + 1);
                            std::size_t consumed = 0;
                            const double expVal = std::stod(expText, &consumed);
                            if (consumed != expText.size() || !std::isfinite(expVal) || expVal < 0.0) {
                                return true;
                            }
                        } catch (...) {
                            return true;
                        }
                    }
                    if ((op == "ln" || op == "log" || op == "log10" || op == "log2" ||
                         op == "tan" || op == "cot" || op == "csc" || op == "sec" ||
                         op == "atanh" || op == "acosh") &&
                        mathTreeReferencesIdentifier(element, zeroId, depth + 1)) {
                        return true;
                    }
                }
            }
            for (const auto* child = element->FirstChildElement(); child != nullptr;
                 child = child->NextSiblingElement()) {
                if (mathTreeHasPotentialSingularityAtZero(child, zeroId, depth + 1)) {
                    return true;
                }
            }
            return false;
        }

        // Provably check whether a MathML expression evaluates to 0 whenever
        // `zeroId == 0` (used to guard slow reactions consuming an irreversibly
        // depleted fast species against draining the conserved pool backwards).
        bool mathExpressionVanishesAtZero(const TiXmlElement* element,
                                          const std::string& zeroId,
                                          int depth = 0) {
            if (depth > kMaxMathDepth || element == nullptr) return false;
            const std::string tag = localName(element->Value());
            if (tag == "math") {
                return mathExpressionVanishesAtZero(
                    element->FirstChildElement(), zeroId, depth + 1);
            }
            if (tag == "ci") {
                return elementText(element) == zeroId;
            }
            if (tag == "cn") {
                return isZeroCn(element);
            }
            if (tag == "piecewise") {
                bool sawOtherwise = false;
                for (const auto* part = element->FirstChildElement(); part != nullptr;
                     part = part->NextSiblingElement()) {
                    const std::string partTag = localName(part->Value());
                    if (partTag == "otherwise") {
                        sawOtherwise = true;
                        if (!mathExpressionVanishesAtZero(
                                part->FirstChildElement(), zeroId, depth + 1)) {
                            return false;
                        }
                    } else if (partTag == "piece") {
                        const auto children = childElements(part);
                        if (children.size() != 2 ||
                            !mathExpressionVanishesAtZero(children[0], zeroId, depth + 1)) {
                            return false;
                        }
                    } else {
                        return false;
                    }
                }
                return sawOtherwise;
            }
            if (tag != "apply") return false;
            const auto children = childElements(element);
            if (children.size() < 2) return false;
            const std::string op = localName(children.front()->Value());
            if (op == "times") {
                bool anyVanishes = false;
                for (std::size_t i = 1; i < children.size(); ++i) {
                    if (mathExpressionVanishesAtZero(children[i], zeroId, depth + 1)) {
                        anyVanishes = true;
                    } else if (mathTreeHasPotentialSingularityAtZero(children[i], zeroId, depth + 1)) {
                        return false;
                    }
                }
                return anyVanishes;
            }
            if (op == "divide" && children.size() == 3) {
                return mathExpressionVanishesAtZero(children[1], zeroId, depth + 1) &&
                       !mathExpressionVanishesAtZero(children[2], zeroId, depth + 1);
            }
            if (op == "power" && children.size() == 3) {
                if (!mathExpressionVanishesAtZero(children[1], zeroId, depth + 1)) {
                    return false;
                }
                try {
                    const std::string expText = mathExpression(children[2], depth + 1);
                    std::size_t consumed = 0;
                    const double expVal = std::stod(expText, &consumed);
                    return consumed == expText.size() && std::isfinite(expVal) && expVal > 0.0;
                } catch (...) {
                    return false;
                }
            }
            if (op == "plus") {
                for (std::size_t i = 1; i < children.size(); ++i) {
                    if (!mathExpressionVanishesAtZero(children[i], zeroId, depth + 1)) {
                        return false;
                    }
                }
                return true;
            }
            if (op == "minus") {
                if (children.size() == 2) {
                    return mathExpressionVanishesAtZero(children[1], zeroId, depth + 1);
                }
                if (children.size() == 3) {
                    return mathExpressionVanishesAtZero(children[1], zeroId, depth + 1) &&
                           mathExpressionVanishesAtZero(children[2], zeroId, depth + 1);
                }
                return false;
            }
            if (children.size() == 2 &&
                (op == "abs" || op == "sin" || op == "sinh" || op == "tan" ||
                 op == "tanh" || op == "asin" || op == "arcsin" || op == "atan" ||
                 op == "arctan" || op == "asinh" || op == "arcsinh" ||
                 op == "atanh" || op == "arctanh" || op == "sqrt" || op == "root")) {
                return mathExpressionVanishesAtZero(children[1], zeroId, depth + 1);
            }
            return false;
        }

        std::string lowerSbmlReactionRate(
            const TiXmlElement* reaction,
            const NetReader::ParseResult& result,
            const std::unordered_map<std::string, int>& speciesIndices,
            const std::unordered_map<std::string, std::string>& speciesCompartments,
            const std::unordered_map<std::string, double>& speciesConcDivisors,
            const std::unordered_set<std::string>& assignmentRuleSpecies,
            const std::unordered_set<std::string>& assignmentRuleVariables,
            const std::unordered_map<std::string, std::string>& linearRuleSubs,
            const std::unordered_map<std::string, std::string>& reservedIdRenames,
            const std::vector<std::string>& reactantIds,
            const std::vector<std::string>& productIds,
            int index,
            std::vector<std::pair<std::string, int>>& referencedSpeciesGroups,
            std::unordered_set<std::size_t>& absoluteFluxReactionIndices,
            bool forceAbsoluteFlux = false) {
            const auto emitId = [&](const std::string& rawId) -> std::string {
                const auto it = reservedIdRenames.find(rawId);
                return it != reservedIdRenames.end() ? it->second : rawId;
            };
            const auto* kineticLaw = firstChildLocal(reaction, "kineticLaw");
            const auto* math = firstChildLocal(kineticLaw, "math");
            if (math == nullptr) {
                throw std::runtime_error("reaction has no kinetic law");
            }
            bool totalRate = forceAbsoluteFlux;
            bool absoluteFlux = forceAbsoluteFlux;
            const auto* annotation = firstChildLocal(reaction, "annotation");
            if (annotation != nullptr) {
                for (auto* marker = annotation->FirstChildElement(); marker != nullptr;
                     marker = marker->NextSiblingElement()) {
                    if (bng::compile::isTotalRateMarkerName(marker->Value())) {
                        totalRate = true;
                        absoluteFlux = true;
                    }
                    if (std::string(marker->Value()) == "bng:absoluteFlux" ||
                        std::string(marker->Value()) == "absoluteFlux") {
                        absoluteFlux = true;
                    }
                }
            }
            for (const auto& reactantId : reactantIds) {
                if (assignmentRuleSpecies.count(reactantId) != 0) {
                    absoluteFlux = true;
                    break;
                }
            }
            if (absoluteFlux) {
                if (!forceAbsoluteFlux) {
                    absoluteFluxReactionIndices.insert(static_cast<std::size_t>(index));
                }
                totalRate = true;
            }
            const auto localParams = collectLocalParameters(kineticLaw);
            auto idSubs = localParams;
            for (const auto& [compId, compSize] : result.compartmentSizes) {
                if (idSubs.find(compId) == idSubs.end() &&
                    speciesIndices.find(compId) == speciesIndices.end() &&
                    assignmentRuleVariables.count(compId) == 0 &&
                    result.parameters.find(emitId(compId)) == result.parameters.end()) {
                    std::ostringstream cs;
                    cs << std::setprecision(17) << compSize;
                    idSubs[compId] = cs.str();
                }
            }
            for (const auto& [ruleName, ruleSub] : linearRuleSubs) {
                if (idSubs.find(ruleName) == idSubs.end()) {
                    idSubs[ruleName] = ruleSub;
                }
            }
            for (const auto& assignedSp : assignmentRuleSpecies) {
                if (idSubs.find(assignedSp) == idSubs.end()) {
                    idSubs[assignedSp] = emitId(assignedSp) + "()";
                }
            }
            std::unordered_set<std::string> reactantIdSet(reactantIds.begin(), reactantIds.end());
            struct PostStripReactantSub {
                std::string rawId;
                std::string stripToken;
                std::string groupId;
                int speciesIndex = 0;
                std::string replacement;
            };
            std::vector<PostStripReactantSub> postStripReactantSubs;
            {
                std::vector<std::string> mathIds;
                collectIdentifiers(math, mathIds);
                std::unordered_set<std::string> queuedPostStrip;
                for (const auto& mathId : mathIds) {
                    if (idSubs.find(mathId) != idSubs.end()) continue;
                    if (assignmentRuleSpecies.count(mathId) != 0) continue;
                    const auto spIt = speciesIndices.find(mathId);
                    if (spIt == speciesIndices.end()) continue;
                    std::string groupId = emitId(mathId);
                    if (result.parameters.find(groupId) != result.parameters.end()) {
                        groupId = "__sbml_sp_" + groupId;
                    }
                    if (!absoluteFlux && !totalRate && reactantIdSet.count(mathId) != 0) {
                        if (queuedPostStrip.insert(mathId).second) {
                            std::string replacement = groupId;
                            if (const auto divIt = speciesConcDivisors.find(mathId);
                                divIt != speciesConcDivisors.end()) {
                                std::ostringstream sub;
                                sub << "(" << groupId << "/" << std::setprecision(17)
                                    << divIt->second << ")";
                                replacement = sub.str();
                            }
                            postStripReactantSubs.push_back(PostStripReactantSub{
                                mathId, emitId(mathId), groupId, spIt->second, std::move(replacement)});
                        }
                        continue;
                    }
                    referencedSpeciesGroups.emplace_back(groupId, spIt->second);
                    if (const auto divIt = speciesConcDivisors.find(mathId);
                        divIt != speciesConcDivisors.end()) {
                        std::ostringstream sub;
                        sub << "(" << groupId << "/" << std::setprecision(17)
                            << divIt->second << ")";
                        idSubs[mathId] = sub.str();
                    } else if (groupId != mathId) {
                        idSubs[mathId] = groupId;
                    }
                }
            }
            for (const auto& [rawId, renamedId] : reservedIdRenames) {
                if (idSubs.find(rawId) == idSubs.end()) {
                    idSubs[rawId] = renamedId;
                }
            }
            std::vector<std::string> stripReactantIds;
            if (!absoluteFlux && !totalRate) {
                stripReactantIds.reserve(reactantIds.size());
                for (const auto& rId : reactantIds) {
                    stripReactantIds.push_back(
                        localParams.find(rId) == localParams.end() ? emitId(rId) : rId);
                }
            }
            std::string expression;
            if (absoluteFlux || totalRate) {
                expression = mathExpression(math, 0, &idSubs);
            } else {
                const auto rawExpr = mathExpression(math, 0, &idSubs);
                if (!tryStripReactantFactors(rawExpr, stripReactantIds, expression)) {
                    // Non-mass-action SBML kinetic law (e.g. Michaelis-Menten,
                    // Hill, Sat, or piecewise extent flux): preserve exact SBML
                    // flux semantics by lowering as an absolute-flux reaction.
                    absoluteFlux = true;
                    totalRate = true;
                    if (!forceAbsoluteFlux) {
                        absoluteFluxReactionIndices.insert(static_cast<std::size_t>(index));
                    }
                    for (const auto& sub : postStripReactantSubs) {
                        referencedSpeciesGroups.emplace_back(sub.groupId, sub.speciesIndex);
                        idSubs[sub.rawId] = sub.replacement;
                    }
                    postStripReactantSubs.clear();
                    expression = mathExpression(math, 0, &idSubs);
                }
            }
            if (!absoluteFlux && !totalRate && !postStripReactantSubs.empty()) {
                const auto isIdentChar = [](unsigned char c) {
                    return std::isalnum(c) != 0 || c == '_';
                };
                for (const auto& sub : postStripReactantSubs) {
                    std::string replaced;
                    replaced.reserve(expression.size());
                    bool matched = false;
                    std::size_t pos = 0;
                    while (pos < expression.size()) {
                        const auto hit = expression.find(sub.stripToken, pos);
                        if (hit == std::string::npos) {
                            replaced.append(expression, pos, std::string::npos);
                            break;
                        }
                        const bool leftOk = hit == 0 ||
                            !isIdentChar(static_cast<unsigned char>(expression[hit - 1]));
                        const std::size_t after = hit + sub.stripToken.size();
                        const bool rightOk = after >= expression.size() ||
                            !isIdentChar(static_cast<unsigned char>(expression[after]));
                        if (leftOk && rightOk) {
                            replaced.append(expression, pos, hit - pos);
                            replaced.append(sub.replacement);
                            matched = true;
                            pos = after;
                        } else {
                            replaced.append(expression, pos, after - pos);
                            pos = after;
                        }
                    }
                    if (matched) {
                        referencedSpeciesGroups.emplace_back(sub.groupId, sub.speciesIndex);
                        expression = std::move(replaced);
                    }
                }
            }
            if (!absoluteFlux && !totalRate) {
                double totalDivisor = 1.0;
                for (const auto& reactantId : reactantIds) {
                    if (const auto it = speciesConcDivisors.find(reactantId);
                        it != speciesConcDivisors.end()) {
                        totalDivisor *= it->second;
                    }
                }
                if (!result.compartmentSizes.empty()) {
                    double bngUnitFactor = 1.0;
                    if (!reactantIds.empty()) {
                        std::vector<compile::ReactantCompartment> reactantComps;
                        reactantComps.reserve(reactantIds.size());
                        for (const auto& reactantId : reactantIds) {
                            const auto compIt = speciesCompartments.find(reactantId);
                            if (compIt == speciesCompartments.end()) continue;
                            const auto sizeIt = result.compartmentSizes.find(compIt->second);
                            const auto dimIt = result.compartmentDimensions.find(compIt->second);
                            if (sizeIt == result.compartmentSizes.end() ||
                                dimIt == result.compartmentDimensions.end()) {
                                continue;
                            }
                            reactantComps.push_back({dimIt->second, sizeIt->second});
                        }
                        if (const auto uf = compile::reactantUnitConversionFactor(reactantComps);
                            uf.has_value()) {
                            bngUnitFactor = *uf;
                        }
                    } else if (!productIds.empty()) {
                        std::string prodComp;
                        bool allSame = true;
                        for (const auto& productId : productIds) {
                            const auto compIt = speciesCompartments.find(productId);
                            if (compIt == speciesCompartments.end() || compIt->second.empty()) {
                                allSame = false;
                                break;
                            }
                            if (prodComp.empty()) {
                                prodComp = compIt->second;
                            } else if (prodComp != compIt->second) {
                                allSame = false;
                                break;
                            }
                        }
                        if (allSame && !prodComp.empty()) {
                            if (const auto sizeIt = result.compartmentSizes.find(prodComp);
                                sizeIt != result.compartmentSizes.end()) {
                                bngUnitFactor = sizeIt->second;
                            }
                        }
                    }
                    totalDivisor *= bngUnitFactor;
                }
                if (std::abs(totalDivisor - 1.0) > 1e-15) {
                    std::ostringstream scaled;
                    scaled << "(" << expression << ")/" << std::setprecision(17) << totalDivisor;
                    expression = scaled.str();
                }
            }
            return expression;
        }

void lowerStructuredBng2Sbml(
    const TiXmlElement* model,
    NetReader::ParseResult& result,
    const std::unordered_map<std::string, int>& speciesIndices,
    const std::unordered_map<std::string, std::string>& speciesCompartments,
    const std::unordered_map<std::string, double>& speciesConcDivisors,
    const std::unordered_set<std::string>& assignmentRuleSpecies,
    const std::unordered_set<std::string>& assignmentRuleVariables,
    const std::unordered_map<std::string, std::string>& linearRuleSubs,
    const std::unordered_map<std::string, std::string>& reservedIdRenames) {
    const auto* speciesList = firstChildLocal(model, "listOfSpecies");
    std::map<std::string, std::string> idToName;
    std::map<std::string, StructuredSpeciesName> parsedNames;
    std::map<std::string, StructuredMoleculeType> moleculeTypes;
    std::vector<std::string> ids;
    for (const auto* species = firstChildLocal(speciesList, "species"); species != nullptr;
         species = nextSiblingLocal(species, "species")) {
        const auto id = attribute(species, "id");
        const auto name = attribute(species, "name", id);
        StructuredSpeciesName parsed;
        if (!parseStructuredSpeciesName(name, parsed)) {
            throw std::runtime_error(
                "SBML atomize=true could not infer molecule boundaries from species name " +
                name);
        }
        idToName[id] = name;
        parsedNames[name] = parsed;
        ids.push_back(id);
        for (const auto& molecule : parsed.molecules) {
            moleculeTypes[molecule];
        }
        if (!parsed.state.empty()) {
            moleculeTypes[parsed.molecules.front()].states.insert("0");
            moleculeTypes[parsed.molecules.front()].states.insert(parsed.state);
        }
    }

    for (const auto& [name, parsed] : parsedNames) {
        for (std::size_t i = 1; i < parsed.molecules.size(); ++i) {
            const auto& left = parsed.molecules[i - 1];
            const auto& right = parsed.molecules[i];
            moleculeTypes[left].sites.insert(lowerName(right));
            moleculeTypes[right].sites.insert(lowerName(left));
        }
    }

    std::vector<std::string> loweredSpecies;
    loweredSpecies.reserve(ids.size());
    std::map<std::string, std::string> groupNames;
    for (const auto* species = firstChildLocal(speciesList, "species"); species != nullptr;
         species = nextSiblingLocal(species, "species")) {
        const auto id = attribute(species, "id");
        const auto name = idToName.at(id);
        std::string pattern;
        const auto compartment = attribute(species, "compartment");
        if (!compartment.empty()) {
            pattern = "@" + compartment + "::";
        }
        if (parseBool(attribute(species, "constant")) ||
            parseBool(attribute(species, "boundaryCondition"))) {
            pattern += '$';
        }
        pattern += lowerStructuredSpecies(parsedNames.at(name), moleculeTypes);
        std::string amount;
        const auto spIdxIt = speciesIndices.find(id);
        if (spIdxIt != speciesIndices.end() && spIdxIt->second >= 1 &&
            static_cast<std::size_t>(spIdxIt->second - 1) < result.species.size()) {
            amount = result.species[static_cast<std::size_t>(spIdxIt->second - 1)].second;
        }
        if (amount.empty()) {
            amount = attribute(species, "initialAmount");
        }
        if (amount.empty()) {
            amount = attribute(species, "initialConcentration", "0");
        }
        loweredSpecies.emplace_back(pattern + "\t" + amount);
        auto groupName = sanitizeName(name);
        if (!compartment.empty()) {
            groupName += "_" + sanitizeName(compartment);
        }
        if (!groupNames.emplace(id, groupName).second) {
            throw std::runtime_error("duplicate structured SBML species id " + id);
        }
    }
    result.species.clear();
    for (const auto& entry : loweredSpecies) {
        const auto tab = entry.find('\t');
        result.species.emplace_back(entry.substr(0, tab), entry.substr(tab + 1));
    }

    result.reactions.clear();
    result.absoluteFluxReactionIndices.clear();
    result.rawFunctionLines.erase(
        std::remove_if(result.rawFunctionLines.begin(), result.rawFunctionLines.end(),
                       [](const std::string& line) {
                           return line.find("functionRate") != std::string::npos;
                       }),
        result.rawFunctionLines.end());
    int reactionIndex = 0;
    int generatedFunctionIndex = 1;
    int nextFunctionLineIndex = static_cast<int>(result.rawFunctionLines.size()) + 1;
    std::vector<std::pair<std::string, int>> referencedSpeciesGroups;
    for (const auto* reaction = firstChildLocal(firstChildLocal(model, "listOfReactions"), "reaction");
         reaction != nullptr; reaction = nextSiblingLocal(reaction, "reaction")) {
        ++reactionIndex;
        std::vector<int> reactantIndices;
        std::vector<std::string> reactantIds;
        std::vector<int> productIndices;
        std::vector<std::string> productIds;
        const auto collect = [&](const char* listName, std::vector<int>& indices,
                                 std::vector<std::string>* names) {
            const auto* list = firstChildLocal(reaction, listName);
            if (list == nullptr) {
                return;
            }
            for (const auto* reference = firstChildLocal(list, "speciesReference");
                 reference != nullptr;
                 reference = nextSiblingLocal(reference, "speciesReference")) {
                const auto id = attribute(reference, "species");
                const auto found = speciesIndices.find(id);
                if (found == speciesIndices.end()) {
                    throw std::runtime_error("structured SBML references unknown species " + id);
                }
                const auto copies = stoichiometry(reference);
                for (int copy = 0; copy < copies; ++copy) {
                    indices.push_back(found->second);
                    if (names != nullptr) {
                        names->push_back(id);
                    }
                }
            }
        };
        collect("listOfReactants", reactantIndices, &reactantIds);
        collect("listOfProducts", productIndices, &productIds);
        auto rate = lowerSbmlReactionRate(
            reaction, result, speciesIndices, speciesCompartments,
            speciesConcDivisors, assignmentRuleSpecies, assignmentRuleVariables,
            linearRuleSubs, reservedIdRenames, reactantIds, productIds,
            reactionIndex, referencedSpeciesGroups,
            result.absoluteFluxReactionIndices);
        std::map<int, int> counts;
        for (const auto index : reactantIndices) {
            ++counts[index];
        }
        if (counts.size() < reactantIndices.size()) {
            if (reactantIndices.size() != 2 || counts.size() != 1 || rate.empty()) {
                throw std::runtime_error(
                    "SBML atomize=true supports only binary duplicate-reactant symmetry factors");
            }
            const auto functionName = "functionRate" + std::to_string(generatedFunctionIndex++);
            const bool simpleRate = !rate.empty() && std::all_of(
                rate.begin(), rate.end(), [](unsigned char ch) {
                    return std::isalnum(ch) != 0 || ch == '_' || ch == '.';
                });
            const std::string doubledRate = simpleRate ? (rate + "*2") : ("(" + rate + ")*2");
            result.functions.emplace_back(functionName, doubledRate);
            result.rawFunctionLines.push_back(
                std::to_string(nextFunctionLineIndex++) + " " + functionName + "() " + doubledRate);
            rate = "0.5*" + functionName;
        }
        std::ostringstream line;
        line << reactionIndex << ' ' << indexList(reactantIndices) << ' '
             << indexList(productIndices) << ' ' << rate;
        const auto id = attribute(reaction, "id");
        if (!id.empty()) {
            line << " #" << id;
        }
        result.reactions.push_back(line.str());
    }

    result.rawGroupLines.clear();
    int groupIndex = 0;
    std::set<std::string> emittedStructuredGroups;
    for (const auto* species = firstChildLocal(speciesList, "species"); species != nullptr;
         species = nextSiblingLocal(species, "species")) {
        ++groupIndex;
        const auto id = attribute(species, "id");
        emittedStructuredGroups.insert(groupNames.at(id));
        result.rawGroupLines.push_back(
            std::to_string(groupIndex) + " " + groupNames.at(id) + " " +
            std::to_string(speciesIndices.at(id)));
    }
    for (const auto& [groupName, spIndex] : referencedSpeciesGroups) {
        if (emittedStructuredGroups.insert(groupName).second) {
            ++groupIndex;
            result.rawGroupLines.push_back(
                std::to_string(groupIndex) + " " + groupName + " " +
                std::to_string(spIndex));
        }
    }
}

bool elementContainsDelay(const TiXmlElement* elem) {
    if (elem == nullptr) return false;
    const std::string tag = localName(elem->Value());
    if (tag == "annotation" || tag == "notes") return false;
    if (tag == "delay") {
        const auto* math = firstChildLocal(elem, "math");
        if (math == nullptr) return false;
        try {
            const std::string expr = stripOuterParens(mathExpression(math));
            if (!expr.empty()) {
                std::size_t consumed = 0;
                const double val = std::stod(expr, &consumed);
                if (consumed == expr.size() && val == 0.0) {
                    return false;
                }
            }
        } catch (...) {
        }
        return true;
    }
    if (tag == "csymbol") {
        const std::string url = attribute(elem, "definitionURL");
        const std::string text = trim(elementText(elem));
        if (url == "http://www.sbml.org/sbml/symbols/delay" || text == "delay") {
            return true;
        }
    }
    for (const auto* child = elem->FirstChildElement(); child != nullptr;
         child = child->NextSiblingElement()) {
        if (elementContainsDelay(child)) return true;
    }
    return false;
}

bool elementContainsRateOf(const TiXmlElement* elem) {
    if (elem == nullptr) return false;
    const std::string tag = localName(elem->Value());
    if (tag == "annotation" || tag == "notes") return false;
    if (tag == "csymbol") {
        const std::string url = attribute(elem, "definitionURL");
        const std::string text = trim(elementText(elem));
        if (url == "http://www.sbml.org/sbml/symbols/rateOf" || text == "rateOf") {
            return true;
        }
    }
    for (const auto* child = elem->FirstChildElement(); child != nullptr;
         child = child->NextSiblingElement()) {
        if (elementContainsRateOf(child)) return true;
    }
    return false;
}

class ConstExprEvaluator {
public:
    explicit ConstExprEvaluator(const std::unordered_map<std::string, double>& env)
        : env_(env) {}

    bool evaluate(const std::string& expr, double& out) {
        src_ = expr;
        pos_ = 0;
        if (!parseOr(out)) return false;
        skipWs();
        return pos_ == src_.size() && std::isfinite(out);
    }

private:
    const std::unordered_map<std::string, double>& env_;
    std::string src_;
    std::size_t pos_ = 0;

    void skipWs() {
        while (pos_ < src_.size() && std::isspace(static_cast<unsigned char>(src_[pos_]))) {
            ++pos_;
        }
    }

    bool matchStr(const char* s) {
        skipWs();
        const std::size_t len = std::strlen(s);
        if (src_.compare(pos_, len, s) == 0) {
            pos_ += len;
            return true;
        }
        return false;
    }

    bool parseOr(double& out) {
        if (!parseAnd(out)) return false;
        while (matchStr("||")) {
            double rhs = 0.0;
            if (!parseAnd(rhs)) return false;
            out = (out != 0.0 || rhs != 0.0) ? 1.0 : 0.0;
        }
        return true;
    }

    bool parseAnd(double& out) {
        if (!parseRel(out)) return false;
        while (matchStr("&&")) {
            double rhs = 0.0;
            if (!parseRel(rhs)) return false;
            out = (out != 0.0 && rhs != 0.0) ? 1.0 : 0.0;
        }
        return true;
    }

    bool parseRel(double& out) {
        if (!parseAdd(out)) return false;
        for (;;) {
            if (matchStr("<=")) {
                double rhs = 0.0; if (!parseAdd(rhs)) return false;
                out = (out <= rhs) ? 1.0 : 0.0;
            } else if (matchStr(">=")) {
                double rhs = 0.0; if (!parseAdd(rhs)) return false;
                out = (out >= rhs) ? 1.0 : 0.0;
            } else if (matchStr("==")) {
                double rhs = 0.0; if (!parseAdd(rhs)) return false;
                out = (out == rhs) ? 1.0 : 0.0;
            } else if (matchStr("!=")) {
                double rhs = 0.0; if (!parseAdd(rhs)) return false;
                out = (out != rhs) ? 1.0 : 0.0;
            } else if (matchStr("<")) {
                double rhs = 0.0; if (!parseAdd(rhs)) return false;
                out = (out < rhs) ? 1.0 : 0.0;
            } else if (matchStr(">")) {
                double rhs = 0.0; if (!parseAdd(rhs)) return false;
                out = (out > rhs) ? 1.0 : 0.0;
            } else {
                break;
            }
        }
        return true;
    }

    bool parseAdd(double& out) {
        if (!parseMul(out)) return false;
        for (;;) {
            if (matchStr("+")) {
                double rhs = 0.0; if (!parseMul(rhs)) return false;
                out += rhs;
            } else if (matchStr("-")) {
                double rhs = 0.0; if (!parseMul(rhs)) return false;
                out -= rhs;
            } else {
                break;
            }
        }
        return true;
    }

    bool parseMul(double& out) {
        if (!parsePow(out)) return false;
        for (;;) {
            if (matchStr("*")) {
                double rhs = 0.0; if (!parsePow(rhs)) return false;
                out *= rhs;
            } else if (matchStr("/")) {
                double rhs = 0.0; if (!parsePow(rhs)) return false;
                if (rhs == 0.0) return false;
                out /= rhs;
            } else {
                break;
            }
        }
        return true;
    }

    bool parsePow(double& out) {
        if (!parseUnary(out)) return false;
        if (matchStr("^")) {
            double rhs = 0.0;
            if (!parsePow(rhs)) return false;
            out = std::pow(out, rhs);
        }
        return true;
    }

    bool parseUnary(double& out) {
        if (matchStr("-")) {
            if (!parseUnary(out)) return false;
            out = -out;
            return true;
        }
        if (matchStr("+")) {
            return parseUnary(out);
        }
        if (matchStr("!")) {
            if (!parseUnary(out)) return false;
            out = (out == 0.0) ? 1.0 : 0.0;
            return true;
        }
        return parsePrimary(out);
    }

    bool parsePrimary(double& out) {
        skipWs();
        if (pos_ >= src_.size()) return false;
        if (matchStr("(")) {
            if (!parseOr(out)) return false;
            return matchStr(")");
        }
        if (std::isdigit(static_cast<unsigned char>(src_[pos_])) || src_[pos_] == '.') {
            const char* start = src_.c_str() + pos_;
            char* endPtr = nullptr;
            out = std::strtod(start, &endPtr);
            if (endPtr == start) return false;
            pos_ += static_cast<std::size_t>(endPtr - start);
            return true;
        }
        if (std::isalpha(static_cast<unsigned char>(src_[pos_])) || src_[pos_] == '_') {
            std::size_t start = pos_;
            while (pos_ < src_.size() &&
                   (std::isalnum(static_cast<unsigned char>(src_[pos_])) || src_[pos_] == '_')) {
                ++pos_;
            }
            const std::string ident = src_.substr(start, pos_ - start);
            if (matchStr("(")) {
                std::vector<double> args;
                if (!matchStr(")")) {
                    for (;;) {
                        double arg = 0.0;
                        if (!parseOr(arg)) return false;
                        args.push_back(arg);
                        if (matchStr(")")) break;
                        if (!matchStr(",")) return false;
                    }
                }
                if (ident == "exp" && args.size() == 1) { out = std::exp(args[0]); return true; }
                if ((ident == "ln" || ident == "log") && args.size() == 1) { out = std::log(args[0]); return true; }
                if (ident == "log10" && args.size() == 1) { out = std::log10(args[0]); return true; }
                if (ident == "log2" && args.size() == 1) { out = std::log2(args[0]); return true; }
                if (ident == "sqrt" && args.size() == 1) { out = std::sqrt(args[0]); return true; }
                if (ident == "abs" && args.size() == 1) { out = std::abs(args[0]); return true; }
                if (ident == "sin" && args.size() == 1) { out = std::sin(args[0]); return true; }
                if (ident == "cos" && args.size() == 1) { out = std::cos(args[0]); return true; }
                if (ident == "tan" && args.size() == 1) { out = std::tan(args[0]); return true; }
                if (ident == "asin" && args.size() == 1) { out = std::asin(args[0]); return true; }
                if (ident == "acos" && args.size() == 1) { out = std::acos(args[0]); return true; }
                if (ident == "atan" && args.size() == 1) { out = std::atan(args[0]); return true; }
                if (ident == "sinh" && args.size() == 1) { out = std::sinh(args[0]); return true; }
                if (ident == "cosh" && args.size() == 1) { out = std::cosh(args[0]); return true; }
                if (ident == "tanh" && args.size() == 1) { out = std::tanh(args[0]); return true; }
                if (ident == "floor" && args.size() == 1) { out = std::floor(args[0]); return true; }
                if (ident == "ceil" && args.size() == 1) { out = std::ceil(args[0]); return true; }
                if ((ident == "pow" || ident == "power") && args.size() == 2) { out = std::pow(args[0], args[1]); return true; }
                if (ident == "quotient" && args.size() == 2 && args[1] != 0.0) { out = std::trunc(args[0] / args[1]); return true; }
                if (ident == "min" && !args.empty()) { out = *std::min_element(args.begin(), args.end()); return true; }
                if (ident == "max" && !args.empty()) { out = *std::max_element(args.begin(), args.end()); return true; }
                if (ident == "if" && args.size() == 3) { out = (args[0] != 0.0) ? args[1] : args[2]; return true; }
                return false;
            }
            if (ident == "pi") { out = 3.1415926535897932; return true; }
            if (ident == "e") { out = 2.7182818284590451; return true; }
            const auto it = env_.find(ident);
            if (it == env_.end()) return false;
            out = it->second;
            return true;
        }
        return false;
    }
};

bool tryEvaluateConstantExpr(const std::string& expr,
                             const std::unordered_map<std::string, double>& env,
                             double& out) {
    ConstExprEvaluator eval(env);
    return eval.evaluate(expr, out);
}

std::string findUsedUnsupportedPackage(
    const TiXmlElement* elem,
    const std::unordered_map<std::string, std::string>& unsupportedPrefixes) {
    if (elem == nullptr || unsupportedPrefixes.empty()) return {};
    const std::string rawTag = elem->Value() ? elem->Value() : "";
    const std::string local = localName(rawTag.c_str());
    if (local == "annotation" || local == "notes") return {};
    const auto colon = rawTag.find(':');
    if (colon != std::string::npos) {
        const std::string pfx = rawTag.substr(0, colon);
        if (unsupportedPrefixes.count(pfx) != 0) return pfx;
    }
    for (const TiXmlAttribute* attr = elem->FirstAttribute(); attr != nullptr;
         attr = attr->Next()) {
        const std::string attrName = attr->Name() ? attr->Name() : "";
        const auto attrColon = attrName.find(':');
        if (attrColon != std::string::npos) {
            const std::string pfx = attrName.substr(0, attrColon);
            if (unsupportedPrefixes.count(pfx) != 0) return pfx;
        }
    }
    for (const auto* child = elem->FirstChildElement(); child != nullptr;
         child = child->NextSiblingElement()) {
        const auto found = findUsedUnsupportedPackage(child, unsupportedPrefixes);
        if (!found.empty()) return found;
    }
    return {};
}

template <typename ParamMap>
bool exprOnlyReferencesDeclaredParams(
    const std::string& expr,
    const ParamMap& declaredParams) {
    for (std::size_t i = 0; i < expr.size();) {
        const unsigned char ch = static_cast<unsigned char>(expr[i]);
        if (std::isdigit(ch) || ch == '.') {
            while (i < expr.size() &&
                   (std::isdigit(static_cast<unsigned char>(expr[i])) || expr[i] == '.')) {
                ++i;
            }
            if (i < expr.size() && (expr[i] == 'e' || expr[i] == 'E')) {
                ++i;
                if (i < expr.size() && (expr[i] == '+' || expr[i] == '-')) {
                    ++i;
                }
                while (i < expr.size() && std::isdigit(static_cast<unsigned char>(expr[i]))) {
                    ++i;
                }
            }
            continue;
        }
        if (std::isalpha(ch) || ch == '_') {
            const std::size_t start = i;
            while (i < expr.size() &&
                   (std::isalnum(static_cast<unsigned char>(expr[i])) || expr[i] == '_')) {
                ++i;
            }
            const std::string ident = expr.substr(start, i - start);
            std::size_t look = i;
            while (look < expr.size() && std::isspace(static_cast<unsigned char>(expr[look]))) {
                ++look;
            }
            if (look < expr.size() && expr[look] == '(') {
                continue;
            }
            if (ident == "pi" || ident == "e" || ident == "time") {
                continue;
            }
            if (declaredParams.find(ident) == declaredParams.end()) {
                return false;
            }
            continue;
        }
        ++i;
    }
    return true;
}

NetReader::ParseResult parseDocument(
    const TiXmlDocument& document,
    bool atomize,
    bool rejectUnsupportedFeatures,
    bool lowerRateRulesToReactions) {
    NetReader::ParseResult result;
    const auto* root = document.RootElement();
    const auto* model = firstChildLocal(root, "model");
    if (root == nullptr || localName(root->Value()) != "sbml" || model == nullptr) {
        result.error = "SBML document has no model element";
        return result;
    }
    try {
        // Reject SBML Level 3 packages declared as required="true" OR actively
        // used in model elements/attributes (e.g. comp, multi, fbc, qual,
        // spatial). The distrib package csymbols are supported natively.
        std::unordered_map<std::string, std::string> xmlnsPrefixToUri;
        std::unordered_map<std::string, std::string> unsupportedPkgPrefixes;
        for (const TiXmlAttribute* attr = root->FirstAttribute(); attr != nullptr;
             attr = attr->Next()) {
            const std::string attrName = attr->Name() ? attr->Name() : "";
            const std::string attrVal = attr->Value() ? attr->Value() : "";
            if (attrName.rfind("xmlns:", 0) == 0) {
                const std::string pfx = attrName.substr(6);
                xmlnsPrefixToUri[pfx] = attrVal;
                const bool isCoreOrXml =
                    attrVal.find("/sbml/level") != std::string::npos &&
                    attrVal.find("/core") == std::string::npos &&
                    attrVal.find("/distrib/") == std::string::npos;
                if (isCoreOrXml || pfx == "comp" || pfx == "multi" ||
                    pfx == "fbc" || pfx == "qual" || pfx == "spatial" ||
                    pfx == "layout" || pfx == "groups") {
                    unsupportedPkgPrefixes[pfx] = attrVal;
                }
            }
        }
        for (const TiXmlAttribute* attr = root->FirstAttribute(); attr != nullptr;
             attr = attr->Next()) {
            const std::string attrName = attr->Name() ? attr->Name() : "";
            const auto colon = attrName.find(':');
            if (colon == std::string::npos) continue;
            const std::string pkgPrefix = attrName.substr(0, colon);
            const std::string attrLocal = attrName.substr(colon + 1);
            if (attrLocal != "required" || !parseBool(attr->Value() ? attr->Value() : "")) {
                continue;
            }
            const auto uriIt = xmlnsPrefixToUri.find(pkgPrefix);
            const bool isDistrib =
                pkgPrefix == "distrib" ||
                (uriIt != xmlnsPrefixToUri.end() &&
                 uriIt->second.find("/distrib/") != std::string::npos);
            if (!isDistrib) {
                throw std::runtime_error(
                    "SBML required package '" + pkgPrefix + "' (" + attrName +
                    "=\"true\") is not supported by native SbmlReader; "
                    "use bionetgen.from_sbml() for full SBML import");
            }
        }
        if (const auto usedPkg = findUsedUnsupportedPackage(model, unsupportedPkgPrefixes);
            !usedPkg.empty()) {
            throw std::runtime_error(
                "SBML package '" + usedPkg +
                "' constructs are not supported by native SbmlReader; "
                "use bionetgen.from_sbml() for full SBML import");
        }
        if (rejectUnsupportedFeatures) {
            for (const auto& [pfx, uri] : unsupportedPkgPrefixes) {
                if (pfx == "comp" || pfx == "multi" || pfx == "fbc" ||
                    pfx == "qual" || pfx == "spatial" ||
                    uri.find("/sbml/level") != std::string::npos) {
                    throw std::runtime_error(
                        "SBML package '" + pfx +
                        "' is not supported by native SbmlReader; "
                        "use bionetgen.from_sbml() for full SBML import");
                }
            }
        }
        std::unordered_map<std::string, SbmlFunctionDef> sbmlFunctionDefs;
        if (const auto* funcDefs = firstChildLocal(model, "listOfFunctionDefinitions");
            funcDefs != nullptr) {
            for (const auto* fn = firstChildLocal(funcDefs, "functionDefinition");
                 fn != nullptr; fn = nextSiblingLocal(fn, "functionDefinition")) {
                const auto id = attribute(fn, "id");
                const auto* mathEl = firstChildLocal(fn, "math");
                const auto* lambdaEl =
                    mathEl != nullptr ? firstChildLocal(mathEl, "lambda") : nullptr;
                if (id.empty() || lambdaEl == nullptr) {
                    result.hasFunctionDefinitions = true;
                    continue;
                }
                SbmlFunctionDef def;
                const TiXmlElement* bodyEl = nullptr;
                bool ok = true;
                for (const auto* child = lambdaEl->FirstChildElement(); child != nullptr;
                     child = child->NextSiblingElement()) {
                    const std::string ctag = localName(child->Value());
                    if (ctag == "bvar") {
                        const auto* ciEl = firstChildLocal(child, "ci");
                        const std::string argName = ciEl != nullptr ? trim(elementText(ciEl)) : "";
                        if (argName.empty()) {
                            ok = false;
                            break;
                        }
                        def.args.push_back(argName);
                    } else {
                        bodyEl = child;
                    }
                }
                if (!ok || bodyEl == nullptr) {
                    result.hasFunctionDefinitions = true;
                } else {
                    def.body = bodyEl;
                    sbmlFunctionDefs[id] = std::move(def);
                }
            }
        }
        ScopedSbmlFunctionDefs funcDefsScope(&sbmlFunctionDefs);

        if (elementContainsDelay(model)) {
            result.hasDelays = true;
        }

        std::unordered_set<std::string> rateRuleTargets;
        if (const auto* preRules = firstChildLocal(model, "listOfRules");
            preRules != nullptr) {
            for (const auto* rr = firstChildLocal(preRules, "rateRule");
                 rr != nullptr; rr = nextSiblingLocal(rr, "rateRule")) {
                const auto v = attribute(rr, "variable");
                if (!v.empty()) rateRuleTargets.insert(v);
            }
        }
        std::unordered_set<std::string> eventTargets;
        if (const auto* preEvents = firstChildLocal(model, "listOfEvents");
            preEvents != nullptr) {
            for (const auto* ev = firstChildLocal(preEvents, "event");
                 ev != nullptr; ev = nextSiblingLocal(ev, "event")) {
                if (const auto* eal = firstChildLocal(ev, "listOfEventAssignments")) {
                    for (const auto* ea = firstChildLocal(eal, "eventAssignment");
                         ea != nullptr; ea = nextSiblingLocal(ea, "eventAssignment")) {
                        const auto v = attribute(ea, "variable");
                        if (!v.empty()) eventTargets.insert(v);
                    }
                }
            }
        }

        result.fromSbml = true;
        std::unordered_map<std::string, int> speciesIndices;
        std::set<std::string> usedNames;

        // Collect all declared SBML SIds so any user identifier colliding with
        // BNG3's simulation clock symbol "time" or BNGL lexer/math keywords
        // (sin, cos, exp, ln, if, min, max, etc.) can be hygienically renamed
        // without colliding with any existing model identifier.
        std::unordered_set<std::string> allDeclaredIds;
        std::vector<std::string> reservedIdsToRename;
        std::unordered_set<std::string> seenReservedIds;
        const auto registerDeclaredId = [&](const std::string& id, bool canCollideWithBngl, const char* role) {
            if (id.empty()) return;
            validateSbmlSId(id, role);
            allDeclaredIds.insert(id);
            if (canCollideWithBngl && isReservedBnglIdentifier(id) &&
                seenReservedIds.insert(id).second) {
                reservedIdsToRename.push_back(id);
            }
        };
        if (const auto* comps = firstChildLocal(model, "listOfCompartments")) {
            for (const auto* c = firstChildLocal(comps, "compartment"); c != nullptr;
                 c = nextSiblingLocal(c, "compartment")) {
                registerDeclaredId(attribute(c, "id"), false, "compartment id");
            }
        }
        if (const auto* sps = firstChildLocal(model, "listOfSpecies")) {
            for (const auto* s = firstChildLocal(sps, "species"); s != nullptr;
                 s = nextSiblingLocal(s, "species")) {
                registerDeclaredId(attribute(s, "id"), true, "species id");
            }
        }
        if (const auto* ps = firstChildLocal(model, "listOfParameters")) {
            for (const auto* p = firstChildLocal(ps, "parameter"); p != nullptr;
                 p = nextSiblingLocal(p, "parameter")) {
                registerDeclaredId(attribute(p, "id"), true, "parameter id");
            }
        }
        if (const auto* rs = firstChildLocal(model, "listOfRules")) {
            for (auto* r = rs->FirstChildElement(); r != nullptr;
                 r = r->NextSiblingElement()) {
                registerDeclaredId(attribute(r, "variable"), true, "rule variable");
            }
        }
        if (const auto* rxns = firstChildLocal(model, "listOfReactions")) {
            for (const auto* rxn = firstChildLocal(rxns, "reaction"); rxn != nullptr;
                 rxn = nextSiblingLocal(rxn, "reaction")) {
                registerDeclaredId(attribute(rxn, "id"), false, "reaction id");
                for (const char* listTag : {"listOfReactants", "listOfProducts"}) {
                    if (const auto* list = firstChildLocal(rxn, listTag)) {
                        for (const auto* ref = firstChildLocal(list, "speciesReference");
                             ref != nullptr;
                             ref = nextSiblingLocal(ref, "speciesReference")) {
                            registerDeclaredId(attribute(ref, "id"), true, "speciesReference id");
                        }
                    }
                }
            }
        }
        std::unordered_map<std::string, std::string> reservedIdRenames;
        for (const auto& reservedId : reservedIdsToRename) {
            std::string candidate = "__sbml_id_" + reservedId;
            for (int suffix = 1; allDeclaredIds.count(candidate) != 0; ++suffix) {
                candidate = "__sbml_id_" + reservedId + "_" + std::to_string(suffix);
            }
            allDeclaredIds.insert(candidate);
            reservedIdRenames[reservedId] = candidate;
        }
        const auto emitId = [&](const std::string& rawId) -> std::string {
            const auto it = reservedIdRenames.find(rawId);
            return it != reservedIdRenames.end() ? it->second : rawId;
        };

        const auto* unitDefinitions = firstChildLocal(model, "listOfUnitDefinitions");
        if (unitDefinitions != nullptr) {
            for (const auto* definition = firstChildLocal(unitDefinitions, "unitDefinition");
                 definition != nullptr;
                 definition = nextSiblingLocal(definition, "unitDefinition")) {
                const auto id = attribute(definition, "id");
                if (id.empty()) continue;
                validateSbmlSId(id, "unitDefinition id");
                const auto expression = unitDefinitionExpression(definition);
                if (expression.empty()) throw std::runtime_error(
                    "SBML unit definition '" + id + "' is empty");
                result.unitDefinitions[id] = expression;
            }
        }
        for (const char* role : {"timeUnits", "substanceUnits", "volumeUnits",
                                 "areaUnits", "lengthUnits", "extentUnits"}) {
            const auto value = attribute(model, role);
            if (!value.empty()) result.unitDefaults[role] = value;
        }
        // Level 2 expresses model-wide defaults through UnitDefinition ids,
        // not Model attributes.  The reserved ids have the same default-unit
        // meaning as their corresponding Level 3 attributes.
        if (attribute(root, "level") == "2") {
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

        if (!attribute(model, "conversionFactor").empty()) {
            throw std::runtime_error(
                "SBML model conversionFactor is not supported by native SbmlReader; "
                "use bionetgen.from_sbml() for full SBML import");
        }

        const auto* compartments = firstChildLocal(model, "listOfCompartments");
        bool sawAnyExplicitUnit = !result.unitDefaults.empty();
        if (compartments != nullptr) {
            for (const auto* compartment = firstChildLocal(compartments, "compartment");
                 compartment != nullptr;
                 compartment = nextSiblingLocal(compartment, "compartment")) {
                const auto id = attribute(compartment, "id");
                if (id.empty()) {
                    throw std::runtime_error(
                        "SBML compartment is missing required 'id' attribute");
                }
                result.compartments.push_back(id);
                const auto unit = attribute(compartment, "units");
                if (!unit.empty()) {
                    result.compartmentUnits[id] = unit;
                    sawAnyExplicitUnit = true;
                }
                const auto sizeText = attribute(compartment, "size", "1");
                const auto dimText = attribute(compartment, "spatialDimensions", "3");
                try {
                    std::size_t sizeConsumed = 0;
                    const double size = std::stod(sizeText, &sizeConsumed);
                    if (sizeConsumed != sizeText.size() || !std::isfinite(size) || size <= 0.0) {
                        throw std::runtime_error("invalid size");
                    }
                    int dim = 0;
                    if (!parseIntegralDouble(dimText, dim) || dim < 0) {
                        throw std::runtime_error("invalid dimension");
                    }
                    result.compartmentSizes[id] = size;
                    result.compartmentDimensions[id] = dim;
                } catch (...) {
                    throw std::runtime_error(
                        "SBML compartment '" + id +
                        "' size must be finite and positive and spatialDimensions non-negative");
                }
            }
        }

        std::unordered_map<std::string, double> rawConstantParams;
        const auto* parameterList = firstChildLocal(model, "listOfParameters");
        if (parameterList != nullptr) {
            for (const auto* parameter = firstChildLocal(parameterList, "parameter");
                 parameter != nullptr;
                 parameter = nextSiblingLocal(parameter, "parameter")) {
                const auto id = attribute(parameter, "id");
                if (id.empty()) continue;
                const auto emittedParamId = emitId(id);
                const auto unit = attribute(parameter, "units");
                if (!unit.empty()) result.parameterUnits[emittedParamId] = unit;
                const auto value = trim(attribute(parameter, "value"));
                if (!value.empty()) {
                    std::size_t consumed = 0;
                    const double numVal = std::stod(value, &consumed);
                    if (consumed != value.size()) {
                        throw std::runtime_error(
                            "SBML parameter '" + id + "' has invalid numeric value: " + value);
                    }
                    result.parameters[emittedParamId] = numVal;
                    if (rateRuleTargets.count(id) == 0 && eventTargets.count(id) == 0) {
                        rawConstantParams[id] = numVal;
                    }
                } else {
                    result.parameters[emittedParamId] = 0.0;
                }
            }
        }

        if (const auto* preSpList = firstChildLocal(model, "listOfSpecies");
            preSpList != nullptr && !sawAnyExplicitUnit) {
            for (const auto* sp = firstChildLocal(preSpList, "species");
                 sp != nullptr; sp = nextSiblingLocal(sp, "species")) {
                if (!attribute(sp, "substanceUnits").empty() ||
                    !attribute(sp, "units").empty()) {
                    sawAnyExplicitUnit = true;
                    break;
                }
            }
        }
        if (attribute(root, "level") == "2" && sawAnyExplicitUnit &&
            result.unitDefaults.count("volumeUnits") == 0) {
            result.unitDefaults["volumeUnits"] = "litre";
        }

        struct PendingInitAssign {
            std::string symbol;
            const TiXmlElement* math = nullptr;
            std::vector<std::string> identifiers;
        };
        std::vector<PendingInitAssign> orderedInitAssigns;
        std::vector<bool> initAssignHandled;
        if (const auto* initAssignments = firstChildLocal(model, "listOfInitialAssignments");
            initAssignments != nullptr) {
            std::vector<PendingInitAssign> rawAssigns;
            std::unordered_map<std::string, std::size_t> assignBySym;
            for (const auto* ia = firstChildLocal(initAssignments, "initialAssignment");
                 ia != nullptr; ia = nextSiblingLocal(ia, "initialAssignment")) {
                PendingInitAssign entry;
                entry.symbol = attribute(ia, "symbol");
                entry.math = firstChildLocal(ia, "math");
                if (entry.math != nullptr) {
                    collectIdentifiers(entry.math, entry.identifiers);
                }
                if (!entry.symbol.empty()) {
                    assignBySym[entry.symbol] = rawAssigns.size();
                }
                rawAssigns.push_back(std::move(entry));
            }
            std::vector<std::vector<std::size_t>> deps(rawAssigns.size());
            std::vector<std::size_t> inDeg(rawAssigns.size(), 0);
            for (std::size_t i = 0; i < rawAssigns.size(); ++i) {
                std::unordered_set<std::size_t> seen;
                for (const auto& id : rawAssigns[i].identifiers) {
                    if (id == rawAssigns[i].symbol) continue;
                    const auto it = assignBySym.find(id);
                    if (it != assignBySym.end() && it->second != i &&
                        seen.insert(it->second).second) {
                        deps[it->second].push_back(i);
                        ++inDeg[i];
                    }
                }
            }
            std::priority_queue<std::size_t, std::vector<std::size_t>, std::greater<std::size_t>> q;
            for (std::size_t i = 0; i < rawAssigns.size(); ++i) {
                if (inDeg[i] == 0) q.push(i);
            }
            std::vector<bool> visited(rawAssigns.size(), false);
            while (!q.empty()) {
                const auto u = q.top();
                q.pop();
                orderedInitAssigns.push_back(rawAssigns[u]);
                visited[u] = true;
                for (const auto v : deps[u]) {
                    if (--inDeg[v] == 0) q.push(v);
                }
            }
            for (std::size_t i = 0; i < rawAssigns.size(); ++i) {
                if (!visited[i]) orderedInitAssigns.push_back(rawAssigns[i]);
            }
            initAssignHandled.assign(orderedInitAssigns.size(), false);
        }

        std::unordered_map<std::string, double> initEnv;
        for (const auto& [compId, compVal] : result.compartmentSizes) {
            initEnv[compId] = compVal;
        }
        for (const auto& [paramId, paramVal] : result.parameters) {
            initEnv[paramId] = paramVal;
        }
        if (parameterList != nullptr) {
            for (const auto* p = firstChildLocal(parameterList, "parameter");
                 p != nullptr; p = nextSiblingLocal(p, "parameter")) {
                const auto id = attribute(p, "id");
                const auto it = result.parameters.find(emitId(id));
                if (!id.empty() && it != result.parameters.end()) {
                    initEnv[id] = it->second;
                }
            }
        }

        for (std::size_t i = 0; i < orderedInitAssigns.size(); ++i) {
            const auto& ia = orderedInitAssigns[i];
            if (ia.symbol.empty() || ia.math == nullptr) {
                result.hasInitialAssignments = true;
                initAssignHandled[i] = true;
                continue;
            }
            const bool isCompartment = result.compartmentSizes.count(ia.symbol) != 0;
            const bool isParameter = result.parameters.count(emitId(ia.symbol)) != 0;
            if (!isCompartment && !isParameter) {
                continue;
            }
            try {
                const auto expr = mathExpression(ia.math, 0, &reservedIdRenames);
                double val = 0.0;
                if (tryEvaluateConstantExpr(expr, initEnv, val)) {
                    if (isCompartment) {
                        if (!std::isfinite(val) || val <= 0.0) {
                            result.hasInitialAssignments = true;
                        } else {
                            result.compartmentSizes[ia.symbol] = val;
                            initEnv[ia.symbol] = val;
                        }
                    } else {
                        const auto ep = emitId(ia.symbol);
                        result.parameters[ep] = val;
                        if (exprOnlyReferencesDeclaredParams(expr, result.parameters)) {
                            result.parameterExpressions[ep] = expr;
                        } else {
                            result.parameterExpressions.erase(ep);
                        }
                        if (rateRuleTargets.count(ia.symbol) == 0 &&
                            eventTargets.count(ia.symbol) == 0) {
                            rawConstantParams[ia.symbol] = val;
                        }
                        initEnv[ia.symbol] = val;
                        initEnv[ep] = val;
                    }
                    initAssignHandled[i] = true;
                }
            } catch (...) {
            }
        }

        std::unordered_map<std::string, double> speciesConcDivisors;
        std::unordered_map<std::string, std::string> speciesCompartments;
        std::unordered_set<std::string> fixedSpeciesIds;
        std::unordered_set<std::string> boundaryConditionDynamicSpeciesIds;
        std::unordered_map<std::string, bool> speciesHasOnlySubstanceMap;
        std::unordered_map<std::string, std::string> speciesUnitMap;
        const auto* speciesList = firstChildLocal(model, "listOfSpecies");
        if (speciesList != nullptr) {
            int index = 0;
            for (const auto* species = firstChildLocal(speciesList, "species");
                 species != nullptr;
                 species = nextSiblingLocal(species, "species")) {
                ++index;
                const auto id = attribute(species, "id");
                if (id.empty()) {
                    throw std::runtime_error(
                        "SBML species is missing required 'id' attribute");
                }
                if (!attribute(species, "conversionFactor").empty()) {
                    throw std::runtime_error(
                        "SBML species conversionFactor is not supported by native SbmlReader; "
                        "use bionetgen.from_sbml() for full SBML import");
                }
                const auto rawName = attribute(species, "name", id);
                const bool rawIsPattern = looksLikeBnglPattern(rawName);
                auto standardized = rawIsPattern ? trim(rawName) : sanitizeName(rawName);
                const auto compartment = attribute(species, "compartment");
                if (!compartment.empty() &&
                    result.compartmentSizes.find(compartment) == result.compartmentSizes.end()) {
                    throw std::runtime_error(
                        "SBML species '" + id + "' references unknown compartment '" +
                        compartment + "'");
                }
                const auto makeSpeciesBody = [](const std::string& cand, bool isPat) {
                    return isPat ? cand : cand + "()";
                };
                std::string body = makeSpeciesBody(standardized, rawIsPattern);
                std::string uniqueKey = compartment + "::" + body;
                if (!usedNames.insert(uniqueKey).second) {
                    // Allocate a strictly unique normalized species identifier keyed by SId.
                    std::string base = sanitizeName(rawName) + "_" + sanitizeName(id);
                    if (base.empty()) base = "S_" + sanitizeName(id);
                    body = base + "()";
                    uniqueKey = compartment + "::" + body;
                    std::size_t suffix = 2;
                    while (!usedNames.insert(uniqueKey).second) {
                        body = base + "_" + std::to_string(suffix++) + "()";
                        uniqueKey = compartment + "::" + body;
                    }
                }
                std::string pattern;
                if (!compartment.empty()) {
                    pattern = "@" + compartment + "::";
                    speciesCompartments[id] = compartment;
                }
                const bool isConstant = parseBool(attribute(species, "constant"));
                const bool isBoundary = parseBool(attribute(species, "boundaryCondition"));
                const bool isDynamicBoundary =
                    !isConstant && isBoundary &&
                    (rateRuleTargets.count(id) != 0 || eventTargets.count(id) != 0);
                if (isConstant || (isBoundary && !isDynamicBoundary)) {
                    pattern += '$';
                    fixedSpeciesIds.insert(id);
                } else if (isDynamicBoundary) {
                    boundaryConditionDynamicSpeciesIds.insert(id);
                }
                pattern += body;
                speciesIndices[id] = index;
                std::string amount = attribute(species, "initialAmount");
                const bool initialConcentration = amount.empty() &&
                    !attribute(species, "initialConcentration").empty();
                if (amount.empty()) {
                    amount = attribute(species, "initialConcentration", "0");
                }
                const auto speciesUnit = attribute(
                    species, "substanceUnits", attribute(species, "units"));
                speciesUnitMap[id] = speciesUnit;
                const bool unitlessModel =
                    speciesUnit.empty() && result.unitDefaults.empty();
                bool recordAsInitialConcentration = initialConcentration;
                double compSize = 1.0;
                if (!compartment.empty()) {
                    compSize = result.compartmentSizes.at(compartment);
                }
                if (initialConcentration && unitlessModel) {
                    std::size_t consumed = 0;
                    const double concVal = std::stod(amount, &consumed);
                    if (consumed != amount.size() || !std::isfinite(concVal)) {
                        throw std::runtime_error(
                            "SBML species '" + id + "' has invalid initialConcentration: " + amount);
                    }
                    std::ostringstream amtStream;
                    amtStream << std::setprecision(17) << (concVal * compSize);
                    amount = amtStream.str();
                    recordAsInitialConcentration = false;
                }
                const bool hasOnlySubstanceUnits =
                    parseBool(attribute(species, "hasOnlySubstanceUnits"));
                speciesHasOnlySubstanceMap[id] = hasOnlySubstanceUnits;
                if (!hasOnlySubstanceUnits && !compartment.empty() &&
                    std::abs(compSize - 1.0) > 1e-15) {
                    speciesConcDivisors[id] = compSize;
                }
                result.species.emplace_back(pattern, amount);
                result.speciesUnits.push_back(speciesUnit);
                result.speciesInitialConcentrations.push_back(recordAsInitialConcentration);

                try {
                    std::size_t c = 0;
                    double numInit = std::stod(amount, &c);
                    if (c == amount.size() && std::isfinite(numInit)) {
                        initEnv[id] = (speciesConcDivisors.count(id) && !recordAsInitialConcentration)
                            ? (numInit / compSize)
                            : numInit;
                    }
                } catch (...) {
                }
            }
        }

        // Phase B initialAssignments: species targets and species-dependent parameters.
        for (std::size_t i = 0; i < orderedInitAssigns.size(); ++i) {
            if (initAssignHandled[i]) continue;
            const auto& ia = orderedInitAssigns[i];
            if (ia.symbol.empty() || ia.math == nullptr) {
                result.hasInitialAssignments = true;
                continue;
            }
            const auto spIt = speciesIndices.find(ia.symbol);
            const bool isParameter = result.parameters.count(emitId(ia.symbol)) != 0;
            try {
                const auto expr = mathExpression(ia.math, 0, &reservedIdRenames);
                double val = 0.0;
                if (!tryEvaluateConstantExpr(expr, initEnv, val)) {
                    result.hasInitialAssignments = true;
                    continue;
                }
                if (spIt != speciesIndices.end()) {
                    const std::size_t idx0 = static_cast<std::size_t>(spIt->second - 1);
                    const bool hasOnlySub = speciesHasOnlySubstanceMap.count(ia.symbol)
                        ? speciesHasOnlySubstanceMap.at(ia.symbol)
                        : false;
                    const auto compIt = speciesCompartments.find(ia.symbol);
                    const double compSize = (compIt != speciesCompartments.end())
                        ? result.compartmentSizes.at(compIt->second)
                        : 1.0;
                    const std::string& spUnit = speciesUnitMap.count(ia.symbol)
                        ? speciesUnitMap.at(ia.symbol)
                        : std::string();
                    const bool unitlessModel = spUnit.empty() && result.unitDefaults.empty();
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
                    initEnv[ia.symbol] = val;
                } else if (isParameter) {
                    const auto ep = emitId(ia.symbol);
                    result.parameters[ep] = val;
                    if (exprOnlyReferencesDeclaredParams(expr, result.parameters)) {
                        result.parameterExpressions[ep] = expr;
                    } else {
                        result.parameterExpressions.erase(ep);
                    }
                    if (rateRuleTargets.count(ia.symbol) == 0 &&
                        eventTargets.count(ia.symbol) == 0) {
                        rawConstantParams[ia.symbol] = val;
                    }
                    initEnv[ia.symbol] = val;
                    initEnv[ep] = val;
                } else {
                    result.hasInitialAssignments = true;
                }
            } catch (...) {
                result.hasInitialAssignments = true;
            }
        }

        const auto* reactionList = firstChildLocal(model, "listOfReactions");
        std::unordered_set<std::string> assignmentRuleSpecies;
        std::unordered_set<std::string> assignmentRuleVariables;
        std::unordered_set<std::string> usedInReactionsOrRules;
        const auto* rules = firstChildLocal(model, "listOfRules");
        if (rules != nullptr) {
            for (const auto* rule = firstChildLocal(rules, "assignmentRule");
                 rule != nullptr;
                 rule = nextSiblingLocal(rule, "assignmentRule")) {
                const auto var = attribute(rule, "variable");
                if (!var.empty()) {
                    if (result.compartmentSizes.find(var) != result.compartmentSizes.end()) {
                        std::size_t reactionCount = 0;
                        for (const auto* reaction = firstChildLocal(reactionList, "reaction");
                             reaction != nullptr;
                             reaction = nextSiblingLocal(reaction, "reaction")) {
                            ++reactionCount;
                        }
                        result.sbmlDocumentStructure = {result.species.size(), reactionCount};
                        throw std::runtime_error(
                            "SBML assignmentRule targeting compartment '" + var +
                            "' is not supported by native SbmlReader; "
                            "use bionetgen.from_sbml() for full SBML import");
                    }
                    assignmentRuleVariables.insert(var);
                    rawConstantParams.erase(var);
                }
                if (!var.empty() && speciesIndices.find(var) != speciesIndices.end()) {
                    assignmentRuleSpecies.insert(var);
                }
                const auto* ruleMath = firstChildLocal(rule, "math");
                if (ruleMath != nullptr) {
                    std::vector<std::string> ids;
                    collectIdentifiers(ruleMath, ids);
                    for (const auto& id : ids) {
                        if (id != var) usedInReactionsOrRules.insert(id);
                    }
                }
            }
        }
        if (reactionList != nullptr) {
            for (const auto* reaction = firstChildLocal(reactionList, "reaction");
                 reaction != nullptr;
                 reaction = nextSiblingLocal(reaction, "reaction")) {
                const auto* kineticLaw = firstChildLocal(reaction, "kineticLaw");
                const auto* math = firstChildLocal(kineticLaw, "math");
                if (math != nullptr) {
                    std::vector<std::string> ids;
                    collectIdentifiers(math, ids);
                    usedInReactionsOrRules.insert(ids.begin(), ids.end());
                }
                for (const char* listTag : {"listOfReactants", "listOfProducts"}) {
                    if (const auto* list = firstChildLocal(reaction, listTag)) {
                        for (const auto* ref = firstChildLocal(list, "speciesReference");
                             ref != nullptr;
                             ref = nextSiblingLocal(ref, "speciesReference")) {
                            const auto refId = attribute(ref, "id");
                            if (!refId.empty()) usedInReactionsOrRules.insert(refId);
                            if (const auto* sm = firstChildLocal(ref, "stoichiometryMath")) {
                                if (const auto* smMath = firstChildLocal(sm, "math")) {
                                    std::vector<std::string> ids;
                                    collectIdentifiers(smMath, ids);
                                    usedInReactionsOrRules.insert(ids.begin(), ids.end());
                                }
                            }
                        }
                    }
                }
            }
        }

        int groupIndex = 0;
        std::set<std::string> emittedGroupNames;
        std::unordered_map<std::string, std::string> linearRuleSubs;
        std::unordered_map<std::string, std::string> assignmentRuleExprRefs;

        struct PendingRateRule {
            std::string variable;
            int speciesIndex = 0;
            double concMultiplier = 1.0;
            const TiXmlElement* math = nullptr;
        };
        std::vector<PendingRateRule> pendingRateRules;

        // Promote dynamic parameters targeted by <rateRule> into virtual species
        // when lowering rateRules to synthetic reactions (hosted parseString path).
        // Native file parse() preserves historical read_sbml reaction counts by
        // flagging result.hasRateRules instead of synthesizing reactions.
        if (rules != nullptr) {
            for (const auto* rr = firstChildLocal(rules, "rateRule");
                 rr != nullptr; rr = nextSiblingLocal(rr, "rateRule")) {
                if (!lowerRateRulesToReactions) {
                    result.hasRateRules = true;
                    continue;
                }
                const auto var = attribute(rr, "variable");
                if (var.empty() || result.compartmentSizes.count(var) != 0) {
                    result.hasRateRules = true;
                    continue;
                }
                const auto spIt = speciesIndices.find(var);
                if (spIt != speciesIndices.end()) {
                    if (fixedSpeciesIds.count(var) != 0) {
                        result.hasRateRules = true;
                        continue;
                    }
                    double mult = 1.0;
                    if (const auto divIt = speciesConcDivisors.find(var);
                        divIt != speciesConcDivisors.end()) {
                        mult = divIt->second;
                    }
                    pendingRateRules.push_back(
                        PendingRateRule{var, spIt->second, mult, firstChildLocal(rr, "math")});
                } else {
                    const auto ep = emitId(var);
                    const auto pIt = result.parameters.find(ep);
                    if (pIt == result.parameters.end()) {
                        result.hasRateRules = true;
                        continue;
                    }
                    const double initVal = pIt->second;
                    result.parameters.erase(ep);
                    rawConstantParams.erase(var);
                    const int newSpIdx = static_cast<int>(result.species.size()) + 1;
                    result.species.emplace_back("__sbml_param_" + ep + "()", formatDouble(initVal));
                    result.speciesUnits.emplace_back("");
                    result.speciesInitialConcentrations.push_back(false);
                    speciesIndices[var] = newSpIdx;
                    if (emittedGroupNames.insert(ep).second) {
                        ++groupIndex;
                        result.rawGroupLines.push_back(
                            std::to_string(groupIndex) + " " + ep + " " + std::to_string(newSpIdx));
                    }
                    linearRuleSubs[var] = ep;
                    pendingRateRules.push_back(
                        PendingRateRule{var, newSpIdx, 1.0, firstChildLocal(rr, "math")});
                }
            }
        }

        if (rules != nullptr) {
            for (auto* anyRule = rules->FirstChildElement();
                 anyRule != nullptr;
                 anyRule = anyRule->NextSiblingElement()) {
                const std::string ruleTag = localName(anyRule->Value());
                if (ruleTag == "algebraicRule") {
                    throw std::runtime_error(
                        "SBML " + ruleTag +
                        " is not supported by native SbmlReader; "
                        "use bionetgen.from_sbml() for full SBML import");
                }
            }
            int functionIndex = 1;
            struct PendingAssignmentRule {
                const TiXmlElement* element = nullptr;
                std::string variable;
                std::vector<std::string> identifiers;
            };
            std::vector<PendingAssignmentRule> pendingRules;
            std::unordered_map<std::string, std::size_t> ruleIndexByVar;
            for (const auto* rule = firstChildLocal(rules, "assignmentRule");
                 rule != nullptr;
                 rule = nextSiblingLocal(rule, "assignmentRule")) {
                PendingAssignmentRule entry;
                entry.element = rule;
                entry.variable = attribute(rule, "variable", "group");
                collectIdentifiers(firstChildLocal(rule, "math"), entry.identifiers);
                const std::size_t idx = pendingRules.size();
                if (!entry.variable.empty()) {
                    ruleIndexByVar.emplace(entry.variable, idx);
                }
                pendingRules.push_back(std::move(entry));
            }
            // Lower assignment rules in dependency order (dependencies before
            // dependents, breaking ties by original XML order) so
            // concentration-scaled linear species substitutions in
            // linearRuleSubs are populated before any dependent rule consumes
            // them, regardless of XML declaration order.
            std::vector<std::vector<std::size_t>> dependents(pendingRules.size());
            std::vector<std::size_t> inDegree(pendingRules.size(), 0);
            for (std::size_t i = 0; i < pendingRules.size(); ++i) {
                std::unordered_set<std::size_t> seenDeps;
                for (const auto& ident : pendingRules[i].identifiers) {
                    if (ident == pendingRules[i].variable) continue;
                    const auto depIt = ruleIndexByVar.find(ident);
                    if (depIt == ruleIndexByVar.end() || depIt->second == i) continue;
                    if (seenDeps.insert(depIt->second).second) {
                        dependents[depIt->second].push_back(i);
                        ++inDegree[i];
                    }
                }
            }
            std::priority_queue<std::size_t, std::vector<std::size_t>, std::greater<std::size_t>> ready;
            for (std::size_t i = 0; i < pendingRules.size(); ++i) {
                if (inDegree[i] == 0) ready.push(i);
            }
            std::vector<std::size_t> orderedRuleIndices;
            orderedRuleIndices.reserve(pendingRules.size());
            std::vector<bool> scheduled(pendingRules.size(), false);
            while (!ready.empty()) {
                const std::size_t u = ready.top();
                ready.pop();
                orderedRuleIndices.push_back(u);
                scheduled[u] = true;
                for (const std::size_t v : dependents[u]) {
                    if (--inDegree[v] == 0) ready.push(v);
                }
            }
            for (std::size_t i = 0; i < pendingRules.size(); ++i) {
                if (!scheduled[i]) orderedRuleIndices.push_back(i);
            }

            for (const std::size_t ruleIdx : orderedRuleIndices) {
                const auto* rule = pendingRules[ruleIdx].element;
                const auto* ruleMath = firstChildLocal(rule, "math");
                const auto& identifiers = pendingRules[ruleIdx].identifiers;
                const auto& variable = pendingRules[ruleIdx].variable;
                const auto emittedVariable = emitId(variable);
                const bool referencesAssignmentRuleSpecies =
                    assignmentRuleSpecies.count(variable) != 0 ||
                    std::any_of(
                        identifiers.begin(), identifiers.end(), [&](const std::string& ident) {
                            return assignmentRuleSpecies.count(ident) != 0;
                        });
                std::map<int, int> linearWeights;
                if (!referencesAssignmentRuleSpecies &&
                    tryExtractLinearSpeciesGroup(ruleMath, speciesIndices, linearWeights) &&
                    !linearWeights.empty()) {
                    ++groupIndex;
                    const auto sanitized = sanitizeName(emittedVariable);
                    result.parameters.erase(emittedVariable);
                    result.parameters.erase(sanitized);
                    emittedGroupNames.insert(sanitized);
                    std::ostringstream line;
                    line << groupIndex << ' ' << sanitized << ' '
                         << weightedList(linearWeights);
                    result.rawGroupLines.push_back(line.str());
                    assignmentRuleExprRefs[variable] = sanitized;

                    const bool referencesScaledSpecies = std::any_of(
                        identifiers.begin(), identifiers.end(), [&](const std::string& ident) {
                            return speciesConcDivisors.find(ident) != speciesConcDivisors.end();
                        });
                    if (referencesScaledSpecies &&
                        (usedInReactionsOrRules.count(variable) != 0 ||
                         usedInReactionsOrRules.count(sanitized) != 0)) {
                        std::unordered_map<std::string, std::string> ruleIdSubs = reservedIdRenames;
                        for (const auto& identifier : identifiers) {
                            const auto found = speciesIndices.find(identifier);
                            if (found == speciesIndices.end()) continue;
                            std::string groupId = emitId(identifier);
                            if (result.parameters.find(groupId) != result.parameters.end() ||
                                groupId == sanitized) {
                                groupId = "__sbml_sp_" + groupId;
                            }
                            if (emittedGroupNames.insert(groupId).second) {
                                ++groupIndex;
                                std::ostringstream gline;
                                gline << groupIndex << ' ' << groupId << ' ' << found->second;
                                result.rawGroupLines.push_back(gline.str());
                            }
                            if (const auto divIt = speciesConcDivisors.find(identifier);
                                divIt != speciesConcDivisors.end()) {
                                std::ostringstream sub;
                                sub << "(" << groupId << "/" << std::setprecision(17)
                                    << divIt->second << ")";
                                ruleIdSubs[identifier] = sub.str();
                            } else if (groupId != identifier) {
                                ruleIdSubs[identifier] = groupId;
                            }
                        }
                        const auto scaledExpr = mathExpression(ruleMath, 0, &ruleIdSubs);
                        const std::string fnName = "__sbml_rule_" + sanitized;
                        result.functions.emplace_back(fnName, scaledExpr);
                        std::ostringstream fline;
                        fline << functionIndex++ << ' ' << fnName << "() " << scaledExpr;
                        result.rawFunctionLines.push_back(fline.str());
                        linearRuleSubs[variable] = fnName + "()";
                        linearRuleSubs[sanitized] = fnName + "()";
                        assignmentRuleExprRefs[variable] = fnName + "()";
                    }
                    continue;
                }

                // General / nonlinear assignmentRule: preserve the exact
                // mathematical expression as a function, and ensure any
                // referenced species IDs are exposed as observable groups
                // with concentration scaling when applicable.
                std::unordered_map<std::string, std::string> ruleIdSubs = reservedIdRenames;
                for (const auto& [ruleName, ruleSub] : linearRuleSubs) {
                    ruleIdSubs[ruleName] = ruleSub;
                }
                for (const auto& [compId, compSize] : result.compartmentSizes) {
                    if (speciesIndices.find(compId) == speciesIndices.end() &&
                        assignmentRuleVariables.count(compId) == 0 &&
                        result.parameters.find(emitId(compId)) == result.parameters.end()) {
                        std::ostringstream cs;
                        cs << std::setprecision(17) << compSize;
                        ruleIdSubs[compId] = cs.str();
                    }
                }
                for (const auto& identifier : identifiers) {
                    const auto found = speciesIndices.find(identifier);
                    if (found == speciesIndices.end()) continue;
                    if (assignmentRuleSpecies.count(identifier) != 0) {
                        ruleIdSubs[identifier] = emitId(identifier) + "()";
                        continue;
                    }
                    std::string groupId = emitId(identifier);
                    if (result.parameters.find(groupId) != result.parameters.end()) {
                        groupId = "__sbml_sp_" + groupId;
                    }
                    if (emittedGroupNames.insert(groupId).second) {
                        ++groupIndex;
                        std::ostringstream gline;
                        gline << groupIndex << ' ' << groupId << ' ' << found->second;
                        result.rawGroupLines.push_back(gline.str());
                    }
                    if (const auto divIt = speciesConcDivisors.find(identifier);
                        divIt != speciesConcDivisors.end()) {
                        std::ostringstream sub;
                        sub << "(" << groupId << "/" << std::setprecision(17)
                            << divIt->second << ")";
                        ruleIdSubs[identifier] = sub.str();
                    } else if (groupId != identifier) {
                        ruleIdSubs[identifier] = groupId;
                    }
                }
                const auto ruleVar = attribute(rule, "variable");
                const auto emittedRuleVar = emitId(ruleVar);
                const auto expression = mathExpression(ruleMath, 0, &ruleIdSubs);
                if (!ruleVar.empty() && !expression.empty()) {
                    result.parameters.erase(emittedRuleVar);
                    result.functions.emplace_back(emittedRuleVar, expression);
                    std::ostringstream line;
                    line << functionIndex++ << ' ' << emittedRuleVar << "() "
                         << expression;
                    result.rawFunctionLines.push_back(line.str());
                    assignmentRuleExprRefs[ruleVar] = emittedRuleVar + "()";
                }
            }
        }

        // Fast-reaction pseudo-steady-state reduction for constant-coefficient
        // single-pair linear irreversible or reversible fast reactions; reject
        // all other fast-reaction shapes explicitly rather than executing them
        // at finite rate.
        struct FastPairInfo {
            std::string reactantId;
            std::string productId;
            int reactantIndex = 0;
            int productIndex = 0;
            int nuR = 1;
            int nuP = 1;
            double fR = 0.0;
            double fP = 0.0;
        };
        std::vector<FastPairInfo> fastPairs;
        std::unordered_map<std::string, std::size_t> speciesToFastPair;
        std::unordered_set<const TiXmlElement*> fastReactionElements;

        if (reactionList != nullptr) {
            for (const auto* reaction = firstChildLocal(reactionList, "reaction");
                 reaction != nullptr;
                 reaction = nextSiblingLocal(reaction, "reaction")) {
                if (!parseBool(attribute(reaction, "fast"))) continue;
                fastReactionElements.insert(reaction);
                const std::string rxnId = attribute(reaction, "id", "(unnamed)");
                const auto failFast = [&](const std::string& detail) {
                    throw std::runtime_error(
                        "SBML fast reaction '" + rxnId + "' (" + detail +
                        ") is not supported by native SbmlReader; "
                        "use bionetgen.from_sbml() for full SBML import");
                };
                std::vector<const TiXmlElement*> rRefs;
                std::vector<const TiXmlElement*> pRefs;
                if (const auto* rList = firstChildLocal(reaction, "listOfReactants")) {
                    for (const auto* ref = firstChildLocal(rList, "speciesReference");
                         ref != nullptr; ref = nextSiblingLocal(ref, "speciesReference")) {
                        rRefs.push_back(ref);
                    }
                }
                if (const auto* pList = firstChildLocal(reaction, "listOfProducts")) {
                    for (const auto* ref = firstChildLocal(pList, "speciesReference");
                         ref != nullptr; ref = nextSiblingLocal(ref, "speciesReference")) {
                        pRefs.push_back(ref);
                    }
                }
                if (rRefs.size() != 1 || pRefs.size() != 1) {
                    failFast("requires a single reactant and single product");
                }
                const auto rRefId = attribute(rRefs[0], "id");
                const auto pRefId = attribute(pRefs[0], "id");
                if (firstChildLocal(rRefs[0], "stoichiometryMath") != nullptr ||
                    firstChildLocal(pRefs[0], "stoichiometryMath") != nullptr ||
                    (!rRefId.empty() && assignmentRuleVariables.count(rRefId) != 0) ||
                    (!pRefId.empty() && assignmentRuleVariables.count(pRefId) != 0)) {
                    failFast("dynamic stoichiometry in fast reaction");
                }
                const std::string rSp = attribute(rRefs[0], "species");
                const std::string pSp = attribute(pRefs[0], "species");
                if (rSp == pSp || speciesIndices.find(rSp) == speciesIndices.end() ||
                    speciesIndices.find(pSp) == speciesIndices.end()) {
                    failFast("invalid fast species participants");
                }
                if (fixedSpeciesIds.count(rSp) != 0 || fixedSpeciesIds.count(pSp) != 0 ||
                    assignmentRuleSpecies.count(rSp) != 0 || assignmentRuleSpecies.count(pSp) != 0) {
                    failFast("fixed or rule-assigned fast species");
                }
                if (speciesToFastPair.count(rSp) != 0 || speciesToFastPair.count(pSp) != 0) {
                    failFast("coupled multi-reaction fast subsystem");
                }
                const int idxR = speciesIndices.at(rSp);
                const int idxP = speciesIndices.at(pSp);
                if (result.speciesInitialConcentrations[static_cast<std::size_t>(idxR - 1)] ||
                    result.speciesInitialConcentrations[static_cast<std::size_t>(idxP - 1)]) {
                    failFast("unit-bearing concentration initial value");
                }
                const int nuR = stoichiometry(rRefs[0]);
                const int nuP = stoichiometry(pRefs[0]);
                const auto* kineticLaw = firstChildLocal(reaction, "kineticLaw");
                const auto* math = firstChildLocal(kineticLaw, "math");
                if (math == nullptr) {
                    failFast("missing kinetic law");
                }
                std::unordered_map<std::string, double> localParamValues;
                for (const auto& [lpId, lpText] : collectLocalParameters(kineticLaw)) {
                    localParamValues[lpId] = std::stod(stripOuterParens(lpText));
                }
                AffineFastRate linearRate{};
                if (!tryExtractLinearFastRate(
                        math, rSp, pSp, localParamValues, rawConstantParams,
                        result.compartmentSizes, speciesConcDivisors, linearRate)) {
                    failFast("nonlinear or time/state-dependent fast kinetic law");
                }
                if (linearRate.constant != 0.0) {
                    failFast("nonzero constant term in fast kinetic law");
                }
                const double aR = linearRate.coeffR;
                const double aP = -linearRate.coeffP;
                const bool validEquilibrium =
                    (aR > 0.0 && aP >= 0.0) || (aR >= 0.0 && aP > 0.0);
                if (!validEquilibrium) {
                    failFast("fast kinetic law does not define a stable equilibrium");
                }
                const double denom = static_cast<double>(nuP) * aP + static_cast<double>(nuR) * aR;
                if (!std::isfinite(denom) || denom <= 0.0) {
                    failFast("degenerate fast equilibrium denominator");
                }
                const double fR = aP / denom;
                const double fP = aR / denom;

                double r0 = 0.0;
                double p0 = 0.0;
                try {
                    const auto& rAmtStr = result.species[static_cast<std::size_t>(idxR - 1)].second;
                    const auto& pAmtStr = result.species[static_cast<std::size_t>(idxP - 1)].second;
                    std::size_t rConsumed = 0;
                    std::size_t pConsumed = 0;
                    r0 = std::stod(rAmtStr, &rConsumed);
                    p0 = std::stod(pAmtStr, &pConsumed);
                    if (rConsumed != rAmtStr.size() || pConsumed != pAmtStr.size() ||
                        !std::isfinite(r0) || !std::isfinite(p0)) {
                        throw std::runtime_error("non-numeric");
                    }
                } catch (...) {
                    failFast("non-numeric initial species amount");
                }
                const double w0 = static_cast<double>(nuP) * r0 + static_cast<double>(nuR) * p0;
                result.species[static_cast<std::size_t>(idxR - 1)].second = formatDouble(fR * w0);
                result.species[static_cast<std::size_t>(idxP - 1)].second = formatDouble(fP * w0);

                const std::size_t pairIdx = fastPairs.size();
                fastPairs.push_back(FastPairInfo{rSp, pSp, idxR, idxP, nuR, nuP, fR, fP});
                speciesToFastPair[rSp] = pairIdx;
                speciesToFastPair[pSp] = pairIdx;
            }
        }

        std::vector<std::pair<std::string, int>> referencedSpeciesGroups;
        const auto resolveStoichMath = [&](const TiXmlElement* reference) -> std::optional<std::string> {
            if (const auto* stoichMath = firstChildLocal(reference, "stoichiometryMath")) {
                const auto* smMath = firstChildLocal(stoichMath, "math");
                if (smMath == nullptr) {
                    throw std::runtime_error("SBML stoichiometryMath is missing <math> element");
                }
                std::unordered_map<std::string, std::string> stoichSubs = reservedIdRenames;
                for (const auto& [compId, compSize] : result.compartmentSizes) {
                    if (speciesIndices.find(compId) == speciesIndices.end() &&
                        result.parameters.find(emitId(compId)) == result.parameters.end()) {
                        stoichSubs[compId] = formatDouble(compSize);
                    }
                }
                for (const auto& [ruleName, ruleSub] : linearRuleSubs) {
                    stoichSubs[ruleName] = ruleSub;
                }
                for (const auto& assignedSp : assignmentRuleSpecies) {
                    stoichSubs[assignedSp] = emitId(assignedSp) + "()";
                }
                std::vector<std::string> smIds;
                collectIdentifiers(smMath, smIds);
                for (const auto& smId : smIds) {
                    if (assignmentRuleSpecies.count(smId) != 0) continue;
                    const auto spIt = speciesIndices.find(smId);
                    if (spIt == speciesIndices.end()) continue;
                    std::string groupId = emitId(smId);
                    if (result.parameters.find(groupId) != result.parameters.end()) {
                        groupId = "__sbml_sp_" + groupId;
                    }
                    referencedSpeciesGroups.emplace_back(groupId, spIt->second);
                    if (const auto divIt = speciesConcDivisors.find(smId);
                        divIt != speciesConcDivisors.end()) {
                        stoichSubs[smId] = "(" + groupId + "/" + formatDouble(divIt->second) + ")";
                    } else if (groupId != smId) {
                        stoichSubs[smId] = groupId;
                    }
                }
                return mathExpression(smMath, 0, &stoichSubs);
            }
            const auto refId = attribute(reference, "id");
            if (!refId.empty()) {
                if (const auto it = assignmentRuleExprRefs.find(refId);
                    it != assignmentRuleExprRefs.end()) {
                    return it->second;
                }
            }
            return std::nullopt;
        };

        int index = 0;
        if (reactionList != nullptr) {
            for (const auto* reaction = firstChildLocal(reactionList, "reaction");
                 reaction != nullptr;
                 reaction = nextSiblingLocal(reaction, "reaction")) {
                if (fastReactionElements.count(reaction) != 0) {
                    continue;
                }
                struct RefEntry {
                    std::string speciesId;
                    int speciesIndex = 0;
                    bool isDynamic = false;
                    int staticStoich = 1;
                    std::string dynamicExpr;
                };
                std::vector<RefEntry> reactantRefs;
                std::vector<RefEntry> productRefs;
                bool hasDynamicStoich = false;
                bool touchesFastSpecies = false;
                bool touchesDynamicBoundary = false;

                const auto collectRefs = [&](const char* listTag, std::vector<RefEntry>& out) {
                    const auto* list = firstChildLocal(reaction, listTag);
                    if (list == nullptr) return;
                    for (const auto* reference = firstChildLocal(list, "speciesReference");
                         reference != nullptr;
                         reference = nextSiblingLocal(reference, "speciesReference")) {
                        const auto spId = attribute(reference, "species");
                        const auto found = speciesIndices.find(spId);
                        if (found == speciesIndices.end()) {
                            throw std::runtime_error(
                                "reaction references unknown species " + spId);
                        }
                        if (speciesToFastPair.count(spId) != 0) {
                            touchesFastSpecies = true;
                        }
                        if (boundaryConditionDynamicSpeciesIds.count(spId) != 0) {
                            touchesDynamicBoundary = true;
                        }
                        RefEntry entry;
                        entry.speciesId = spId;
                        entry.speciesIndex = found->second;
                        if (const auto dyn = resolveStoichMath(reference); dyn.has_value()) {
                            entry.isDynamic = true;
                            entry.dynamicExpr = *dyn;
                            hasDynamicStoich = true;
                        } else {
                            entry.staticStoich = stoichiometry(reference);
                        }
                        out.push_back(std::move(entry));
                    }
                };
                collectRefs("listOfReactants", reactantRefs);
                collectRefs("listOfProducts", productRefs);

                const auto rxnId = attribute(reaction, "id");
                if (!hasDynamicStoich && !touchesFastSpecies && !touchesDynamicBoundary) {
                    ++index;
                    std::vector<int> reactantIndices;
                    std::vector<std::string> reactantIds;
                    for (const auto& entry : reactantRefs) {
                        for (int copy = 0; copy < entry.staticStoich; ++copy) {
                            reactantIndices.push_back(entry.speciesIndex);
                            reactantIds.push_back(entry.speciesId);
                        }
                    }
                    std::vector<int> productIndices;
                    std::vector<std::string> productIds;
                    for (const auto& entry : productRefs) {
                        for (int copy = 0; copy < entry.staticStoich; ++copy) {
                            productIndices.push_back(entry.speciesIndex);
                            productIds.push_back(entry.speciesId);
                        }
                    }
                    auto expression = lowerSbmlReactionRate(
                        reaction, result, speciesIndices, speciesCompartments,
                        speciesConcDivisors, assignmentRuleSpecies,
                        assignmentRuleVariables, linearRuleSubs,
                        reservedIdRenames, reactantIds, productIds, index,
                        referencedSpeciesGroups, result.absoluteFluxReactionIndices);
                    std::ostringstream line;
                    line << index << ' ' << indexList(reactantIndices) << ' '
                         << indexList(productIndices) << ' ' << expression;
                    if (!rxnId.empty()) {
                        line << " #" << rxnId;
                    }
                    result.reactions.push_back(line.str());
                    continue;
                }

                // Dynamic stoichiometry or slow reaction coupled to a fast
                // subsystem: lower the full kinetic law as an absolute flux
                // and emit per-species reactions preserving exact ODE stoichiometry.
                std::vector<std::string> emptyReactantIds;
                std::vector<std::string> emptyProductIds;
                const auto fluxExpr = lowerSbmlReactionRate(
                    reaction, result, speciesIndices, speciesCompartments,
                    speciesConcDivisors, assignmentRuleSpecies,
                    assignmentRuleVariables, linearRuleSubs,
                    reservedIdRenames, emptyReactantIds, emptyProductIds, index + 1,
                    referencedSpeciesGroups, result.absoluteFluxReactionIndices,
                    /*forceAbsoluteFlux=*/true);

                const auto emitAbsoluteFluxRxn = [&](int reactantSp, int productSp,
                                                     const std::string& rateExpr) {
                    ++index;
                    result.absoluteFluxReactionIndices.insert(static_cast<std::size_t>(index));
                    std::ostringstream line;
                    line << index << ' ' << reactantSp << ' ' << productSp << ' ' << rateExpr;
                    if (!rxnId.empty()) {
                        line << " #" << rxnId;
                    }
                    result.reactions.push_back(line.str());
                };

                if (touchesFastSpecies) {
                    std::set<std::size_t> touchedPairIndices;
                    for (const auto& entry : reactantRefs) {
                        if (const auto it = speciesToFastPair.find(entry.speciesId);
                            it != speciesToFastPair.end()) {
                            touchedPairIndices.insert(it->second);
                        }
                    }
                    for (const auto& entry : productRefs) {
                        if (const auto it = speciesToFastPair.find(entry.speciesId);
                            it != speciesToFastPair.end()) {
                            touchedPairIndices.insert(it->second);
                        }
                    }
                    const auto* kl = firstChildLocal(reaction, "kineticLaw");
                    const auto* klMath = firstChildLocal(kl, "math");
                    for (const std::size_t pairIdx : touchedPairIndices) {
                        const auto& pair = fastPairs[pairIdx];
                        double constDeltaW = 0.0;
                        std::vector<std::string> dynamicTerms;
                        bool consumesDepletedR = false;
                        bool consumesDepletedP = false;
                        for (const auto& entry : reactantRefs) {
                            if (entry.speciesId == pair.reactantId) {
                                if (pair.fR == 0.0) consumesDepletedR = true;
                                if (entry.isDynamic) {
                                    dynamicTerms.push_back(
                                        "-(" + std::to_string(pair.nuP) + "*(" + entry.dynamicExpr + "))");
                                } else {
                                    constDeltaW -= static_cast<double>(pair.nuP * entry.staticStoich);
                                }
                            } else if (entry.speciesId == pair.productId) {
                                if (pair.fP == 0.0) consumesDepletedP = true;
                                if (entry.isDynamic) {
                                    dynamicTerms.push_back(
                                        "-(" + std::to_string(pair.nuR) + "*(" + entry.dynamicExpr + "))");
                                } else {
                                    constDeltaW -= static_cast<double>(pair.nuR * entry.staticStoich);
                                }
                            }
                        }
                        for (const auto& entry : productRefs) {
                            if (entry.speciesId == pair.reactantId) {
                                if (entry.isDynamic) {
                                    dynamicTerms.push_back(
                                        "(" + std::to_string(pair.nuP) + "*(" + entry.dynamicExpr + "))");
                                } else {
                                    constDeltaW += static_cast<double>(pair.nuP * entry.staticStoich);
                                }
                            } else if (entry.speciesId == pair.productId) {
                                if (entry.isDynamic) {
                                    dynamicTerms.push_back(
                                        "(" + std::to_string(pair.nuR) + "*(" + entry.dynamicExpr + "))");
                                } else {
                                    constDeltaW += static_cast<double>(pair.nuR * entry.staticStoich);
                                }
                            }
                        }
                        if ((consumesDepletedR && !mathExpressionVanishesAtZero(klMath, pair.reactantId)) ||
                            (consumesDepletedP && !mathExpressionVanishesAtZero(klMath, pair.productId))) {
                            throw std::runtime_error(
                                "SBML slow reaction '" + rxnId +
                                "' consumes an irreversibly depleted fast species without "
                                "vanishing at zero; use bionetgen.from_sbml() for full SBML import");
                        }
                        if (dynamicTerms.empty()) {
                            if (constDeltaW != 0.0) {
                                const auto emitFastUpdate = [&](int spIdx, double factor) {
                                    if (factor == 0.0) return;
                                    const double coeff = factor * constDeltaW;
                                    if (coeff > 0.0) {
                                        const std::string rate = (coeff == 1.0)
                                            ? fluxExpr
                                            : "((" + formatDouble(coeff) + ")*(" + fluxExpr + "))";
                                        emitAbsoluteFluxRxn(0, spIdx, rate);
                                    } else if (coeff < 0.0) {
                                        const double mag = -coeff;
                                        const std::string rate = (mag == 1.0)
                                            ? fluxExpr
                                            : "((" + formatDouble(mag) + ")*(" + fluxExpr + "))";
                                        emitAbsoluteFluxRxn(spIdx, 0, rate);
                                    }
                                };
                                emitFastUpdate(pair.reactantIndex, pair.fR);
                                emitFastUpdate(pair.productIndex, pair.fP);
                            }
                        } else {
                            std::string deltaWExpr = join(dynamicTerms, "+");
                            if (constDeltaW != 0.0) {
                                deltaWExpr = "(" + formatDouble(constDeltaW) + "+" + deltaWExpr + ")";
                            }
                            if (pair.fR != 0.0) {
                                emitAbsoluteFluxRxn(
                                    0, pair.reactantIndex,
                                    "((" + formatDouble(pair.fR) + ")*(" + deltaWExpr + ")*(" + fluxExpr + "))");
                            }
                            if (pair.fP != 0.0) {
                                emitAbsoluteFluxRxn(
                                    0, pair.productIndex,
                                    "((" + formatDouble(pair.fP) + ")*(" + deltaWExpr + ")*(" + fluxExpr + "))");
                            }
                        }
                    }
                }

                for (const auto& entry : reactantRefs) {
                    if (speciesToFastPair.count(entry.speciesId) != 0) continue;
                    if (boundaryConditionDynamicSpeciesIds.count(entry.speciesId) != 0) continue;
                    const std::string stoichExpr = entry.isDynamic
                        ? entry.dynamicExpr
                        : std::to_string(entry.staticStoich);
                    const std::string rate = (stoichExpr == "1")
                        ? fluxExpr
                        : "((" + stoichExpr + ")*(" + fluxExpr + "))";
                    emitAbsoluteFluxRxn(entry.speciesIndex, 0, rate);
                }
                for (const auto& entry : productRefs) {
                    if (speciesToFastPair.count(entry.speciesId) != 0) continue;
                    if (boundaryConditionDynamicSpeciesIds.count(entry.speciesId) != 0) continue;
                    const std::string stoichExpr = entry.isDynamic
                        ? entry.dynamicExpr
                        : std::to_string(entry.staticStoich);
                    const std::string rate = (stoichExpr == "1")
                        ? fluxExpr
                        : "((" + stoichExpr + ")*(" + fluxExpr + "))";
                    emitAbsoluteFluxRxn(0, entry.speciesIndex, rate);
                }
            }
        }

        const auto buildRuleOrEventSubs =
            [&](const TiXmlElement* mathRoot,
                std::unordered_map<std::string, std::string>& outSubs) {
                outSubs = reservedIdRenames;
                for (const auto& [ruleName, ruleSub] : linearRuleSubs) {
                    outSubs[ruleName] = ruleSub;
                }
                for (const auto& [compId, compSize] : result.compartmentSizes) {
                    if (speciesIndices.find(compId) == speciesIndices.end() &&
                        assignmentRuleVariables.count(compId) == 0 &&
                        result.parameters.find(emitId(compId)) == result.parameters.end()) {
                        outSubs[compId] = formatDouble(compSize);
                    }
                }
                if (mathRoot == nullptr) return;
                std::vector<std::string> ids;
                collectIdentifiers(mathRoot, ids);
                for (const auto& identifier : ids) {
                    const auto found = speciesIndices.find(identifier);
                    if (found == speciesIndices.end()) continue;
                    if (assignmentRuleSpecies.count(identifier) != 0) {
                        outSubs[identifier] = emitId(identifier) + "()";
                        continue;
                    }
                    std::string groupId = emitId(identifier);
                    if (result.parameters.find(groupId) != result.parameters.end()) {
                        groupId = "__sbml_sp_" + groupId;
                    }
                    if (emittedGroupNames.insert(groupId).second) {
                        ++groupIndex;
                        std::ostringstream gline;
                        gline << groupIndex << ' ' << groupId << ' ' << found->second;
                        result.rawGroupLines.push_back(gline.str());
                    }
                    if (const auto divIt = speciesConcDivisors.find(identifier);
                        divIt != speciesConcDivisors.end()) {
                        outSubs[identifier] = "(" + groupId + "/" + formatDouble(divIt->second) + ")";
                    } else if (groupId != identifier) {
                        outSubs[identifier] = groupId;
                    }
                }
            };

        for (const auto& rr : pendingRateRules) {
            if (rr.math == nullptr) {
                result.hasRateRules = true;
                continue;
            }
            std::unordered_map<std::string, std::string> rrSubs;
            buildRuleOrEventSubs(rr.math, rrSubs);
            auto rhsExpr = mathExpression(rr.math, 0, &rrSubs);
            if (std::abs(rr.concMultiplier - 1.0) > 1e-15) {
                rhsExpr = "((" + formatDouble(rr.concMultiplier) + ")*(" + rhsExpr + "))";
            }
            ++index;
            result.absoluteFluxReactionIndices.insert(static_cast<std::size_t>(index));
            result.reactions.push_back(
                std::to_string(index) + " 0 " + std::to_string(rr.speciesIndex) + " " +
                rhsExpr + " #rateRule_" + rr.variable);
        }

        if (const auto* eventsList = firstChildLocal(model, "listOfEvents");
            eventsList != nullptr) {
            int eventAutoIdx = 1;
            for (const auto* evEl = firstChildLocal(eventsList, "event");
                 evEl != nullptr; evEl = nextSiblingLocal(evEl, "event")) {
                NetReader::ParseResult::ParsedEvent parsedEv;
                parsedEv.id = attribute(evEl, "id");
                if (parsedEv.id.empty()) {
                    parsedEv.id = "event_" + std::to_string(eventAutoIdx++);
                }
                const auto useTrigTimeAttr = attribute(evEl, "useValuesFromTriggerTime", "true");
                parsedEv.useValuesFromTriggerTime = parseBool(useTrigTimeAttr);
                if (!parsedEv.useValuesFromTriggerTime) {
                    result.hasUnsupportedEvents = true;
                }

                const auto* trigEl = firstChildLocal(evEl, "trigger");
                const auto* trigMath = trigEl != nullptr ? firstChildLocal(trigEl, "math") : nullptr;
                if (trigEl == nullptr || trigMath == nullptr) {
                    result.hasUnsupportedEvents = true;
                    continue;
                }
                parsedEv.initialValue = parseBool(attribute(trigEl, "initialValue", "1"));
                parsedEv.persistent = parseBool(attribute(trigEl, "persistent", "1"));
                if (!parsedEv.persistent || elementContainsRateOf(trigMath)) {
                    result.hasUnsupportedEvents = true;
                }
                std::unordered_map<std::string, std::string> trigSubs;
                buildRuleOrEventSubs(trigMath, trigSubs);
                parsedEv.trigger = mathExpression(trigMath, 0, &trigSubs);

                if (const auto* delayEl = firstChildLocal(evEl, "delay"); delayEl != nullptr) {
                    if (elementContainsDelay(delayEl)) {
                        result.hasDelays = true;
                        result.hasUnsupportedEvents = true;
                    } else {
                        parsedEv.delay = "0";
                    }
                }
                if (const auto* prioEl = firstChildLocal(evEl, "priority"); prioEl != nullptr) {
                    if (const auto* prioMath = firstChildLocal(prioEl, "math")) {
                        std::unordered_map<std::string, std::string> prioSubs;
                        buildRuleOrEventSubs(prioMath, prioSubs);
                        parsedEv.priority = mathExpression(prioMath, 0, &prioSubs);
                    }
                }

                if (const auto* assignList = firstChildLocal(evEl, "listOfEventAssignments")) {
                    for (const auto* ea = firstChildLocal(assignList, "eventAssignment");
                         ea != nullptr; ea = nextSiblingLocal(ea, "eventAssignment")) {
                        const auto var = attribute(ea, "variable");
                        const auto* eaMath = firstChildLocal(ea, "math");
                        if (var.empty() || eaMath == nullptr ||
                            result.compartmentSizes.count(var) != 0) {
                            result.hasUnsupportedEvents = true;
                            continue;
                        }
                        std::unordered_map<std::string, std::string> eaSubs;
                        buildRuleOrEventSubs(eaMath, eaSubs);
                        std::string rhs = mathExpression(eaMath, 0, &eaSubs);

                        if (const auto spIt = speciesIndices.find(var);
                            spIt != speciesIndices.end()) {
                            std::string groupId = emitId(var);
                            if (result.parameters.find(groupId) != result.parameters.end()) {
                                groupId = "__sbml_sp_" + groupId;
                            }
                            if (emittedGroupNames.insert(groupId).second) {
                                ++groupIndex;
                                result.rawGroupLines.push_back(
                                    std::to_string(groupIndex) + " " + groupId + " " +
                                    std::to_string(spIt->second));
                            }
                            if (const auto divIt = speciesConcDivisors.find(var);
                                divIt != speciesConcDivisors.end()) {
                                rhs = "((" + formatDouble(divIt->second) + ")*(" + rhs + "))";
                            }
                            parsedEv.assignments.emplace_back(groupId, rhs);
                        } else if (result.parameters.count(emitId(var)) != 0) {
                            parsedEv.assignments.emplace_back(emitId(var), rhs);
                        } else {
                            result.hasUnsupportedEvents = true;
                        }
                    }
                }
                result.events.push_back(std::move(parsedEv));
            }
            result.hasEvents = !result.events.empty() || result.hasUnsupportedEvents;
        }
        for (const auto& [groupName, spIndex] : referencedSpeciesGroups) {
            if (assignmentRuleSpecies.count(groupName) == 0 &&
                emittedGroupNames.insert(groupName).second) {
                ++groupIndex;
                std::ostringstream gline;
                gline << groupIndex << ' ' << groupName << ' ' << spIndex;
                result.rawGroupLines.push_back(gline.str());
            }
        }

        if (atomize) {
            if (!isStructuredBng2Sbml(model)) {
                throw std::runtime_error(
                    "SBML atomize=true could not infer the supported BNG2 structured "
                    "dialect; use the Python Atomizer for arbitrary SBML");
            }
            lowerStructuredBng2Sbml(
                model, result, speciesIndices, speciesCompartments,
                speciesConcDivisors, assignmentRuleSpecies,
                assignmentRuleVariables, linearRuleSubs,
                reservedIdRenames);
        }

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
    result.error = "HOST_FS_UNSUPPORTED: SbmlReader::parse(path) is disabled in hosted profile; use parseString()";
    return result;
#else
    const auto filename = filepath.string();
    TiXmlDocument document(filename.c_str());
    if (!document.LoadFile()) {
        NetReader::ParseResult result;
        result.error = "Failed to parse SBML: " + std::string(document.ErrorDesc());
        return result;
    }
    return parseDocument(
        document, atomize, /*rejectUnsupportedFeatures=*/false,
        /*lowerRateRulesToReactions=*/false);
#endif
}

NetReader::ParseResult SbmlReader::parseString(
    const std::string& xml, bool atomize, bool rejectUnsupportedFeatures) {
    TiXmlDocument document;
    document.Parse(xml.c_str(), nullptr, TIXML_ENCODING_UTF8);
    if (document.Error()) {
        NetReader::ParseResult result;
        result.error = "Failed to parse SBML: " + std::string(document.ErrorDesc());
        return result;
    }
    return parseDocument(
        document, atomize, rejectUnsupportedFeatures,
        /*lowerRateRulesToReactions=*/true);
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
