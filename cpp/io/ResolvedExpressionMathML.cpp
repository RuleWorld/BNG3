#include "ResolvedExpressionMathML.hpp"
#include <cmath>
#include <iomanip>
#include <sstream>
#include <stdexcept>
#include "compile/CompiledModel.hpp"

namespace bng::io {
namespace {

std::string esc(const std::string& x) {
    std::string r;
    for (char c : x) {
        switch (c) {
            case '&': r += "&amp;"; break;
            case '<': r += "&lt;"; break;
            case '>': r += "&gt;"; break;
            case '"': r += "&quot;"; break;
            case '\'': r += "&apos;"; break;
            default: r += c;
        }
    }
    return r;
}

std::string symbolName(const compile::SymbolRef& s, const compile::CompiledModel& m) {
    using K = compile::SymbolKind;
    switch (s.kind) {
        case K::Parameter: { auto* p = m.parameter(compile::ParameterId::fromDenseIndex(s.index)); return p ? p->name : ""; }
        case K::Function: { auto* p = m.function(compile::FunctionId::fromDenseIndex(s.index)); return p ? p->name : ""; }
        case K::Observable: { auto* p = m.observable(compile::ObservableId::fromDenseIndex(s.index)); return p ? p->name : ""; }
        case K::Compartment: { auto* p = m.compartment(compile::CompartmentId::fromDenseIndex(s.index)); return p ? p->name : ""; }
        case K::MoleculeType: { auto* p = m.moleculeType(compile::MoleculeTypeId::fromDenseIndex(s.index)); return p ? p->name : ""; }
        case K::PopulationType: { const auto& pts = m.populationTypes(); return s.index < pts.size() ? pts[s.index].name : ""; }
        default: return "";
    }
}

const char* binTag(compile::BinaryOp o) {
    using O = compile::BinaryOp;
    switch (o) {
        case O::Add: return "plus";
        case O::Subtract: return "minus";
        case O::Multiply: return "times";
        case O::Divide: return "divide";
        case O::Modulo: return "rem";
        case O::Power: return "power";
        case O::Less: return "lt";
        case O::LessEqual: return "leq";
        case O::Greater: return "gt";
        case O::GreaterEqual: return "geq";
        case O::Equal: return "eq";
        case O::NotEqual: return "neq";
        case O::LogicalAnd: return "and";
        case O::LogicalOr: return "or";
        case O::LogicalXor: return "xor";
        default: return nullptr;
    }
}

const char* builtTag(compile::BuiltinFunction f) {
    using F = compile::BuiltinFunction;
    switch (f) {
        case F::Abs: return "abs";
        case F::Acos: return "arccos";
        case F::Acosh: return "arccosh";
        case F::Asin: return "arcsin";
        case F::Asinh: return "arcsinh";
        case F::Atan: return "arctan";
        case F::Atanh: return "arctanh";
        case F::Ceil: return "ceiling";
        case F::Cos: return "cos";
        case F::Cosh: return "cosh";
        case F::Exp: return "exp";
        case F::Factorial: return "factorial";
        case F::Floor: return "floor";
        case F::Ln: return "ln";
        case F::Max: return "max";
        case F::Min: return "min";
        case F::Quotient: return "quotient";
        case F::Rem: return "rem";
        case F::Sin: return "sin";
        case F::Sinh: return "sinh";
        case F::Sqrt: return "root";
        case F::Sum: return "plus";
        case F::Tan: return "tan";
        case F::Tanh: return "tanh";
        default: return nullptr;
    }
}

bool isBooleanExpr(const compile::ResolvedExpression& e) {
    using K = compile::ResolvedExpressionKind;
    if (e.kind == K::Unary && e.unaryOp) {
        return *e.unaryOp == compile::UnaryOp::LogicalNot;
    }
    if (e.kind == K::Binary && e.binaryOp) {
        using O = compile::BinaryOp;
        switch (*e.binaryOp) {
            case O::Less:
            case O::LessEqual:
            case O::Greater:
            case O::GreaterEqual:
            case O::Equal:
            case O::NotEqual:
            case O::LogicalAnd:
            case O::LogicalOr:
            case O::LogicalXor:
                return true;
            default:
                return false;
        }
    }
    return false;
}

std::string render(const compile::ResolvedExpression& e,
                   const compile::CompiledModel& m,
                   const std::string& i,
                   bool expectBoolean = false) {
    const bool nodeIsBoolean = isBooleanExpr(e);
    if (expectBoolean && !nodeIsBoolean) {
        std::ostringstream o;
        o << i << "<apply>\n"
          << i << "  <neq/>\n"
          << render(e, m, i + "  ", false)
          << i << "  <cn>0</cn>\n"
          << i << "</apply>\n";
        return o.str();
    }
    if (!expectBoolean && nodeIsBoolean) {
        std::ostringstream o;
        o << i << "<piecewise>\n"
          << i << "  <piece>\n"
          << i << "    <cn>1</cn>\n"
          << render(e, m, i + "    ", true)
          << i << "  </piece>\n"
          << i << "  <otherwise>\n"
          << i << "    <cn>0</cn>\n"
          << i << "  </otherwise>\n"
          << i << "</piecewise>\n";
        return o.str();
    }

    using K = compile::ResolvedExpressionKind;
    std::ostringstream o;
    auto child = [&](const auto& x, bool childBool = false) {
        return render(x, m, i + "  ", childBool);
    };
    switch (e.kind) {
        case K::Number:
            if (std::isnan(e.numberValue)) {
                o << i << "<notanumber/>\n";
            } else if (std::isinf(e.numberValue)) {
                if (e.numberValue > 0.0) {
                    o << i << "<infinity/>\n";
                } else {
                    o << i << "<apply>\n"
                      << i << "  <minus/>\n"
                      << i << "  <infinity/>\n"
                      << i << "</apply>\n";
                }
            } else {
                o << i << "<cn>" << std::setprecision(17) << e.numberValue << "</cn>\n";
            }
            return o.str();
        case K::ParameterRef:
        case K::ObservableRef:
        case K::FunctionRef: {
            if (!e.symbol) throw std::invalid_argument("resolved expression reference has no symbol");
            auto n = symbolName(*e.symbol, m);
            if (n.empty()) throw std::invalid_argument("resolved expression reference points to unknown symbol");
            if (e.kind != K::FunctionRef && e.arguments.empty()) {
                o << i << "<ci>" << esc(n) << "</ci>\n";
            } else {
                o << i << "<apply>\n" << i << "  <ci>" << esc(n) << "</ci>\n";
                for (auto& a : e.arguments) o << child(a);
                o << i << "</apply>\n";
            }
            return o.str();
        }
        case K::TimeRef:
            o << i << "<csymbol encoding=\"text\" definitionURL=\"http://www.sbml.org/sbml/symbols/time\">time</csymbol>\n";
            return o.str();
        case K::LocalRef:
            if (e.localName.empty()) throw std::invalid_argument("empty local reference");
            o << i << "<ci>" << esc(e.localName) << "</ci>\n";
            return o.str();
        case K::ReactantCountRef:
            throw std::invalid_argument("reactant_N has no standalone SBML binding");
        case K::Unary: {
            if (e.arguments.size() != 1 || !e.unaryOp) throw std::invalid_argument("malformed unary expression");
            if (*e.unaryOp == compile::UnaryOp::Plus) return render(e.arguments[0], m, i, expectBoolean);
            const bool isNot = *e.unaryOp == compile::UnaryOp::LogicalNot;
            const char* t = *e.unaryOp == compile::UnaryOp::Negate ? "minus" : isNot ? "not" : nullptr;
            if (!t) throw std::invalid_argument("unsupported unary expression");
            o << i << "<apply>\n" << i << "  <" << t << "/>\n" << child(e.arguments[0], isNot) << i << "</apply>\n";
            return o.str();
        }
        case K::Binary: {
            if (e.arguments.size() < 2 || !e.binaryOp) throw std::invalid_argument("malformed binary expression");
            auto* t = binTag(*e.binaryOp);
            if (!t) throw std::invalid_argument("unsupported binary expression");
            const bool boolOperands =
                *e.binaryOp == compile::BinaryOp::LogicalAnd ||
                *e.binaryOp == compile::BinaryOp::LogicalOr ||
                *e.binaryOp == compile::BinaryOp::LogicalXor;
            o << i << "<apply>\n" << i << "  <" << t << "/>\n";
            for (auto& a : e.arguments) o << child(a, boolOperands);
            o << i << "</apply>\n";
            return o.str();
        }
        case K::BuiltinCall: {
            if (!e.builtin) throw std::invalid_argument("unresolved builtin");
            using F = compile::BuiltinFunction;
            if (*e.builtin == F::Pi) return i + "<pi/>\n";
            if (*e.builtin == F::E) return i + "<exponentiale/>\n";
            if (*e.builtin == F::Time) return i + "<csymbol encoding=\"text\" definitionURL=\"http://www.sbml.org/sbml/symbols/time\">time</csymbol>\n";
            if (*e.builtin == F::If) {
                if (e.arguments.size() != 3) throw std::invalid_argument("if() requires 3 args");
                o << i << "<piecewise>\n"
                  << i << "  <piece>\n"
                  << render(e.arguments[1], m, i + "    ", false)
                  << render(e.arguments[0], m, i + "    ", true)
                  << i << "  </piece>\n"
                  << i << "  <otherwise>\n"
                  << render(e.arguments[2], m, i + "    ", false)
                  << i << "  </otherwise>\n"
                  << i << "</piecewise>\n";
                return o.str();
            }
            if (*e.builtin == F::Log10 || *e.builtin == F::Log2) {
                if (e.arguments.size() != 1) throw std::invalid_argument("log requires one arg");
                o << i << "<apply>\n"
                  << i << "  <log/>\n"
                  << i << "  <logbase><cn>" << (*e.builtin == F::Log10 ? 10 : 2) << "</cn></logbase>\n"
                  << child(e.arguments[0])
                  << i << "</apply>\n";
                return o.str();
            }
            if (*e.builtin == F::Sum) {
                if (e.arguments.empty()) return i + "<cn>0</cn>\n";
                if (e.arguments.size() == 1) return render(e.arguments[0], m, i, false);
            }
            if (*e.builtin == F::Avg) {
                if (e.arguments.empty()) {
                    throw std::invalid_argument("avg requires at least one arg");
                }
                if (e.arguments.size() == 1) return render(e.arguments[0], m, i, false);
                o << i << "<apply>\n"
                  << i << "  <divide/>\n"
                  << i << "  <apply>\n"
                  << i << "    <plus/>\n";
                for (auto& a : e.arguments) o << render(a, m, i + "    ", false);
                o << i << "  </apply>\n"
                  << i << "  <cn>" << e.arguments.size() << "</cn>\n"
                  << i << "</apply>\n";
                return o.str();
            }
            if ((*e.builtin == F::Max || *e.builtin == F::Min) && e.arguments.empty()) {
                throw std::invalid_argument("max/min requires at least one arg");
            }
            auto* t = builtTag(*e.builtin);
            if (!t) throw std::invalid_argument("builtin has no faithful generic SBML mapping: " + e.operation);
            if (e.arguments.empty()) {
                throw std::invalid_argument("builtin requires at least one arg: " + e.operation);
            }
            o << i << "<apply>\n" << i << "  <" << t << "/>\n";
            for (auto& a : e.arguments) o << child(a);
            o << i << "</apply>\n";
            return o.str();
        }
        case K::TableFunction:
            throw std::invalid_argument("table functions require explicit SBML lowering");
        case K::Unresolved:
            throw std::invalid_argument("unresolved expression cannot be emitted as SBML");
    }
    throw std::invalid_argument("unknown expression kind");
}

} // namespace

std::string resolvedExpressionToMathML(const compile::ResolvedExpression& e,
                                       const compile::CompiledModel& m,
                                       const std::string& i) {
    return render(e, m, i);
}

} // namespace bng::io
