/// ExpressionBuiltins.hpp
///
/// One table of BNGL built-in function names for the whole platform.
///
/// WO-3 (expression unification) is the long-running task of making
/// `bng::ast::Expression` the single runtime evaluator and retiring NFsim's
/// ExprTk path. That is a large change gated on the expression parity suite.
/// This header is the narrow, safe slice of it: the *name and arity metadata*
/// that three places previously duplicated, each with its own drift.
///
/// The three consumers were:
///
///   1. `cpp/ast/Expression.cpp` — the shared evaluator (ODE RHS, SSA
///      propensity, network generation, observables, functions).
///   2. `cpp/nfsim/NFinput/NFinput_fromAst.cpp` — `isSupportedGlobalBuiltin`,
///      the gate deciding whether the direct AST->NFsim path can handle a
///      function call or must fall back to the XML bridge.
///   3. `cpp/nfsim/NFfunction/nfsim_funcparser.h` — the ExprTk shim, which
///      registers adapters for the names ExprTk lacks.
///
/// Because those lists were independent, they disagreed. The disagreements
/// were not theoretical:
///
///   - `sign` and `log` were accepted by the NFsim gate but had no
///     implementation in the shared evaluator, so they worked under NFsim and
///     fell through to the user-function resolver under ODE/SSA.
///   - `avg` is a BNG2 built-in, is implemented in the shared evaluator, and
///     is native to ExprTk, yet the gate rejected it and forced an
///     unnecessary XML fallback.
///   - The gate lower-cased names while the ExprTk shim is compiled with
///     `exprtk_disable_caseinsensitivity`, so `SIN(x)` passed the gate and
///     then failed later inside `GlobalFunction::prepareForSimulation()`.
///
/// Every entry below records which backends can evaluate the name, so a
/// contract test can assert the engines agree instead of discovering a
/// mismatch from a model that silently changed meaning.
///
/// ORACLE
/// ------
/// `oracle` records whether the name exists in the BNG2 reference
/// implementation, `legacy/perl/Perl2/Expression.pm` (the `%functions` table
/// at line 56). That file is the compatibility oracle for BNGL expression
/// semantics; it is not a BNG3 design document. Names marked
/// `Bng3Extension` are supported by BNG3 but absent from BNG2, and are
/// therefore a deliberate superset rather than a parity claim.
///
/// Deliberately ABSENT from this table:
///
///   - `log`. BNG2 has no bare `log`; it exposes `ln`, `log10`, and `log2`
///     only. ExprTk's `log` is the natural logarithm, so accepting `log`
///     meant a model written expecting base 10 silently got base e. It is now
///     rejected with a diagnostic naming the three explicit spellings.
///   - `Sat`, `MM`, `Hill`, `Arrhenius`, `FunctionProduct`, `TFUN`/`tfun`.
///     These are rate-law and table-function constructs, not ordinary scalar
///     built-ins. They have dedicated lowering paths and must not be admitted
///     by a generic function gate.
///   - `time`/`t`, `_pi`, `_e`. Resolved before builtin dispatch: `time` from
///     the evaluation context, the constants from the symbol table.

#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <string_view>

namespace bng::ast::builtins {

/// Presence in the BNG2 Perl reference implementation.
enum class Oracle {
    Bng2Builtin,    ///< in legacy/perl/Perl2/Expression.pm %functions
    Bng3Extension,  ///< supported by BNG3, absent from BNG2
};

/// How NFsim can evaluate the name.
enum class NfsimBackend {
    ExprTkNative,  ///< ExprTk provides it directly
    ExprTkShim,    ///< provided by an adapter in nfsim_funcparser.h
    Unavailable,   ///< NFsim cannot evaluate it; direct path must fail closed
};

/// Negative arity means variadic (at least one argument).
inline constexpr int kVariadic = -1;

struct Builtin {
    std::string_view name;
    int              arity;
    Oracle           oracle;
    NfsimBackend     nfsim;
    /// True when cpp/ast/Expression.cpp evaluates this name. The SBML distrib
    /// entries are false because they require the seeded event-assignment RNG.
    bool             sharedEvaluator;
};

/// The table. Keep alphabetical; keep it the only list.
inline constexpr std::array<Builtin, 44> kBuiltins{{
    {"abs",   1,         Oracle::Bng2Builtin,   NfsimBackend::ExprTkNative, true},
    {"acos",  1,         Oracle::Bng2Builtin,   NfsimBackend::ExprTkNative, true},
    {"acosh", 1,         Oracle::Bng2Builtin,   NfsimBackend::ExprTkNative, true},
    {"asin",  1,         Oracle::Bng2Builtin,   NfsimBackend::ExprTkNative, true},
    {"asinh", 1,         Oracle::Bng2Builtin,   NfsimBackend::ExprTkNative, true},
    {"atan",  1,         Oracle::Bng2Builtin,   NfsimBackend::ExprTkNative, true},
    {"atanh", 1,         Oracle::Bng2Builtin,   NfsimBackend::ExprTkNative, true},
    {"avg",   kVariadic, Oracle::Bng2Builtin,   NfsimBackend::ExprTkNative, true},
    // floor/ceil are commented out in the BNG2 table ("not supported by
    // muParser"), so they are a BNG3 extension rather than parity.
    {"ceil",  1,         Oracle::Bng3Extension, NfsimBackend::ExprTkNative, true},
    {"cos",   1,         Oracle::Bng2Builtin,   NfsimBackend::ExprTkNative, true},
    {"cosh",  1,         Oracle::Bng2Builtin,   NfsimBackend::ExprTkNative, true},
    // SBML distrib functions are event-assignment draws. They are parsed as
    // builtins so they cannot be mistaken for unresolved user functions, but
    // are sampled by the seeded event runtime rather than this deterministic
    // shared evaluator.
    {"distrib_bernoulli", kVariadic, Oracle::Bng3Extension, NfsimBackend::Unavailable, false},
    {"distrib_binomial",  kVariadic, Oracle::Bng3Extension, NfsimBackend::Unavailable, false},
    {"distrib_cauchy",    kVariadic, Oracle::Bng3Extension, NfsimBackend::Unavailable, false},
    {"distrib_chisquare", kVariadic, Oracle::Bng3Extension, NfsimBackend::Unavailable, false},
    {"distrib_exponential", kVariadic, Oracle::Bng3Extension, NfsimBackend::Unavailable, false},
    {"distrib_gamma",     kVariadic, Oracle::Bng3Extension, NfsimBackend::Unavailable, false},
    {"distrib_laplace",   kVariadic, Oracle::Bng3Extension, NfsimBackend::Unavailable, false},
    {"distrib_lognormal", kVariadic, Oracle::Bng3Extension, NfsimBackend::Unavailable, false},
    {"distrib_normal",    kVariadic, Oracle::Bng3Extension, NfsimBackend::Unavailable, false},
    {"distrib_poisson",   kVariadic, Oracle::Bng3Extension, NfsimBackend::Unavailable, false},
    {"distrib_rayleigh",  kVariadic, Oracle::Bng3Extension, NfsimBackend::Unavailable, false},
    {"distrib_uniform",   kVariadic, Oracle::Bng3Extension, NfsimBackend::Unavailable, false},
    {"exp",   1,         Oracle::Bng2Builtin,   NfsimBackend::ExprTkNative, true},
    {"factorial", 1,     Oracle::Bng3Extension, NfsimBackend::ExprTkShim,   true},
    {"floor", 1,         Oracle::Bng3Extension, NfsimBackend::ExprTkNative, true},
    // ExprTk parses `if` as a built-in keyword; both it and BNG2 use `!= 0`
    // truthiness, which is what the shared evaluator implements.
    {"if",    3,         Oracle::Bng2Builtin,   NfsimBackend::ExprTkNative, true},
    {"ln",    1,         Oracle::Bng2Builtin,   NfsimBackend::ExprTkShim,   true},
    {"log10", 1,         Oracle::Bng2Builtin,   NfsimBackend::ExprTkNative, true},
    {"log2",  1,         Oracle::Bng2Builtin,   NfsimBackend::ExprTkNative, true},
    {"max",   kVariadic, Oracle::Bng2Builtin,   NfsimBackend::ExprTkNative, true},
    {"min",   kVariadic, Oracle::Bng2Builtin,   NfsimBackend::ExprTkNative, true},
    {"mratio", 3,        Oracle::Bng2Builtin,   NfsimBackend::ExprTkShim,   true},
    // Sentinel for SBML MathML <piecewise> without an <otherwise> branch.
    // Evaluated lazily by `if(...)`; raises an explicit domain error only when
    // no <piece> condition matches.
    {"piecewise_undefined", 0, Oracle::Bng3Extension, NfsimBackend::ExprTkShim, true},
    // SBML L3V2 Core §3.4.1 / MathML truncating integer quotient and remainder.
    {"quotient", 2,      Oracle::Bng3Extension, NfsimBackend::ExprTkShim,   true},
    {"rem",   2,         Oracle::Bng3Extension, NfsimBackend::ExprTkShim,   true},
    // round-half-up, floor(x + 0.5); see Expression.cpp and the shim.
    {"rint",  1,         Oracle::Bng2Builtin,   NfsimBackend::ExprTkShim,   true},
    {"sign",  1,         Oracle::Bng3Extension, NfsimBackend::ExprTkShim,   true},
    {"sin",   1,         Oracle::Bng2Builtin,   NfsimBackend::ExprTkNative, true},
    {"sinh",  1,         Oracle::Bng2Builtin,   NfsimBackend::ExprTkNative, true},
    {"sqrt",  1,         Oracle::Bng2Builtin,   NfsimBackend::ExprTkNative, true},
    {"sum",   kVariadic, Oracle::Bng2Builtin,   NfsimBackend::ExprTkNative, true},
    {"tan",   1,         Oracle::Bng2Builtin,   NfsimBackend::ExprTkNative, true},
    {"tanh",  1,         Oracle::Bng2Builtin,   NfsimBackend::ExprTkNative, true},
}};

/// Case-SENSITIVE lookup. The ExprTk shim is compiled with
/// `exprtk_disable_caseinsensitivity`, and the BNG2 table is lower-case, so a
/// case-insensitive match here would admit spellings no backend can evaluate.
inline const Builtin* find(std::string_view name) {
    const auto it = std::find_if(kBuiltins.begin(), kBuiltins.end(),
                                [&](const Builtin& b) { return b.name == name; });
    return it == kBuiltins.end() ? nullptr : &*it;
}

inline bool isBuiltin(std::string_view name) { return find(name) != nullptr; }

/// True when NFsim can evaluate `name`, i.e. the direct AST path may keep it
/// instead of falling back to the XML bridge.
inline bool isNfsimEvaluable(std::string_view name) {
    const Builtin* builtin = find(name);
    return builtin != nullptr && builtin->nfsim != NfsimBackend::Unavailable;
}

/// True when the shared `bng::ast::Expression` evaluator implements `name`.
inline bool isSharedEvaluable(std::string_view name) {
    const Builtin* builtin = find(name);
    return builtin != nullptr && builtin->sharedEvaluator;
}

/// `true` when `count` arguments is acceptable for `name`.
inline bool acceptsArgumentCount(std::string_view name, std::size_t count) {
    const Builtin* builtin = find(name);
    if (builtin == nullptr) return false;
    if (builtin->arity == kVariadic) return count >= 1;
    return static_cast<int>(count) == builtin->arity;
}

/// Diagnostic for a name this table rejects. Returns a hint for the known
/// removals so the user is not left guessing, and an empty string otherwise
/// (callers supply their own generic message).
inline std::string rejectionHint(std::string_view name) {
    if (name == "log") {
        return "BNGL has no 'log'; use 'ln' (natural), 'log10', or 'log2'";
    }
    if (name == "Sat" || name == "MM" || name == "Hill" ||
        name == "Arrhenius" || name == "FunctionProduct") {
        return "rate-law constructs are lowered separately and cannot appear "
               "as a general function call here";
    }
    if (name == "TFUN" || name == "tfun") {
        return "table functions are lowered separately via the TFUN adapter";
    }
    return {};
}

/// Evaluate Kummer's confluent hypergeometric ratio M(a+1, b+1, z) / M(a, b, z)
/// using Gauss's continued fraction and modified Lentz's method (matching
/// BNG2 Expression.pm::Mratio / Network3 Util::Mratio).
inline double evaluateMratio(double a, double b, double z) {
    if (!std::isfinite(a) || !std::isfinite(b) || !std::isfinite(z)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    constexpr double kEps = 1e-16;
    constexpr double kTiny = 1e-32;
    constexpr int kMaxIterations = 1000000;

    double fSave = kTiny;
    double cSave = fSave;
    double dSave = 0.0;
    double err = 1.0 + kEps;
    double f = fSave;
    int iOdd = 0;
    int iEven = 0;

    for (int j = 1; err > kEps && j <= kMaxIterations; ++j) {
        double p = 1.0;
        if (j > 1) {
            const double den = (b + static_cast<double>(j - 2)) *
                               (b + static_cast<double>(j - 1));
            if (den == 0.0) {
                return std::numeric_limits<double>::quiet_NaN();
            }
            double num = 0.0;
            if ((j % 2) != 0) {
                ++iOdd;
                num = z * (a + static_cast<double>(iOdd));
            } else {
                ++iEven;
                num = z * (a - (b + static_cast<double>(iEven - 1)));
            }
            p = num / den;
        }

        constexpr double q = 1.0;
        double d = q + p * dSave;
        if (std::abs(d) < kTiny) d = kTiny;
        double c = q + p / cSave;
        if (std::abs(c) < kTiny) c = kTiny;
        d = 1.0 / d;

        const double delta = c * d;
        f = delta * fSave;
        if (!std::isfinite(f)) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        err = std::abs(delta - 1.0);

        fSave = f;
        cSave = c;
        dSave = d;
    }

    return f;
}

/// Round the exact truncating quotient to the output float (SBML L3V2 Core
/// §3.4.1 / MathML `<quotient/>`), without truncating a rounded-up division.
inline double evaluateQuotient(double a, double b) {
    if (!std::isfinite(a) || std::isnan(b) || b == 0.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (std::isinf(b) || a == 0.0) {
        return 0.0;
    }
    const double dividend = std::abs(a);
    const double divisor = std::abs(b);
    double q = std::trunc(dividend / divisor);
    if (std::isfinite(q) && q != 0.0) {
        constexpr int digits = std::numeric_limits<double>::digits;
        if (q <= std::ldexp(1.0, digits)) {
            // All integers in this range are representable. The only error
            // is rounding up across an integer; the exact remainder modulo
            // 2*b gives the parity of the true truncated quotient.
            const bool odd = std::fmod(dividend, 2.0 * divisor) >= divisor;
            if (odd != (std::fmod(q, 2.0) != 0.0)) q -= 1.0;
        } else {
            const int shift = std::ilogb(q) - (digits - 1);
            const double step = std::ldexp(1.0, shift);
            // A truncation of less than one can only change the rounding if
            // it lands on the lower midpoint of an odd rounded result. Odd
            // results have the same spacing to their predecessor. Reduce the
            // dividend modulo two steps and test [midpoint, midpoint + b).
            if (std::fmod(q / step, 2.0) != 0.0) {
                const double stride = std::ldexp(divisor, shift);
                const double offset = std::fmod(dividend, 2.0 * stride) - 0.5 * stride;
                if (offset >= 0.0 && offset < divisor) q -= step;
            }
        }
    }
    return (q == 0.0 || std::signbit(a) == std::signbit(b)) ? q : -q;
}

/// Exact IEEE-754 truncating remainder `fmod(a, b)` (SBML L3V2 Core §3.4.1 /
/// MathML `<rem/>`).
inline double evaluateRemainder(double a, double b) {
    if (!std::isfinite(a) || !std::isfinite(b) || b == 0.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    return std::fmod(a, b);
}

/// Exact round-half-up (towards +infinity), matching BNG2's `floor(x + 0.5)`
/// in real arithmetic without IEEE-754 double-rounding at `0.5 - 2^-54` or
/// odd integers in `[2^52, 2^53)`.
inline double evaluateRintHalfUp(double x) {
    if (!std::isfinite(x)) {
        return x;
    }
    const double fl = std::floor(x);
    return (x - fl >= 0.5) ? (fl + 1.0) : fl;
}

/// Multiply three finite values in `(min * max) * mid` magnitude order so
/// intermediate overflow or underflow cannot occur when the final product is
/// representable.
inline double safeMultiply3(double a, double b, double c) {
    double t0 = a;
    double t1 = b;
    double t2 = c;
    if (std::abs(t0) > std::abs(t1)) std::swap(t0, t1);
    if (std::abs(t1) > std::abs(t2)) std::swap(t1, t2);
    if (std::abs(t0) > std::abs(t1)) std::swap(t0, t1);
    return (t0 * t2) * t1;
}

/// Overflow- and underflow-safe saturation rate `Vmax * S / (Km + S)`.
inline double evaluateSaturation(double Vmax, double Km, double S) {
    if (std::isnan(Vmax) || std::isnan(Km) || std::isnan(S)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (Km >= 0.0 && S <= 0.0) {
        return 0.0;
    }
    const double absK = std::abs(Km);
    const double absS = std::abs(S);
    const double scale = std::max(absK, absS);
    if (scale == 0.0) {
        return 0.0;
    }
    if (absS >= absK) {
        const double sHat = std::copysign(1.0, S);
        const double kHat = Km / scale;
        const double denom = kHat + sHat;
        return (denom != 0.0) ? (Vmax * (sHat / denom)) : 0.0;
    }
    const double kHat = std::copysign(1.0, Km);
    const double sHat = S / scale;
    const double denom = kHat + sHat;
    if (denom == 0.0) {
        return 0.0;
    }
    if (scale <= 1.0) {
        if (std::abs(Vmax) > 1.0) {
            return ((Vmax * S) / scale) / denom;
        }
        return (Vmax * sHat) / denom;
    }
    if (std::abs(Vmax) >= absS) {
        return ((Vmax / scale) * S) / denom;
    }
    return (Vmax * sHat) / denom;
}

/// Scale-invariant self-consistent 4-argument Michaelis-Menten rate
/// `MM(kcat, Km, St, Et) = kcat * C`, where `C` is the equilibrium bound
/// complex satisfying `(St - C) * (Et - C) = Km * C`.
inline double evaluateMichaelisMenten4(double kcat, double Km, double St, double Et) {
    if (std::isnan(kcat) || std::isnan(Km) || std::isnan(St) || std::isnan(Et)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (St <= 0.0 || Et <= 0.0) {
        return 0.0;
    }
    if (Km == 0.0) {
        return kcat * std::min(St, Et);
    }
    if (std::isinf(Km) && Km > 0.0) {
        return (std::isfinite(kcat) && std::isfinite(St) && std::isfinite(Et))
            ? 0.0
            : std::numeric_limits<double>::quiet_NaN();
    }
    if (Km > 0.0 && (std::isinf(St) || std::isinf(Et))) {
        return kcat * std::min(St, Et);
    }
    if (Km < 0.0) {
        const double b = St - Km - Et;
        const double disc = b * b + 4.0 * St * Km;
        if (disc < 0.0) return 0.0;
        const double q = std::sqrt(disc);
        const double S = (b >= 0.0)
            ? (0.5 * (b + q))
            : ((q - b) != 0.0 ? (2.0 * St * Km / (q - b)) : 0.0);
        return (Km + S != 0.0) ? (kcat * Et * S / (Km + S)) : 0.0;
    }
    const double M = std::max({Km, St, Et});
    if (M == 0.0) {
        return 0.0;
    }
    const double kHat = Km / M;
    const double sHat = St / M;
    const double eHat = Et / M;
    const double bHat = sHat - kHat - eHat;
    const double disc = bHat * bHat + 4.0 * sHat * kHat;
    const double qHat = (disc > 0.0) ? std::sqrt(disc) : 0.0;
    const double sigma = sHat + eHat + kHat + qHat;
    if (sigma == 0.0) {
        return 0.0;
    }
    const double lo = std::min(St, Et);
    const double hi = std::max(St, Et);
    if (hi == M) {
        return (2.0 / sigma) * (kcat * lo);
    }
    if (Km <= 1.0 || std::abs(kcat) < hi) {
        return (2.0 / sigma) * safeMultiply3(kcat, lo, hi / Km);
    }
    return (2.0 / sigma) * safeMultiply3(kcat / Km, lo, hi);
}

inline constexpr const char* kPiecewiseUndefinedMessage =
    "SBML piecewise expression is undefined: no branch condition matched and no otherwise branch was provided";

/// Evaluate Hill(Vmax, Kh, n, S) = Vmax * S^n / (Kh^n + S^n) without intermediate
/// underflow or overflow of S^n and Kh^n for positive S and Kh.
inline double evaluateHillRate(double vmax, double kh, double n, double s) {
    if (std::isnan(vmax) || std::isnan(kh) || std::isnan(n) || std::isnan(s)) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (s <= 0.0) {
        return 0.0;
    }
    if (kh > 0.0) {
        if (n == 0.0) return 0.5 * vmax;
        const double logRatio = n * (std::log(s) - std::log(kh));
        if (std::isnan(logRatio)) return logRatio;
        if (logRatio >= 0.0) {
            return vmax / (1.0 + std::exp(-logRatio));
        }
        const double e = std::exp(logRatio);
        return vmax * (e / (1.0 + e));
    }
    if (kh == 0.0) {
        if (n > 0.0) return vmax;
        if (n == 0.0) return 0.5 * vmax;
        return 0.0;
    }
    // kh < 0: avoid S^n / Kh^n overflow or underflow for integer exponents by
    // working in log-ratio space; non-integer exponents yield NaN.
    if (!std::isfinite(n) || std::trunc(n) != n) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (n == 0.0) {
        return 0.5 * vmax;
    }
    const double absKh = -kh;
    const double logRatio = n * (std::log(s) - std::log(absKh));
    if (std::isnan(logRatio)) {
        return logRatio;
    }
    const double absN = std::abs(n);
    const bool isEven = absN >= 9007199254740992.0 || std::fmod(absN, 2.0) == 0.0;
    if (isEven) {
        if (logRatio >= 0.0) {
            return vmax / (1.0 + std::exp(-logRatio));
        }
        const double e = std::exp(logRatio);
        return vmax * (e / (1.0 + e));
    }
    if (logRatio == 0.0) {
        return 0.0;
    }
    if (logRatio > 0.0) {
        return -vmax / std::expm1(-logRatio);
    }
    return vmax * (std::exp(logRatio) / std::expm1(logRatio));
}
} // namespace bng::ast::builtins
