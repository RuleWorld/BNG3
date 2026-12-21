#include "atomizer/units.hpp"

#include <algorithm>
#include <bit>
#include <cctype>
#include <cerrno>
#include "atomizer/to_chars_compat.hpp"
#include <charconv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <limits>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

namespace bng::atomizer {

namespace {

constexpr uint32_t kBase = 1000000000U; // 10^9

// ---------------------------------------------------------------------------
// Arbitrary-precision base-10^9 unsigned integer for exact Decimal60 math
// ---------------------------------------------------------------------------

void trim_limbs(std::vector<uint32_t>& limbs) {
    while (!limbs.empty() && limbs.back() == 0U) {
        limbs.pop_back();
    }
}

int cmp_limbs(const std::vector<uint32_t>& a, const std::vector<uint32_t>& b) noexcept {
    std::size_t sa = a.size();
    while (sa > 0 && a[sa - 1] == 0) --sa;
    std::size_t sb = b.size();
    while (sb > 0 && b[sb - 1] == 0) --sb;
    if (sa != sb) return sa < sb ? -1 : 1;
    for (std::size_t i = sa; i > 0; --i) {
        if (a[i - 1] != b[i - 1]) {
            return a[i - 1] < b[i - 1] ? -1 : 1;
        }
    }
    return 0;
}

void sub_limbs_inplace(std::vector<uint32_t>& a, const std::vector<uint32_t>& b) {
    int64_t borrow = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        int64_t diff = static_cast<int64_t>(a[i]) - borrow -
                       (i < b.size() ? static_cast<int64_t>(b[i]) : 0LL);
        if (diff < 0) {
            diff += static_cast<int64_t>(kBase);
            borrow = 1;
        } else {
            borrow = 0;
        }
        a[i] = static_cast<uint32_t>(diff);
    }
    trim_limbs(a);
}

std::vector<uint32_t> mul_limbs(const std::vector<uint32_t>& a,
                                const std::vector<uint32_t>& b) {
    if (a.empty() || b.empty()) return {};
    std::vector<uint32_t> out(a.size() + b.size(), 0U);
    for (std::size_t i = 0; i < a.size(); ++i) {
        uint64_t carry = 0;
        uint64_t ai = a[i];
        for (std::size_t j = 0; j < b.size(); ++j) {
            uint64_t cur = static_cast<uint64_t>(out[i + j]) + ai * b[j] + carry;
            out[i + j] = static_cast<uint32_t>(cur % kBase);
            carry = cur / kBase;
        }
        out[i + b.size()] += static_cast<uint32_t>(carry);
    }
    trim_limbs(out);
    return out;
}

void mul_small_inplace(std::vector<uint32_t>& a, uint32_t m) {
    if (a.empty() || m == 1U) return;
    if (m == 0U) {
        a.clear();
        return;
    }
    uint64_t carry = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        uint64_t cur = static_cast<uint64_t>(a[i]) * m + carry;
        a[i] = static_cast<uint32_t>(cur % kBase);
        carry = cur / kBase;
    }
    if (carry > 0) {
        a.push_back(static_cast<uint32_t>(carry));
    }
}

void add_small_inplace(std::vector<uint32_t>& a, uint32_t v) {
    uint64_t carry = v;
    for (std::size_t i = 0; i < a.size() && carry > 0; ++i) {
        uint64_t cur = static_cast<uint64_t>(a[i]) + carry;
        a[i] = static_cast<uint32_t>(cur % kBase);
        carry = cur / kBase;
    }
    if (carry > 0) {
        a.push_back(static_cast<uint32_t>(carry));
    }
}

std::vector<uint32_t> limbs_from_u64(uint64_t v) {
    std::vector<uint32_t> out;
    while (v > 0) {
        out.push_back(static_cast<uint32_t>(v % kBase));
        v /= kBase;
    }
    return out;
}

std::vector<uint32_t> pow_u32_limbs(uint32_t base, uint32_t exp) {
    std::vector<uint32_t> res = {1U};
    std::vector<uint32_t> cur = limbs_from_u64(base);
    while (exp > 0U) {
        if (exp & 1U) res = mul_limbs(res, cur);
        exp >>= 1U;
        if (exp > 0U) cur = mul_limbs(cur, cur);
    }
    return res;
}

std::size_t decimal_digits(const std::vector<uint32_t>& limbs) noexcept {
    if (limbs.empty()) return 0;
    std::size_t d = (limbs.size() - 1) * 9U;
    uint32_t top = limbs.back();
    while (top > 0) {
        ++d;
        top /= 10U;
    }
    return d;
}

std::vector<uint32_t> shl_dec(const std::vector<uint32_t>& limbs, std::size_t digits) {
    if (limbs.empty() || digits == 0) return limbs;
    std::size_t word_shift = digits / 9U;
    std::size_t rem_digits = digits % 9U;
    std::vector<uint32_t> out(word_shift, 0U);
    out.insert(out.end(), limbs.begin(), limbs.end());
    if (rem_digits > 0) {
        uint32_t mul = 1U;
        for (std::size_t i = 0; i < rem_digits; ++i) mul *= 10U;
        mul_small_inplace(out, mul);
    }
    trim_limbs(out);
    return out;
}

void divmod_pow10(const std::vector<uint32_t>& limbs,
                  std::size_t digits,
                  std::vector<uint32_t>& q,
                  std::vector<uint32_t>& r) {
    if (digits == 0) {
        q = limbs;
        r.clear();
        return;
    }
    std::size_t word_shift = digits / 9U;
    std::size_t rem_digits = digits % 9U;
    if (word_shift >= limbs.size()) {
        q.clear();
        r = limbs;
        return;
    }
    r.assign(limbs.begin(), limbs.begin() + static_cast<std::ptrdiff_t>(word_shift));
    q.assign(limbs.begin() + static_cast<std::ptrdiff_t>(word_shift), limbs.end());
    if (rem_digits > 0) {
        uint32_t div = 1U;
        for (std::size_t i = 0; i < rem_digits; ++i) div *= 10U;
        uint64_t rem = 0;
        for (std::size_t i = q.size(); i > 0; --i) {
            uint64_t cur = rem * kBase + q[i - 1];
            q[i - 1] = static_cast<uint32_t>(cur / div);
            rem = cur % div;
        }
        // Prepend rem into r at position word_shift
        if (rem > 0) {
            r.resize(word_shift + 1, 0U);
            r[word_shift] = static_cast<uint32_t>(rem);
        }
    }
    trim_limbs(q);
    trim_limbs(r);
}

void divmod_limbs(const std::vector<uint32_t>& a,
                  const std::vector<uint32_t>& b,
                  std::vector<uint32_t>& q,
                  std::vector<uint32_t>& r) {
    q.clear();
    r.clear();
    if (a.empty()) return;
    if (cmp_limbs(a, b) < 0) {
        r = a;
        return;
    }
    q.assign(a.size(), 0U);
    for (std::size_t i = a.size(); i > 0; --i) {
        // r = r * kBase + a[i - 1]
        if (!r.empty()) {
            r.insert(r.begin(), a[i - 1]);
        } else if (a[i - 1] != 0U) {
            r.push_back(a[i - 1]);
        }
        if (cmp_limbs(r, b) < 0) {
            q[i - 1] = 0U;
            continue;
        }
        uint32_t lo = 1U;
        uint32_t hi = kBase - 1U;
        uint32_t best = 0U;
        while (lo <= hi) {
            uint32_t mid = lo + (hi - lo) / 2U;
            std::vector<uint32_t> prod = b;
            mul_small_inplace(prod, mid);
            int c = cmp_limbs(prod, r);
            if (c <= 0) {
                best = mid;
                lo = mid + 1U;
            } else {
                hi = mid - 1U;
            }
        }
        q[i - 1] = best;
        if (best > 0U) {
            std::vector<uint32_t> prod = b;
            mul_small_inplace(prod, best);
            sub_limbs_inplace(r, prod);
        }
    }
    trim_limbs(q);
    trim_limbs(r);
}

// Round `limbs * 10^exp10` half-to-even to `prec` significant decimal digits.
void round_half_even(std::vector<uint32_t>& limbs, int64_t& exp10, int prec) {
    trim_limbs(limbs);
    if (limbs.empty()) {
        exp10 = 0;
        return;
    }
    std::size_t d = decimal_digits(limbs);
    if (d <= static_cast<std::size_t>(prec)) {
        return;
    }
    std::size_t drop = d - static_cast<std::size_t>(prec);
    std::vector<uint32_t> q;
    std::vector<uint32_t> r;
    divmod_pow10(limbs, drop, q, r);

    // half = 5 * 10^(drop - 1)
    std::vector<uint32_t> half = shl_dec({5U}, drop - 1U);
    int c = cmp_limbs(r, half);
    bool q_odd = !q.empty() && ((q[0] & 1U) != 0U);
    if (c > 0 || (c == 0 && q_odd)) {
        add_small_inplace(q, 1U);
        if (decimal_digits(q) > static_cast<std::size_t>(prec)) {
            std::vector<uint32_t> q2;
            std::vector<uint32_t> r2;
            divmod_pow10(q, 1U, q2, r2);
            q = std::move(q2);
            exp10 += 1;
        }
    }
    limbs = std::move(q);
    exp10 += static_cast<int64_t>(drop);
}

std::string limbs_to_dec_string(const std::vector<uint32_t>& limbs) {
    if (limbs.empty()) return "0";
    std::string out = std::to_string(limbs.back());
    for (std::size_t i = limbs.size() - 1; i > 0; --i) {
        char buf[16];
        std::snprintf(buf, sizeof(buf), "%09u", limbs[i - 1]);
        out.append(buf, 9);
    }
    return out;
}

// ---------------------------------------------------------------------------
// Expression / unit helpers
// ---------------------------------------------------------------------------

bool near_one(double factor) noexcept {
    return std::abs(factor - 1.0) < 1e-12;
}

bool is_close_rel(double a, double b, double rel_tol = 1e-12) noexcept {
    if (a == b) return true;
    if (!std::isfinite(a) || !std::isfinite(b)) return false;
    return std::abs(a - b) <= rel_tol * std::max(std::abs(a), std::abs(b));
}

std::string format_17g(double value) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.17g", value);
    return std::string(buf);
}

std::string format_g(double value) {
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%g", value);
    return std::string(buf);
}

std::string trim_copy(std::string_view s) {
    while (!s.empty() && std::isspace(static_cast<unsigned char>(s.front()))) {
        s.remove_prefix(1);
    }
    while (!s.empty() && std::isspace(static_cast<unsigned char>(s.back()))) {
        s.remove_suffix(1);
    }
    return std::string(s);
}

bool is_word_char(char c) noexcept {
    return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') ||
           (c >= '0' && c <= '9') || c == '_';
}

bool is_symbol_prev_excluded(char c) noexcept {
    return is_word_char(c) || c == '.' || c == '$';
}

bool is_followed_by_lparen(std::string_view text, std::size_t pos) noexcept {
    while (pos < text.size() && std::isspace(static_cast<unsigned char>(text[pos]))) {
        ++pos;
    }
    return pos < text.size() && text[pos] == '(';
}

std::vector<std::string> split_arguments(std::string_view inner) {
    std::vector<std::string> arguments;
    std::string current;
    int depth = 0;
    for (char ch : inner) {
        if (ch == '(') {
            ++depth;
        } else if (ch == ')') {
            --depth;
        }
        if (ch == ',' && depth == 0) {
            arguments.push_back(trim_copy(current));
            current.clear();
        } else {
            current.push_back(ch);
        }
    }
    arguments.push_back(trim_copy(current));
    return arguments;
}

std::string substitute_formal_arguments(std::string_view body,
                                        const std::vector<std::string>& formals,
                                        const std::vector<std::string>& actuals) {
    std::unordered_map<std::string, std::string> mapping;
    std::vector<std::string> ordered_names;
    for (std::size_t i = 0; i < formals.size() && i < actuals.size(); ++i) {
        std::string f = trim_copy(formals[i]);
        if (f.empty()) continue;
        if (mapping.emplace(f, trim_copy(actuals[i])).second) {
            ordered_names.push_back(f);
        }
    }
    if (mapping.empty()) {
        return std::string(body);
    }
    std::sort(ordered_names.begin(), ordered_names.end(),
              [](const std::string& a, const std::string& b) {
                  if (a.size() != b.size()) return a.size() > b.size();
                  return a < b;
              });

    std::string out;
    out.reserve(body.size() + 16);
    std::size_t i = 0;
    while (i < body.size()) {
        bool matched = false;
        // Word-delimiter check before position i
        bool prev_word = (i > 0 && is_word_char(body[i - 1]));
        if (!prev_word) {
            for (const auto& name : ordered_names) {
                if (i + name.size() <= body.size() &&
                    body.compare(i, name.size(), name) == 0) {
                    std::size_t end = i + name.size();
                    bool next_word = (end < body.size() && is_word_char(body[end]));
                    if (!next_word && !is_followed_by_lparen(body, end)) {
                        out.push_back('(');
                        out += mapping[name];
                        out.push_back(')');
                        i = end;
                        matched = true;
                        break;
                    }
                }
            }
        }
        if (!matched) {
            out.push_back(body[i]);
            ++i;
        }
    }
    return out;
}

bool contains_non_call_symbol(std::string_view text, std::string_view symbol) {
    if (symbol.empty() || text.size() < symbol.size()) return false;
    std::size_t pos = 0;
    while ((pos = text.find(symbol, pos)) != std::string_view::npos) {
        bool prev_ok = (pos == 0 || !is_symbol_prev_excluded(text[pos - 1]));
        std::size_t end = pos + symbol.size();
        bool next_ok = (end == text.size() || !is_word_char(text[end]));
        if (prev_ok && next_ok && !is_followed_by_lparen(text, end)) {
            return true;
        }
        pos += 1;
    }
    return false;
}

std::string substitute_source_coordinates(std::string_view expression,
                                        const std::unordered_map<std::string, double>& factors) {
    if (factors.empty()) return std::string(expression);
    std::vector<std::string> identifiers;
    identifiers.reserve(factors.size());
    for (const auto& [sym, _] : factors) {
        identifiers.push_back(sym);
    }
    std::sort(identifiers.begin(), identifiers.end(),
              [](const std::string& a, const std::string& b) {
                  if (a.size() != b.size()) return a.size() > b.size();
                  return a < b;
              });

    // Build quick first-char filter or lookup
    std::string out;
    out.reserve(expression.size() + 32);
    std::size_t i = 0;
    while (i < expression.size()) {
        bool matched = false;
        bool prev_excluded = (i > 0 && is_symbol_prev_excluded(expression[i - 1]));
        if (!prev_excluded) {
            for (const auto& sym : identifiers) {
                if (i + sym.size() <= expression.size() &&
                    expression.compare(i, sym.size(), sym) == 0) {
                    std::size_t end = i + sym.size();
                    bool next_word = (end < expression.size() && is_word_char(expression[end]));
                    if (!next_word && !is_followed_by_lparen(expression, end)) {
                        double factor = factors.at(sym);
                        out += "(" + sym + " / " + format_17g(factor) + ")";
                        i = end;
                        matched = true;
                        break;
                    }
                }
            }
        }
        if (!matched) {
            out.push_back(expression[i]);
            ++i;
        }
    }
    return out;
}

std::string source_coordinate_expression(
    std::string_view expression_sv,
    const std::unordered_map<std::string, double>& symbol_factors,
    double result_factor,
    const OrderedMap<std::string, SBMLFunctionDefinition>& function_definitions) {
    if (expression_sv.empty()) {
        return {};
    }
    std::string expression(expression_sv);
    if (!function_definitions.empty()) {
        expression = inline_sbml_functions(expression, function_definitions);
    }

    std::unordered_map<std::string, double> factors;
    for (const auto& [symbol, factor] : symbol_factors) {
        if (!symbol.empty() && std::isfinite(factor) && factor != 0.0 && !near_one(factor)) {
            factors.emplace(symbol, factor);
        }
    }

    if (!function_definitions.empty() && expression.find('(') != std::string::npos) {
        for (const auto& [fn_id, _] : function_definitions) {
            if (fn_id.empty()) continue;
            std::size_t cursor = 0;
            while (cursor < expression.size()) {
                std::size_t found = expression.find(fn_id, cursor);
                if (found == std::string::npos) break;
                bool prev_ok = (found == 0 || !is_word_char(expression[found - 1]));
                std::size_t after_name = found + fn_id.size();
                if (!prev_ok) {
                    cursor = found + 1;
                    continue;
                }
                std::size_t lp = after_name;
                while (lp < expression.size() &&
                       std::isspace(static_cast<unsigned char>(expression[lp]))) {
                    ++lp;
                }
                if (lp >= expression.size() || expression[lp] != '(') {
                    cursor = after_name;
                    continue;
                }
                int depth = 1;
                std::size_t end = lp + 1;
                while (depth > 0 && end < expression.size()) {
                    if (expression[end] == '(') ++depth;
                    else if (expression[end] == ')') --depth;
                    ++end;
                }
                if (depth != 0) break;
                std::vector<std::string> actuals = split_arguments(
                    std::string_view(expression).substr(lp + 1, end - lp - 2));
                std::string actual_text;
                for (std::size_t k = 0; k < actuals.size(); ++k) {
                    if (k > 0) actual_text.push_back(' ');
                    actual_text += actuals[k];
                }
                for (const auto& [sym, _f] : factors) {
                    if (contains_non_call_symbol(actual_text, sym)) {
                        throw std::runtime_error(
                            "SBML unit normalization for unresolved function call '" +
                            fn_id + "' with scaled actual arguments is not losslessly representable.");
                    }
                }
                cursor = end;
            }
        }
    }

    if (!factors.empty()) {
        expression = substitute_source_coordinates(expression, factors);
    }
    if (std::isfinite(result_factor) && !near_one(result_factor)) {
        expression = "(" + format_17g(result_factor) + ") * (" + expression + ")";
    }
    return expression;
}

bool is_sid_char(char c) noexcept {
    return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') ||
           (c >= '0' && c <= '9') || c == '_';
}

bool is_sid_start(char c) noexcept {
    return (c >= 'A' && c <= 'Z') || (c >= 'a' && c <= 'z') || c == '_';
}

double resolve_base_factor(const std::unordered_map<std::string, double>& base_factors,
                           const std::string& key) {
    auto it = base_factors.find(key);
    if (it != base_factors.end()) return it->second;
    std::string std_key = standardize_name(key);
    auto it2 = base_factors.find(std_key);
    if (it2 != base_factors.end()) return it2->second;
    return 1.0;
}

SBMLImportWarning make_unit_warning(std::string message) {
    SBMLImportWarning w;
    w.category = "units";
    w.message = std::move(message);
    w.count = 1;
    w.severity = "info";
    return w;
}

} // namespace

// ---------------------------------------------------------------------------
// Decimal60 implementation
// ---------------------------------------------------------------------------

Decimal60 Decimal60::zero() {
    return Decimal60{};
}

Decimal60 Decimal60::one() {
    Decimal60 d;
    d.limbs = {1U};
    return d;
}

Decimal60 Decimal60::pow10(int64_t exponent) {
    Decimal60 d = one();
    d.exp10 = exponent;
    return d;
}

bool Decimal60::is_zero() const noexcept {
    for (uint32_t v : limbs) {
        if (v != 0U) return false;
    }
    return true;
}

std::optional<Decimal60> Decimal60::from_double_exact(double value) {
    if (!std::isfinite(value)) return std::nullopt;
    if (value == 0.0) return zero();

    uint64_t bits = std::bit_cast<uint64_t>(value);
    bool neg = (bits >> 63) != 0ULL;
    uint32_t exp_bits = static_cast<uint32_t>((bits >> 52) & 0x7FFULL);
    uint64_t frac_bits = bits & ((1ULL << 52) - 1ULL);

    uint64_t mant = 0;
    int exp2 = 0;
    if (exp_bits == 0U) {
        mant = frac_bits;
        exp2 = -1074;
    } else {
        mant = (1ULL << 52) | frac_bits;
        exp2 = static_cast<int>(exp_bits) - 1075;
    }
    while (mant != 0ULL && (mant & 1ULL) == 0ULL) {
        mant >>= 1ULL;
        ++exp2;
    }

    Decimal60 out;
    out.negative = neg;
    if (exp2 >= 0) {
        out.limbs = mul_limbs(limbs_from_u64(mant),
                              pow_u32_limbs(2U, static_cast<uint32_t>(exp2)));
        out.exp10 = 0;
    } else {
        uint32_t neg_exp2 = static_cast<uint32_t>(-exp2);
        out.limbs = mul_limbs(limbs_from_u64(mant), pow_u32_limbs(5U, neg_exp2));
        out.exp10 = exp2;
    }
    trim_limbs(out.limbs);
    return out;
}

std::optional<Decimal60> Decimal60::from_double_repr(double value) {
    if (!std::isfinite(value)) return std::nullopt;
    if (value == 0.0) return zero();
    char buf[64];
    auto res = bng::atomizer::double_to_chars_general(buf, buf + sizeof(buf), value);
    if (res.ec != std::errc{}) return std::nullopt;
    return from_string(std::string_view(buf, static_cast<std::size_t>(res.ptr - buf)));
}

std::optional<Decimal60> Decimal60::from_string(std::string_view text) {
    while (!text.empty() && std::isspace(static_cast<unsigned char>(text.front()))) {
        text.remove_prefix(1);
    }
    while (!text.empty() && std::isspace(static_cast<unsigned char>(text.back()))) {
        text.remove_suffix(1);
    }
    if (text.empty()) return std::nullopt;

    bool neg = false;
    if (text.front() == '-') {
        neg = true;
        text.remove_prefix(1);
    } else if (text.front() == '+') {
        text.remove_prefix(1);
    }
    if (text.empty()) return std::nullopt;

    std::size_t exp_pos = text.find_first_of("eE");
    std::string_view mant_sv = (exp_pos == std::string_view::npos)
                                   ? text
                                   : text.substr(0, exp_pos);
    int64_t exp10 = 0;
    if (exp_pos != std::string_view::npos) {
        std::string_view exp_sv = text.substr(exp_pos + 1);
        if (exp_sv.empty()) return std::nullopt;
        if (exp_sv.front() == '+') exp_sv.remove_prefix(1);
        auto er = std::from_chars(exp_sv.data(), exp_sv.data() + exp_sv.size(), exp10);
        if (er.ec != std::errc{} || er.ptr != exp_sv.data() + exp_sv.size()) {
            return std::nullopt;
        }
    }

    std::string digits;
    digits.reserve(mant_sv.size());
    bool seen_dot = false;
    bool seen_digit = false;
    int64_t frac_digits = 0;
    for (char c : mant_sv) {
        if (c >= '0' && c <= '9') {
            seen_digit = true;
            if (!digits.empty() || c != '0') {
                digits.push_back(c);
            }
            if (seen_dot) {
                ++frac_digits;
            }
        } else if (c == '.' && !seen_dot) {
            seen_dot = true;
        } else {
            return std::nullopt;
        }
    }
    if (!seen_digit) return std::nullopt;
    if (digits.empty()) return zero();

    exp10 -= frac_digits;
    // Strip trailing zeros
    while (!digits.empty() && digits.back() == '0') {
        digits.pop_back();
        ++exp10;
    }

    Decimal60 out;
    out.negative = neg;
    out.exp10 = exp10;
    // Parse digits in chunks of 9 from the back
    std::size_t end = digits.size();
    while (end > 0) {
        std::size_t start = (end >= 9) ? (end - 9) : 0;
        uint32_t limb = 0;
        for (std::size_t k = start; k < end; ++k) {
            limb = limb * 10U + static_cast<uint32_t>(digits[k] - '0');
        }
        out.limbs.push_back(limb);
        end = start;
    }
    trim_limbs(out.limbs);
    return out;
}

std::string Decimal60::to_string() const {
    if (is_zero()) return "0";
    std::string digits = limbs_to_dec_string(limbs);
    std::string out;
    if (negative) out.push_back('-');
    if (exp10 == 0) {
        out += digits;
        return out;
    }
    out += digits[0];
    if (digits.size() > 1) {
        out.push_back('.');
        out.append(digits.data() + 1, digits.size() - 1);
    }
    int64_t sci_exp = exp10 + static_cast<int64_t>(digits.size()) - 1;
    out.push_back('e');
    if (sci_exp >= 0) out.push_back('+');
    out += std::to_string(sci_exp);
    return out;
}

double Decimal60::to_double() const {
    if (is_zero()) return negative ? -0.0 : 0.0;
    std::string s = to_string();
    char* end = nullptr;
    errno = 0;
    double out = std::strtod(s.c_str(), &end);
    if (end == s.c_str()) {
        return 0.0;
    }
    return out; // 0.0 on underflow or +/-HUGE_VAL on overflow
}

Decimal60 Decimal60::operator*(const Decimal60& rhs) const {
    if (is_zero() || rhs.is_zero()) return zero();
    Decimal60 out;
    out.negative = (negative != rhs.negative);
    out.limbs = mul_limbs(limbs, rhs.limbs);
    out.exp10 = exp10 + rhs.exp10;
    round_half_even(out.limbs, out.exp10, SCALING_PRECISION);
    return out;
}

Decimal60 Decimal60::operator/(const Decimal60& rhs) const {
    if (rhs.is_zero()) {
        throw std::runtime_error("Decimal60 division by zero");
    }
    if (is_zero()) return zero();

    std::size_t da = decimal_digits(limbs);
    std::size_t db = decimal_digits(rhs.limbs);
    std::size_t shift = static_cast<std::size_t>(SCALING_PRECISION) + 2U + db;
    if (shift > da) {
        shift -= da;
    } else {
        shift = 2U;
    }

    std::vector<uint32_t> scaled_a = shl_dec(limbs, shift);
    std::vector<uint32_t> q;
    std::vector<uint32_t> r;
    divmod_limbs(scaled_a, rhs.limbs, q, r);

    int64_t new_exp10 = exp10 - rhs.exp10 - static_cast<int64_t>(shift);
    std::size_t dq = decimal_digits(q);
    if (dq > static_cast<std::size_t>(SCALING_PRECISION)) {
        std::size_t drop = dq - static_cast<std::size_t>(SCALING_PRECISION);
        std::vector<uint32_t> q_hi;
        std::vector<uint32_t> q_lo;
        divmod_pow10(q, drop, q_hi, q_lo);

        std::vector<uint32_t> half = shl_dec({5U}, drop - 1U);
        int c = cmp_limbs(q_lo, half);
        bool q_odd = !q_hi.empty() && ((q_hi[0] & 1U) != 0U);
        if (c > 0 || (c == 0 && (!r.empty() || q_odd))) {
            add_small_inplace(q_hi, 1U);
            if (decimal_digits(q_hi) > static_cast<std::size_t>(SCALING_PRECISION)) {
                std::vector<uint32_t> q2;
                std::vector<uint32_t> r2;
                divmod_pow10(q_hi, 1U, q2, r2);
                q_hi = std::move(q2);
                new_exp10 += 1;
            }
        }
        q = std::move(q_hi);
        new_exp10 += static_cast<int64_t>(drop);
    }

    Decimal60 out;
    out.negative = (negative != rhs.negative);
    out.limbs = std::move(q);
    out.exp10 = new_exp10;
    trim_limbs(out.limbs);
    return out;
}

Decimal60 Decimal60::pow_int(int64_t exponent) const {
    if (exponent == 0) return one();
    Decimal60 res = one();
    Decimal60 base = *this;
    uint64_t e = (exponent < 0)
        ? static_cast<uint64_t>(-(exponent + 1)) + 1ULL
        : static_cast<uint64_t>(exponent);
    while (e > 0ULL) {
        if (e & 1ULL) res = res * base;
        e >>= 1ULL;
        if (e > 0ULL) base = base * base;
    }
    return (exponent < 0) ? (one() / res) : res;
}

// ---------------------------------------------------------------------------
// Public unit API
// ---------------------------------------------------------------------------

const OrderedMap<std::string, std::vector<SBMLUnit>>& default_unit_definitions() {
    static const OrderedMap<std::string, std::vector<SBMLUnit>> kDefaults = {
        {"substance", {{"mole", 0, 1.0, 1.0}}},
        {"volume", {{"litre", 0, 1.0, 1.0}}},
        {"area", {{"metre", 0, 2.0, 1.0}}},
        {"length", {{"metre", 0, 1.0, 1.0}}},
        {"time", {{"second", 0, 1.0, 1.0}}},
        {"mole", {{"mole", 0, 1.0, 1.0}}},
        {"item", {{"item", 0, 1.0, 1.0}}},
        {"litre", {{"litre", 0, 1.0, 1.0}}},
        {"second", {{"second", 0, 1.0, 1.0}}},
        {"metre", {{"metre", 0, 1.0, 1.0}}},
        {"kilogram", {{"kilogram", 0, 1.0, 1.0}}},
        {"dimensionless", {{"dimensionless", 0, 1.0, 1.0}}},
    };
    return kDefaults;
}

double unit_conversion_factor(const std::vector<SBMLUnit>& terms) {
    double direct = 1.0;
    bool direct_ok = true;
    double log10_sum = 0.0;
    bool zero_factor = false;
    const double min_normal = std::numeric_limits<double>::min();

    for (const auto& term : terms) {
        double scale = static_cast<double>(term.scale);
        double exponent = std::isfinite(term.exponent) ? term.exponent : 1.0;
        double multiplier = std::isfinite(term.multiplier) ? term.multiplier : 1.0;

        if (multiplier < 0.0) {
            return 1.0;
        }
        if (exponent == 0.0) {
            continue;
        }
        if (multiplier == 0.0) {
            if (exponent < 0.0) {
                return 1.0;
            }
            zero_factor = true;
            continue;
        }
        log10_sum += exponent * (std::log10(multiplier) + scale);
        if (!std::isfinite(log10_sum)) {
            return 1.0;
        }
        if (direct_ok) {
            double term_factor = std::pow(multiplier * std::pow(10.0, scale), exponent);
            direct *= term_factor;
            if (!std::isfinite(term_factor) || term_factor < min_normal ||
                !std::isfinite(direct) || direct < min_normal) {
                direct_ok = false;
            }
        }
    }
    if (zero_factor) {
        return 0.0;
    }
    if (direct_ok) {
        return direct;
    }
    double factor = std::pow(10.0, log10_sum);
    return std::isfinite(factor) ? factor : 1.0;
}

std::optional<Decimal60> decimal_conversion_factor(const std::vector<SBMLUnit>& terms) {
    Decimal60 factor = Decimal60::one();
    for (const auto& term : terms) {
        if (!std::isfinite(term.exponent) || std::floor(term.exponent) != term.exponent) {
            return std::nullopt;
        }
        int64_t scale = static_cast<int64_t>(term.scale);
        int64_t exponent = static_cast<int64_t>(term.exponent);
        double multiplier = std::isfinite(term.multiplier) ? term.multiplier : 1.0;
        if (multiplier < 0.0) {
            return std::nullopt;
        }
        if (exponent == 0) {
            continue;
        }
        if (multiplier == 0.0) {
            return std::nullopt;
        }
        auto mult_dec = Decimal60::from_double_repr(multiplier);
        if (!mult_dec.has_value()) {
            return std::nullopt;
        }
        Decimal60 base = *mult_dec * Decimal60::pow10(scale);
        Decimal60 term_dec = base.pow_int(exponent);
        factor = factor * term_dec;
    }
    if (factor.is_zero()) {
        return std::nullopt;
    }
    return factor;
}

double resolve_unit_factor(std::string_view unit_id, const SBMLModel& model) {
    if (unit_id.empty()) {
        return 1.0;
    }
    auto it = model.unit_definitions.find(std::string(unit_id));
    if (it == model.unit_definitions.end()) {
        return 1.0;
    }
    double factor = unit_conversion_factor(it->second);
    return (std::isfinite(factor) && factor != 0.0) ? factor : 1.0;
}

std::optional<Decimal60> resolve_decimal_unit_factor(std::string_view unit_id,
                                                     const SBMLModel& model) {
    if (unit_id.empty()) {
        return std::nullopt;
    }
    auto it = model.unit_definitions.find(std::string(unit_id));
    if (it == model.unit_definitions.end()) {
        return std::nullopt;
    }
    return decimal_conversion_factor(it->second);
}

double scaled_value(double value,
                    const std::optional<Decimal60>& factor,
                    double fallback) {
    if (!factor.has_value()) {
        return value * fallback;
    }
    auto val_dec = Decimal60::from_double_exact(value);
    if (!val_dec.has_value()) {
        return value * fallback;
    }
    double out = (*val_dec * *factor).to_double();
    if (!std::isfinite(out)) {
        return value * fallback;
    }
    return out;
}

std::string inline_sbml_functions(
    std::string_view expression,
    const OrderedMap<std::string, SBMLFunctionDefinition>& function_definitions) {
    std::string result(expression);
    if (function_definitions.empty() || result.find('(') == std::string::npos) {
        return result;
    }

    constexpr int kMaxPasses = 20;
    for (int pass = 0; pass < kMaxPasses; ++pass) {
        std::string next_result;
        next_result.reserve(result.size());
        std::size_t cursor = 0;
        std::size_t search_pos = 0;
        bool changed = false;

        while (search_pos < result.size()) {
            // Find next `<ident>\s*(`
            std::size_t lparen = result.find('(', search_pos);
            if (lparen == std::string::npos) {
                break;
            }
            // Walk backward past whitespace to find identifier end
            std::size_t id_end = lparen;
            while (id_end > search_pos &&
                   std::isspace(static_cast<unsigned char>(result[id_end - 1]))) {
                --id_end;
            }
            std::size_t id_start = id_end;
            while (id_start > 0 && is_word_char(result[id_start - 1])) {
                --id_start;
            }
            if (id_start == id_end || id_start < search_pos) {
                search_pos = lparen + 1;
                continue;
            }
            std::string call_name = result.substr(id_start, id_end - id_start);
            auto def_it = function_definitions.find(call_name);
            if (def_it == function_definitions.end()) {
                search_pos = lparen + 1;
                continue;
            }
            // Match closing parenthesis
            int depth = 1;
            std::size_t close = lparen + 1;
            while (close < result.size() && depth > 0) {
                if (result[close] == '(') ++depth;
                else if (result[close] == ')') --depth;
                ++close;
            }
            if (depth != 0) {
                break;
            }
            std::string_view inner =
                std::string_view(result).substr(lparen + 1, close - lparen - 2);
            std::vector<std::string> args = split_arguments(inner);
            const auto& def = def_it->second;
            std::string expanded = def.arguments.empty()
                                       ? def.math
                                       : substitute_formal_arguments(def.math, def.arguments, args);
            std::string replacement = "(" + expanded + ")";
            std::string_view original =
                std::string_view(result).substr(id_start, close - id_start);
            if (replacement == original) {
                search_pos = close;
                continue;
            }
            next_result.append(result, cursor, id_start - cursor);
            next_result += replacement;
            cursor = close;
            search_pos = close;
            changed = true;
        }
        if (!changed) {
            break;
        }
        next_result.append(result, cursor, result.size() - cursor);
        result = std::move(next_result);
    }
    return result;
}

std::vector<SBMLImportWarning> apply_unit_scaling(SBMLModel& model) {
    std::vector<SBMLImportWarning> warnings;
    const std::string& substance_default = model.substance_units;
    const std::string& volume_default = model.volume_units;
    const std::string& area_default = model.area_units;
    const std::string& length_default = model.length_units;

    if (substance_default.empty() && volume_default.empty()) {
        bool has_finite_quantity = false;
        for (const auto& [_, p] : model.parameters) {
            if (std::isfinite(p.value)) {
                has_finite_quantity = true;
                break;
            }
        }
        if (!has_finite_quantity) {
            for (const auto& [_, sp] : model.species) {
                if (std::isfinite(sp.initial_amount) ||
                    std::isfinite(sp.initial_concentration)) {
                    has_finite_quantity = true;
                    break;
                }
            }
        }
        if (!has_finite_quantity) {
            for (const auto& [_, comp] : model.compartments) {
                if (std::isfinite(comp.size)) {
                    has_finite_quantity = true;
                    break;
                }
            }
        }
        if (!has_finite_quantity && !model.unit_definitions.empty()) {
            return warnings;
        }
        warnings.push_back(make_unit_warning(
            "Model omits substanceUnits and volumeUnits; preserved source "
            "numeric scale and skipped unit normalization."));
        return warnings;
    }

    std::unordered_map<std::string, double> coordinate_factors;
    std::unordered_map<std::string, std::unordered_map<std::string, double>>
        local_coordinate_factors;

    auto scale_parameter = [&](SBMLParameter& parameter,
                               const std::string& scope,
                               std::unordered_map<std::string, double>& coord_map) -> double {
        double factor = resolve_unit_factor(parameter.units, model);
        if (!parameter.id.empty()) {
            coord_map[parameter.id] = factor;
        }
        auto exact_factor = resolve_decimal_unit_factor(parameter.units, model);
        if (!near_one(factor) && std::isfinite(parameter.value)) {
            parameter.value = scaled_value(parameter.value, exact_factor, factor);
            warnings.push_back(make_unit_warning(
                "Scaled " + scope + " parameter \"" + parameter.id + "\" by " +
                format_g(factor) + " (unit \"" + parameter.units +
                "\") to SI base units."));
        }
        return factor;
    };

    for (auto& [_, parameter] : model.parameters) {
        scale_parameter(parameter, "global", coordinate_factors);
    }
    for (auto& [rxn_id, reaction] : model.reactions) {
        if (!reaction.kinetic_law.has_value()) continue;
        std::unordered_map<std::string, double> local_factors;
        std::string scope = "local (" + (reaction.id.empty() ? std::string("reaction") : reaction.id) + ")";
        for (auto& local_param : reaction.kinetic_law->local_parameters) {
            double factor = scale_parameter(local_param, scope, local_factors);
            if (!local_param.id.empty()) {
                local_factors[local_param.id] = factor;
            }
        }
        if (!local_factors.empty()) {
            local_coordinate_factors[rxn_id] = std::move(local_factors);
        }
    }

    std::unordered_map<std::string, double> compartment_factors;
    std::unordered_map<std::string, std::optional<Decimal60>> compartment_exact_factors;
    for (auto& [comp_id, comp] : model.compartments) {
        double dims = comp.spatial_dimensions;
        std::string default_units;
        if (dims == 2.0) default_units = area_default;
        else if (dims == 1.0) default_units = length_default;
        else if (dims == 3.0) default_units = volume_default;

        const std::string& units = !comp.units.empty() ? comp.units : default_units;
        double factor = resolve_unit_factor(units, model);
        compartment_factors[comp_id] = factor;
        coordinate_factors[comp_id] = factor;
        auto exact_factor = resolve_decimal_unit_factor(units, model);
        compartment_exact_factors[comp_id] = exact_factor;
        if (!near_one(factor) && std::isfinite(comp.size)) {
            comp.size = scaled_value(comp.size, exact_factor, factor);
            warnings.push_back(make_unit_warning(
                "Scaled compartment \"" + comp_id + "\" size by " +
                format_g(factor) + " (unit \"" + units + "\")."));
        }
    }

    std::unordered_map<std::string, double> species_amount_factors;
    for (auto& [species_id, species] : model.species) {
        const std::string& substance_units =
            !species.substance_units.empty() ? species.substance_units : substance_default;
        double substance_factor = resolve_unit_factor(substance_units, model);
        auto substance_exact_factor = resolve_decimal_unit_factor(substance_units, model);

        auto comp_it = model.compartments.find(species.compartment);
        double dims = (comp_it != model.compartments.end()) ? comp_it->second.spatial_dimensions : 3.0;
        double volume_factor = 1.0;
        if (dims != 0.0) {
            auto vf_it = compartment_factors.find(species.compartment);
            if (vf_it != compartment_factors.end()) {
                volume_factor = vf_it->second;
            }
        }
        double safe_volume_factor = (volume_factor != 0.0) ? volume_factor : 1.0;
        species_amount_factors[species_id] = substance_factor;
        coordinate_factors[species_id] =
            (dims == 0.0 || species.has_only_substance_units)
                ? substance_factor
                : (substance_factor / safe_volume_factor);

        std::optional<Decimal60> volume_exact_factor;
        if (auto vef_it = compartment_exact_factors.find(species.compartment);
            vef_it != compartment_exact_factors.end()) {
            volume_exact_factor = vef_it->second;
        }

        double amount = species.initial_amount;
        bool amount_set = species.initial_amount_set.value_or(false) || (amount != 0.0);
        if (amount_set && !near_one(substance_factor) && std::isfinite(amount)) {
            species.initial_amount = scaled_value(amount, substance_exact_factor, substance_factor);
            warnings.push_back(make_unit_warning(
                "Scaled species \"" + species_id + "\" initialAmount by " +
                format_g(substance_factor) + "."));
        }

        double conc_factor = substance_factor / safe_volume_factor;
        std::optional<Decimal60> conc_exact_factor;
        if (substance_exact_factor.has_value() && volume_exact_factor.has_value() &&
            !volume_exact_factor->is_zero()) {
            conc_exact_factor = (*substance_exact_factor) / (*volume_exact_factor);
        }
        double conc = species.initial_concentration;
        bool conc_set = species.initial_concentration_set.value_or(false) || (conc != 0.0);
        if (conc_set && !near_one(conc_factor) && std::isfinite(conc)) {
            species.initial_concentration = scaled_value(conc, conc_exact_factor, conc_factor);
            warnings.push_back(make_unit_warning(
                "Scaled species \"" + species_id + "\" initialConcentration by " +
                format_g(conc_factor) + "."));
        }
    }

    auto get_coord_factor = [&](const std::string& symbol) -> double {
        if (symbol.empty()) return 1.0;
        auto it = coordinate_factors.find(symbol);
        if (it != coordinate_factors.end()) return it->second;
        std::string std_sym = standardize_name(symbol);
        auto it2 = coordinate_factors.find(std_sym);
        if (it2 != coordinate_factors.end()) return it2->second;
        return 1.0;
    };

    std::unordered_set<std::string> dynamic_sref_ids;
    for (const auto& ia : model.initial_assignments) {
        if (!ia.symbol.empty()) dynamic_sref_ids.insert(ia.symbol);
    }
    for (const auto& rule : model.rules) {
        if (rule.variable.has_value() && !rule.variable->empty()) {
            dynamic_sref_ids.insert(*rule.variable);
        }
    }
    for (const auto& ev : model.events) {
        for (const auto& asgn : ev.assignments) {
            if (!asgn.variable.empty()) dynamic_sref_ids.insert(asgn.variable);
        }
    }

    auto is_dynamic_stoich = [&](const SBMLSpeciesReference& ref) -> bool {
        if (ref.variable_stoichiometry) return true;
        if (!ref.stoichiometry_math.empty()) return true;
        if (!ref.constant) return true;
        if (ref.id.has_value() && !ref.id->empty() &&
            dynamic_sref_ids.count(*ref.id) > 0) {
            return true;
        }
        return false;
    };

    std::unordered_map<std::string, double> reaction_rate_factors;
    for (const auto& [rxn_id, reaction] : model.reactions) {
        OrderedMap<std::string, double> participants;
        OrderedMap<std::string, double> net_stoichiometry;
        std::unordered_set<std::string> dynamic_stoich_species;

        for (const auto& ref : reaction.reactants) {
            if (is_ghost_empty_set(ref.species, &model)) continue;
            net_stoichiometry[ref.species] -= ref.stoichiometry;
            if (is_dynamic_stoich(ref)) dynamic_stoich_species.insert(ref.species);
        }
        for (const auto& ref : reaction.products) {
            if (is_ghost_empty_set(ref.species, &model)) continue;
            net_stoichiometry[ref.species] += ref.stoichiometry;
            if (is_dynamic_stoich(ref)) dynamic_stoich_species.insert(ref.species);
        }

        for (const auto& [sp_id, coeff] : net_stoichiometry) {
            if (coeff == 0.0 && dynamic_stoich_species.count(sp_id) == 0) {
                continue;
            }
            auto sp_it = model.species.find(sp_id);
            if (sp_it == model.species.end() ||
                sp_it->second.boundary_condition || sp_it->second.constant) {
                continue;
            }
            std::string cf_id;
            if (sp_it->second.conversion_factor.has_value() &&
                !sp_it->second.conversion_factor->empty()) {
                cf_id = *sp_it->second.conversion_factor;
            } else if (model.conversion_factor.has_value() &&
                       !model.conversion_factor->empty()) {
                cf_id = *model.conversion_factor;
            }
            double cf_scale = get_coord_factor(cf_id);
            double sp_amt_factor = 1.0;
            if (auto af_it = species_amount_factors.find(sp_id);
                af_it != species_amount_factors.end()) {
                sp_amt_factor = af_it->second;
            }
            participants[sp_id] = sp_amt_factor / cf_scale;
        }

        double rate_factor = 1.0;
        if (!participants.empty()) {
            rate_factor = participants.entries().front().second;
            for (std::size_t i = 1; i < participants.size(); ++i) {
                if (!is_close_rel(participants.entries()[i].second, rate_factor, 1e-12)) {
                    throw std::runtime_error(
                        "Reaction \"" + rxn_id + "\" normalized flux scaling is not "
                        "losslessly representable because its species require different "
                        "normalized flux scales.");
                }
            }
        }
        reaction_rate_factors[rxn_id] = rate_factor;
        coordinate_factors[rxn_id] = rate_factor;
    }

    auto sref_species_factor = [&](const std::string& ref_species_id,
                                   const std::string& ref_comp_id) -> double {
        double sf = 1.0;
        if (auto it = species_amount_factors.find(ref_species_id);
            it != species_amount_factors.end()) {
            sf = it->second;
        }
        auto sp_it = model.species.find(ref_species_id);
        if (sp_it == model.species.end() || sp_it->second.has_only_substance_units) {
            return sf;
        }
        auto comp_it = model.compartments.find(ref_comp_id);
        double dim = (comp_it != model.compartments.end()) ? comp_it->second.spatial_dimensions : 3.0;
        if (dim == 0.0) return sf;
        double vf = 1.0;
        if (auto vf_it = compartment_factors.find(ref_comp_id);
            vf_it != compartment_factors.end()) {
            vf = vf_it->second;
        }
        return sf / (vf != 0.0 ? vf : 1.0);
    };

    auto multi_token_factors = [&](std::string_view expression,
                                   const std::unordered_map<std::string, double>& base_factors,
                                   const std::string& rxn_id) -> std::unordered_map<std::string, double> {
        std::unordered_map<std::string, double> extra;
        if (expression.find("__SBML_MULTI_") == std::string_view::npos) {
            return extra;
        }
        auto parse_sid = [&](std::size_t pos, std::string& out_sid) -> std::size_t {
            if (pos >= expression.size() || !is_sid_start(expression[pos])) return std::string::npos;
            std::size_t end = pos + 1;
            while (end < expression.size() && is_sid_char(expression[end]) &&
                   expression.compare(end, 2, "__") != 0) {
                ++end;
            }
            out_sid.assign(expression.substr(pos, end - pos));
            return end;
        };

        constexpr std::string_view kSum = "__SBML_MULTI_SUM__";
        constexpr std::string_view kSumRef = "__SBML_MULTI_SUMREF__";
        constexpr std::string_view kNumeric = "__SBML_MULTI_NUMERIC__";
        constexpr std::string_view kNumRef = "__SBML_MULTI_NUMREF__";
        constexpr std::string_view kSref = "__SBML_MULTI_SREF__";

        std::size_t pos = 0;
        while ((pos = expression.find("__SBML_MULTI_", pos)) != std::string_view::npos) {
            if (expression.compare(pos, kSum.size(), kSum) == 0) {
                std::string sp_id;
                std::size_t end = parse_sid(pos + kSum.size(), sp_id);
                if (end != std::string::npos && expression.compare(end, 2, "__") == 0) {
                    std::string tok(expression.substr(pos, end + 2 - pos));
                    auto it = base_factors.find(sp_id);
                    extra[tok] = (it != base_factors.end()) ? it->second : 1.0;
                    pos = end + 2;
                    continue;
                }
            } else if (expression.compare(pos, kSumRef.size(), kSumRef) == 0) {
                std::string sref_id;
                std::size_t mid = parse_sid(pos + kSumRef.size(), sref_id);
                if (mid != std::string::npos && expression.compare(mid, 2, "__") == 0) {
                    std::string sp_id;
                    std::size_t end = parse_sid(mid + 2, sp_id);
                    if (end != std::string::npos && expression.compare(end, 2, "__") == 0) {
                        std::string tok(expression.substr(pos, end + 2 - pos));
                        auto obs_it = model.multi_species_ref_observables.find({rxn_id, sref_id});
                        if (obs_it != model.multi_species_ref_observables.end()) {
                            extra[tok] = sref_species_factor(obs_it->second.first, obs_it->second.second);
                        } else {
                            auto bf_it = base_factors.find(sp_id);
                            extra[tok] = (bf_it != base_factors.end()) ? bf_it->second : 1.0;
                        }
                        pos = end + 2;
                        continue;
                    }
                }
            } else if (expression.compare(pos, kNumeric.size(), kNumeric) == 0) {
                std::string val_id;
                std::size_t end = parse_sid(pos + kNumeric.size(), val_id);
                if (end != std::string::npos && expression.compare(end, 2, "__") == 0) {
                    std::string tok(expression.substr(pos, end + 2 - pos));
                    auto mv_it = model.multi_numeric_values.find(val_id);
                    if (mv_it != model.multi_numeric_values.end() && !mv_it->second.empty()) {
                        extra[tok] = resolve_base_factor(base_factors, mv_it->second);
                    }
                    pos = end + 2;
                    continue;
                }
            } else if (expression.compare(pos, kNumRef.size(), kNumRef) == 0) {
                std::string sref_id;
                std::size_t mid = parse_sid(pos + kNumRef.size(), sref_id);
                if (mid != std::string::npos && expression.compare(mid, 2, "__") == 0) {
                    std::string val_id;
                    std::size_t end = parse_sid(mid + 2, val_id);
                    if (end != std::string::npos && expression.compare(end, 2, "__") == 0) {
                        std::string tok(expression.substr(pos, end + 2 - pos));
                        auto mv_it = model.multi_numeric_values.find(val_id);
                        if (mv_it != model.multi_numeric_values.end() && !mv_it->second.empty()) {
                            extra[tok] = resolve_base_factor(base_factors, mv_it->second);
                        }
                        pos = end + 2;
                        continue;
                    }
                }
            } else if (expression.compare(pos, kSref.size(), kSref) == 0) {
                std::string sref_id;
                std::size_t mid = parse_sid(pos + kSref.size(), sref_id);
                if (mid != std::string::npos && expression.compare(mid, 2, "__") == 0) {
                    std::string content;
                    std::size_t end = parse_sid(mid + 2, content);
                    if (end != std::string::npos && expression.compare(end, 2, "__") == 0) {
                        std::string tok(expression.substr(pos, end + 2 - pos));
                        bool is_fc_spec =
                            model.multi_feature_count_specs_json.contains({rxn_id, sref_id + "::" + content}) ||
                            model.multi_feature_count_specs_json.contains({rxn_id + "::" + sref_id, content});
                        if (!is_fc_spec) {
                            auto obs_it = model.multi_species_ref_observables.find({rxn_id, sref_id});
                            if (obs_it != model.multi_species_ref_observables.end()) {
                                extra[tok] = sref_species_factor(obs_it->second.first, obs_it->second.second);
                            } else if (auto bf_it = base_factors.find(content); bf_it != base_factors.end()) {
                                extra[tok] = bf_it->second;
                            }
                        }
                        pos = end + 2;
                        continue;
                    }
                }
            }
            pos += 13;
        }
        return extra;
    };

    for (auto& [rxn_id, reaction] : model.reactions) {
        if (!reaction.kinetic_law.has_value()) continue;
        double rate_factor = reaction_rate_factors[rxn_id];
        auto factors = coordinate_factors;
        if (auto lf_it = local_coordinate_factors.find(rxn_id);
            lf_it != local_coordinate_factors.end()) {
            for (const auto& [lk, lv] : lf_it->second) {
                factors[lk] = lv;
            }
        }
        const std::string& expr = reaction.kinetic_law->math;
        for (const auto& [mk, mv] : multi_token_factors(expr, factors, rxn_id)) {
            factors[mk] = mv;
        }
        reaction.kinetic_law->math = source_coordinate_expression(
            expr, factors, rate_factor, model.function_definitions);
    }

    auto rewrite_expr = [&](std::string& expr, double result_factor) {
        if (expr.empty()) return;
        auto extra = multi_token_factors(expr, coordinate_factors, "");
        if (extra.empty()) {
            expr = source_coordinate_expression(
                expr, coordinate_factors, result_factor, model.function_definitions);
        } else {
            auto merged = coordinate_factors;
            for (const auto& [mk, mv] : extra) merged[mk] = mv;
            expr = source_coordinate_expression(
                expr, merged, result_factor, model.function_definitions);
        }
    };

    for (auto& rule : model.rules) {
        double result_factor =
            rule.variable.has_value() ? get_coord_factor(*rule.variable) : 1.0;
        rewrite_expr(rule.math, rule.type != "algebraic" ? result_factor : 1.0);
    }
    for (auto& ia : model.initial_assignments) {
        double result_factor = get_coord_factor(ia.symbol);
        rewrite_expr(ia.math, result_factor);
    }
    for (auto& ev : model.events) {
        rewrite_expr(ev.trigger, 1.0);
        if (ev.delay.has_value()) {
            rewrite_expr(*ev.delay, 1.0);
        }
        if (ev.priority.has_value()) {
            rewrite_expr(*ev.priority, 1.0);
        }
        for (auto& asgn : ev.assignments) {
            rewrite_expr(asgn.math, get_coord_factor(asgn.variable));
        }
    }

    if (!warnings.empty()) {
        std::size_t count = warnings.size();
        warnings.push_back(make_unit_warning(
            "Applied SBML unit conversion to " + std::to_string(count) +
            " quantity/ies. Check these factors if a model declares inconsistent units."));
    }
    return warnings;
}

} // namespace bng::atomizer
