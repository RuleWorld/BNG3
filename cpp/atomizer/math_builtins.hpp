#pragma once

#include <functional>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace bng::atomizer {

inline constexpr double TRUNCATED_E = 2.71828182845905;
inline constexpr double TRUNCATED_LN10 = 2.302585092994046;

struct MathBuiltin {
    std::string name;
    std::vector<std::string> mathml_names;
    std::function<std::string(const std::vector<std::string>&)> formula;
    std::function<std::string(const std::vector<std::string>&)> lower; // empty if native BNGL
    std::function<std::optional<double>(const std::vector<double>&)> evaluate; // empty if non-numeric

    std::vector<std::string> lowering_names() const;
};

// Exact round-trip shortest double formatting matching Python's `format_number()`.
std::string format_number(double value);
std::string format_number_int(long long value);

// Evaluate MathML `root(degree, radicand)` on the real domain (SBML L3V2 Core §3.4.10).
double evaluate_real_root(double degree, double radicand);

// Shared table of all 40 MathML builtins in canonical writer-lowering order.
const std::vector<MathBuiltin>& math_builtins();

const MathBuiltin* find_builtin_by_name(std::string_view name);
const MathBuiltin* find_builtin_by_mathml(std::string_view mathml_name);

std::string math_builtin_formula(std::string_view mathml_name,
                                 const std::vector<std::string>& arguments);
std::string lower_math_builtin(std::string_view name,
                               const std::vector<std::string>& arguments);
std::optional<double> evaluate_math_builtin(std::string_view name,
                                            const std::vector<double>& values);

bool is_intrinsic_function(std::string_view name);

// Port of helpers.py::convertMathFunction
std::string convert_math_function(std::string_view math_string);

} // namespace bng::atomizer
