#pragma once

#include <string>
#include <string_view>

#include "atomizer/ir.hpp"

namespace bng::atomizer {

// Rewrite `not(cmp(a, b))` into the complementary comparison `cmp'(a, b)`.
std::string complement_negated_comparison(std::string_view trigger);

class SBMLParser {
public:
    static SBMLModel parse(std::string_view sbml_xml, const ParseOptions& options = {});
};

} // namespace bng::atomizer
