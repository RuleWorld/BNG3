#pragma once

#include <optional>
#include <string>
#include <string_view>
#include <vector>

#include "atomizer/ir.hpp"

namespace bng::atomizer {

struct CompFlattenResult {
    std::string sbml_xml;
    std::optional<std::string> error;
    bool had_comp_constructs = false;
    std::vector<SBMLImportWarning> checksum_warnings;
};

// Pure-C++20 RFC 1321 MD5 digest (lowercase 32-char hex string).
std::string md5_hex(std::string_view data);

// Extract declared SBML L3 package URIs in order of appearance.
OrderedMap<std::string, std::string> declared_package_uris(std::string_view sbml_xml);

// Return true if the SBML document declares `comp` and contains any `comp` elements.
bool has_comp_constructs(std::string_view sbml_xml);

// Inspect external comp model definitions for `comp:md5` mismatches before flattening.
std::vector<SBMLImportWarning> collect_comp_checksum_warnings(
    std::string_view sbml_xml,
    const std::optional<std::string>& source_path);

// Flatten SBML Level 3 `comp` v1 hierarchical composition into Core SBML XML.
// Under BNG3_HOSTED_PROFILE, externalModelDefinitions fail closed without filesystem access.
CompFlattenResult flatten_comp_package(
    std::string_view sbml_xml,
    const std::optional<std::string>& source_path = std::nullopt);

} // namespace bng::atomizer
