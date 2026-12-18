#pragma once

#include <filesystem>
#include <string>

#include "io/NetReader.hpp"

namespace bng::io {

/**
 * Thin facade over `bng::atomizer` (`cpp/atomizer/`) converting SBML XML into
 * `NetReader::ParseResult` for `ActionDispatch`, Python `io.read_sbml`, and
 * BNGL emission.
 */
class SbmlReader {
public:
    static NetReader::ParseResult parse(
        const std::filesystem::path& filepath, bool atomize = false);
    static NetReader::ParseResult parseString(
        const std::string& xml,
        bool atomize = false,
        bool rejectUnsupportedFeatures = true);
    static std::string toBnglString(const NetReader::ParseResult& parsed);
};

}  // namespace bng::io
