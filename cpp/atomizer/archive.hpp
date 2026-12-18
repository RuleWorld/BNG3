#pragma once

#include <cstddef>
#include <cstdint>
#include <map>
#include <optional>
#include <span>
#include <string>
#include <string_view>
#include <vector>

#include "atomizer/ir.hpp"

namespace bng::atomizer {

inline constexpr std::size_t MAX_ARCHIVE_MEMBERS = 4096;
inline constexpr std::size_t MAX_MEMBER_BYTES = 64ULL * 1024ULL * 1024ULL;
inline constexpr std::size_t MAX_TOTAL_UNCOMPRESSED_BYTES = 256ULL * 1024ULL * 1024ULL;
inline constexpr double MAX_COMPRESSION_RATIO = 200.0;

struct ArchiveExtractionResult {
    std::string sbml;
    std::string member;
    std::vector<std::string> candidates;
    std::optional<std::string> manifest_member;
    std::vector<std::map<std::string, std::string>> manifest_entries;
    std::vector<std::string> warnings;

    ArchiveMetadata metadata() const;
    std::string to_json() const;
};

// IEEE 802.3 CRC-32 (polynomial 0xEDB88320).
uint32_t crc32(const uint8_t* data, std::size_t size) noexcept;

// Validate and normalize a ZIP member path, rejecting absolute paths and '..' traversal.
std::string validate_zip_member_path(std::string_view name,
                                     std::string_view archive_label = "COMBINE/OMEX");

// Extract one SBML document from a ZIP/COMBINE/OMEX archive in memory.
ArchiveExtractionResult extract_sbml_from_archive(
    std::span<const uint8_t> bytes,
    const std::optional<std::string>& member = std::nullopt,
    std::string_view archive_label = "COMBINE/OMEX");

ArchiveExtractionResult extract_sbml_from_combine_archive(
    std::span<const uint8_t> bytes,
    const std::optional<std::string>& member = std::nullopt);

ArchiveExtractionResult extract_sbml_from_omex(
    std::span<const uint8_t> bytes,
    const std::optional<std::string>& member = std::nullopt);

} // namespace bng::atomizer
