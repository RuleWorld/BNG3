#pragma once

#include <string>
#include <vector>

#include "ast/Model.hpp"
#include "io/SedmlWriter.hpp"

namespace bng::io {

struct OmexMetadata {
    std::string title;
    std::string description;
    std::vector<std::string> creators;
    std::string created;
    std::string modified;
};

struct OmexManifestEntry {
    std::string location;
    std::string format;
    bool master = false;
};

struct OmexArchiveEntry {
    std::string location;
    std::string format;
    std::string content;
    bool master = false;
};

struct OmexArchiveBundle {
    std::string manifestXml;
    std::string metadataRdf;
    std::string sedmlXml;
    std::vector<OmexArchiveEntry> entries;
};

struct OmexOptions {
    std::string modelName;
    std::string bnglCode;
    std::string sbmlXml;
    std::string sedmlXml;
    bool includeMetadata = true;
    OmexMetadata metadata;
    SedmlOptions simulationOptions;
};

/**
 * OmexManifestWriter - Generates COMBINE/OMEX archive index XML, metadata.rdf,
 * and archive descriptor entries for BNGL/SBML + SED-ML archives.
 */
class OmexManifestWriter {
public:
    static std::string generateManifest(const std::vector<OmexManifestEntry>& entries);
    static std::string generateMetadataRdf(const OmexMetadata& metadata);
    static OmexArchiveBundle buildArchiveBundle(const ast::Model& model, const OmexOptions& options);
    static std::vector<OmexManifestEntry> parseManifest(const std::string& manifestXml);
};

} // namespace bng::io
