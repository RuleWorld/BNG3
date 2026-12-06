#pragma once

#include <filesystem>
#include <memory>
#include <mutex>

#include "ast/Model.hpp"

namespace bng::actions {

// Serializes all embedded NFsim (NFcore / NFinput) calls across Python threads
// and action execution because embedded NFcore relies on process-global pools
// and BFS queues.
std::recursive_mutex& nfsimGlobalMutex();

// Resolve and confine a file-backed tfun() path relative to baseDir (when
// non-empty), rejecting traversal, external absolute paths, escaping symlinks,
// and missing files that would otherwise fall back to CWD.
std::filesystem::path resolveConfinedModelTfunPath(
    const std::string& rawPath,
    const std::filesystem::path& baseDir);

// Validate all file-backed tfun() paths referenced anywhere in model against
// baseDir (when non-empty).
void validateConfinedModelTfunPaths(
    const ast::Model& model,
    const std::filesystem::path& baseDir);

// Persistent action execution state across interactive REPL commands.
class ActionSession {
public:
    ActionSession();
    ~ActionSession();
    ActionSession(ActionSession&&) noexcept;
    ActionSession& operator=(ActionSession&&) noexcept;
    ActionSession(const ActionSession&) = delete;
    ActionSession& operator=(const ActionSession&) = delete;

    void reset();

private:
    friend class ActionDispatch;
    struct Impl;
    std::unique_ptr<Impl> impl_;
};

class ActionDispatch {
public:
    static void execute(ast::Model& model,
                        const std::filesystem::path& sourcePath,
                        bool verbose = false,
                        const std::filesystem::path& outputDirectory = {},
                        bool allowExternalReads = false,
                        bool confineExternalAbsoluteReads = false);

    static void execute(ast::Model& model,
                        const std::filesystem::path& sourcePath,
                        ActionSession& session,
                        bool verbose = false,
                        const std::filesystem::path& outputDirectory = {},
                        bool allowExternalReads = false,
                        bool confineExternalAbsoluteReads = false);
};

} // namespace bng::actions
