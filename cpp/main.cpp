#include <algorithm>
#include <cctype>
#include <fstream>
#include <exception>
#include <filesystem>
#include <iostream>
#include <limits>
#include <memory>
#include <string>
#include <vector>

#include "actions/ActionDispatch.hpp"
#include "cli/BatchRunner.hpp"
#include "console/Console.hpp"
#include "io/BnglWriter.hpp"
#include "parser/ParseBngl.hpp"

#ifndef BNG3_VERSION_STRING
#define BNG3_VERSION_STRING "3.0.0a1"
#endif

namespace {

struct ParseResult {
    int syntaxErrors = 0;
    bool opened = false;
    std::unique_ptr<bng::ast::Model> model;
    std::string error;
};

ParseResult parseFile(const std::string& path) {
    std::ifstream inputStream(path);
    if (!inputStream) {
        ParseResult result;
        result.syntaxErrors = -1;
        return result;
    }

    ParseResult result;
    result.opened = true;
    try {
        result.model = bng::parser::parseModelFromFile(path);
    } catch (const std::exception& ex) {
        result.error = ex.what();
    }

    return result;
}

void printUsage() {
    std::cerr << "Usage: bng_cpp [--check] [--verbose] [--version] [--outdir DIR] [--allow-external-reads] [--console|-i] [--parallel JOBS] [--parallel-dir DIR] <model1.bngl> [model2.bngl ...]\n";
    std::cerr << "  --outdir DIR            Write output files into DIR (alias: --output_dir)\n";
    std::cerr << "  --allow-external-reads  Allow reading input files outside the model directory\n";
    std::cerr << "  --console, -i           Enter interactive console mode\n";
    std::cerr << "  --parallel JOBS         Run independent models in isolated child processes (alias: --jobs)\n";
    std::cerr << "  --parallel-dir DIR      Store isolated job outputs under DIR\n";
}

bool parsePositiveSize(const std::string& value, std::size_t& result) {
    if (value.empty() ||
        !std::all_of(value.begin(), value.end(), [](unsigned char ch) {
            return std::isdigit(ch) != 0;
        })) {
        return false;
    }
    try {
        std::size_t consumed = 0;
        const auto parsed = std::stoull(value, &consumed);
        if (consumed != value.size() || parsed == 0 ||
            parsed > static_cast<unsigned long long>(std::numeric_limits<std::size_t>::max())) {
            return false;
        }
        result = static_cast<std::size_t>(parsed);
        return true;
    } catch (...) {
        return false;
    }
}

} // namespace

int main(int argc, char** argv) {
    bool checkOnly = false;
    bool formatOnly = false;
    bool verbose = false;
    bool consoleMode = false;
    bool allowExternalReads = false;
    std::size_t parallelJobs = 0;
    std::filesystem::path parallelDirectory;
    std::filesystem::path outputDirectory;
    std::vector<std::string> inputs;

    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--check") {
            checkOnly = true;
            continue;
        }
        if (arg == "--format") {
            formatOnly = true;
            continue;
        }
        if (arg == "--verbose") {
            verbose = true;
            continue;
        }
        if (arg == "--allow-external-reads") {
            allowExternalReads = true;
            continue;
        }
        if (arg == "--version") {
            std::cout << "bng_cpp version " << BNG3_VERSION_STRING << "\n";
            return 0;
        }
        if (arg == "--console" || arg == "-i") {
            consoleMode = true;
            continue;
        }
        if (arg == "--parallel" || arg == "--jobs") {
            if (i + 1 >= argc || !parsePositiveSize(argv[++i], parallelJobs)) {
                std::cerr << "error: --parallel requires a positive integer job count\n";
                return 1;
            }
            continue;
        }
        if (arg.rfind("--parallel=", 0) == 0 || arg.rfind("--jobs=", 0) == 0) {
            const auto separator = arg.find('=');
            if (!parsePositiveSize(arg.substr(separator + 1), parallelJobs)) {
                std::cerr << "error: --parallel requires a positive integer job count\n";
                return 1;
            }
            continue;
        }
        if (arg == "--parallel-dir") {
            if (i + 1 >= argc) {
                std::cerr << "error: --parallel-dir requires a directory\n";
                return 1;
            }
            parallelDirectory = argv[++i];
            if (parallelDirectory.empty()) {
                std::cerr << "error: --parallel-dir requires a directory\n";
                return 1;
            }
            continue;
        }
        if (arg.rfind("--parallel-dir=", 0) == 0) {
            parallelDirectory = arg.substr(std::string("--parallel-dir=").size());
            if (parallelDirectory.empty()) {
                std::cerr << "error: --parallel-dir requires a directory\n";
                return 1;
            }
            continue;
        }
        if (arg == "--outdir" || arg == "--output_dir") {
            if (i + 1 >= argc) {
                std::cerr << "error: --outdir requires a directory\n";
                return 1;
            }
            outputDirectory = argv[++i];
            if (outputDirectory.empty()) {
                std::cerr << "error: --outdir requires a directory\n";
                return 1;
            }
            continue;
        }
        if (arg.rfind("--outdir=", 0) == 0 || arg.rfind("--output_dir=", 0) == 0) {
            const auto separator = arg.find('=');
            outputDirectory = arg.substr(separator + 1);
            if (outputDirectory.empty()) {
                std::cerr << "error: --outdir requires a directory\n";
                return 1;
            }
            continue;
        }
        inputs.push_back(arg);
    }

    if (parallelJobs != 0 && consoleMode) {
        std::cerr << "error: --parallel cannot be combined with --console\n";
        return 1;
    }
    if (parallelJobs == 0 && !parallelDirectory.empty()) {
        std::cerr << "error: --parallel-dir requires --parallel\n";
        return 1;
    }
    if (parallelJobs != 0 && !outputDirectory.empty()) {
        std::cerr << "error: --outdir cannot be combined with --parallel; use --parallel-dir instead\n";
        return 1;
    }

    // Console mode: optionally load a model, then enter REPL
    if (consoleMode) {
        std::unique_ptr<bng::ast::Model> model;
        std::string sourcePath = ".";
        if (!inputs.empty()) {
            auto result = parseFile(inputs[0]);
            if (result.opened && result.syntaxErrors == 0 && result.error.empty() && result.model) {
                model = std::move(result.model);
                sourcePath = inputs[0];
            } else {
                std::cerr << "WARNING: Could not load " << inputs[0] << ", starting with empty model.\n";
            }
        }
        if (!model) {
            model = std::make_unique<bng::ast::Model>();
        }
        if (!outputDirectory.empty()) {
            std::filesystem::create_directories(outputDirectory);
        }
        bng::console::Console::run(
            std::move(model), sourcePath, verbose, outputDirectory, allowExternalReads);
        return 0;
    }

    if (inputs.empty()) {
        printUsage();
        return 1;
    }

    if (formatOnly) {
        int failures = 0;
        for (const auto& input : inputs) {
            std::ifstream in(input);
            if (!in) {
                std::cerr << "error: could not open " << input << '\n';
                ++failures;
                continue;
            }
            const std::string src((std::istreambuf_iterator<char>(in)),
                                  std::istreambuf_iterator<char>());
            std::cout << bng::io::BnglWriter::formatSource(src);
        }
        return failures == 0 ? 0 : 1;
    }

    if (parallelJobs != 0) {
        bng::cli::ParallelBatchOptions options;
        options.executable = argv[0];
        options.maxJobs = parallelJobs;
        options.outputRoot = parallelDirectory;
        options.checkOnly = checkOnly;
        options.verbose = verbose;
        options.allowExternalReads = allowExternalReads;
        for (const auto& input : inputs) options.inputs.emplace_back(input);
        return bng::cli::runParallelBatch(options);
    }

    int failures = 0;
    for (const auto& input : inputs) {
        const auto result = parseFile(input);
        if (!result.opened) {
            std::cerr << "error: could not open " << input << '\n';
            ++failures;
            continue;
        }

        if (result.syntaxErrors != 0) {
            std::cerr << input << ": parse failed with " << result.syntaxErrors << " syntax error(s)\n";
            ++failures;
            continue;
        }

        if (!result.error.empty()) {
            std::cerr << input << ": semantic parse failed: " << result.error << '\n';
            ++failures;
            continue;
        }

        std::cout << input << ": parse ok"
                  << " (parameters=" << result.model->getParameters().size()
                  << ", functions=" << result.model->getFunctions().size()
                  << ", molecule_types=" << result.model->getMoleculeTypes().size()
                  << ", seed_species=" << result.model->getSeedSpecies().size()
                  << ", observables=" << result.model->getObservables().size()
                  << ", reaction_rules=" << result.model->getReactionRules().size()
                  << ", population_maps=" << result.model->getPopulationMaps().size()
                  << ", actions=" << result.model->getActions().size()
                  << ")\n";
    }

    if (!checkOnly && failures == 0) {
        for (const auto& input : inputs) {
            const auto result = parseFile(input);
            if (result.opened && result.syntaxErrors == 0 && result.error.empty()) {
                if (verbose) {
                    std::cerr << "[bng_cpp] executing actions for " << input << '\n';
                }
                try {
                    if (!outputDirectory.empty()) {
                        std::filesystem::create_directories(outputDirectory);
                    }
                    bng::actions::ActionDispatch::execute(
                        *result.model, input, verbose, outputDirectory,
                        allowExternalReads, /*confineExternalAbsoluteReads=*/true);
                } catch (const std::exception& ex) {
                    std::cerr << input << ": action execution failed: " << ex.what() << '\n';
                    ++failures;
                } catch (...) {
                    std::cerr << input << ": action execution failed with an unknown exception\n";
                    ++failures;
                }
            }
        }
    }

    return failures == 0 ? 0 : 1;
}
