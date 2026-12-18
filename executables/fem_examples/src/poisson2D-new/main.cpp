// --- FEM Includes ---
#include "packages/deck/inc/InputDeck.hpp"
#include "packages/deck/inc/DomainExtension.hpp"

// --- Utility Includes ---
#include "packages/commandline/inc/ArgParse.hpp"
#include "packages/macros/inc/logging.hpp"
#include "packages/concurrency/inc/ThreadPoolBase.hpp"

// --- STL Includes ---
#include <iostream>
#include <fstream>

/// @name Definitions
/// @{

using Scalar = double;

const unsigned Dimension = 2;

template <unsigned Dim>
struct DomainExtensionUtility {}; // struct DomainExtensionUtility

/// @}
/// @name Main analysis.
/// @{

namespace cie {

void run(Ref<const utils::ArgParse::Results> rArguments) {
    // Load the provided configuration file.
    cie::io::JSONObject configuration;
    CIE_BEGIN_EXCEPTION_TRACING
        const auto configPath =
            rArguments.get<std::filesystem::path>("config-path");
        std::ifstream configFile(configPath);
        configuration = cie::io::JSONObject(configFile);
    CIE_END_EXCEPTION_TRACING

    // Construct a thread pool.
    mp::ThreadPoolBase threads;

    // Load the specified input deck.
    fem::InputDeck<Scalar, Dimension> deck;
    CIE_BEGIN_EXCEPTION_TRACING
        auto subconfig = configuration["domains"];
        deck = fem::InputDeck<Scalar, Dimension>(subconfig);
    CIE_END_EXCEPTION_TRACING

    // Construct spatial indices around the loaded meshes.
    using DomainExtensionFactory =
        fem::DomainExtensionUtility<Scalar, Dimension>;
    DomainExtensionFactory::Container domainExtensions;
    CIE_BEGIN_EXCEPTION_TRACING
        auto subconfig = configuration["domains"];
        DomainExtensionFactory::fill(
            domainExtensions, deck, subconfig, threads);
    CIE_END_EXCEPTION_TRACING
} // run

} // namespace cie

/// @}
/// @name Entry Point.
/// @{

int main(int argc, const char** argv) {
    CIE_LOG_BLOCK("main")

    try {
        // Build CLI.
        cie::utils::ArgParse parser("2D Poisson Example");
        CIE_BEGIN_EXCEPTION_TRACING
            parser.addPositional("config-path")
                .addFlag({"-h", "--help"}, "Print this help and exit.");
        CIE_END_EXCEPTION_TRACING

        // Parse command line arguments.
        cie::utils::ArgParse::Results arguments;
        CIE_BEGIN_EXCEPTION_TRACING
            arguments = parser.parseArguments(argc - 1, argv + 1);
        CIE_END_EXCEPTION_TRACING

        // Help and exit if requested.
        CIE_BEGIN_EXCEPTION_TRACING
            if (arguments.get<bool>("h")) {
                parser.help(std::cout);
                return 0;
            }
        CIE_END_EXCEPTION_TRACING

        // Run the analysis.
        CIE_BEGIN_EXCEPTION_TRACING
            cie::run(arguments);
        CIE_END_EXCEPTION_TRACING
    } catch (std::exception& rException) {
        std::cerr << rException.what() << "\n";
        return 1;
    }

    return 0;
} // main

/// @}
