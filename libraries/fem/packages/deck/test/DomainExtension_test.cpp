// --- Utility Includes ---
#include "packages/testing/inc/essentials.hpp"

// --- FEM Includes ---
#include "packages/deck/inc/DomainExtension.hpp"
#include "packages/deck/inc/InputDeck.hpp"

// --- STL Includes ---
#include <array>
#include <cstddef>
#include <limits>
#include <string>
#include <vector>

namespace cie::fem {

namespace {

constexpr std::size_t invalidID = std::numeric_limits<std::size_t>::max();

} // namespace

CIE_TEST_CASE("DomainExtension triangle lookup", "[deck]") {
    CIE_TEST_CASE_INIT("DomainExtension triangle lookup")

    using Scalar = double;
    using Domain = TesselatedDomain<Scalar, 2, 2>;
    using Extension = DomainExtension<Scalar, 2, 2>;

    // Two overlapping triangulated squares:
    //  A: [0, 2] x [0, 2], diagonal from (2, 0) to (0, 2).
    //  B: [1, 3] x [0, 2], diagonal from (3, 0) to (1, 2).
    const std::vector<Scalar> domainACoordinates{
        0.0, 0.0, 2.0, 0.0, 0.0, 2.0, 2.0, 0.0, 2.0, 2.0, 0.0, 2.0};
    const std::vector<Scalar> domainBCoordinates{
        1.0, 0.0, 3.0, 0.0, 1.0, 2.0, 3.0, 0.0, 3.0, 2.0, 1.0, 2.0};

    std::vector<Domain> domains;
    domains.emplace_back("A", domainACoordinates);
    domains.emplace_back("B", domainBCoordinates);

    const std::array<Scalar, 2> domainData{10.0, 20.0};

    cie::io::JSONObject configuration;
    Extension extension(domains, configuration, {});

    const std::array<Scalar, 14> points{
        0.5,
        0.5, // A, first triangle
        2.5,
        0.3, // B, first triangle
        1.5,
        0.3, // A and B -> A has priority
        5.0,
        5.0, // outside of both
        0.5,
        1.8, // A, second triangle
        2.5,
        1.5, // B, second triangle
        0.0,
        1.0, // on an edge of A, first triangle
    };

    std::array<std::size_t, 7> domainIndices;
    std::array<std::size_t, 7> primitiveIndices;
    CIE_TEST_REQUIRE_NOTHROW(
        extension.subdomain(points, domainIndices, primitiveIndices));

    CIE_TEST_REQUIRE(domainIndices[0] !=
                     std::numeric_limits<std::size_t>::max());
    CIE_TEST_CHECK(domainData[domainIndices[0]] == 10.0);
    CIE_TEST_CHECK(primitiveIndices[0] == 0);

    CIE_TEST_REQUIRE(domainIndices[1] !=
                     std::numeric_limits<std::size_t>::max());
    CIE_TEST_CHECK(domainData[domainIndices[1]] == 20.0);
    CIE_TEST_CHECK(primitiveIndices[1] == 0);

    CIE_TEST_REQUIRE(domainIndices[2] !=
                     std::numeric_limits<std::size_t>::max());
    CIE_TEST_CHECK(domainData[domainIndices[2]] == 10.0);
    CIE_TEST_CHECK(primitiveIndices[2] == 0);

    CIE_TEST_CHECK(domainIndices[3] == std::numeric_limits<std::size_t>::max());
    CIE_TEST_CHECK(primitiveIndices[3] == invalidID);

    CIE_TEST_REQUIRE(domainIndices[4] !=
                     std::numeric_limits<std::size_t>::max());
    CIE_TEST_CHECK(domainData[domainIndices[4]] == 10.0);
    CIE_TEST_CHECK(primitiveIndices[4] == 1);

    CIE_TEST_REQUIRE(domainIndices[5] !=
                     std::numeric_limits<std::size_t>::max());
    CIE_TEST_CHECK(domainData[domainIndices[5]] == 20.0);
    CIE_TEST_CHECK(primitiveIndices[5] == 1);

    CIE_TEST_REQUIRE(domainIndices[6] !=
                     std::numeric_limits<std::size_t>::max());
    CIE_TEST_CHECK(domainData[domainIndices[6]] == 10.0);
    CIE_TEST_CHECK(primitiveIndices[6] == 0);

    // Domains store their own copy of the domainIndices.
    CIE_TEST_CHECK(domainIndices[0] != domainIndices[1]);
}

CIE_TEST_CASE("DomainExtension line segment lookup", "[deck]") {
    CIE_TEST_CASE_INIT("DomainExtension line segment lookup")

    using Scalar = double;
    using Domain = TesselatedDomain<Scalar, 1, 2>;
    using Extension = DomainExtension<Scalar, 1, 2>;

    // Two segments forming an L shape along the positive axes.
    const std::vector<Scalar> coordinates{
        0.0,
        0.0,
        2.0,
        0.0, // horizontal
        2.0,
        0.0,
        2.0,
        2.0, // vertical
    };

    std::vector<Domain> domains;
    domains.emplace_back("segments", coordinates);
    const std::array<Scalar, 1> domainData{3.5};

    cie::io::JSONObject configuration;
    Extension extension(domains, configuration, {});

    const std::array<Scalar, 14> points{
        1.0,
        0.0, // on the horizontal segment
        2.0,
        1.0, // on the vertical segment
        1.0,
        1.0, // not on either segment
        3.0,
        0.0, // collinear with the horizontal segment, but outside it
        -1.0,
        0.0, // collinear with the horizontal segment, but outside it
        0.0,
        0.0, // endpoint of the horizontal segment
        2.0,
        2.0, // endpoint of the vertical segment
    };

    std::array<std::size_t, 7> domainIndices;
    std::array<std::size_t, 7> primitiveIndices;
    CIE_TEST_REQUIRE_NOTHROW(
        extension.subdomain(points, domainIndices, primitiveIndices));

    CIE_TEST_REQUIRE(domainIndices[0] !=
                     std::numeric_limits<std::size_t>::max());
    CIE_TEST_CHECK(domainData[domainIndices[0]] == 3.5);
    CIE_TEST_CHECK(primitiveIndices[0] == 0);

    CIE_TEST_REQUIRE(domainIndices[1] !=
                     std::numeric_limits<std::size_t>::max());
    CIE_TEST_CHECK(domainData[domainIndices[1]] == 3.5);
    CIE_TEST_CHECK(primitiveIndices[1] == 1);

    CIE_TEST_CHECK(domainIndices[2] == std::numeric_limits<std::size_t>::max());
    CIE_TEST_CHECK(primitiveIndices[2] == invalidID);

    CIE_TEST_CHECK(domainIndices[3] == std::numeric_limits<std::size_t>::max());
    CIE_TEST_CHECK(primitiveIndices[3] == invalidID);

    CIE_TEST_CHECK(domainIndices[4] == std::numeric_limits<std::size_t>::max());
    CIE_TEST_CHECK(primitiveIndices[4] == invalidID);

    CIE_TEST_REQUIRE(domainIndices[5] !=
                     std::numeric_limits<std::size_t>::max());
    CIE_TEST_CHECK(domainData[domainIndices[5]] == 3.5);
    CIE_TEST_CHECK(primitiveIndices[5] == 0);

    CIE_TEST_REQUIRE(domainIndices[6] !=
                     std::numeric_limits<std::size_t>::max());
    CIE_TEST_CHECK(domainData[domainIndices[6]] == 3.5);
    CIE_TEST_CHECK(primitiveIndices[6] == 1);
}

CIE_TEST_CASE("DomainExtension empty and invalid inputs", "[deck]") {
    CIE_TEST_CASE_INIT("DomainExtension empty and invalid inputs")

    using Scalar = double;
    using Domain = TesselatedDomain<Scalar, 2, 2>;
    using Extension = DomainExtension<Scalar, 2, 2>;

    {
        CIE_TEST_CASE_INIT("empty extension")
        Extension extension;
        const std::array<Scalar, 2> points{0.0, 0.0};
        std::array<std::size_t, 1> domainIndices{42ul};
        std::array<std::size_t, 1> primitiveIndices{0};

        CIE_TEST_REQUIRE_NOTHROW(
            extension.subdomain(points, domainIndices, primitiveIndices));
        CIE_TEST_CHECK(domainIndices[0] ==
                       std::numeric_limits<std::size_t>::max());
        CIE_TEST_CHECK(primitiveIndices[0] == invalidID);
    }

    {
        CIE_TEST_CASE_INIT("invalid subdomain arguments")
        Extension extension;
        std::array<std::size_t, 2> domainIndices{};
        std::array<std::size_t, 2> primitiveIndices{};

        const std::array<Scalar, 3> badPointCount{0.0, 0.0, 0.0};
        CIE_TEST_CHECK_THROWS(extension.subdomain(
            badPointCount, domainIndices, primitiveIndices));

        const std::array<Scalar, 4> goodPointCount{0.0, 0.0, 0.0, 0.0};
        std::array<std::size_t, 1> badIds{};
        CIE_TEST_CHECK_THROWS(
            extension.subdomain(goodPointCount, domainIndices, badIds));
    }

    {
        CIE_TEST_CASE_INIT("mismatched domains and domain domainIndices")
        const std::array<Domain, 0> domains{};
        const std::array<Scalar, 1> domainData{1.0};
        cie::io::JSONObject configuration;
        CIE_TEST_CHECK_THROWS(Extension(domains, configuration, {}));
    }
}

} // namespace cie::fem
