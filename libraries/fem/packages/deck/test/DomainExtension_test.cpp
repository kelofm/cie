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
    using Extension = DomainExtension<Scalar, 2, 2, Scalar>;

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
    Extension extension(domains, domainData, configuration, {});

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

    std::array<const Scalar*, 7> data;
    std::array<std::size_t, 7> ids;
    CIE_TEST_REQUIRE_NOTHROW(extension.subdomain(points, data, ids));

    CIE_TEST_REQUIRE(data[0] != nullptr);
    CIE_TEST_CHECK(*data[0] == 10.0);
    CIE_TEST_CHECK(ids[0] == 0);

    CIE_TEST_REQUIRE(data[1] != nullptr);
    CIE_TEST_CHECK(*data[1] == 20.0);
    CIE_TEST_CHECK(ids[1] == 0);

    CIE_TEST_REQUIRE(data[2] != nullptr);
    CIE_TEST_CHECK(*data[2] == 10.0);
    CIE_TEST_CHECK(ids[2] == 0);

    CIE_TEST_CHECK(data[3] == nullptr);
    CIE_TEST_CHECK(ids[3] == invalidID);

    CIE_TEST_REQUIRE(data[4] != nullptr);
    CIE_TEST_CHECK(*data[4] == 10.0);
    CIE_TEST_CHECK(ids[4] == 1);

    CIE_TEST_REQUIRE(data[5] != nullptr);
    CIE_TEST_CHECK(*data[5] == 20.0);
    CIE_TEST_CHECK(ids[5] == 1);

    CIE_TEST_REQUIRE(data[6] != nullptr);
    CIE_TEST_CHECK(*data[6] == 10.0);
    CIE_TEST_CHECK(ids[6] == 0);

    // Domains store their own copy of the data.
    CIE_TEST_CHECK(data[0] != data[1]);
}

CIE_TEST_CASE("DomainExtension line segment lookup", "[deck]") {
    CIE_TEST_CASE_INIT("DomainExtension line segment lookup")

    using Scalar = double;
    using Domain = TesselatedDomain<Scalar, 1, 2>;
    using Extension = DomainExtension<Scalar, 1, 2, Scalar>;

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
    Extension extension(domains, domainData, configuration, {});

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

    std::array<const Scalar*, 7> data;
    std::array<std::size_t, 7> ids;
    CIE_TEST_REQUIRE_NOTHROW(extension.subdomain(points, data, ids));

    CIE_TEST_REQUIRE(data[0] != nullptr);
    CIE_TEST_CHECK(*data[0] == 3.5);
    CIE_TEST_CHECK(ids[0] == 0);

    CIE_TEST_REQUIRE(data[1] != nullptr);
    CIE_TEST_CHECK(*data[1] == 3.5);
    CIE_TEST_CHECK(ids[1] == 1);

    CIE_TEST_CHECK(data[2] == nullptr);
    CIE_TEST_CHECK(ids[2] == invalidID);

    CIE_TEST_CHECK(data[3] == nullptr);
    CIE_TEST_CHECK(ids[3] == invalidID);

    CIE_TEST_CHECK(data[4] == nullptr);
    CIE_TEST_CHECK(ids[4] == invalidID);

    CIE_TEST_REQUIRE(data[5] != nullptr);
    CIE_TEST_CHECK(*data[5] == 3.5);
    CIE_TEST_CHECK(ids[5] == 0);

    CIE_TEST_REQUIRE(data[6] != nullptr);
    CIE_TEST_CHECK(*data[6] == 3.5);
    CIE_TEST_CHECK(ids[6] == 1);
}

CIE_TEST_CASE("DomainExtension empty and invalid inputs", "[deck]") {
    CIE_TEST_CASE_INIT("DomainExtension empty and invalid inputs")

    using Scalar = double;
    using Domain = TesselatedDomain<Scalar, 2, 2>;
    using Extension = DomainExtension<Scalar, 2, 2, Scalar>;

    {
        CIE_TEST_CASE_INIT("empty extension")
        Extension extension;
        const std::array<Scalar, 2> points{0.0, 0.0};
        const Scalar sentinel = 42.0;
        std::array<const Scalar*, 1> data{&sentinel};
        std::array<std::size_t, 1> ids{0};

        CIE_TEST_REQUIRE_NOTHROW(extension.subdomain(points, data, ids));
        CIE_TEST_CHECK(data[0] == nullptr);
        CIE_TEST_CHECK(ids[0] == invalidID);
    }

    {
        CIE_TEST_CASE_INIT("invalid subdomain arguments")
        Extension extension;
        std::array<const Scalar*, 2> data{};
        std::array<std::size_t, 2> ids{};

        const std::array<Scalar, 3> badPointCount{0.0, 0.0, 0.0};
        CIE_TEST_CHECK_THROWS(extension.subdomain(badPointCount, data, ids));

        const std::array<Scalar, 4> goodPointCount{0.0, 0.0, 0.0, 0.0};
        std::array<std::size_t, 1> badIds{};
        CIE_TEST_CHECK_THROWS(
            extension.subdomain(goodPointCount, data, badIds));
    }

    {
        CIE_TEST_CASE_INIT("mismatched domains and domain data")
        const std::array<Domain, 0> domains{};
        const std::array<Scalar, 1> domainData{1.0};
        cie::io::JSONObject configuration;
        CIE_TEST_CHECK_THROWS(
            Extension(domains, domainData, configuration, {}));
    }
}

} // namespace cie::fem
