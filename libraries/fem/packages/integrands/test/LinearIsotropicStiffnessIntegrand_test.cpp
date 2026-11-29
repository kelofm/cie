// --- Utility Includes ---
#include "packages/io/inc/Serializer.hpp"
#include "packages/testing/inc/essentials.hpp"
#include "packages/stl_extension/inc/TrackedAllocator.hpp"

// --- FEM Includes ---
#include "packages/maths/inc/Polynomial.hpp"
#include "packages/maths/inc/AnsatzSpace.hpp"
#include "packages/maths/inc/IdentityTransform.hpp"
#include "packages/maths/inc/PerspectiveTransform.hpp"
#include "packages/integrands/inc/LinearIsotropicStiffnessIntegrand.hpp"
#include "packages/integrands/inc/ScaledMultiMaterialIntegrand.hpp"

// --- External Includes ---
#include "Eigen/LU"

namespace cie::fem {

CIE_TEST_CASE("LinearIsotropicStiffnessIntegrand", "[integrands]") {
    CIE_TEST_CASE_INIT("LinearIsotropicStiffnessIntegrand")
    using Scalar = double;
    constexpr unsigned Dimension = 2u;

    using Basis = maths::Polynomial<Scalar, 1>;
    using Ansatz = maths::AnsatzSpace<Basis, Dimension>;
    using Transform = maths::IdentityTransform<Scalar, Dimension>;

    // Define a bilinear ansatz space.
    const auto pAnsatzSpace = std::make_shared<Ansatz>(
        Ansatz::AnsatzSet{Basis({0.5, 0.5}), Basis({0.5, -0.5})});

    // Compute the derivatives of the ansatz space.
    const auto pAnsatzDerivatives =
        std::make_shared<Ansatz::Derivative>(pAnsatzSpace->makeDerivative());

    // Construct the integrand.
    constexpr Scalar modulus = 10.0;
    LinearIsotropicStiffnessIntegrand<Ansatz::Derivative, Transform> integrand(
        modulus, *pAnsatzDerivatives, Transform().makeDerivative());
    CIE_TEST_REQUIRE(integrand.size() == 16);
    static_assert(maths::SliceableExpression<decltype(integrand)>);

    // Slicing metadata passes transparently through the material wrapper.
    {
        using Integrand =
            LinearIsotropicStiffnessIntegrand<Ansatz::Derivative, Transform>;
        using ScaledIntegrand =
            ScaledMultiMaterialIntegrand<Integrand, Scalar, 1>;
        const std::array<std::pair<Scalar, Scalar>, 1> materialMap{
            {{0.0, 1.0}}};
        ScaledIntegrand scaledIntegrand(Integrand(integrand), materialMap);
        static_assert(maths::SliceableExpression<ScaledIntegrand>);

        const auto tile = maths::BasisMaskStorage<Dimension>::fromRanges(
            Ansatz::Context::Shape{2, 2},
            Ansatz::Context::Shape{0, 0},
            std::array<Ansatz::Context::Value, 2 * Dimension>{0, 1, 0, 2});
        const ScaledIntegrand::InContext inContext{tile.view(), tile.view()};
        CIE_TEST_REQUIRE(scaledIntegrand.size(inContext) ==
                         integrand.size(inContext));
        CIE_TEST_REQUIRE(scaledIntegrand.bufferSize(inContext) ==
                         integrand.bufferSize(inContext));
        maths::BasisMaskArena wrappedArena, baseArena;
        const auto wrappedOutputContext =
            scaledIntegrand.outContext(inContext, wrappedArena);
        const auto baseOutputContext =
            integrand.outContext(inContext, baseArena);
        CIE_TEST_REQUIRE(wrappedOutputContext == baseOutputContext);
    }

    // Set buffer.
    std::vector<Scalar> stiffness(integrand.size());
    std::vector<Scalar> buffer(integrand.bufferSize());

    // Check stiffness values.
    std::vector<Scalar> reference(integrand.size());
    StaticArray<Scalar, Dimension> location;

    DynamicArray<std::pair<StaticArray<Scalar, Dimension>, //< sample point
                           std::vector<Scalar>             //< reference values
                           >>
        references;
    references.reserve(4);

    references.emplace_back(StaticArray<Scalar, Dimension>{{-1.0, -1.0}},
                            std::vector<Scalar>{{0.00,
                                                 0.00,
                                                 0.00,
                                                 0.00,
                                                 0.00,
                                                 0.25,
                                                 0.00,
                                                 -0.25,
                                                 0.00,
                                                 0.00,
                                                 0.25,
                                                 -0.25,
                                                 0.00,
                                                 -0.25,
                                                 -0.25,
                                                 0.50}});

    references.emplace_back(StaticArray<Scalar, Dimension>{{1.0, -1.0}},
                            std::vector<Scalar>{{0.25,
                                                 0.00,
                                                 -0.25,
                                                 0.00,
                                                 0.00,
                                                 0.00,
                                                 0.00,
                                                 0.00,
                                                 -0.25,
                                                 0.00,
                                                 0.50,
                                                 -0.25,
                                                 0.00,
                                                 0.00,
                                                 -0.25,
                                                 0.25}});

    references.emplace_back(StaticArray<Scalar, Dimension>{{-1.0, 1.0}},
                            std::vector<Scalar>{{0.25,
                                                 -0.25,
                                                 0.00,
                                                 0.00,
                                                 -0.25,
                                                 0.50,
                                                 0.00,
                                                 -0.25,
                                                 0.00,
                                                 0.00,
                                                 0.00,
                                                 0.00,
                                                 0.00,
                                                 -0.25,
                                                 0.00,
                                                 0.25}});

    references.emplace_back(StaticArray<Scalar, Dimension>{{1.0, 1.0}},
                            std::vector<Scalar>{{0.50,
                                                 -0.25,
                                                 -0.25,
                                                 0.00,
                                                 -0.25,
                                                 0.25,
                                                 0.00,
                                                 0.00,
                                                 -0.25,
                                                 0.00,
                                                 0.25,
                                                 0.00,
                                                 0.00,
                                                 0.00,
                                                 0.00,
                                                 0.00}});

    for (const auto& [rSamplePoint, rReference] : references) {
        // Evaluate the whole expression.
        {
            std::vector<Scalar> result(integrand.size());
            CIE_TEST_REQUIRE_NOTHROW(buffer.resize(integrand.bufferSize()));
            CIE_TEST_CHECK_NOTHROW(
                integrand.evaluate(rSamplePoint, result, buffer));
            for (unsigned iComponent = 0u; iComponent < rReference.size();
                 ++iComponent) {
                CIE_TEST_CHECK(
                    result[iComponent] ==
                    Approx(modulus * rReference[iComponent]).margin(1e-14));
            } // for iComponent in range(rReference.size())
        }

        // Evaluate the expression by subsets.
        {
            using ContextStorage = maths::BasisMaskStorage<Dimension>;
            using ContextShape = Ansatz::Context::Shape;
            std::vector<ContextStorage> tiling;
            tiling.emplace_back(ContextStorage::fromRanges(
                ContextShape{2, 2},
                ContextShape{0, 0},
                std::array<Ansatz::Context::Value, 2 * Dimension>{0, 1, 0, 2}));
            tiling.emplace_back(ContextStorage::fromRanges(
                ContextShape{2, 2},
                ContextShape{0, 0},
                std::array<Ansatz::Context::Value, 2 * Dimension>{1, 2, 0, 2}));

            maths::BasisMaskArena arena;
            std::vector<Scalar> result(integrand.size(), Scalar(0));
            const std::array<Ansatz::Context::Value, 2 * Dimension>
                outputBounds{2, 2, 2, 2};
            for (const auto& rRowTile : tiling) {
                for (const auto& rColumnTile : tiling) {
                    const LinearIsotropicStiffnessIntegrand<
                        Ansatz::Derivative,
                        Transform>::InContext inContext{rRowTile.view(),
                                                        rColumnTile.view()};
                    std::vector<Scalar> tileResults(integrand.size(inContext));
                    CIE_TEST_REQUIRE_NOTHROW(
                        buffer.resize(integrand.bufferSize(inContext)));
                    CIE_TEST_CHECK_NOTHROW(integrand.evaluate(
                        rSamplePoint, tileResults, buffer, inContext));

                    const auto tileOutputContext =
                        integrand.outContext(inContext, arena);
                    std::vector<Ansatz::Context::Value> tileOutputMap(
                        tileResults.size());
                    CIE_TEST_REQUIRE(tileOutputContext.count() ==
                                     tileResults.size());
                    CIE_TEST_REQUIRE_NOTHROW(
                        tileOutputContext.expand(outputBounds, tileOutputMap));
                    arena.reset();
                    for (std::size_t iComponent = 0;
                         iComponent < tileResults.size();
                         ++iComponent)
                        result[tileOutputMap[iComponent]] +=
                            tileResults[iComponent];
                } // for rColumnTile
            } // for rRowTile

            for (unsigned iComponent = 0u; iComponent < rReference.size();
                 ++iComponent)
                CIE_TEST_CHECK(
                    result[iComponent] ==
                    Approx(modulus * rReference[iComponent]).margin(1e-14));
        }
    } // for rSamplePoint, rReferences in references
}

CIE_TEST_CASE("LinearIsotropicStiffnessIntegrand - non-affine mapping",
              "[integrands]") {
    CIE_TEST_CASE_INIT("LinearIsotropicStiffnessIntegrand - non-affine mapping")
    using Scalar = double;
    constexpr unsigned Dimension = 2u;
    constexpr unsigned AnsatzCount = 4u;

    using Basis = maths::Polynomial<Scalar, 1>;
    using Ansatz = maths::AnsatzSpace<Basis, Dimension>;
    using Transform = maths::PerspectiveTransform<Scalar, Dimension>;

    const auto pAnsatzSpace = std::make_shared<Ansatz>(
        Ansatz::AnsatzSet{Basis({0.5, 0.5}), Basis({0.5, -0.5})});
    const auto pAnsatzDerivatives =
        std::make_shared<Ansatz::Derivative>(pAnsatzSpace->makeDerivative());

    const std::array<typename Transform::Point, 4> mappedCorners{
        typename Transform::Point{1.0, 1.0},
        typename Transform::Point{3.0, 3.0},
        typename Transform::Point{0.0, 1.0},
        typename Transform::Point{3.0, 4.0}};
    const Transform transform(mappedCorners);
    constexpr Scalar modulus = 3.0;
    LinearIsotropicStiffnessIntegrand<Ansatz::Derivative, Transform> integrand(
        modulus, *pAnsatzDerivatives, transform.makeDerivative());

    const StaticArray<Scalar, Dimension> point{0.23, -0.37};
    std::vector<Scalar> result(integrand.size());
    std::vector<Scalar> buffer(integrand.bufferSize());
    integrand.evaluate(point, result, buffer);

    // Independent reference: evaluate J at the reference quadrature point,
    // then form J^{-1} J^{-T} and contract the reference-space gradients.
    const auto jacobianExpression = transform.makeDerivative();
    std::array<Scalar, Dimension * Dimension> jacobian{};
    std::array<Scalar, Transform::Derivative::bufferSize()> jacobianBuffer{};
    jacobianExpression.evaluate(point, jacobian, jacobianBuffer);
    const Eigen::Map<
        const Eigen::Matrix<Scalar, Dimension, Dimension, Eigen::RowMajor>>
        jacobianMatrix(jacobian.data());
    const Eigen::Matrix<Scalar, Dimension, Dimension> inverse =
        jacobianMatrix.inverse();
    const Eigen::Matrix<Scalar, Dimension, Dimension> metric =
        inverse * inverse.transpose();
    const Scalar determinant = std::abs(jacobianMatrix.determinant());

    std::vector<Scalar> referenceDerivatives(pAnsatzDerivatives->size());
    std::vector<Scalar> ansatzBuffer(pAnsatzDerivatives->bufferSize());
    pAnsatzDerivatives->evaluate(point, referenceDerivatives, ansatzBuffer);

    for (unsigned iRow = 0u; iRow < AnsatzCount; ++iRow) {
        for (unsigned iColumn = 0u; iColumn < AnsatzCount; ++iColumn) {
            Scalar referenceValue = 0;
            for (unsigned i = 0u; i < Dimension; ++i) {
                for (unsigned j = 0u; j < Dimension; ++j) {
                    referenceValue +=
                        referenceDerivatives[i * AnsatzCount + iRow] *
                        metric(i, j) *
                        referenceDerivatives[j * AnsatzCount + iColumn];
                }
            }
            CIE_TEST_CHECK(
                result[iRow * AnsatzCount + iColumn] ==
                Approx(modulus * determinant * referenceValue).margin(1e-12));
        }
    }
}

CIE_TEST_CASE("LinearIsotropicStiffnessIntegrand - tracked allocator",
              "[integrands]") {
    CIE_TEST_CASE_INIT("LinearIsotropicStiffnessIntegrand - tracked allocator")
    using Scalar = float;
    constexpr unsigned Dimension = 2;

    using Basis =
        maths::Polynomial<Scalar>::Rebind<TrackedStandardAllocator, Scalar>;
    using Ansatz =
        maths::AnsatzSpace<Basis, Dimension>::Rebind<TrackedStandardAllocator,
                                                     Scalar>;
    using Transform = maths::IdentityTransform<Scalar, Dimension>::
        Rebind<TrackedStandardAllocator, Scalar>;

    // Define the allocators.
    AllocatorStats producerStats, consumerStats;
    TrackedStandardAllocator<Scalar> producerAllocator(std::allocator<Scalar>(),
                                                       producerStats);
    TrackedStandardAllocator<Scalar> consumerAllocator(std::allocator<Scalar>(),
                                                       producerStats);

    Ansatz ansatzSpace;
    Ansatz::Derivative ansatzDerivatives;

    {
        // Define a bilinear ansatz space.
        const Ansatz producerAnsatzSpace(Ansatz::AnsatzSet(
            {Basis(Basis::Coefficients({0.5, 0.5}, producerAllocator)),
             Basis(Basis::Coefficients({0.5, -0.5}, producerAllocator))},
            producerAllocator));

        // Compute the derivatives of the ansatz space.
        const Ansatz::Derivative producerAnsatzDerivatives =
            producerAnsatzSpace.makeDerivative();

        // Serialize the producers.
        std::stringstream stream;
        cie::io::BinarySerializer::serialize(stream, producerAnsatzSpace);
        cie::io::BinarySerializer::serialize(stream, producerAnsatzDerivatives);

        // Deserialize to consumers.
        CIE_TEST_REQUIRE_NOTHROW(cie::io::BinarySerializer::deserialize(
            stream, ansatzSpace, consumerAllocator));
        CIE_TEST_REQUIRE_NOTHROW(cie::io::BinarySerializer::deserialize(
            stream, ansatzDerivatives, consumerAllocator));
    }

    CIE_TEST_CHECK(consumerStats.peak() <= producerStats.peak());

    // Construct the integrand.
    constexpr Scalar modulus = 10.0;
    LinearIsotropicStiffnessIntegrand<Ansatz::Derivative, Transform> integrand(
        modulus, ansatzDerivatives, Transform().makeDerivative());
    static_assert(maths::SliceableExpression<decltype(integrand)>);
    CIE_TEST_REQUIRE(integrand.size() == 16);

    // Set buffer.
    std::vector<Scalar> stiffness(integrand.size());
    std::vector<Scalar> buffer(integrand.bufferSize());

    // Check stiffness values.
    std::vector<Scalar> reference(integrand.size());
    StaticArray<Scalar, Dimension> location;

    DynamicArray<std::pair<StaticArray<Scalar, Dimension>, //< sample point
                           std::vector<Scalar>             //< reference values
                           >>
        references;
    references.reserve(4);

    references.emplace_back(StaticArray<Scalar, Dimension>{{-1.0, -1.0}},
                            std::vector<Scalar>{{0.00,
                                                 0.00,
                                                 0.00,
                                                 0.00,
                                                 0.00,
                                                 0.25,
                                                 0.00,
                                                 -0.25,
                                                 0.00,
                                                 0.00,
                                                 0.25,
                                                 -0.25,
                                                 0.00,
                                                 -0.25,
                                                 -0.25,
                                                 0.50}});

    references.emplace_back(StaticArray<Scalar, Dimension>{{1.0, -1.0}},
                            std::vector<Scalar>{{0.25,
                                                 0.00,
                                                 -0.25,
                                                 0.00,
                                                 0.00,
                                                 0.00,
                                                 0.00,
                                                 0.00,
                                                 -0.25,
                                                 0.00,
                                                 0.50,
                                                 -0.25,
                                                 0.00,
                                                 0.00,
                                                 -0.25,
                                                 0.25}});

    references.emplace_back(StaticArray<Scalar, Dimension>{{-1.0, 1.0}},
                            std::vector<Scalar>{{0.25,
                                                 -0.25,
                                                 0.00,
                                                 0.00,
                                                 -0.25,
                                                 0.50,
                                                 0.00,
                                                 -0.25,
                                                 0.00,
                                                 0.00,
                                                 0.00,
                                                 0.00,
                                                 0.00,
                                                 -0.25,
                                                 0.00,
                                                 0.25}});

    references.emplace_back(StaticArray<Scalar, Dimension>{{1.0, 1.0}},
                            std::vector<Scalar>{{0.50,
                                                 -0.25,
                                                 -0.25,
                                                 0.00,
                                                 -0.25,
                                                 0.25,
                                                 0.00,
                                                 0.00,
                                                 -0.25,
                                                 0.00,
                                                 0.25,
                                                 0.00,
                                                 0.00,
                                                 0.00,
                                                 0.00,
                                                 0.00}});

    for (const auto& [rSamplePoint, rReference] : references) {
        std::vector<Scalar> result(integrand.size());
        CIE_TEST_CHECK_NOTHROW(
            integrand.evaluate(rSamplePoint, result, buffer));
        for (unsigned iComponent = 0u; iComponent < rReference.size();
             ++iComponent) {
            CIE_TEST_CHECK(
                result[iComponent] ==
                Approx(modulus * rReference[iComponent]).margin(1e-14));
        } // for iComponent in range(rReference.size())

        using ContextStorage = maths::BasisMaskStorage<Dimension>;
        using ContextShape = Ansatz::Context::Shape;
        std::vector<ContextStorage> tiling;
        tiling.emplace_back(ContextStorage::fromRanges(
            ContextShape{2, 2},
            ContextShape{0, 0},
            std::array<Ansatz::Context::Value, 2 * Dimension>{0, 1, 0, 2}));
        tiling.emplace_back(ContextStorage::fromRanges(
            ContextShape{2, 2},
            ContextShape{0, 0},
            std::array<Ansatz::Context::Value, 2 * Dimension>{1, 2, 0, 2}));
        maths::BasisMaskArena arena;
        std::vector<Scalar> tiledResult(integrand.size(), Scalar(0));
        const std::array<Ansatz::Context::Value, 2 * Dimension> outputBounds{
            2, 2, 2, 2};
        for (const auto& rRowTile : tiling) {
            for (const auto& rColumnTile : tiling) {
                const decltype(integrand)::InContext inContext{
                    rRowTile.view(), rColumnTile.view()};
                std::vector<Scalar> tileResult(integrand.size(inContext));
                CIE_TEST_REQUIRE_NOTHROW(
                    buffer.resize(integrand.bufferSize(inContext)));
                CIE_TEST_CHECK_NOTHROW(integrand.evaluate(
                    rSamplePoint, tileResult, buffer, inContext));
                const auto outputContext =
                    integrand.outContext(inContext, arena);
                std::vector<Ansatz::Context::Value> outputIndices(
                    tileResult.size());
                CIE_TEST_REQUIRE(outputContext.count() == tileResult.size());
                CIE_TEST_REQUIRE_NOTHROW(
                    outputContext.expand(outputBounds, outputIndices));
                arena.reset();
                for (std::size_t iComponent = 0u;
                     iComponent < tileResult.size();
                     ++iComponent)
                    tiledResult[outputIndices[iComponent]] +=
                        tileResult[iComponent];
            }
        }
        for (unsigned iComponent = 0u; iComponent < rReference.size();
             ++iComponent)
            CIE_TEST_CHECK(
                tiledResult[iComponent] ==
                Approx(modulus * rReference[iComponent]).margin(1e-6));
    } // for rSamplePoint, rReferences in references
}

} // namespace cie::fem
