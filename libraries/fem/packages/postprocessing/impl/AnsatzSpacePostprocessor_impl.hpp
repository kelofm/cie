#pragma once

// --- FEM Includes ---
#include "packages/postprocessing/inc/AnsatzSpacePostprocessor.hpp"

// --- Utility Includes ---
#include "packages/concurrency/inc/ParallelFor.hpp"
#include "packages/macros/inc/exceptions.hpp"

// --- STL Includes ---
#include <cmath>
#include <format>
#include <limits>
#include <type_traits>

namespace cie::fem {

template <maths::Expression TA, unsigned PD>
AnsatzSpacePostprocessor<TA, PD>::AnsatzSpacePostprocessor() noexcept
    : AnsatzSpacePostprocessor(std::nullopt) {}

template <maths::Expression TA, unsigned PD>
AnsatzSpacePostprocessor<TA, PD>::AnsatzSpacePostprocessor(
    std::optional<Value> maybeNanReplacement) noexcept
    : _nanReplacement(maybeNanReplacement.value_or(Value(0))),
      _replaceNans(maybeNanReplacement.has_value()) {}

template <maths::Expression TA, unsigned PD>
void AnsatzSpacePostprocessor<TA, PD>::validateFinite(
    std::span<const Value> values,
    std::string_view description) {
    // Requires IEEE semantics. In particular, do not compile this code with
    // -ffinite-math-only (part of -ffast-math), which allows the compiler to
    // optimize finite checks away.
    for (std::size_t i = 0ul; i < values.size(); ++i) {
        if (!std::isfinite(values[i])) {
            CIE_THROW(Exception,
                      std::format("non-finite value in {} at index {}: {}",
                                  description,
                                  i,
                                  values[i]))
        }
    }
}

template <maths::Expression TA, unsigned PD>
void AnsatzSpacePostprocessor<TA, PD>::interpolate(
    Ref<const TA> rAnsatzSpace,
    std::span<const ParametricCoordinate<Value>, ParametricDimension>
        parametricPoint,
    std::span<const Value> fieldValues,
    std::uint8_t fieldComponentCount,
    std::span<const std::size_t> dofIndices,
    std::span<const std::uint8_t> dofOrders,
    std::span<const std::uint8_t> outputOrders,
    std::span<Value> ansatzValueBuffer,
    std::span<Value> ansatzBuffer,
    std::span<Value> out) noexcept {
    assert(rAnsatzSpace.size() == ansatzValueBuffer.size());
    assert(rAnsatzSpace.bufferSize() <= ansatzBuffer.size());
    assert(dofOrders.size() == rAnsatzSpace.size());
    assert(fieldComponentCount);
    assert(dofIndices.size() % fieldComponentCount == 0);
    assert(dofIndices.size() / fieldComponentCount == rAnsatzSpace.size());
    assert(out.size() == outputOrders.size() * fieldComponentCount);
    std::fill(out.begin(), out.end(), Value(0));

    rAnsatzSpace.evaluate(Kernel<PD, Value>::decay(parametricPoint),
                          ansatzValueBuffer,
                          ansatzBuffer);

    for (std::uint8_t iFieldComponent = 0;
         iFieldComponent < fieldComponentCount;
         ++iFieldComponent) {
        for (std::size_t iOutputOrder = 0ul; iOutputOrder < outputOrders.size();
             ++iOutputOrder) {
            const auto outputOrder = outputOrders[iOutputOrder];
            for (std::size_t iAnsatz = 0ul; iAnsatz < ansatzValueBuffer.size();
                 ++iAnsatz) {
                const std::size_t iDof =
                    dofIndices[iFieldComponent * ansatzValueBuffer.size() +
                               iAnsatz];
                if (iDof == std::numeric_limits<std::size_t>::max())
                    continue;
                if (dofOrders[iAnsatz] == outputOrder) {
                    out[iFieldComponent * outputOrders.size() + iOutputOrder] +=
                        ansatzValueBuffer[iAnsatz] * fieldValues[iDof];
                }
            } // for iAnsatz in range(ansatzValueBuffer.size())
        } // for outputOrder
    } // for iFieldComponent in range(fieldComponentCount)

    if (_replaceNans)
        for (Ref<Value> rOut : out)
            if (std::isnan(rOut))
                rOut = _nanReplacement;
}

template <maths::Expression TA, unsigned PhysicalDimension>
template <DiscretizationLike TM>
void AnsatzSpacePostprocessor<TA, PhysicalDimension>::interpolate(
    std::span<const PhysicalCoordinate<Value>> physicalPoints,
    Ref<const TM> rMesh,
    Ref<const Assembler> rAssembler,
    Ref<const geo::StaticBVH<Value, PhysicalDimension>> rBVH,
    std::span<const std::span<const Value>> fieldValues,
    std::uint8_t fieldComponentCount,
    bool componentOrders,
    std::span<const std::uint8_t> outputOrders,
    std::span<const std::span<Value>> out,
    OptionalRef<mp::ThreadPoolBase> rMaybeThreads) {
    CIE_CHECK(physicalPoints.size() % PhysicalDimension == 0,
              std::format("expecting {}-D points, but got {} components",
                          PhysicalDimension,
                          physicalPoints.size()));

    CIE_CHECK(fieldValues.size() == out.size(),
              std::format("got {} fields, {} output arrays",
                          fieldValues.size(),
                          out.size()))

    const auto& rCells = rMesh.cells();
    const std::size_t pointCount = physicalPoints.size() / PhysicalDimension;

    //using TCell = typename std::remove_cvref_t<decltype(rCells)>::value_type;
    //constexpr unsigned physicalDimension = TCell::PhysicalDimension;
    for (std::size_t iOutSpan = 0ul; iOutSpan < out.size(); ++iOutSpan) {
        const auto span = out[iOutSpan];
        CIE_CHECK(
            span.size() ==
                pointCount * fieldComponentCount * outputOrders.size(),
            std::format("expecting output array {} of size {} for {} sample "
                        "points, but got an array of size {}",
                        iOutSpan,
                        pointCount * fieldComponentCount * outputOrders.size(),
                        pointCount,
                        span.size()));
    }
    CIE_BEGIN_EXCEPTION_TRACING(void) rAssembler;
    const auto kernel = [&](std::size_t iPoint,
                            Ref<std::vector<Value>> rOutputBuffer,
                            Ref<std::vector<std::size_t>> rDoFIndexBuffer,
                            Ref<std::vector<Value>> rAnsatzValueBuffer,
                            Ref<std::vector<Value>> rAnsatzBuffer) -> void {
        std::vector<std::uint8_t> zeroOrders;
        const std::span<const PhysicalCoordinate<Value>, PhysicalDimension>
            physicalCoordinates(physicalPoints.data() +
                                    iPoint * PhysicalDimension,
                                PhysicalDimension);
        using CellType = std::remove_cvref_t<decltype(rCells[0])>;
        typename CellType::Point physicalPoint;
        std::copy_n(physicalCoordinates.data(),
                    PhysicalDimension,
                    physicalPoint.data());
        const auto maybeCell =
            rBVH.findPoint(std::span<const Value, PhysicalDimension>(
                               physicalPoint.data(), PhysicalDimension),
                           [&rCells, &physicalPoint](std::size_t iCell) {
                               return rCells[iCell].at(physicalPoint);
                           });

        if (maybeCell.has_value()) {
            // Transform the point from physical space to the
            // found cell's parametric space.
            const auto& rCell = rCells[maybeCell.value()];
            std::array<ParametricCoordinate<Value>, ParametricDimension>
                parametricCoordinates;
            rCell.transform(physicalCoordinates, parametricCoordinates, {});

            // Resize required buffers.
            const auto rDoFs = rAssembler.denseDofs(rCell.id());
            Ref<const TA> rAnsatz = rMesh.ansatz(rCell.ansatzID());
            rDoFIndexBuffer.resize(rDoFs.size());
            rAnsatzValueBuffer.resize(rAnsatz.size());
            rAnsatzBuffer.resize(rAnsatz.bufferSize());
            CIE_CHECK(
                rAnsatz.size() &&
                    rDoFs.size() == fieldComponentCount * rAnsatz.size(),
                "The cell's DoF map does not match its field component count")
            CIE_CHECK(rCell.orders().size() == rAnsatz.size(),
                      "The cell's order labels do not match its ansatz size")

            std::copy(rDoFs.begin(), rDoFs.end(), rDoFIndexBuffer.begin());

            std::span<const std::uint8_t> cellOrders;
            if (componentOrders) {
                cellOrders = rCell.orders();
            } else {
                zeroOrders.assign(rAnsatz.size(), std::uint8_t(0));
                cellOrders = zeroOrders;
            }

            // Perform the interpolation.
            std::fill(rOutputBuffer.begin(),
                      rOutputBuffer.end(),
                      static_cast<Value>(0));

            for (std::size_t iField = 0ul; iField < out.size(); ++iField) {
                const auto fieldSpan = fieldValues[iField];
                const auto outSpan = out[iField];

                this->interpolate(rAnsatz,
                                  parametricCoordinates,
                                  fieldSpan,
                                  fieldComponentCount,
                                  rDoFIndexBuffer,
                                  cellOrders,
                                  outputOrders,
                                  rAnsatzValueBuffer,
                                  rAnsatzBuffer,
                                  rOutputBuffer);

                // Map interpolated values to the output array.
                // rOutputBuffer[iFieldComponent][iOrder]
                // outSpan[iFieldComponent][iPoint][iOrder]
                for (std::size_t iFieldComponent = 0ul;
                     iFieldComponent < fieldComponentCount;
                     ++iFieldComponent) {
                    std::span<Value> inRange(rOutputBuffer.data() +
                                                 iFieldComponent *
                                                     outputOrders.size(),
                                             outputOrders.size());
                    std::span<Value> outRange(
                        outSpan.data() +
                            iPoint * fieldComponentCount * outputOrders.size() +
                            iFieldComponent * outputOrders.size(),
                        outputOrders.size());
                    std::copy(inRange.begin(), inRange.end(), outRange.begin());
                } // for iFieldComponent in fieldComponentCount
            } // for iField in out.size()
        } /*if iMaybeCell != rCells.size()*/ else {
            for (std::size_t iField = 0ul; iField < out.size(); ++iField)
                for (std::size_t iFieldComponent = 0ul;
                     iFieldComponent < fieldComponentCount;
                     ++iFieldComponent) {
                    std::span<Value> outRange(
                        out[iField].data() +
                            iPoint * fieldComponentCount * outputOrders.size() +
                            iFieldComponent * outputOrders.size(),
                        outputOrders.size());
                    std::fill(
                        outRange.begin(), outRange.end(), _nanReplacement);
                } // for iFieldComponent
        }
    }; // kernel

    std::vector<Value> outputBuffer(fieldComponentCount * outputOrders.size()),
        ansatzValueBuffer, ansatzBuffer;
    std::vector<std::size_t> dofIndexBuffer;
    if (!rMaybeThreads.has_value()) {
        for (std::size_t iPoint = 0ul; iPoint < pointCount; ++iPoint) {
            kernel(iPoint,
                   outputBuffer,
                   dofIndexBuffer,
                   ansatzValueBuffer,
                   ansatzBuffer);
        } // for iPoint
    } else {
        // The samples are independent, so the output does not depend on
        // how the range is partitioned. Every thread owns its scratch
        // buffers, and 16 partitions per thread keep the workers busy
        // even when the platform schedules them unevenly.
        Ref<mp::ThreadPoolBase> rThreads = rMaybeThreads.value();
        mp::ParallelFor<std::size_t>(rThreads)
            .firstPrivate(
                std::vector<Value>(fieldComponentCount * outputOrders.size()),
                std::vector<std::size_t>(),
                std::vector<Value>(),
                std::vector<Value>())
            .execute(mp::DynamicIndexPartitionFactory({0ul, pointCount, 1},
                                                      0x10 * rThreads.size()),
                     [&kernel](std::size_t iPoint,
                               Ref<std::vector<Value>> rOutputBuffer,
                               Ref<std::vector<std::size_t>> rDoFIndexBuffer,
                               Ref<std::vector<Value>> rAnsatzValueBuffer,
                               Ref<std::vector<Value>> rAnsatzBuffer) -> void {
                         kernel(iPoint,
                                rOutputBuffer,
                                rDoFIndexBuffer,
                                rAnsatzValueBuffer,
                                rAnsatzBuffer);
                     });
    } // if rMaybeThreads
    CIE_END_EXCEPTION_TRACING
}

} // namespace cie::fem
