#pragma once

// --- FEM Includes ---
#include "packages/maths/inc/Comparison.hpp"
#include "packages/refinement/inc/HpCell.hpp"

// --- STL Includes ---
#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

namespace cie::fem {

template <unsigned Dim,
          concepts::Numeric TValue,
          maths::SpatialTransform TSpatialTransform,
          class TData>
HpCell<Dim, TValue, TSpatialTransform, TData>::HpCell(
    VertexID id,
    AnsatzID ansatzID,
    OrientedAxes<Dim> axes,
    RightRef<SpatialTransform> rSpatialTransform,
    ActiveMask activeMask,
    std::vector<Size> dofs,
    std::vector<std::uint8_t> orders,
    CellIndex treeCell) noexcept
    requires std::is_void_v<TData>
    : Base(id, ansatzID, axes, std::move(rSpatialTransform))
    , _activeMask(std::move(activeMask))
    , _dofs(std::move(dofs))
    , _orders(std::move(orders))
    , _treeCell(treeCell) {}

template <unsigned Dim,
          concepts::Numeric TValue,
          maths::SpatialTransform TSpatialTransform,
          class TData>
HpCell<Dim, TValue, TSpatialTransform, TData>::HpCell(
    VertexID id,
    AnsatzID ansatzID,
    OrientedAxes<Dim> axes,
    RightRef<SpatialTransform> rSpatialTransform,
    std::conditional_t<std::is_void_v<TData>, std::nullptr_t, TData> data,
    ActiveMask activeMask,
    std::vector<Size> dofs,
    std::vector<std::uint8_t> orders,
    CellIndex treeCell) noexcept
    requires(!std::is_void_v<TData>)
    : Base(id, ansatzID, axes, std::move(rSpatialTransform), std::move(data))
    , _activeMask(std::move(activeMask))
    , _dofs(std::move(dofs))
    , _orders(std::move(orders))
    , _treeCell(treeCell) {}

template <unsigned Dim,
          concepts::Numeric TValue,
          maths::SpatialTransform TSpatialTransform,
          class TData>
bool HpCell<Dim, TValue, TSpatialTransform, TData>::at(Point point) const {
    const utils::Comparison<TValue> comparison(1e-8, 1e-10);
    StaticArray<ParametricCoordinate<TValue>, Dim> local;
    const auto physical =
        Kernel<Dim, TValue>::template cast<PhysicalCoordinate<TValue>>(
            std::span<const TValue, Dim>(point.data(), Dim));
    std::vector<TValue> buffer(this->makeSpatialTransform().bufferSize());

    this->transform(physical, Kernel<Dim, TValue>::view(local), buffer);

    return std::all_of(local.begin(), local.end(), [&comparison](TValue value) {
        const TValue magnitude = std::abs(value);
        return comparison.less(magnitude, static_cast<TValue>(1)) ||
               comparison.equal(magnitude, static_cast<TValue>(1));
    });
}

template <unsigned Dim,
          concepts::Numeric TValue,
          maths::SpatialTransform TSpatialTransform,
          class TData>
void HpCell<Dim, TValue, TSpatialTransform, TData>::computeBoundingBoxImpl(
    Ref<BoundingBox> rBox) const noexcept {
    typename BoundingBox::Point opposite;
    StaticArray<ParametricCoordinate<TValue>, Dim> localCorner;
    StaticArray<PhysicalCoordinate<TValue>, Dim> globalCorner;
    std::vector<TValue> buffer(this->makeSpatialTransform().bufferSize());

    std::fill_n(rBox.base().data(), Dim, std::numeric_limits<TValue>::max());
    std::fill_n(opposite.data(), Dim, std::numeric_limits<TValue>::lowest());

    for (Size iCorner = 0; iCorner < (Size(1) << Dim); ++iCorner) {
        for (unsigned axis = 0; axis < Dim; ++axis)
            localCorner[axis] =
                ((iCorner >> axis) & Size(1)) ? TValue(1) : TValue(-1);

        this->transform(Kernel<Dim, TValue>::view(localCorner),
                        Kernel<Dim, TValue>::view(globalCorner),
                        buffer);

        for (unsigned axis = 0; axis < Dim; ++axis) {
            rBox.base()[axis] =
                std::min<TValue>(rBox.base()[axis], globalCorner[axis]);
            opposite[axis] =
                std::max<TValue>(opposite[axis], globalCorner[axis]);
        }
    }

    std::transform(opposite.begin(),
                   opposite.end(),
                   rBox.base().begin(),
                   rBox.lengths().begin(),
                   std::minus<TValue>());
}

} // namespace cie::fem
