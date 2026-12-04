#pragma once

// --- Utility Includes ---
#include "packages/macros/inc/exceptions.hpp"
#include "packages/stl_extension/inc/zip.hpp"
#include "packages/macros/inc/logging.hpp"

namespace cie::geo {

template <geo::CubeLike PrimitiveType>
CornerSampler<PrimitiveType>::CornerSampler() {
    CIE_BEGIN_EXCEPTION_TRACING

        typename IndexConverter::Resolution resolution;
        for (auto& r_resolution : resolution)
            r_resolution = 2;

        _p_indexConverter.reset(new IndexConverter(resolution));

    CIE_END_EXCEPTION_TRACING
}

template <geo::CubeLike PrimitiveType>
inline Size CornerSampler<PrimitiveType>::size() const {
    return _p_indexConverter->size();
}

template <geo::CubeLike PrimitiveType>
typename PrimitiveType::Point
CornerSampler<PrimitiveType>::getSamplePoint(const PrimitiveType& r_primitive,
                                             const Size index) const {
    CIE_BEGIN_EXCEPTION_TRACING
        CIE_PROFILE_SCOPE

        auto point = r_primitive.base();

        for (auto&& [r_component, r_index] :
             utils::zip(point, _p_indexConverter->convert(index)))
            r_component += r_index * r_primitive.length();

        return point;

    CIE_END_EXCEPTION_TRACING
}

template <concepts::Box PrimitiveType>
CornerSampler<PrimitiveType>::CornerSampler() {
    CIE_BEGIN_EXCEPTION_TRACING

        typename IndexConverter::Resolution resolution;
        for (auto& r_resolution : resolution)
            r_resolution = 2;

        _p_indexConverter.reset(new IndexConverter(resolution));

    CIE_END_EXCEPTION_TRACING
}

template <concepts::Box PrimitiveType>
inline Size CornerSampler<PrimitiveType>::size() const {
    return _p_indexConverter->size();
}

template <concepts::Box PrimitiveType>
typename PrimitiveType::Point
CornerSampler<PrimitiveType>::getSamplePoint(const PrimitiveType& r_primitive,
                                             const Size index) const {
    CIE_BEGIN_EXCEPTION_TRACING
        CIE_PROFILE_SCOPE

        auto point = r_primitive.base();

        for (auto&& [r_component, r_index, r_length] :
             utils::zip(point,
                        _p_indexConverter->convert(index),
                        r_primitive.lengths()))
            r_component += r_index * r_length;

        return point;

    CIE_END_EXCEPTION_TRACING
}

} // namespace cie::geo
