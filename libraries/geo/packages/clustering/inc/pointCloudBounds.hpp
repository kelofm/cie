#pragma once

// --- Geo Includes ---
#include "packages/primitives/inc/Box.hpp"

// --- Utility Includes ---
#include "packages/stl_extension/inc/OptionalRef.hpp"
#include "packages/concurrency/inc/ThreadPoolBase.hpp"

namespace cie::geo {

template <class TValue, unsigned Dimension>
geo::stack::Box<Dimension, TValue>
pointCloudBounds(std::span<const TValue> coordinates,
                 OptionalRef<mp::ThreadPoolBase> rMaybeThreads = {});

} // namespace cie::geo
