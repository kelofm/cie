#pragma once

// --- Geo Includes ---
#include "packages/primitives/inc/Box.hpp"
#include "packages/clustering/inc/pointCloudBounds.hpp"

// --- Utility Includes ---
#include "packages/types/inc/types.hpp"
#include "packages/stl_extension/inc/OptionalRef.hpp"
#include "packages/concurrency/inc/ThreadPoolBase.hpp"

// --- STL Includes ---
#include <span>
#include <memory>
#include <iosfwd>

namespace cie::io {

struct STLIO {
    template <class TValue, unsigned Dimension> class Input;

    template <class TValue, unsigned Dimension> class Output;
}; // struct STLIO

template <class TValue,
          unsigned Dimension,
          class TAllocator = std::allocator<TValue>>
class STL {
    public:
    STL() noexcept
        : _triangleCount(0ul)
        , _coordinates()
        , _normals() {}

    [[nodiscard]] std::size_t triangleCount() const noexcept {
        return _triangleCount;
    }

    [[nodiscard]] std::span<const TValue> coordinates() const noexcept {
        return _coordinates;
    }

    [[nodiscard]] std::span<const TValue> normals() const noexcept {
        return _normals;
    }

    [[nodiscard]] geo::stack::Box<Dimension, TValue>
    bounds(OptionalRef<mp::ThreadPoolBase> rMaybeThreads = {}) const {
        return geo::pointCloudBounds<TValue, Dimension>(this->coordinates(),
                                                        rMaybeThreads);
    }

    private:
    friend class STLIO::Input<TValue, Dimension>;

    std::size_t _triangleCount;

    std::vector<TValue, TAllocator> _coordinates;

    std::vector<TValue, TAllocator> _normals;
}; // class STL

template <class TValue, unsigned Dimension> class STLIO::Input {
    public:
    Input() noexcept = default;

    Input(Ref<std::istream> rStream);

    ~Input();

    [[nodiscard]] std::size_t triangleCount() const noexcept;

    [[nodiscard]] geo::stack::Box<Dimension, TValue>
    bounds(std::span<const TValue> coordinates,
           OptionalRef<mp::ThreadPoolBase> rMaybeThreads = {}) const;

    template <class TAllocator = std::allocator<TValue>>
    void execute(Ref<STL<TValue, Dimension, TAllocator>> rSTL);

    private:
    struct Impl;
    std::unique_ptr<Impl> _pImpl;
}; // class STLIO::Input

template <class TValue, unsigned Dimension> class STLIO::Output {
    public:
    Output() noexcept = default;

    Output(Ref<std::ostream> rStream);

    ~Output();

    template <class TAllocator = std::allocator<TValue>>
    void execute(Ref<const STL<TValue, Dimension, TAllocator>> rSTL);

    private:
    struct Impl;
    std::unique_ptr<Impl> _pImpl;
}; // class STLIO::Output

} // namespace cie::io
