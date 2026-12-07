#pragma once

// --- Utility Includes ---
#include "packages/concurrency/inc/ThreadPoolBase.hpp"
#include "packages/stl_extension/inc/OptionalRef.hpp"

// --- STL Includes ---
#include <vector>
#include <span>

namespace cie::linalg {

template <class T> class DefaultSpace {
public:
    using Value = T;

    using Vector = std::vector<T>;

    using VectorView = std::span<T>;

    using ConstVectorView = std::span<const T>;

    template <class TT> using Rebind = DefaultSpace<TT>;

    constexpr DefaultSpace() noexcept = default;

    DefaultSpace(OptionalRef<mp::ThreadPoolBase> rMaybeThreads) noexcept;

    DefaultSpace(Ref<mp::ThreadPoolBase> rThreads);

    [[nodiscard]] static VectorView view(Ref<Vector> rVector) noexcept;

    [[nodiscard]] static ConstVectorView
    view(Ref<const Vector> rVector) noexcept;

    [[nodiscard]] static VectorView view(std::span<Value> span) noexcept;

    [[nodiscard]] static ConstVectorView
    view(std::span<const Value> span) noexcept;

    [[nodiscard]] Value* data(VectorView view) noexcept;

    [[nodiscard]] const Value* data(ConstVectorView view) const noexcept;

    [[nodiscard]] static std::size_t size(ConstVectorView view) noexcept;

    [[nodiscard]] static Vector makeVector(std::size_t size);

    [[nodiscard]] Value innerProduct(ConstVectorView left,
                                     ConstVectorView right) const;

    void scale(VectorView target, ConstVectorView source, Value scale) const;

    void scale(VectorView view, Value value) const;

    void add(VectorView target, ConstVectorView source, Value scale) const;

    /** @brief Compute @code target = targetScale * target + sourceScale * source * diagonal @endcode
     *  @details If @a targetScale is zero, @a target is not read. If @a sourceScale
     *           is zero, @a source and @a diagonal are not read.
     */
    void scaleAdd(VectorView target,
                  Value targetScale,
                  ConstVectorView source,
                  ConstVectorView diagonal,
                  Value sourceScale) const;

    void assign(VectorView target, ConstVectorView source) const;

    void fill(VectorView view, Value value) const;

    OptionalRef<mp::ThreadPoolBase> getThreads();

    template <class TT> [[nodiscard]] std::shared_ptr<Rebind<TT>> rebind();

private:
    OptionalRef<mp::ThreadPoolBase> _maybeThreads;
}; // class DefaultSpace

} // namespace cie::linalg
