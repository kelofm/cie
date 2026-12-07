#pragma once
#ifdef CIE_ENABLE_SYCL

    // --- Utility Includes ---
    #include "packages/concurrency/inc/sycl.hpp"

namespace cie::linalg {

template <class T> class SYCLSpace;

template <class T> class SYCLVector {
public:
    SYCLVector() noexcept = default;

    SYCLVector(DeviceMemory<T>&& rMemory, std::size_t size);

    [[nodiscard]] std::size_t size() const noexcept;

    [[nodiscard]] Ptr<const T> get() const noexcept;

    [[nodiscard]] Ptr<T> get() noexcept;

    [[nodiscard]] Ptr<const T> data() const noexcept;

    [[nodiscard]] Ptr<T> data() noexcept;

private:
    DeviceMemory<T> _pMemory;

    std::size_t _size;
}; // class SYCLVector

template <class T> class SYCLView {
public:
    SYCLView() noexcept = default;

    SYCLView(std::conditional_t<std::is_const_v<T>,
                                Ref<const SYCLVector<std::remove_const_t<T>>>,
                                Ref<SYCLVector<std::remove_const_t<T>>>>
                 rVector) noexcept;

    SYCLView(std::span<T> span) noexcept;

    [[nodiscard]] std::size_t size() const noexcept;

    [[nodiscard]] Ptr<const T> get() const noexcept;

    [[nodiscard]] Ptr<T> get() noexcept
        requires(!std::is_const_v<T>);

    [[nodiscard]] Ptr<const T> data() const noexcept;

    [[nodiscard]] Ptr<T> data() noexcept
        requires(!std::is_const_v<T>);

    [[nodiscard]] operator SYCLView<const T>() const noexcept;

    [[nodiscard]] explicit operator std::span<const T>() const noexcept;

    [[nodiscard]] explicit operator std::span<T>() noexcept
        requires(!std::is_const_v<T>);

private:
    std::span<T> _wrapped;
}; // class SYCLView

template <class T> class SYCLSpace {
public:
    using Vector = SYCLVector<T>;

    using Value = T;

    using VectorView = SYCLView<T>;

    using ConstVectorView = SYCLView<const T>;

    template <class TT> using Rebind = SYCLSpace<TT>;

    SYCLSpace() noexcept = default;

    SYCLSpace(std::shared_ptr<sycl::queue> pQueue);

    [[nodiscard]] static VectorView view(Ref<Vector> rVector) noexcept;

    [[nodiscard]] static ConstVectorView
    view(Ref<const Vector> rVector) noexcept;

    [[nodiscard]] static VectorView view(std::span<Value> span) noexcept;

    [[nodiscard]] static ConstVectorView
    view(std::span<const Value> span) noexcept;

    [[nodiscard]] Value* data(VectorView view) noexcept;

    [[nodiscard]] const Value* data(ConstVectorView view) const noexcept;

    [[nodiscard]] static std::size_t size(ConstVectorView view) noexcept;

    [[nodiscard]] Vector makeVector(std::size_t size) const;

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

    void assign(VectorView target, std::span<const T> source) const;

    void assign(std::span<T> target, ConstVectorView source) const;

    void fill(VectorView target, Value value) const;

    template <class TT> [[nodiscard]] std::shared_ptr<Rebind<TT>> rebind();

    [[nodiscard]] std::shared_ptr<sycl::queue> getQueue() const;

private:
    std::shared_ptr<sycl::queue> _pQueue;

    std::size_t _maxWorkGroupSize;
}; // class SYCLSpace

} // namespace cie::linalg

#endif
