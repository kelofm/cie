#pragma once

// --- Utility Includes ---
#include "packages/types/inc/types.hpp"

// --- STL Includes ---
#include <array>
#include <bit>
#include <concepts>
#include <cstddef>
#include <cstdint>
#include <span>
#include <tuple>
#include <type_traits>
#include <vector>

namespace cie::fem::maths {

/// @brief Read-only, non-owning boolean matrix indicating which ansatz functions are active.
/// @details The matrix has @p Dim axes and is stored as a densely bit-packed contiguous
///          array of 64-bit words. The flat index of an entry is computed row-major with
///          axis 0 varying fastest. Each mask carries the extent of every axis (@p shape)
///          and the global index of its first entry on every axis (@p offset), which allows
///          compact masks over subsets of the complete ansatz index space.
/// @ingroup fem
template <unsigned Dim> class BasisMask {
    public:
    static constexpr unsigned Dimension = Dim;

    using Value = std::size_t;

    using Shape = std::array<Value, Dim>;

    public:
    constexpr BasisMask() noexcept;

    constexpr BasisMask(std::span<const std::uint64_t> words,
                        Ref<const Shape> rShape) noexcept;

    constexpr BasisMask(std::span<const std::uint64_t> words,
                        Ref<const Shape> rShape,
                        Ref<const Shape> rOffset) noexcept;

    /// @brief Number of entries in a matrix with the given shape.
    static constexpr Value entryCount(Ref<const Shape> rShape) noexcept;

    /// @brief Number of 64-bit words required to pack a matrix with the given shape.
    static constexpr Value wordCount(Ref<const Shape> rShape) noexcept;

    constexpr std::span<const std::uint64_t> words() const noexcept;

    constexpr Ref<const Shape> shape() const noexcept;

    constexpr Ref<const Shape> offset() const noexcept;

    /// @brief Number of active (set) entries.
    constexpr Value count() const noexcept;

    constexpr bool empty() const noexcept;

    /// @brief Test an entry given by its local multi-index.
    constexpr bool test(Ref<const Shape> rIndex) const noexcept;

    /// @brief Test an entry given by its local flat index.
    constexpr bool test(Value flatIndex) const noexcept;

    /// @brief Write the global flat indices of all active entries to @p out.
    /// @details Flat indices are computed row-major with respect to @p rBounds,
    ///          using this mask's per-axis offset. Returns false if @p out is too small.
    constexpr bool expand(Ref<const Shape> rBounds,
                          std::span<Value> out) const noexcept;

    /// @brief Invoke @p callback for every active entry.
    /// @details The callback is invoked as @p callback(flatIndex, index), where
    ///          @p flatIndex is the local flat index and @p index is the global
    ///          multi-index (local index plus this mask's offset). Entries are
    ///          visited in ascending local flat-index order.
    template <class TCallback>
    constexpr void forEachActive(TCallback&& callback) const;

    /// @brief Decode a local flat index to its local multi-index.
    static constexpr void
    decode(Value flat, Ref<const Shape> rShape, Ref<Shape> rOut) noexcept;

    /// @brief Set or clear an entry in an externally owned bit-packed array.
    static void set(std::span<std::uint64_t> words,
                    Value flatIndex,
                    bool value = true) noexcept;

    constexpr bool operator==(Ref<const BasisMask> rRhs) const noexcept;

    private:
    static constexpr Value stride(unsigned dimension,
                                  Ref<const Shape> rShape) noexcept;

    static constexpr Value flatIndex(Ref<const Shape> rIndex,
                                     Ref<const Shape> rShape) noexcept;

    private:
    std::span<const std::uint64_t> _words;

    Shape _shape;

    Shape _offset;
}; // class BasisMask

/// @brief Monotonic arena allocating contiguous bit-packed masks.
/// @details Views returned by @ref allocate are invalidated when the arena grows.
///          Callers should consume each mask before allocating the next one, or call
///          @ref reserve beforehand if multiple masks must stay valid simultaneously.
/// @ingroup fem
class BasisMaskArena {
    public:
    /// @brief Allocate and zero @p wordCount contiguous words.
    std::span<std::uint64_t> allocate(std::size_t wordCount);

    /// @brief Make all previously allocated words available for reuse.
    void reset() noexcept;

    /// @brief Release all backing storage.
    void release() noexcept;

    std::size_t size() const noexcept;

    std::size_t capacity() const noexcept;

    void reserve(std::size_t wordCount);

    private:
    std::vector<std::uint64_t> _words;

    std::size_t _offset = 0ul;
}; // class BasisMaskArena

/// @brief Owning storage for a @ref BasisMask.
/// @details This is the owning counterpart of @ref BasisMask. It is used where masks are
///          constructed (cell activity, complete contexts, submask extraction), while the
///          sliceable-expression interface itself only passes non-owning @ref BasisMask views.
/// @ingroup fem
template <unsigned Dim> class BasisMaskStorage {
    public:
    static constexpr unsigned Dimension = Dim;

    using Value = typename BasisMask<Dim>::Value;

    using Shape = typename BasisMask<Dim>::Shape;

    public:
    BasisMaskStorage() noexcept;

    explicit BasisMaskStorage(Ref<const Shape> rShape);

    BasisMaskStorage(Ref<const Shape> rShape, Ref<const Shape> rOffset);

    explicit BasisMaskStorage(Ref<const BasisMask<Dim>> rMask);

    /// @brief Construct a fully active mask.
    static BasisMaskStorage full(Ref<const Shape> rShape,
                                 Ref<const Shape> rOffset = Shape{});

    /// @brief Construct a mask activating the given absolute index ranges.
    /// @details @p rRanges contains @p 2*Dim values, one [begin,end) pair per axis,
    ///          expressed in the same coordinate system as @p rOffset.
    static BasisMaskStorage fromRanges(Ref<const Shape> rShape,
                                       Ref<const Shape> rOffset,
                                       std::span<const Value, 2 * Dim> rRanges);

    /// @brief Extract a sub-mask in the given absolute index box.
    static BasisMaskStorage slice(Ref<const BasisMask<Dim>> rMask,
                                  Ref<const Shape> rOffset,
                                  Ref<const Shape> rShape);

    BasisMask<Dim> view() const noexcept;

    Ref<const Shape> shape() const noexcept;

    Ref<const Shape> offset() const noexcept;

    Value count() const noexcept;

    bool expand(Ref<const Shape> rBounds, std::span<Value> out) const noexcept;

    void setAll() noexcept;

    void clear() noexcept;

    void set(Value flatIndex, bool value = true) noexcept;

    std::span<const std::uint64_t> words() const noexcept;

    std::span<std::uint64_t> words() noexcept;

    bool operator==(Ref<const BasisMask<Dim>> rRhs) const noexcept;

    private:
    std::vector<std::uint64_t> _words;

    Shape _shape;

    Shape _offset;
}; // class BasisMaskStorage

/// @brief Construct a mask with an appended, fully active axis.
/// @param rMask Input mask.
/// @param extent Extent of the appended axis.
/// @param rArena Arena owning the returned mask's bit storage.
/// @ingroup fem
template <unsigned Dim>
BasisMask<Dim + 1> appendActiveAxis(Ref<const BasisMask<Dim>> rMask,
                                    typename BasisMask<Dim>::Value extent,
                                    Ref<BasisMaskArena> rArena);

/// @brief Construct the tensor product of a row and a column mask.
/// @details The first @p Dim axes of the result correspond to @p rColumns and the
///          last @p Dim axes to @p rRows, matching the row-major output convention.
/// @param rRows Row mask.
/// @param rColumns Column mask.
/// @param rArena Arena owning the returned mask's bit storage.
/// @ingroup fem
template <unsigned Dim>
BasisMask<2 * Dim> tensorProduct(Ref<const BasisMask<Dim>> rRows,
                                 Ref<const BasisMask<Dim>> rColumns,
                                 Ref<BasisMaskArena> rArena);

/// @brief Concept satisfied by both @ref BasisMask and @ref BasisMaskStorage.
/// @ingroup fem
template <class T>
concept BasisMaskLike =
    requires(const std::remove_cvref_t<T>& rMask,
             const typename std::remove_cvref_t<T>::Shape& rShape,
             std::span<typename std::remove_cvref_t<T>::Value> out) {
        typename std::remove_cvref_t<T>::Value;
        typename std::remove_cvref_t<T>::Shape;
        { std::remove_cvref_t<T>::Dimension } -> std::convertible_to<unsigned>;
        {
            rMask.words()
        } -> std::convertible_to<std::span<const std::uint64_t>>;
        {
            rMask.shape()
        } -> std::same_as<const typename std::remove_cvref_t<T>::Shape&>;
        {
            rMask.offset()
        } -> std::same_as<const typename std::remove_cvref_t<T>::Shape&>;
        {
            rMask.count()
        } -> std::same_as<typename std::remove_cvref_t<T>::Value>;
        { rMask.expand(rShape, out) } -> std::same_as<bool>;
    }; // concept BasisMaskLike

} // namespace cie::fem::maths

#include "packages/maths/impl/BasisMask_impl.hpp"
