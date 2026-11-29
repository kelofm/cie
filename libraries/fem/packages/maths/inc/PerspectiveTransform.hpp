#pragma once

// --- Utility Includes ---
#include "packages/macros/inc/typedefs.hpp"
#include "packages/io/inc/Traits.hpp"

// --- FEM Includes ---
#include "packages/utilities/inc/kernel.hpp"
#include "packages/maths/inc/Expression.hpp"


namespace cie::fem::maths {


template <concepts::Numeric TValue, unsigned Dimension>
class PerspectiveTransform;


/// @addtogroup fem
/// @{


/** @brief Expression representing the derivative of @ref PerspectiveTransform.
 *  @details Given the transformation matrix of a @ref PerspectiveTransform "perspective transform" @f$t_{ij}@f$,
 *           in @f$d@f$ dimensions and the input vector @f$x@f$ in homogenized space
 *           @f$\xi = \begin{bmatrix} x^T & 1 \end{bmatrix}^T,
 *           @f$ this class is responsible for computing
 *           @f[
 *              \frac{
 *                  t_{ij} (t_{dk} \xi_k) - t_{dj} (t_{ik} \xi_k)
 *              }{
 *                  (t_{dk} \xi_k)^2
 *              }
 *           @f]
 *           where @f$ i, j \in \{0 \ldots d-1\} @f$ and @f$ k \in \{0 \ldots d\} @f$.
 */
template <concepts::Numeric TValue, unsigned Dimension>
class PerspectiveTransformDerivative : public ExpressionTraits<TValue> {
private:
    using TransformationMatrix = typename Kernel<Dimension,TValue>::dense::template static_matrix<Dimension+1, Dimension+1>;

public:
    static constexpr inline unsigned ParametricDimension = Dimension;

    static constexpr inline unsigned PhysicalDimension = Dimension;

    CIE_DEFINE_CLASS_POINTERS(PerspectiveTransformDerivative)

    using typename ExpressionTraits<TValue>::Span;

    using typename ExpressionTraits<TValue>::ConstSpan;

    using typename ExpressionTraits<TValue>::BufferSpan;

    template <template <class ...> class, class>
    using Rebind = PerspectiveTransformDerivative;

    /// @brief Identity by default.
    PerspectiveTransformDerivative() noexcept;

    /// @brief Evaluate the derivative at the provided point.
    void evaluate(
        ConstSpan in,
        Span out,
        BufferSpan buffer) const;

    /// @brief Get the number of scalar components returned by @ref evaluate.
    static constexpr unsigned size() noexcept;

    static constexpr unsigned bufferSize() noexcept;

    /// @brief Compute the determinant of the perspective transform's jacobian.
    TValue evaluateDeterminant(
        ConstSpan in,
        BufferSpan buffer) const;

    void serialize(
        Ref<cie::io::Traits::SerializerStream> rStream,
        tags::Binary tag = {}) const;

    template <class TStream, class TAllocator>
    static void deserialize(
        Ref<TStream> rStream,
        Ref<PerspectiveTransformDerivative> rInstance,
        Ref<const TAllocator> rAllocator,
        tags::Binary tag = {});

private:
    friend class PerspectiveTransform<TValue,Dimension>;

    /// @brief Construct from a @ref PerspectiveTransform.
    PerspectiveTransformDerivative(Ref<const PerspectiveTransform<TValue,Dimension>> rTransform);

    /// @brief Construct directly from a transformation matrix representing a @ref PerspectiveTransform.
    PerspectiveTransformDerivative(Ref<const TransformationMatrix> rTransformationMatrix) noexcept;

private:
    TransformationMatrix _transformationMatrix;
}; // class PerspectiveTransformDerivative



/** @brief Class representing a perspective transform.
 *  @details Uniquely defines a mapping between any pair of generalized quads.
 *  @note Unfortunately, I haven't found the proper term for quadrilaterals
 *        generalized to arbitrary dimensions, so @a generalized @a quad
 *        will have to do for now.
 */
template <concepts::Numeric TValue, unsigned Dimension>
class PerspectiveTransform : private ExpressionTraits<TValue> {
public:
    static constexpr inline unsigned ParametricDimension = Dimension;

    static constexpr inline unsigned PhysicalDimension = Dimension;

    CIE_DEFINE_CLASS_POINTERS(PerspectiveTransform)

    using TransformationMatrix = typename Kernel<Dimension,TValue>::dense::template static_matrix<Dimension+1, Dimension+1>;

    using typename ExpressionTraits<TValue>::Value;

    using typename ExpressionTraits<TValue>::Span;

    using typename ExpressionTraits<TValue>::ConstSpan;

    using typename ExpressionTraits<TValue>::BufferSpan;

    using Derivative = PerspectiveTransformDerivative<TValue,Dimension>;

    using Inverse = PerspectiveTransform;

    using Point = typename Kernel<Dimension,TValue>::Point;

    template <template <class ...> class, class>
    using Rebind = PerspectiveTransform;

    /// @brief Identity transform by default
    PerspectiveTransform() noexcept;

    /** @brief Perspective transformation from @f$ 2^D @f$ transformed points.
     *
     *  @details The transformation is characterized by how it deforms a cube
     *           defined on @f$ [-1,1]^D @f$.
     *
     *  @details To avoid unintended overlapping transformations, the order of vertices
     *           should match an outer product with smaller spatial indices varying more
     *           frequently. Example in 3D:
     *           @f[ \begin{bmatrix}
     *           -1 &  1 & -1 &  1 & -1 &  1 & -1 &  1 \\
     *           -1 & -1 &  1 &  1 & -1 & -1 &  1 &  1 \\
     *           -1 & -1 & -1 & -1 &  1 &  1 &  1 &  1
     *           \end{bmatrix} @f]
     *
     *  @param transformed Array of the transformed cube's vertices.
     */
    PerspectiveTransform(std::span<const Point> transformed);

    /// @brief Apply the transformation on a vector defined by the provided components.
    void evaluate(
        ConstSpan in,
        Span out,
        BufferSpan buffer) const;

    /// @brief Get the number of scalar components returned by @ref evaluate.
    static constexpr unsigned size() noexcept;

    static constexpr unsigned bufferSize() noexcept;

    /// @brief Construct the inverse transform.
    Inverse makeInverse() const;

    /// @brief Construct the derivative of the perspective transform.
    Derivative makeDerivative() const;

    /// @brief Get the matrix representation of the transformation.
    Ref<const TransformationMatrix> getTransformationMatrix() const noexcept;

    void serialize(
        Ref<cie::io::Traits::SerializerStream> rStream,
        tags::Binary tag = {}) const;

    template <class TStream, class TAllocator>
    static void deserialize(
        Ref<TStream> rStream,
        Ref<PerspectiveTransform> rInstance,
        Ref<const TAllocator> rAllocator,
        tags::Binary tag = {});

private:
    /// @brief Construct from a precomputed transformation matrix.
    PerspectiveTransform(RightRef<TransformationMatrix> rMatrix) noexcept;

    /// @brief Get the matrix representation of the transformation.
    Ref<TransformationMatrix> getTransformationMatrix() noexcept;

    /// @brief Compute the transformation matrix from the homogeneous representation of transformed points.
    /// @param transformed Transformed vertices of the reference cube in the order documented
    ///        in the constructor.
    /// @param[out] rMatrix Transformation matrix to write to.
    static void computeTransformationMatrix(
        std::span<const Point> transformed,
        Ref<TransformationMatrix> rMatrix);

private:
    TransformationMatrix _transformationMatrix;
}; // class PerspectiveTransform


/// @}


} // namespace cie::fem::maths

#include "packages/maths/impl/PerspectiveTransform_impl.hpp"
