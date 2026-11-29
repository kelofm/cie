// --- External Includes ---
#include "Eigen/LU"
#include "Eigen/SVD"

// --- FEM Includes ---
#include "packages/maths/inc/PerspectiveTransform.hpp"
#include "packages/utilities/inc/template_macros.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/checks.hpp"
#include "packages/exceptions/inc/exception.hpp"
#include "packages/macros/inc/exceptions.hpp"

// --- STL Includes ---
#include <array>


namespace cie::fem::maths {


template <concepts::Numeric TValue, unsigned Dimension>
PerspectiveTransform<TValue,Dimension>::PerspectiveTransform(std::span<const Point> transformed)
    : PerspectiveTransform() {
        CIE_OUT_OF_RANGE_CHECK(transformed.size() == (Size(1) << Dimension))

        CIE_BEGIN_EXCEPTION_TRACING
            this->computeTransformationMatrix(
                transformed,
                this->getTransformationMatrix());
        CIE_END_EXCEPTION_TRACING
}


template <concepts::Numeric TValue, unsigned Dimension>
PerspectiveTransformDerivative<TValue,Dimension>::PerspectiveTransformDerivative() noexcept
    : PerspectiveTransformDerivative(TransformationMatrix::makeIdentityMatrix())
{
}


template <concepts::Numeric TValue, unsigned Dimension>
PerspectiveTransformDerivative<TValue,Dimension>::PerspectiveTransformDerivative(Ref<const PerspectiveTransform<TValue,Dimension>> rTransform)
    : PerspectiveTransformDerivative(rTransform.getTransformationMatrix())
{
}


template <concepts::Numeric TValue, unsigned Dimension>
PerspectiveTransformDerivative<TValue,Dimension>::PerspectiveTransformDerivative(Ref<const TransformationMatrix> rTransformationMatrix) noexcept
    : _transformationMatrix(rTransformationMatrix)
{
}

namespace detail {


/// @brief Direct linear transform (DLT) computing the homogeneous matrix of a
///        perspective projection from @f$ 2^D @f$ point correspondences.
template <class TValue, unsigned Dimension>
struct ComputePerspectiveMatrix {
    using Point = typename PerspectiveTransform<TValue,Dimension>::Point;

    using TransformationMatrix =
        typename PerspectiveTransform<TValue,Dimension>::TransformationMatrix;

    static void compute(
        std::span<const Point> transformed,
        Ref<TransformationMatrix> rMatrix) {
            CIE_BEGIN_EXCEPTION_TRACING
                constexpr Size pointCount = Size(1) << Dimension;
                constexpr Size unknownCount =
                    (Dimension + 1) * (Dimension + 1);
                constexpr Size equationCount = Dimension * pointCount;

                using EquationMatrix =
                    Eigen::Matrix<TValue, equationCount, unknownCount>;
                EquationMatrix equations = EquationMatrix::Zero();

                // Each point correspondence x -> y yields D linear equations
                // for the homogeneous matrix T:
                //
                //     y_i (T_D . x) - (T_i . x) = 0
                //
                // where T_i denotes the i-th row of T and x is the reference
                // point in homogeneous coordinates.
                for (Size iPoint=0; iPoint<pointCount; ++iPoint) {
                    std::array<TValue,Dimension+1> reference;
                    for (Size iDimension=0; iDimension<Dimension; ++iDimension)
                        reference[iDimension] =
                            ((iPoint >> iDimension) & 1u)
                                ? static_cast<TValue>(1)
                                : static_cast<TValue>(-1);
                    reference[Dimension] = static_cast<TValue>(1);

                    for (Size iComponent=0; iComponent<Dimension; ++iComponent) {
                        const Size iEquation = iPoint * Dimension + iComponent;
                        const TValue transformedComponent =
                            transformed[iPoint][iComponent];

                        for (Size iDimension=0; iDimension<=Dimension; ++iDimension) {
                            // Denominator row contribution.
                            equations(iEquation,
                                      Dimension * (Dimension + 1) + iDimension) +=
                                transformedComponent * reference[iDimension];

                            // Numerator row contribution.
                            equations(
                                iEquation,
                                iComponent * (Dimension + 1) + iDimension) -=
                                reference[iDimension];
                        } // for iDimension in range(Dimension+1)
                    } // for iComponent in range(Dimension)
                } // for iPoint in range(pointCount)

                // The homogeneous matrix is the right singular vector belonging
                // to the smallest singular value of the equation system.
                Eigen::JacobiSVD<EquationMatrix> svd(
                    equations,
                    Eigen::ComputeFullV);
                const auto solution = svd.matrixV().col(unknownCount - 1);

                for (Size iRow=0; iRow<=Dimension; ++iRow)
                    for (Size iColumn=0; iColumn<=Dimension; ++iColumn)
                        rMatrix(iRow, iColumn) =
                            solution[iRow * (Dimension + 1) + iColumn];
            CIE_END_EXCEPTION_TRACING
    }
}; // struct ComputePerspectiveMatrix


} // namespace detail


template <concepts::Numeric TValue, unsigned Dimension>
PerspectiveTransform<TValue,Dimension>::PerspectiveTransform() noexcept
    : PerspectiveTransform(TransformationMatrix::makeIdentityMatrix())
{
}


template <concepts::Numeric TValue, unsigned Dimension>
PerspectiveTransform<TValue,Dimension>::PerspectiveTransform(RightRef<TransformationMatrix> rMatrix) noexcept
    : _transformationMatrix(std::move(rMatrix))
{
}


template <concepts::Numeric TValue, unsigned Dimension>
void
PerspectiveTransform<TValue,Dimension>::computeTransformationMatrix(
    std::span<const Point> transformed,
    Ref<TransformationMatrix> rMatrix) {
        CIE_BEGIN_EXCEPTION_TRACING
            detail::ComputePerspectiveMatrix<TValue,Dimension>::compute(
                transformed,
                rMatrix);
        CIE_END_EXCEPTION_TRACING
}


template <concepts::Numeric TValue, unsigned Dimension>
typename PerspectiveTransform<TValue,Dimension>::Inverse
PerspectiveTransform<TValue,Dimension>::makeInverse() const {
    CIE_BEGIN_EXCEPTION_TRACING
        return PerspectiveTransform<TValue,Dimension>(
            typename PerspectiveTransform<TValue,Dimension>::TransformationMatrix(this->getTransformationMatrix().wrapped().inverse())
        );
    CIE_END_EXCEPTION_TRACING
}


template <concepts::Numeric TValue, unsigned Dimension>
typename PerspectiveTransform<TValue,Dimension>::Derivative
PerspectiveTransform<TValue,Dimension>::makeDerivative() const {
    return PerspectiveTransformDerivative<TValue,Dimension>(*this);
}


template <concepts::Numeric TValue, unsigned Dimension>
inline Ref<const typename PerspectiveTransform<TValue,Dimension>::TransformationMatrix>
PerspectiveTransform<TValue,Dimension>::getTransformationMatrix() const noexcept {
    return _transformationMatrix;
}


template <concepts::Numeric TValue, unsigned Dimension>
inline Ref<typename PerspectiveTransform<TValue,Dimension>::TransformationMatrix>
PerspectiveTransform<TValue,Dimension>::getTransformationMatrix() noexcept {
    return _transformationMatrix;
}


template <concepts::Numeric TValue, unsigned Dimension>
void PerspectiveTransform<TValue,Dimension>::serialize(
    Ref<cie::io::Traits::SerializerStream> rStream,
    tags::Binary) const {
        cie::io::BinarySerializer::serialize(
            rStream,
            _transformationMatrix.data(),
            _transformationMatrix.size());
}


template <concepts::Numeric TValue, unsigned Dimension>
void PerspectiveTransformDerivative<TValue,Dimension>::serialize(
    Ref<cie::io::Traits::SerializerStream> rStream,
    tags::Binary) const {
        cie::io::BinarySerializer::serialize(
            rStream,
            _transformationMatrix.data(),
            _transformationMatrix.size());
}


CIE_FEM_INSTANTIATE_TEMPLATE(PerspectiveTransformDerivative);


CIE_FEM_INSTANTIATE_TEMPLATE(PerspectiveTransform);


} // namespace cie::fem::maths
