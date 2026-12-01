#pragma once

// --- FEM Includes ---
#include "packages/maths/inc/Expression.hpp"
#include "packages/numeric/inc/CellBase.hpp"

// --- Utility Includes ---
#include "packages/io/inc/Traits.hpp"

// --- STL Includes ---
#include <array>

namespace cie::fem {

/// @brief Dirichlet penalty contribution to the local left-hand-side matrix.
/// @details Computes
///          @f[
///              N_i \left( \xi \right) p N_j \left(\xi \right)
///          @f]
///          where
///          - @f$ p @f$ is the penalty factor,
///          - @f$ N_i @f$ is the ansatz function related to degree of freedom @f$ i @f$,
///          - @f$ \xi @f$ is the local coordinate within the cell to evaluate at,
///          The first input context selects rows and the second selects columns.
template <maths::SliceableExpression TAnsatzSpace,
          maths::Expression TEmbedding,
          CellLike TCell>
class DirichletPenaltyLHSIntegrand
    : public maths::ExpressionTraits<typename TAnsatzSpace::Value> {
    public:
    static constexpr unsigned ParametricDimension =
        TAnsatzSpace::ParametricDimension;

    using typename maths::ExpressionTraits<typename TAnsatzSpace::Value>::Value;
    using typename maths::ExpressionTraits<Value>::ConstSpan;
    using typename maths::ExpressionTraits<Value>::Span;
    using typename maths::ExpressionTraits<Value>::BufferSpan;

    using Context = typename TAnsatzSpace::Context;
    using InContext = std::array<Context, 2>;
    using OutContext = maths::BasisMask<2 * ParametricDimension>;
    using CellInverseTransform = typename TCell::SpatialTransform::Inverse;

    template <template <class...> class TOtherAllocator, class TOther>
    using Rebind = DirichletPenaltyLHSIntegrand<
        typename TAnsatzSpace::template Rebind<TOtherAllocator, TOther>,
        typename TEmbedding::template Rebind<TOtherAllocator, TOther>,
        TCell>;

    DirichletPenaltyLHSIntegrand() noexcept;

    DirichletPenaltyLHSIntegrand(
        const Value penalty,
        Ref<const TAnsatzSpace> rAnsatzSpace,
        Ref<const TEmbedding> rSpatialTransform,
        Ref<const CellInverseTransform> rCellInverseTransform);

    void evaluate(ConstSpan in, Span out, BufferSpan buffer) const;

    void evaluate(ConstSpan in,
                  Span out,
                  BufferSpan buffer,
                  Ref<const InContext> rInContext) const;

    unsigned size() const noexcept;
    unsigned size(Ref<const InContext> rInContext) const noexcept;
    unsigned bufferSize() const;
    unsigned bufferSize(Ref<const InContext> rInContext) const noexcept;
    std::array<typename Context::Value, ParametricDimension>
    contextBounds() const noexcept;
    OutContext outContext(Ref<const InContext> rInContext,
                          Ref<maths::BasisMaskArena> rArena) const;

    void serialize(Ref<cie::io::Traits::SerializerStream> rStream,
                   tags::Binary tag = {}) const;

    template <class TStream, class TAllocator>
    static void deserialize(Ref<TStream> rStream,
                            Ref<DirichletPenaltyLHSIntegrand> rInstance,
                            Ref<const TAllocator> rAllocator,
                            tags::Binary tag = {});

    private:
    TAnsatzSpace _ansatzSpace;
    TEmbedding _embedding;
    CellInverseTransform _cellInverseTransform;
    typename TEmbedding::Derivative _embeddingJacobian;
    Value _penalty;
}; // class DirichletPenaltyLHSIntegrand

/// @brief Dirichlet penalty contribution to the local right-hand-side vector.
/// @details Computes
///          @f[
///              p N_i \left( \xi \right) u_d \left( x(\xi) \right)
///          @f]
///          - @f$ p @f$ is the penalty factor,
///          - @f$ u_d @f$ is the desired state at global position @f$ x @f$,
///          - @f$ N_i @f$ is the ansatz function related to degree of freedom @f$ i @f$,
///          - @f$ \xi @f$ is the local coordinate within the cell to evaluate at,
///          - @f$ x @f$ is the global coordinate within the cell to evaluate at.
template <maths::Expression TDirichlet,
          maths::SliceableExpression TAnsatzSpace,
          maths::Expression TEmbedding,
          CellLike TCell>
class DirichletPenaltyRHSIntegrand
    : public maths::ExpressionTraits<typename TAnsatzSpace::Value> {
    public:
    static constexpr unsigned ParametricDimension =
        TAnsatzSpace::ParametricDimension;

    using typename maths::ExpressionTraits<typename TAnsatzSpace::Value>::Value;
    using typename maths::ExpressionTraits<Value>::ConstSpan;
    using typename maths::ExpressionTraits<Value>::Span;
    using typename maths::ExpressionTraits<Value>::BufferSpan;

    using Context = typename TAnsatzSpace::Context;
    using InContext = std::array<Context, 1>;
    using OutContext = maths::BasisMask<ParametricDimension + 1>;
    using CellInverseTransform = typename TCell::SpatialTransform::Inverse;

    template <template <class...> class TOtherAllocator, class TOther>
    using Rebind = DirichletPenaltyRHSIntegrand<
        typename TDirichlet::template Rebind<TOtherAllocator, TOther>,
        typename TAnsatzSpace::template Rebind<TOtherAllocator, TOther>,
        typename TEmbedding::template Rebind<TOtherAllocator, TOther>,
        TCell>;

    DirichletPenaltyRHSIntegrand() noexcept;

    DirichletPenaltyRHSIntegrand(
        Ref<const TDirichlet> rDirichletFunctor,
        const Value penalty,
        Ref<const TAnsatzSpace> rAnsatzSpace,
        Ref<const TEmbedding> rSpatialTransform,
        Ref<const CellInverseTransform> rCellInverseTransform);

    void evaluate(ConstSpan in, Span out, BufferSpan buffer) const;

    void evaluate(ConstSpan in,
                  Span out,
                  BufferSpan buffer,
                  Ref<const InContext> rInContext) const;

    unsigned size() const noexcept;
    unsigned size(Ref<const InContext> rInContext) const noexcept;
    unsigned bufferSize() const;
    unsigned bufferSize(Ref<const InContext> rInContext) const noexcept;
    std::array<typename Context::Value, ParametricDimension>
    contextBounds() const noexcept;
    OutContext outContext(Ref<const InContext> rInContext,
                          Ref<maths::BasisMaskArena> rArena) const;

    void serialize(Ref<cie::io::Traits::SerializerStream> rStream,
                   tags::Binary tag = {}) const;

    template <class TStream, class TAllocator>
    static void deserialize(Ref<TStream> rStream,
                            Ref<DirichletPenaltyRHSIntegrand> rInstance,
                            Ref<const TAllocator> rAllocator,
                            tags::Binary tag = {});

    private:
    TAnsatzSpace _ansatzSpace;
    TEmbedding _embedding;
    CellInverseTransform _cellInverseTransform;
    typename TEmbedding::Derivative _embeddingJacobian;
    TDirichlet _dirichletFunctor;
    Value _penalty;
}; // class DirichletPenaltyRHSIntegrand

template <maths::SliceableExpression TAnsatzSpace,
          maths::Expression TEmbedding,
          CellLike TCell,
          concepts::Numeric TValue>
DirichletPenaltyLHSIntegrand<TAnsatzSpace, TEmbedding, TCell>
makeDirichletPenaltyLHSIntegrand(const TValue penalty,
                                 Ref<const TAnsatzSpace> rAnsatzSpace,
                                 Ref<const TEmbedding> rSpatialTransform,
                                 Ref<const TCell> rCell) {
    return DirichletPenaltyLHSIntegrand<TAnsatzSpace, TEmbedding, TCell>(
        penalty,
        rAnsatzSpace,
        rSpatialTransform,
        rCell.makeInverseSpatialTransform());
}

template <maths::Expression TDirichlet,
          maths::SliceableExpression TAnsatzSpace,
          maths::Expression TEmbedding,
          CellLike TCell,
          concepts::Numeric TValue>
DirichletPenaltyRHSIntegrand<TDirichlet, TAnsatzSpace, TEmbedding, TCell>
makeDirichletPenaltyRHSIntegrand(Ref<const TDirichlet> rDirichletFunctor,
                                 const TValue penalty,
                                 Ref<const TAnsatzSpace> rAnsatzSpace,
                                 Ref<const TEmbedding> rSpatialTransform,
                                 Ref<const TCell> rCell) {
    return DirichletPenaltyRHSIntegrand<TDirichlet,
                                        TAnsatzSpace,
                                        TEmbedding,
                                        TCell>(
        rDirichletFunctor,
        penalty,
        rAnsatzSpace,
        rSpatialTransform,
        rCell.makeInverseSpatialTransform());
}

} // namespace cie::fem

#include "packages/integrands/impl/DirichletPenaltyIntegrand_impl.hpp"
