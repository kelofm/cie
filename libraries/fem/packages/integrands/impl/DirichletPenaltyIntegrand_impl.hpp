#pragma once

// --- External Includes ---
#include <Eigen/Dense> // Eigen::Map
#include <algorithm>

// --- FEM Includes ---
#include "packages/integrands/inc/DirichletPenaltyIntegrand.hpp"

// --- Utility Includes ---
#include "packages/io/inc/Serializer.hpp"

namespace cie::fem {

template <maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
DirichletPenaltyLHSIntegrand<TAnsatz, TEmbedding, TCell>::
    DirichletPenaltyLHSIntegrand() noexcept
    : _ansatzSpace()
    , _embedding()
    , _cellInverseTransform()
    , _embeddingJacobian()
    , _penalty(0) {}

template <maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
DirichletPenaltyLHSIntegrand<TAnsatz, TEmbedding, TCell>::
    DirichletPenaltyLHSIntegrand(
        const Value penalty,
        Ref<const TAnsatz> rAnsatzSpace,
        Ref<const TEmbedding> rBoundaryTransform,
        Ref<const CellInverseTransform> rCellInverseTransform)
    : _ansatzSpace(rAnsatzSpace)
    , _embedding(rBoundaryTransform)
    , _cellInverseTransform(rCellInverseTransform)
    , _embeddingJacobian(rBoundaryTransform.makeDerivative())
    , _penalty(penalty) {}

template <maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
void DirichletPenaltyLHSIntegrand<TAnsatz, TEmbedding, TCell>::evaluate(
    ConstSpan in, Span out, BufferSpan buffer) const {
    maths::BasisMaskStorage<ParametricDimension> fullMask(
        this->contextBounds());
    fullMask.setAll();
    const InContext inContext{fullMask.view(), fullMask.view()};
    return this->evaluate(in, out, buffer, inContext);
}

template <maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
void DirichletPenaltyLHSIntegrand<TAnsatz, TEmbedding, TCell>::evaluate(
    ConstSpan in,
    Span out,
    BufferSpan buffer,
    Ref<const InContext> rInContext) const {
    using AnsatzInContext = typename TAnsatz::InContext;
    const AnsatzInContext rowContext{rInContext[0]};
    const AnsatzInContext columnContext{rInContext[1]};
    const unsigned rowCount = _ansatzSpace.size(rowContext);
    const unsigned columnCount = _ansatzSpace.size(columnContext);
    assert(out.size() == rowCount * columnCount);
    assert(this->bufferSize(rInContext) <= buffer.size());

    Ptr<Value> pRowAnsatzBuffer = buffer.data();
    Ptr<Value> pColumnAnsatzBuffer = pRowAnsatzBuffer + rowCount;
    Ptr<Value> pEmbeddingBuffer = pColumnAnsatzBuffer + columnCount;
    Ptr<Value> pCellParametricBuffer =
        pEmbeddingBuffer + TCell::PhysicalDimension;
    Ptr<Value> pNestedBuffer =
        pCellParametricBuffer + TCell::ParametricDimension;
    const Span rowAnsatzBuffer(pRowAnsatzBuffer, rowCount);
    const Span columnAnsatzBuffer(pColumnAnsatzBuffer, columnCount);
    const Span boundaryTransformedBuffer(pEmbeddingBuffer,
                                         TCell::PhysicalDimension);
    const Span cellTransformedBuffer(pCellParametricBuffer,
                                     TCell::ParametricDimension);
    const BufferSpan nestedBuffer(pNestedBuffer, buffer.data() + buffer.size());

    const Value boundaryMeasure =
        std::abs(_embeddingJacobian.evaluateDeterminant(in, nestedBuffer));
    const Value scaledPenalty = boundaryMeasure * _penalty;
    _embedding.evaluate(in, boundaryTransformedBuffer, nestedBuffer);
    _cellInverseTransform.evaluate(
        boundaryTransformedBuffer, cellTransformedBuffer, nestedBuffer);
    _ansatzSpace.evaluate(
        cellTransformedBuffer, rowAnsatzBuffer, nestedBuffer, rowContext);
    _ansatzSpace.evaluate(
        cellTransformedBuffer, columnAnsatzBuffer, nestedBuffer, columnContext);

    using DenseMatrix =
        Eigen::Matrix<Value, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor>;
    using MatrixAdaptor = Eigen::Map<DenseMatrix>;
    MatrixAdaptor rowAdaptor(rowAnsatzBuffer.data(), rowCount, 1);
    MatrixAdaptor columnAdaptor(columnAnsatzBuffer.data(), columnCount, 1);
    MatrixAdaptor lhsAdaptor(out.data(), rowCount, columnCount);
    lhsAdaptor.noalias() =
        rowAdaptor * scaledPenalty * columnAdaptor.transpose();
}

template <maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
unsigned DirichletPenaltyLHSIntegrand<TAnsatz, TEmbedding, TCell>::size()
    const noexcept {
    const unsigned ansatzCount = _ansatzSpace.size();
    return ansatzCount * ansatzCount;
}

template <maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
unsigned DirichletPenaltyLHSIntegrand<TAnsatz, TEmbedding, TCell>::size(
    Ref<const InContext> rInContext) const noexcept {
    using AnsatzInContext = typename TAnsatz::InContext;
    return _ansatzSpace.size(AnsatzInContext{rInContext[0]}) *
           _ansatzSpace.size(AnsatzInContext{rInContext[1]});
}

template <maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
unsigned
DirichletPenaltyLHSIntegrand<TAnsatz, TEmbedding, TCell>::bufferSize() const {
    maths::BasisMaskStorage<ParametricDimension> fullMask(
        this->contextBounds());
    fullMask.setAll();
    const InContext inContext{fullMask.view(), fullMask.view()};
    return this->bufferSize(inContext);
}

template <maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
unsigned DirichletPenaltyLHSIntegrand<TAnsatz, TEmbedding, TCell>::bufferSize(
    Ref<const InContext> rInContext) const noexcept {
    using AnsatzInContext = typename TAnsatz::InContext;
    const AnsatzInContext rowContext{rInContext[0]};
    const AnsatzInContext columnContext{rInContext[1]};
    const unsigned rowCount = _ansatzSpace.size(rowContext);
    const unsigned columnCount = _ansatzSpace.size(columnContext);
    const std::array<unsigned, 4> nestedBufferRequirements{
        _ansatzSpace.bufferSize(rowContext),
        _ansatzSpace.bufferSize(columnContext),
        _embedding.bufferSize(),
        _cellInverseTransform.bufferSize()};
    return rowCount + columnCount + TCell::PhysicalDimension +
           TCell::ParametricDimension +
           *std::max_element(nestedBufferRequirements.begin(),
                             nestedBufferRequirements.end());
}

template <maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
std::array<typename DirichletPenaltyLHSIntegrand<TAnsatz, TEmbedding, TCell>::
               Context::Value,
           DirichletPenaltyLHSIntegrand<TAnsatz, TEmbedding, TCell>::
               ParametricDimension>
DirichletPenaltyLHSIntegrand<TAnsatz, TEmbedding, TCell>::contextBounds()
    const noexcept {
    return _ansatzSpace.contextBounds();
}

template <maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
typename DirichletPenaltyLHSIntegrand<TAnsatz, TEmbedding, TCell>::OutContext
DirichletPenaltyLHSIntegrand<TAnsatz, TEmbedding, TCell>::outContext(
    Ref<const InContext> rInContext, Ref<maths::BasisMaskArena> rArena) const {
    return maths::tensorProduct<ParametricDimension>(
        rInContext[0], rInContext[1], rArena);
}

template <maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
void DirichletPenaltyLHSIntegrand<TAnsatz, TEmbedding, TCell>::serialize(
    Ref<cie::io::Traits::SerializerStream> rStream, tags::Binary) const {
    using BS = cie::io::BinarySerializer;
    BS::serialize(rStream, _ansatzSpace);
    BS::serialize(rStream, _embedding);
    BS::serialize(rStream, _cellInverseTransform);
    BS::serialize(rStream, _penalty);
}

template <maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
template <class TStream, class TAllocator>
void DirichletPenaltyLHSIntegrand<TAnsatz, TEmbedding, TCell>::deserialize(
    Ref<TStream> rStream,
    Ref<DirichletPenaltyLHSIntegrand> rInstance,
    Ref<const TAllocator> rAllocator,
    tags::Binary) {
    using BS = cie::io::BinarySerializer;
    BS::deserialize(rStream, rInstance._ansatzSpace, rAllocator);
    BS::deserialize(rStream, rInstance._embedding, rAllocator);
    BS::deserialize(rStream, rInstance._cellInverseTransform, rAllocator);
    rInstance._embeddingJacobian = rInstance._embedding.makeDerivative();
    BS::deserialize(rStream, rInstance._penalty, rAllocator);
}

template <maths::Expression TDirichlet,
          maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
DirichletPenaltyRHSIntegrand<TDirichlet, TAnsatz, TEmbedding, TCell>::
    DirichletPenaltyRHSIntegrand() noexcept
    : _ansatzSpace()
    , _embedding()
    , _cellInverseTransform()
    , _embeddingJacobian()
    , _dirichletFunctor()
    , _penalty(0) {}

template <maths::Expression TDirichlet,
          maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
DirichletPenaltyRHSIntegrand<TDirichlet, TAnsatz, TEmbedding, TCell>::
    DirichletPenaltyRHSIntegrand(
        Ref<const TDirichlet> rDirichletFunctor,
        const Value penalty,
        Ref<const TAnsatz> rAnsatzSpace,
        Ref<const TEmbedding> rBoundaryTransform,
        Ref<const CellInverseTransform> rCellInverseTransform)
    : _ansatzSpace(rAnsatzSpace)
    , _embedding(rBoundaryTransform)
    , _cellInverseTransform(rCellInverseTransform)
    , _embeddingJacobian(rBoundaryTransform.makeDerivative())
    , _dirichletFunctor(rDirichletFunctor)
    , _penalty(penalty) {}

template <maths::Expression TDirichlet,
          maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
void DirichletPenaltyRHSIntegrand<TDirichlet, TAnsatz, TEmbedding, TCell>::
    evaluate(ConstSpan in, Span out, BufferSpan buffer) const {
    maths::BasisMaskStorage<ParametricDimension> fullMask(
        this->contextBounds());
    fullMask.setAll();
    const InContext inContext{fullMask.view()};
    return this->evaluate(in, out, buffer, inContext);
}

template <maths::Expression TDirichlet,
          maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
void DirichletPenaltyRHSIntegrand<TDirichlet, TAnsatz, TEmbedding, TCell>::
    evaluate(ConstSpan in,
             Span out,
             BufferSpan buffer,
             Ref<const InContext> rInContext) const {
    using AnsatzInContext = typename TAnsatz::InContext;
    const AnsatzInContext ansatzContext{rInContext.front()};
    const unsigned ansatzCount = _ansatzSpace.size(ansatzContext);
    const unsigned stateVariableCount = _dirichletFunctor.size();
    assert(out.size() == ansatzCount * stateVariableCount);
    assert(this->bufferSize(rInContext) <= buffer.size());

    Ptr<Value> pAnsatzBuffer = buffer.data();
    Ptr<Value> pEmbeddingBuffer = pAnsatzBuffer + ansatzCount;
    Ptr<Value> pCellParametricBuffer =
        pEmbeddingBuffer + TCell::PhysicalDimension;
    Ptr<Value> pDirichletBuffer =
        pCellParametricBuffer + TCell::ParametricDimension;
    Ptr<Value> pNestedBuffer = pDirichletBuffer + stateVariableCount;
    const Span ansatzBuffer(pAnsatzBuffer, ansatzCount);
    const Span boundaryTransformedBuffer(pEmbeddingBuffer,
                                         TCell::PhysicalDimension);
    const Span cellTransformedBuffer(pCellParametricBuffer,
                                     TCell::ParametricDimension);
    const Span dirichletBuffer(pDirichletBuffer, stateVariableCount);
    const BufferSpan nestedBuffer(pNestedBuffer, buffer.data() + buffer.size());

    const Value boundaryMeasure =
        std::abs(_embeddingJacobian.evaluateDeterminant(in, nestedBuffer));
    const Value scaledPenalty = boundaryMeasure * _penalty;
    _embedding.evaluate(in, boundaryTransformedBuffer, nestedBuffer);
    _cellInverseTransform.evaluate(
        boundaryTransformedBuffer, cellTransformedBuffer, nestedBuffer);
    _ansatzSpace.evaluate(
        cellTransformedBuffer, ansatzBuffer, nestedBuffer, ansatzContext);
    _dirichletFunctor.evaluate(in, dirichletBuffer, nestedBuffer);

    for (unsigned iStateComponent = 0u; iStateComponent < stateVariableCount;
         ++iStateComponent) {
        const Value dirichlet = dirichletBuffer[iStateComponent];
        std::transform(ansatzBuffer.begin(),
                       ansatzBuffer.end(),
                       out.begin() + iStateComponent * ansatzCount,
                       [scaledPenalty, dirichlet](const Value ansatz) -> Value {
                           return dirichlet * ansatz * scaledPenalty;
                       });
    }
}

template <maths::Expression TDirichlet,
          maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
unsigned
DirichletPenaltyRHSIntegrand<TDirichlet, TAnsatz, TEmbedding, TCell>::size()
    const noexcept {
    return _ansatzSpace.size() * _dirichletFunctor.size();
}

template <maths::Expression TDirichlet,
          maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
unsigned
DirichletPenaltyRHSIntegrand<TDirichlet, TAnsatz, TEmbedding, TCell>::size(
    Ref<const InContext> rInContext) const noexcept {
    using AnsatzInContext = typename TAnsatz::InContext;
    return _ansatzSpace.size(AnsatzInContext{rInContext.front()}) *
           _dirichletFunctor.size();
}

template <maths::Expression TDirichlet,
          maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
unsigned DirichletPenaltyRHSIntegrand<TDirichlet, TAnsatz, TEmbedding, TCell>::
    bufferSize() const {
    maths::BasisMaskStorage<ParametricDimension> fullMask(
        this->contextBounds());
    fullMask.setAll();
    const InContext inContext{fullMask.view()};
    return this->bufferSize(inContext);
}

template <maths::Expression TDirichlet,
          maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
unsigned DirichletPenaltyRHSIntegrand<TDirichlet, TAnsatz, TEmbedding, TCell>::
    bufferSize(Ref<const InContext> rInContext) const noexcept {
    using AnsatzInContext = typename TAnsatz::InContext;
    const AnsatzInContext ansatzContext{rInContext.front()};
    const unsigned ansatzCount = _ansatzSpace.size(ansatzContext);
    const unsigned stateVariableCount = _dirichletFunctor.size();
    const std::array<unsigned, 4> nestedBufferRequirements{
        _dirichletFunctor.bufferSize(),
        _ansatzSpace.bufferSize(ansatzContext),
        _embedding.bufferSize(),
        _cellInverseTransform.bufferSize()};
    return ansatzCount + TCell::PhysicalDimension + TCell::ParametricDimension +
           stateVariableCount +
           *std::max_element(nestedBufferRequirements.begin(),
                             nestedBufferRequirements.end());
}

template <maths::Expression TDirichlet,
          maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
std::array<
    typename DirichletPenaltyRHSIntegrand<TDirichlet,
                                          TAnsatz,
                                          TEmbedding,
                                          TCell>::Context::Value,
    DirichletPenaltyRHSIntegrand<TDirichlet, TAnsatz, TEmbedding, TCell>::
        ParametricDimension>
DirichletPenaltyRHSIntegrand<TDirichlet, TAnsatz, TEmbedding, TCell>::
    contextBounds() const noexcept {
    return _ansatzSpace.contextBounds();
}

template <maths::Expression TDirichlet,
          maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
typename DirichletPenaltyRHSIntegrand<TDirichlet, TAnsatz, TEmbedding, TCell>::
    OutContext
    DirichletPenaltyRHSIntegrand<TDirichlet, TAnsatz, TEmbedding, TCell>::
        outContext(Ref<const InContext> rInContext,
                   Ref<maths::BasisMaskArena> rArena) const {
    return maths::appendActiveAxis<ParametricDimension>(
        rInContext.front(), _dirichletFunctor.size(), rArena);
}

template <maths::Expression TDirichlet,
          maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
void DirichletPenaltyRHSIntegrand<TDirichlet, TAnsatz, TEmbedding, TCell>::
    serialize(Ref<cie::io::Traits::SerializerStream> rStream,
              tags::Binary) const {
    using BS = cie::io::BinarySerializer;
    BS::serialize(rStream, _ansatzSpace);
    BS::serialize(rStream, _embedding);
    BS::serialize(rStream, _cellInverseTransform);
    BS::serialize(rStream, _dirichletFunctor);
    BS::serialize(rStream, _penalty);
}

template <maths::Expression TDirichlet,
          maths::SliceableExpression TAnsatz,
          maths::Expression TEmbedding,
          CellLike TCell>
template <class TStream, class TAllocator>
void DirichletPenaltyRHSIntegrand<TDirichlet, TAnsatz, TEmbedding, TCell>::
    deserialize(Ref<TStream> rStream,
                Ref<DirichletPenaltyRHSIntegrand> rInstance,
                Ref<const TAllocator> rAllocator,
                tags::Binary) {
    using BS = cie::io::BinarySerializer;
    BS::deserialize(rStream, rInstance._ansatzSpace, rAllocator);
    BS::deserialize(rStream, rInstance._embedding, rAllocator);
    BS::deserialize(rStream, rInstance._cellInverseTransform, rAllocator);
    rInstance._embeddingJacobian = rInstance._embedding.makeDerivative();
    BS::deserialize(rStream, rInstance._dirichletFunctor, rAllocator);
    BS::deserialize(rStream, rInstance._penalty, rAllocator);
}

} // namespace cie::fem
