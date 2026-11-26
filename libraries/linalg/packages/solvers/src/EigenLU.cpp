// --- External Includes ---
#include "Eigen/Sparse"
#include "Eigen/SparseLU"

// --- Linalg Includes ---
#include "packages/solvers/inc/EigenLU.hpp"

// --- Utility Includes ---
#include "packages/macros/inc/exceptions.hpp"

// --- STL Includes ---
#include <format>

namespace cie::linalg {

template <class T, class I> struct EigenLU<T, I>::Impl {
    /// @brief Matrix type required by the solver (column major).
    using EigenMatrix = Eigen::SparseMatrix<T, Eigen::ColMajor, I>;

    /// @brief Adaptor for the input matrix, which is provided in row major (CSR) format.
    using EigenAdaptor =
        Eigen::Map<const Eigen::SparseMatrix<T, Eigen::RowMajor, I>>;

    Eigen::SparseLU<EigenMatrix> solver;

    std::vector<T> buffer;

    OptionalRef<mp::ThreadPoolBase> maybeThreads;

    int verbosity;
}; // struct Impl

template <class T, class I> EigenLU<T, I>::EigenLU() = default;

template <class T, class I>
EigenLU<T, I>::EigenLU(EigenLU&&) noexcept = default;

template <class T, class I>
EigenLU<T, I>& EigenLU<T, I>::operator=(EigenLU&&) noexcept = default;

template <class T, class I> EigenLU<T, I>::~EigenLU() = default;

template <class T, class I>
EigenLU<T, I>::EigenLU(CSRView<const T, const I> lhs,
                       OptionalRef<mp::ThreadPoolBase> rMaybeThreads)
    : _pImpl(new Impl) {
    typename Impl::EigenAdaptor lhsAdaptor(lhs.rowCount(),
                                           lhs.columnCount(),
                                           lhs.entries().size(),
                                           lhs.rowExtents().data(),
                                           lhs.columnIndices().data(),
                                           lhs.entries().data());

    // SparseLU requires the input matrix to be stored in column major format.
    const typename Impl::EigenMatrix matrix(lhsAdaptor);

    CIE_BEGIN_EXCEPTION_TRACING
    _pImpl->solver.compute(matrix);
    CIE_END_EXCEPTION_TRACING

    // Check whether the factorization was successful.
    switch (_pImpl->solver.info()) {
    case Eigen::ComputationInfo::NoConvergence:
        CIE_THROW(Exception, "EigenLU failed to factorize the input matrix")
        break;
    case Eigen::ComputationInfo::InvalidInput:
        CIE_THROW(Exception, "Invalid input provided to EigenLU")
        break;
    case Eigen::ComputationInfo::NumericalIssue:
        CIE_THROW(Exception,
                  "EigenLU ran into a numerical issue while factorizing the "
                  "provided matrix")
    case Eigen::ComputationInfo::Success:
        break;
    } // switch solver.info

    _pImpl->buffer.resize(lhs.rowCount(), T(0));
    _pImpl->maybeThreads = rMaybeThreads;
}

template <class T, class I>
void EigenLU<T, I>::product(typename Space::Value inScale,
                            typename Space::ConstVectorView in,
                            typename Space::Value outScale,
                            typename Space::VectorView out) {
    CIE_BEGIN_EXCEPTION_TRACING
    using EigenSpan = Eigen::Map<const Eigen::Matrix<T, Eigen::Dynamic, 1>>;
    using EigenMutableSpan = Eigen::Map<Eigen::Matrix<T, Eigen::Dynamic, 1>>;

    EigenSpan inAdaptor(in.data(), in.size(), 1);
    EigenMutableSpan bufferAdaptor(
        _pImpl->buffer.data(), _pImpl->buffer.size(), 1);
    EigenMutableSpan outAdaptor(out.data(), out.size(), 1);

    if (inScale == static_cast<T>(0)) {
        outAdaptor = _pImpl->solver.solve(inAdaptor);
        DefaultSpace<T>(_pImpl->maybeThreads).scale(out, outScale);
    } else {
        DefaultSpace<T>(_pImpl->maybeThreads).scale(out, inScale);
        bufferAdaptor = _pImpl->solver.solve(inAdaptor);
        DefaultSpace<T>(_pImpl->maybeThreads)
            .add(out, _pImpl->buffer, outScale);
    }
    CIE_END_EXCEPTION_TRACING
}

#define CIE_INSTANTIATE_EIGEN_LU(T, I) template class EigenLU<T, I>;

CIE_INSTANTIATE_EIGEN_LU(float, int)
CIE_INSTANTIATE_EIGEN_LU(double, int)

#undef CIE_INSTANTIATE_EIGEN_LU

} // namespace cie::linalg
