// --- Linalg Includes ---
#include "packages/solvers/inc/DefaultSpace.hpp"

// --- Utility Includes ---
#include "packages/concurrency/inc/ParallelFor.hpp"
#include "packages/concurrency/inc/ThreadPoolBase.hpp"
#include "packages/macros/inc/checks.hpp"

// --- STL Includes ---
#include <numeric>
#include <algorithm>


namespace cie::linalg {


template <class T>
DefaultSpace<T>::DefaultSpace(OptionalRef<mp::ThreadPoolBase> rMaybeThreads) noexcept
    : _maybeThreads(rMaybeThreads)
{}


template <class T>
DefaultSpace<T>::DefaultSpace(Ref<mp::ThreadPoolBase> rThreads)
    : _maybeThreads(rThreads)
{}


template <class T>
typename DefaultSpace<T>::VectorView
DefaultSpace<T>::view(Ref<Vector> rVector) noexcept {
    return rVector;
}


template <class T>
typename DefaultSpace<T>::ConstVectorView
DefaultSpace<T>::view(Ref<const Vector> rVector) noexcept {
    return rVector;
}


template <class T>
typename DefaultSpace<T>::VectorView
DefaultSpace<T>::view(std::span<Value> span) noexcept {
    return VectorView(span);
}


template <class T>
typename DefaultSpace<T>::ConstVectorView
DefaultSpace<T>::view(std::span<const Value> span) noexcept {
    return ConstVectorView(span);
}


template <class T>
typename DefaultSpace<T>::Value* DefaultSpace<T>::data(VectorView view) noexcept {
    return view.data();
}


template <class T>
const typename DefaultSpace<T>::Value* DefaultSpace<T>::data(ConstVectorView view) const noexcept {
    return view.data();
}


template <class T>
std::size_t
DefaultSpace<T>::size(ConstVectorView view) noexcept {
    return view.size();
}


template <class T>
typename DefaultSpace<T>::Vector
DefaultSpace<T>::makeVector(std::size_t size) {
    return Vector(size);
}


template <class T>
typename DefaultSpace<T>::Value
DefaultSpace<T>::innerProduct(ConstVectorView left, ConstVectorView right) const {
    if (_maybeThreads.has_value()) {
        // Deterministic 2-stage reduction:
        //  1) split the range into fixed-size chunks independent of the thread count,
        //  2) sum the chunk results in chunk order.
        // This keeps the reduction order independent of the number of threads and of
        // work-stealing/scheduling, at the cost of a small serial final reduction.
        constexpr std::size_t chunkSize = 1024ul;
        const std::size_t componentCount = this->size(left);
        const std::size_t chunkCount = (componentCount + chunkSize - 1ul) / chunkSize;

        std::vector<Value> partials(chunkCount, static_cast<Value>(0));
        Ref<std::vector<Value>> rPartials = partials;

        mp::ParallelFor<std::size_t>(_maybeThreads.value())
            .execute(
                chunkCount,
                [left, right, &rPartials, componentCount] (std::size_t iChunk) -> void {
                    const std::size_t begin = iChunk * chunkSize;
                    const std::size_t end = std::min(componentCount, begin + chunkSize);
                    Value sum = static_cast<Value>(0);
                    for (std::size_t iComponent=begin; iComponent<end; ++iComponent)
                        sum += left[iComponent] * right[iComponent];
                    rPartials[iChunk] = sum;
                });

        // Do the second stage in serial and in a fixed order.
        Value output = static_cast<Value>(0);
        for (const Value partial : rPartials)
            output += partial;
        return output;
    } /*if _maybeThreads.has_value()*/ else {
        return std::inner_product(
            left.begin(),
            left.end(),
            right.begin(),
            static_cast<Value>(0));
    } // else
}


template <class T>
void DefaultSpace<T>::scale(VectorView target, ConstVectorView source, Value scale) const {
    const auto job = [target, source, this] (const auto& op) -> void {
        if (_maybeThreads.has_value()) {
            mp::ParallelFor<>(_maybeThreads.value())
                .execute(
                    this->size(target),
                    [target, source, &op] (std::size_t iComponent) -> void {
                        target[iComponent] = op(target[iComponent], source[iComponent]);
                    });
        } else {
            std::transform(
                target.begin(),
                target.end(),
                source.begin(),
                target.begin(),
                op);
        }
    }; // job

    if (scale == static_cast<T>(1))
        job(std::multiplies<T>());
    else if (scale == static_cast<T>(-1))
        job([] (Value left, Value right) -> Value {return -left * right;});
    else
        job([scale] (Value left, Value right) -> Value {return scale * left * right;});
}


template <class T>
void DefaultSpace<T>::scale(VectorView view, Value value) const {
    if (_maybeThreads.has_value()) {
        mp::ParallelFor<>(_maybeThreads.value())
            .execute(
                view,
                [value] (Ref<Value> rComponent) -> void {
                    rComponent *= value;
                });
    } else {
        for (Ref<Value> rComponent : view)
            rComponent *= value;
    }
}


template <class T>
void DefaultSpace<T>::add(VectorView target, ConstVectorView source, Value scale) const {
    const auto job = [&target, &source, this] (auto op) -> void {
        if (_maybeThreads.has_value()) {
            mp::ParallelFor<>(_maybeThreads.value())
                .execute(
                    target.size(),
                    [&op, &target, &source] (std::size_t iComponent) -> void {
                        target[iComponent] = op(target[iComponent], source[iComponent]);
                    });
        } else {
            std::transform(
                target.begin(),
                target.end(),
                source.begin(),
                target.begin(),
                op);
        }
    }; // job

    if (scale == static_cast<Value>(1))
        job([] (Value left, Value right) -> Value {return left + right;});
    else if (scale == static_cast<Value>(-1))
        job([] (Value left, Value right) -> Value {return left - right;});
    else
        job([scale] (Value left, Value right) -> Value {return left + scale * right;});
}


template <class T>
void DefaultSpace<T>::scaleAdd(
    VectorView target,
    Value targetScale,
    ConstVectorView source,
    ConstVectorView diagonal,
    Value sourceScale) const {
        CIE_CHECK(
            target.size() == source.size() && target.size() == diagonal.size(),
            "incompatible array sizes in scaleAdd")
        if (target.empty()) return;

        if (targetScale == static_cast<Value>(0)) {
            if (sourceScale == static_cast<Value>(0)) {
                this->fill(target, static_cast<Value>(0));
                return;
            }

            const auto job = [&] (auto op) -> void {
                if (_maybeThreads.has_value()) {
                    mp::ParallelFor<>(_maybeThreads.value())
                        .execute(
                            target.size(),
                            [&op, target, source, diagonal] (std::size_t iComponent) -> void {
                                target[iComponent] = op(source[iComponent], diagonal[iComponent]);
                            });
                } else {
                    for (std::size_t iComponent=0; iComponent<target.size(); ++iComponent)
                        target[iComponent] = op(source[iComponent], diagonal[iComponent]);
                }
            }; // job

            if (sourceScale == static_cast<Value>(1))
                job([] (Value left, Value right) -> Value {return left * right;});
            else if (sourceScale == static_cast<Value>(-1))
                job([] (Value left, Value right) -> Value {return -left * right;});
            else
                job([sourceScale] (Value left, Value right) -> Value {return sourceScale * left * right;});
        } else if (sourceScale == static_cast<Value>(0)) {
            this->scale(target, targetScale);
        } else {
            const auto job = [&] (auto op) -> void {
                if (_maybeThreads.has_value()) {
                    mp::ParallelFor<>(_maybeThreads.value())
                        .execute(
                            target.size(),
                            [&op, target, source, diagonal] (std::size_t iComponent) -> void {
                                target[iComponent] = op(target[iComponent], source[iComponent], diagonal[iComponent]);
                            });
                } else {
                    for (std::size_t iComponent=0; iComponent<target.size(); ++iComponent)
                        target[iComponent] = op(target[iComponent], source[iComponent], diagonal[iComponent]);
                }
            }; // job

            job([targetScale, sourceScale] (Value left, Value center, Value right) -> Value {
                return targetScale * left + sourceScale * center * right;
            });
        }
}


template <class T>
void DefaultSpace<T>::assign(VectorView target, ConstVectorView source) const {
    if (_maybeThreads.has_value()) {
        mp::ParallelFor<>(_maybeThreads.value())
            .execute(
                target.size(),
                [&target, &source] (std::size_t iComponent) -> void {
                    target[iComponent] = source[iComponent];
                });
    } else {
        std::copy(
            source.begin(),
            source.end(),
            target.begin());
    } // else
}


template <class T>
void DefaultSpace<T>::fill(VectorView view, Value value) const {
    if (_maybeThreads.has_value()) {
        mp::ParallelFor<>(_maybeThreads.value())
            .execute(
                view,
                [value] (Ref<Value> rComponent) -> void {
                    rComponent = value;
                });
    } else {
        std::fill(
            view.begin(),
            view.end(),
            value);
    } // else
}


template <class T>
OptionalRef<mp::ThreadPoolBase> DefaultSpace<T>::getThreads() {
    return _maybeThreads;
}


template class DefaultSpace<std::uint16_t>;
template class DefaultSpace<int>;
template class DefaultSpace<std::size_t>;
template class DefaultSpace<float>;
template class DefaultSpace<double>;


} // namespace cie::linalg
