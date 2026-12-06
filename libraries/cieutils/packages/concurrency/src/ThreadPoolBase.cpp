// --- Internal Includes ---
#include "packages/macros/inc/exceptions.hpp"
#include "packages/macros/inc/checks.hpp"
#include "packages/concurrency/inc/ThreadPoolBase.hpp"

// --- STL Includes ---
#include <algorithm>
#include <cstdlib>
#include <iostream>
#include <thread>


namespace cie::mp {


ThreadPoolBase::ThreadPoolBase(Size size) :
    _terminate(false),
    _activeThreads(0),
    _arrivedThreads(0),
    _barrierRequested(false),
    _barrierGeneration(0)
{
    CIE_CHECK(size != 0, "Cannot create thread pool of size 0!")
    CIE_BEGIN_EXCEPTION_TRACING

    // Get number of threads available in the machine
    Size maxNumberOfThreads = ThreadPoolBase::maxNumberOfThreads();
    if (maxNumberOfThreads < size) {
        size = maxNumberOfThreads;
    }

    _activeThreads.store(size, std::memory_order_release);

    // Initialize threads
    _threads.reserve(size);

    for (Size iThread=0; iThread<size; ++iThread) {
        _threads.emplace_back(&ThreadPoolBase::jobScheduler, this);
    }
    CIE_END_EXCEPTION_TRACING
}


ThreadPoolBase::ThreadPoolBase() :
    ThreadPoolBase(ThreadPoolBase::maxNumberOfThreads())
{
}


ThreadPoolBase::~ThreadPoolBase()
{
    terminate();
}


Size ThreadPoolBase::maxNumberOfThreads() noexcept
{
    Size output = std::thread::hardware_concurrency();

    // Limit max number of threads if the environment defines OMP_NUM_THREADS
    const auto p_ompNumThreads = std::getenv("OMP_NUM_THREADS");
    if (p_ompNumThreads) {
        const Size ompNumThreads = std::strtoul(p_ompNumThreads, NULL, 10);
        if (ompNumThreads < 1) {
            std::cerr << "Invalid OMP_NUM_THREADS (" << ompNumThreads << ")";
        } else if (ompNumThreads < output) {
            output = ompNumThreads;
        }
    }

    if (output == 0) {
        output = 1;
    }

    return output;
}


void ThreadPoolBase::barrier()
{
    CIE_BEGIN_EXCEPTION_TRACING
    const Size threadCount = _threads.size();

    // Wait until all workers have left the previous barrier.
    Size active = _activeThreads.load(std::memory_order_acquire);
    while (active != threadCount
           && !_terminate.load(std::memory_order_acquire)) {
        _activeThreads.wait(active);
        active = _activeThreads.load(std::memory_order_acquire);
    }
    if (_terminate.load(std::memory_order_acquire)) return;

    // Announce the barrier. The lock is required so a worker cannot miss the
    // condition variable notification that announces this barrier.
    {
        ScopedLock lock(_mutex);
        _arrivedThreads.store(0, std::memory_order_release);
        _barrierRequested.store(true, std::memory_order_release);
    }
    _jobCondition.notify_all();

    // Wait until every worker has arrived.
    Size arrived = _arrivedThreads.load(std::memory_order_acquire);
    while (arrived != threadCount
           && !_terminate.load(std::memory_order_acquire)) {
        _arrivedThreads.wait(arrived);
        arrived = _arrivedThreads.load(std::memory_order_acquire);
    }
    if (arrived != threadCount) return; // termination requested

    // Release the barrier. Clearing the request before advancing the
    // generation prevents a worker that observes the new generation from
    // immediately re-entering the barrier.
    {
        ScopedLock lock(_mutex);
        _barrierRequested.store(false, std::memory_order_release);
    }
    _barrierGeneration.fetch_add(1, std::memory_order_acq_rel);
    _barrierGeneration.notify_all();
    CIE_END_EXCEPTION_TRACING
}


void ThreadPoolBase::terminate()
{
    {
        // The lock synchronizes with the workers' condition variable predicate.
        ScopedLock lock(_mutex);
        _terminate.store(true, std::memory_order_release);
        _barrierRequested.store(false, std::memory_order_release);
    }

    // Release any workers waiting at a barrier and wake workers waiting for jobs.
    _barrierGeneration.fetch_add(1, std::memory_order_acq_rel);
    _barrierGeneration.notify_all();
    _jobCondition.notify_all();
    _activeThreads.notify_all();
    _arrivedThreads.notify_all();

    for (auto& r_thread : _threads) {
        r_thread.join();
    }

    _threads.clear();
}


void ThreadPoolBase::jobScheduler()
{
    while (true) {
        ThreadPoolBase::Job job = nullptr;
        bool shouldTerminate = false;
        bool shouldBarrier = false;

        {
            Lock lock(_mutex);
            if (_jobs.empty()
                && !_terminate.load(std::memory_order_acquire)
                && !_barrierRequested.load(std::memory_order_acquire)) {
                _jobCondition.wait(
                    lock,
                    [this] {
                        return !_jobs.empty()
                            || _terminate.load(std::memory_order_acquire)
                            || _barrierRequested.load(std::memory_order_acquire);
                    });
            }

            // Got a job? -> strip it!
            if (!_jobs.empty()) {
                job = std::move(_jobs.front());
                _jobs.pop();
            } else if (_terminate.load(std::memory_order_acquire)) {
                shouldTerminate = true;
            } else if (_barrierRequested.load(std::memory_order_acquire)) {
                shouldBarrier = true;
            }
        }

        if (job) {
            job();
            continue;
        }
        if (shouldTerminate) break;
        if (!shouldBarrier) continue;

        // Arrive at the barrier.
        const Size threadCount = _threads.size();
        const Size generation = _barrierGeneration.load(std::memory_order_acquire);
        _activeThreads.fetch_sub(1, std::memory_order_acq_rel);
        const Size arrived =
            _arrivedThreads.fetch_add(1, std::memory_order_acq_rel) + 1;
        if (arrived == threadCount) {
            _arrivedThreads.notify_all();
        }

        // Wait until the master advances the generation.
        Size current = _barrierGeneration.load(std::memory_order_acquire);
        while (current == generation
               && !_terminate.load(std::memory_order_acquire)) {
            _barrierGeneration.wait(current);
            current = _barrierGeneration.load(std::memory_order_acquire);
        }

        // Leave the barrier.
        const Size active =
            _activeThreads.fetch_add(1, std::memory_order_acq_rel) + 1;
        if (active == threadCount) {
            _activeThreads.notify_all();
        }

        if (_terminate.load(std::memory_order_acquire)) break;
    }
}


Size ThreadPoolBase::threadIndex() const
{
    CIE_BEGIN_EXCEPTION_TRACING
    const auto id = std::this_thread::get_id();
    const auto it_end = _threads.cend();
    const auto it_thread = std::find_if(_threads.begin(),
                                        it_end,
                                        [id](const Thread& r_thread)
                                            {return id == r_thread.get_id();});

    CIE_CHECK(it_thread != it_end,
              "Thread " << id << " is not part of the thread pool")

    return std::distance(_threads.begin(), it_thread);
    CIE_END_EXCEPTION_TRACING
}


Ref<const ThreadPoolBase::ThreadContainer> ThreadPoolBase::threads() const
{
    return _threads;
}


Ref<std::ostream> operator<<(Ref<std::ostream> r_stream, Ref<const ThreadPoolBase> r_pool)
{
    return r_stream << "Thread pool of size " << r_pool.size();
}


} // namespace cie::mp
