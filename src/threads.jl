# Thread control. R's WGCNA keeps a thread cap in an environment variable and registers
# process clusters for `foreach`; Julia's thread count is fixed at startup, so here the
# cap only limits how many tasks the threaded kernels start. Results never depend on it.

const _THREAD_CAP = Ref(0)      # 0: as many as Julia was started with

"""
    WGCNAnThreads() -> Int

Number of threads the threaded kernels (`cor` and `bicor` with missing data) use by
default. Unlike R this starts at `Threads.nthreads()`, since `julia -t` is already a
request for threads.
"""
WGCNAnThreads() = _THREAD_CAP[] == 0 ? Threads.nthreads() : min(_THREAD_CAP[], Threads.nthreads())

"""
    allowWGCNAThreads(nThreads=nothing)
    enableWGCNAThreads(nThreads=nothing)

Allow up to `nThreads` threads (default: all that Julia has). Julia cannot add threads
while running, so asking for more than `Threads.nthreads()` warns; start `julia -t N`.
"""
function allowWGCNAThreads(nThreads::Union{Nothing,Integer}=nothing)
    avail = Threads.nthreads()
    n = something(nThreads, avail)
    nThreads === nothing || n >= 2 || throw(ArgumentError("nThreads must be at least 2."))
    n > avail && @warn "Requested $n threads but Julia was started with $avail; start it with `julia -t $n`."
    nThreads === nothing && avail == 1 && @warn "Julia was started with one thread; start it with `julia -t auto`."
    _THREAD_CAP[] = n
    n
end
const enableWGCNAThreads = allowWGCNAThreads

"Restrict the threaded kernels to one thread. See [`allowWGCNAThreads`](@ref)."
disableWGCNAThreads() = (_THREAD_CAP[] = 1; nothing)

function _nthreads(nThreads::Integer)
    nThreads < 0 && throw(ArgumentError("nThreads must be non-negative."))
    nThreads == 0 ? WGCNAnThreads() : Int(nThreads)
end

# Run `work(next)` on several tasks, where `next()` hands out 1:n one at a time and then
# 0. Each task calls `work` once, so buffers allocated there are private to it.
function _parallel(work::F, n::Int, nThreads::Integer) where {F}
    counter = Threads.Atomic{Int}(1)
    next = () -> (i = Threads.atomic_add!(counter, 1); i <= n ? i : 0)
    nt = min(_nthreads(nThreads), n)
    if nt <= 1
        work(next)
    else
        @sync for _ in 1:nt
            Threads.@spawn work(next)
        end
    end
    nothing
end

"""
    allocateJobs(nTasks, nWorkers) -> Vector{UnitRange{Int}}

Split `1:nTasks` into `nWorkers` contiguous ranges whose lengths differ by at most one,
longer ones first. Ranges are empty when there are more workers than tasks.
"""
function allocateJobs(nTasks::Integer, nWorkers::Integer)
    nWorkers >= 1 || throw(ArgumentError("nWorkers must be positive."))
    n1, n2 = divrem(Int(nTasks), Int(nWorkers))
    ends = cumsum([n1 + (t <= n2) for t in 1:nWorkers])
    [(t == 1 ? 1 : ends[t - 1] + 1):ends[t] for t in 1:nWorkers]
end

"""
    blockSize(matrixSize; rectangularBlocks=true, maxMemoryAllocation=nothing, overheadFactor=3)

Largest block of a `matrixSize`-column problem whose matrices fit in
`maxMemoryAllocation` bytes (default: the memory now free; R instead probes `malloc`).
"""
function blockSize(matrixSize::Integer; rectangularBlocks::Bool=true,
                   maxMemoryAllocation::Union{Nothing,Real}=nothing, overheadFactor::Real=3)
    entries = something(maxMemoryAllocation, Sys.free_memory()) / 8 / overheadFactor
    min(Int(matrixSize), floor(Int, rectangularBlocks ? entries / matrixSize : sqrt(entries)))
end
