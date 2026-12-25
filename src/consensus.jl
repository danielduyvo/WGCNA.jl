# Consensus of several data sets (R/consensusCalculations.R, R/consensusTOM.R).
#
# Everything here goes through _combine_block, which reads its inputs entry by entry. Inputs
# in files are memory mapped, so combining many sets does not need them all in memory, and
# R's cache of chunks on disk has no counterpart.

# ---------------------------------------------------------------------------- options

struct ConsensusOptions
    calibration::String
    calibrationQuantile::Float64
    sampleForCalibration::Bool
    sampleForCalibrationFactor::Float64
    consensusQuantile::Float64
    useMean::Bool
    setWeights::Union{Nothing,Vector{Float64}}
    suppressNegativeResults::Bool
    analysisName::String
end

"""
    newConsensusOptions(; calibration="full quantile", calibrationQuantile=0.95,
        sampleForCalibration=true, sampleForCalibrationFactor=1000, consensusQuantile=0,
        useMean=false, setWeights=nothing, suppressNegativeResults=false, analysisName="")

How to combine sets: the `consensusQuantile` quantile of each entry over sets (0 is the
minimum), or the mean, weighted by `setWeights`, with `useMean`.

First, `calibration` makes sets comparable: `"full quantile"` normalizes them to a common
distribution, `"single quantile"` raises all but the first to the power that makes their
`calibrationQuantile` agree, estimated from a sample of entries unless
`sampleForCalibration=false`, and `"none"` does nothing. `analysisName` replaces `%a` in file names.
"""
function newConsensusOptions(; calibration::AbstractString="full quantile", calibrationQuantile::Real=0.95,
        sampleForCalibration::Bool=true, sampleForCalibrationFactor::Real=1000, consensusQuantile::Real=0,
        useMean::Bool=false, setWeights=nothing, suppressNegativeResults::Bool=false, analysisName::AbstractString="")
    calibration in ("full quantile", "single quantile", "none") || throw(ArgumentError(
        "calibration must be \"full quantile\", \"single quantile\" or \"none\", not \"$calibration\"."))
    0 <= consensusQuantile <= 1 || throw(ArgumentError("'consensusQuantile' must be between 0 and 1."))
    0 < calibrationQuantile < 1 || throw(ArgumentError("'calibrationQuantile' must be between 0 and 1."))
    setWeights === nothing || all(isfinite, setWeights) || throw(ArgumentError("Entries of 'setWeights' must all be finite."))
    ConsensusOptions(calibration, calibrationQuantile, sampleForCalibration, sampleForCalibrationFactor, consensusQuantile,
                     useMean, setWeights === nothing ? nothing : collect(Float64, setWeights), suppressNegativeResults, analysisName)
end

struct ConsensusTree
    consensusOptions::ConsensusOptions
    inputs::Vector{Union{String,ConsensusTree}}
    analysisName::Union{Nothing,String}
end

"""
    newConsensusTree(inputs; consensusOptions=newConsensusOptions(), analysisName=nothing)

A consensus of `inputs`, each the name of a data set or another consensus tree.
"""
newConsensusTree(inputs; consensusOptions::ConsensusOptions=newConsensusOptions(), analysisName=nothing) =
    isempty(inputs) ? throw(ArgumentError("A consensus tree needs at least one input.")) :
    ConsensusTree(consensusOptions, collect(Union{String,ConsensusTree}, inputs), analysisName)

"""
    consensusTreeInputs(consensusTree; flatten=true)

Names of the data sets that enter a consensus tree. Without `flatten`, the inputs of each
subtree are a vector of their own (flat inside, as in R).
"""
consensusTreeInputs(tree::ConsensusTree; flatten::Bool=true) = flatten ?
    String[s for i in tree.inputs for s in (i isa String ? (i,) : consensusTreeInputs(i))] :
    [i isa String ? i : consensusTreeInputs(i) for i in tree.inputs]

struct CorrelationOptions
    corType::String
    maxPOutliers::Float64
    quickCor::Float64
    pearsonFallback::String
    cosineCorrelation::Bool
    corFnc::Any
    corOptions::NamedTuple
    nThreads::Int
end

"""
    newCorrelationOptions(; corType="pearson", maxPOutliers=0.05, quickCor=0,
        pearsonFallback="individual", cosineCorrelation=false, nThreads=0, corFnc, corOptions)

Correlation options for [`newNetworkOptions`](@ref). `corFnc` and `corOptions`, used for
eigengene correlations, follow from the other arguments unless given.
"""
function newCorrelationOptions(; corType::AbstractString="pearson", maxPOutliers::Real=0.05, quickCor::Real=0,
        pearsonFallback::AbstractString="individual", cosineCorrelation::Bool=false, nThreads::Integer=0,
        corFnc=corType == "bicor" ? "bicor" : "cor", corOptions=nothing)
    _check_cor_type(corType)
    0 <= maxPOutliers <= 1 || throw(ArgumentError("maxPOutliers must be between 0 and 1."))
    quickCor >= 0 || throw(ArgumentError("quickCor must not be negative."))
    nThreads >= 0 || throw(ArgumentError("nThreads must not be negative."))
    pearsonFallback in ("none", "individual", "all") ||
        throw(ArgumentError("pearsonFallback must be \"none\", \"individual\" or \"all\"."))
    basic = (cosine=cosineCorrelation, quick=quickCor, nThreads=nThreads)
    o = corOptions !== nothing ? corOptions : corType == "bicor" ? (; basic..., maxPOutliers, pearsonFallback) : basic
    CorrelationOptions(corType, maxPOutliers, quickCor, pearsonFallback, cosineCorrelation, corFnc, o, nThreads)
end

struct NetworkOptions
    correlationOptions::CorrelationOptions
    replaceMissingAdjacencies::Bool
    power::Float64
    networkType::String
    TOMType::String
    TOMDenom::String
    suppressTOMForZeroAdjacencies::Bool
    suppressNegativeTOM::Bool
end

"""
    newNetworkOptions(; correlationOptions=newCorrelationOptions(), replaceMissingAdjacencies=true,
        power=6, networkType="signed hybrid", checkPower=true, TOMType="signed", TOMDenom="mean",
        suppressTOMForZeroAdjacencies=false, suppressNegativeTOM=false)

Network options of one data set. The defaults differ from those of [`blockwiseModules`](@ref).
"""
function newNetworkOptions(; correlationOptions::CorrelationOptions=newCorrelationOptions(),
        replaceMissingAdjacencies::Bool=true, power::Real=6, networkType::AbstractString="signed hybrid",
        checkPower::Bool=true, TOMType::AbstractString="signed", TOMDenom::AbstractString="mean",
        suppressTOMForZeroAdjacencies::Bool=false, suppressNegativeTOM::Bool=false)
    checkPower && !(1 <= power <= 50) && throw(ArgumentError("power must be between 1 and 50."))
    o = NetworkOptions(correlationOptions, replaceMissingAdjacencies, power, networkType, TOMType, TOMDenom,
                       suppressTOMForZeroAdjacencies, suppressNegativeTOM)
    _tom_options(o)
    o
end

_tom_options(o::NetworkOptions) = (c = o.correlationOptions; _tom_options(; c.corType, c.maxPOutliers, c.quickCor,
    c.pearsonFallback, c.cosineCorrelation, o.networkType, o.TOMType, o.TOMDenom, o.replaceMissingAdjacencies,
    o.suppressTOMForZeroAdjacencies, o.suppressNegativeTOM))
_with_power(o::NetworkOptions, power) =
    NetworkOptions((f === :power ? Float64(power) : getfield(o, f) for f in fieldnames(NetworkOptions))...)

# Options for each of the named sets: one for all, a MultiData looked up by name if it has
# all the names, or one per set in order.
_networks(o::NetworkOptions, names) = fill(o, length(names))
function _networks(o, names)
    v = o isa MultiData ? data(o) : collect(o)
    all(x -> x isa NetworkOptions, v) || throw(ArgumentError(
        "'networkOptions' must come from newNetworkOptions, or be a MultiData or vector of such options, one per set."))
    o isa MultiData && issubset(names, o.names) && return NetworkOptions[v[findfirst(==(n), o.names)] for n in names]
    length(v) == length(names) || throw(ArgumentError("There must be one 'networkOptions' for each of the $(length(names)) sets."))
    Vector{NetworkOptions}(v)
end

# Correlation of genes with eigengenes, or of eigengenes, as the options say. R means to take
# absolute values in unsigned networks, but tests for "signed" within the type's name, which
# "unsigned" contains. So it never does, and neither does this.
function _network_cor(o::NetworkOptions, x, y=nothing; weights=nothing)
    c = o.correlationOptions
    f = _pairwise(_cor_function(c.corFnc))
    y === nothing && return f(x; c.corOptions...)
    weights === nothing || c.corFnc == "bicor" ? f(x, y; c.corOptions...) : f(x, y; weights_x=weights, c.corOptions...)
end

# ---------------------------------------------------------------------------- one block

# stats::quantile(v, p, type = 8)
function _quantile_type8(v, p)
    any(isnan, v) && throw(ArgumentError("Data to be calibrated contain missing values."))
    n = length(v)
    n > 0 || throw(ArgumentError("There are no data to calibrate."))
    h = 1 / 3 + p * (n + 1 / 3)
    j = floor(Int, h + 4eps())
    h -= j
    abs(h) < 4eps() && (h = 0.0)
    lo, hi = clamp(j, 1, n), clamp(j + 1, 1, n)
    s = partialsort!(collect(Float64, v), lo:hi)
    s[1] == s[end] ? s[1] : (1 - h) * s[1] + h * s[end]
end

_power(x, p) = p == 1 ? x : x < 0 && !isinteger(p) ? NaN : x^p

# Quantile of the first `m` entries of `r`, which are sorted by insertion: there are few sets.
function _small_quantile!(r, m, p)
    m == 0 && return NaN
    for i in 2:m
        x, j = r[i], i - 1
        while j >= 1 && r[j] > x
            r[j + 1] = r[j]
            j -= 1
        end
        r[j + 1] = x
    end
    h = (m - 1) * p
    j = floor(Int, h)
    j + 1 >= m ? r[m] : r[j + 1] + (h - j) * (r[j + 2] - r[j + 1])
end

# Combine equally long vectors, raised to `powers`, into one. Also counts, for each input,
# the entries not above the consensus.
function _combine(xs, powers, o::ConsensusOptions)
    n, k = length(xs[1]), length(xs)
    weights = something(o.setWeights, ones(k))
    length(weights) == k || throw(ArgumentError("Length of 'setWeights' must equal the number of sets."))
    weights = weights ./ sum(weights)
    out, counts = Vector{Float64}(undef, n), zeros(Int, k)
    step = 1024
    B, row = Matrix{Float64}(undef, step, k), Vector{Float64}(undef, k)
    for start in 1:step:n
        m = min(step, n - start + 1)
        for s in 1:k
            _fill_powers!(view(B, 1:m, s), xs[s], start - 1, powers[s])
        end
        @inbounds for i in 1:m
            v = NaN
            if k == 1
                v = B[i, 1]
            elseif o.useMean
                top = bottom = 0.0
                for s in 1:k
                    isnan(B[i, s]) || (top += B[i, s] * weights[s]; bottom += weights[s])
                end
                v = any(isnan, view(B, i, :)) ? top / bottom : top      # weights sum to 1
            elseif o.consensusQuantile == 0
                for s in 1:k
                    b = B[i, s]
                    (isnan(v) || b < v) && (v = b)
                end
            else
                c = 0
                for s in 1:k
                    isnan(B[i, s]) || (row[c += 1] = B[i, s])
                end
                v = _small_quantile!(row, c, o.consensusQuantile)
            end
            for s in 1:k
                counts[s] += B[i, s] <= v
            end
            out[start + i - 1] = o.suppressNegativeResults && v < 0 ? 0.0 : v
        end
    end
    out, counts
end
function _fill_powers!(b, x, offset, p)
    if p == 1
        @inbounds for i in eachindex(b)
            b[i] = x[offset + i]
        end
    else
        @inbounds for i in eachindex(b)
            b[i] = _power(x[offset + i], p)
        end
    end
end

# Calibrate the sets' values for one block and combine them. `calibrated(s)` gives the values
# of set `s` that entered the consensus.
function _combine_block(xs, o::ConsensusOptions, rng; useDiskCache::Bool=false, cacheDir=".")
    n, k = length(xs[1]), length(xs)
    allequal(length.(xs)) || throw(ArgumentError("Argument dimensions are not consistent."))
    powers, sample, samples = ones(k), Int[], zeros(0, 0)
    files = String[]
    try
        if o.calibration == "single quantile"
            q = o.calibrationQuantile
            if o.sampleForCalibration
                sample = r_sample(rng, n, floor(Int, min(o.sampleForCalibrationFactor / min(q, 1 - q), n)))
                samples = reduce(hcat, [x[sample] for x in xs])
            end
            at = [_quantile_type8(isempty(sample) ? x : view(samples, :, s), q) for (s, x) in enumerate(xs)]
            powers[2:end] .= log(at[1]) ./ log.(view(at, 2:k))
        elseif o.calibration == "full quantile" && k > 1
            xs = map(xs) do x
                useDiskCache || return collect(Float64, x)
                push!(files, tempname(cacheDir; cleanup=false))
                y = open(io -> Mmap.mmap(io, Vector{Float64}, n), files[end], "w+")
                copyto!(y, x)
            end
            _quantile_normalize!(xs)
        end
        values, counts = _combine(xs, powers, o)
        calibrated = s -> powers[s] == 1 ? collect(Float64, xs[s]) : _power.(xs[s], powers[s])
        (; values, counts, sample, samples, calibrated)
    finally
        foreach(rm, files)          # a mapped file stays readable until it is unmapped
    end
end

# ---------------------------------------------------------------------------- blockwise data

_as_blocks(x::BlockwiseData) = x
_as_blocks(x::AbstractArray{<:Real}) = newBlockwiseData([x])
_as_blocks(x) = throw(ArgumentError("Data to combine must be numeric arrays or BlockwiseData, not $(typeof(x))."))

# Values of block `b` as a vector, without copying if possible.
_block_values(x::BlockwiseData, b) = x.external ? _map_block(x.fileNames[b], x.lengths[b]) : _flat(x.data[b])
_flat(x::Array{Float64}) = vec(x)
_flat(x) = vec(collect(Float64, x))

function _map_block(file, n)
    open(file) do io
        T, dims = _read_header(io, file)
        prod(dims; init=1) == n || throw(ArgumentError("File \"$file\" does not have the expected $n entries."))
        T == Float64 && n > 0 && Base.ENDIAN_BOM == 0x04030201 ? Mmap.mmap(io, Vector{Float64}, n) :
            vec(collect(Float64, read!(io, Array{T}(undef, dims))))
    end
end

_named_sets(x::MultiData) = x.names, data(x)
_named_sets(x::NamedTuple) = collect(String, string.(keys(x))), collect(Any, values(x))
_named_sets(x::AbstractVector{<:Pair}) = String[first(p) for p in x], Any[last(p) for p in x]
_named_sets(x::AbstractVector) = ["Set_$i" for i in eachindex(x)], x

# Take a file name for output, refusing one that is already an input or output of this run.
function _claim!(taken, file)
    path = abspath(file)
    path in taken && throw(ArgumentError(
        "File \"$file\" would be used twice. Use the tags %b, %a and %s, and give consensus trees different analysis names."))
    push!(taken, path)
    file
end

function _consensus_calculation(names, inputs::Vector{BlockwiseData}, o::ConsensusOptions, rng, taken; analysisName=o.analysisName,
        positions, blockNumbers, saveCalibrated, calibratedPattern, save, pattern, getSamples, useDiskCache, cacheDir, verbose, indent)
    getSamples && !(o.sampleForCalibration && o.calibration == "single quantile") && throw(ArgumentError(
        "Calibration samples can only be returned with calibration=\"single quantile\" and sampleForCalibration=true."))
    allequal(x.lengths for x in inputs) || throw(ArgumentError("Argument dimensions are not consistent."))
    save && !occursin("%b", pattern) && throw(ArgumentError(
        "File name for consensus data must contain the tag %b, which is replaced by the block number."))
    k = length(inputs)
    counts, samples = zeros(Int, k), NamedTuple[]
    out, calibrated = nothing, Vector{Union{Nothing,BlockwiseData}}(nothing, k)
    saveCalibrated = saveCalibrated && o.calibration != "none"
    for (b, number) in zip(positions, blockNumbers)
        verbose > 1 && println("  "^indent, "..Working on block ", number, ".")
        shape = inputs[1].attributes === nothing ? (inputs[1].lengths[b],) : inputs[1].attributes[b].size
        r = _combine_block([_block_values(x, b) for x in inputs], o, rng; useDiskCache, cacheDir)
        counts .+= r.counts
        getSamples && push!(samples, (sampleIndex=r.sample, dataSamples=r.samples))
        add(to, values, external, file) = mergeBlockwiseData(to, newBlockwiseData([reshape(values, shape)]; external=external,
            fileNames=external ? [_claim!(taken, file)] : nothing, metaData=[inputs[1].metaData[b]]))
        if saveCalibrated
            for s in 1:k
                calibrated[s] = add(calibrated[s], r.calibrated(s), true,
                                    _process_file_name(calibratedPattern, s, names[s], number; analysis=analysisName))
            end
        end
        out = add(out, r.values, save, _process_file_name(pattern, "", "", number; analysis=analysisName))
    end
    (consensusData=out, nSets=k, saveCalibratedIndividualData=saveCalibrated,
     calibratedIndividualData=saveCalibrated ? Vector{BlockwiseData}(calibrated) : nothing,
     calibrationSamples=getSamples ? samples : nothing, originCount=counts, consensusOptions=o)
end

function _use_blocks(useBlocks, n)
    b = useBlocks === nothing ? collect(1:n) : useBlocks isa Integer ? [Int(useBlocks)] : collect(Int, useBlocks)
    isempty(b) && throw(ArgumentError("'useBlocks' must not be empty."))
    allunique(b) || throw(ArgumentError("Entries of 'useBlocks' must be unique."))
    all(in(1:n), b) || throw(ArgumentError("All entries of 'useBlocks' must be valid blocks."))
    b
end
_input_files(inputs) = Set{String}(abspath(f) for x in inputs for f in x.fileNames)

"""
    consensusCalculation(individualData, consensusOptions; useBlocks=nothing, randomSeed=nothing,
        saveCalibratedIndividualData=false,
        calibratedIndividualDataFilePattern="calibratedIndividualData-%a-Set%s-Block%b.blk",
        saveConsensusData=nothing, consensusDataFileNames="consensusData-%a-Block%b.blk",
        getCalibrationSamples=false, useDiskCache=false, cacheDir=".", verbose=1)
        -> (consensusData, nSets, saveCalibratedIndividualData, calibratedIndividualData,
            calibrationSamples, originCount, consensusOptions)

Combine sets entry by entry as [`newConsensusOptions`](@ref) says. `individualData` is a
[`MultiData`](@ref) or vector of equally sized arrays or [`BlockwiseData`](@ref);
`consensusData` is a `BlockwiseData`, saved to files if the input was, unless
`saveConsensusData` says otherwise. `originCount` counts, for each set, the entries that are
not above the consensus. In file names `%b`, `%a`, `%s` and `%N` stand for the block, the
analysis name, and the number and name of the set.

Memory beyond the inputs and the result is small, except for `"full quantile"`: that needs a
copy of a block of every set, on disk in `cacheDir` with `useDiskCache`, and sorts it,
O(n log n).
"""
function consensusCalculation(individualData, consensusOptions::ConsensusOptions; useBlocks=nothing,
        randomSeed::Union{Nothing,Integer,RRNG}=nothing, saveCalibratedIndividualData::Bool=false,
        calibratedIndividualDataFilePattern::AbstractString="calibratedIndividualData-%a-Set%s-Block%b.blk",
        saveConsensusData::Union{Nothing,Bool}=nothing, consensusDataFileNames::AbstractString="consensusData-%a-Block%b.blk",
        getCalibrationSamples::Bool=false, useDiskCache::Bool=false, cacheDir::AbstractString=".", verbose::Integer=1,
        indent::Integer=0)
    names, sets = _named_sets(individualData)
    inputs = BlockwiseData[_as_blocks(x) for x in sets]
    isempty(inputs) && throw(ArgumentError("No data given."))
    blocks = _use_blocks(useBlocks, BD_nBlocks(inputs[1]))
    _consensus_calculation(names, inputs, consensusOptions, _as_rrng(something(randomSeed, _random_seed())), _input_files(inputs);
        positions=blocks, blockNumbers=blocks, saveCalibrated=saveCalibratedIndividualData,
        calibratedPattern=calibratedIndividualDataFilePattern, save=something(saveConsensusData, inputs[1].external),
        pattern=consensusDataFileNames, getSamples=getCalibrationSamples, useDiskCache, cacheDir, verbose, indent)
end

function _find_set(names, name)
    i = findfirst(==(name), names)
    i === nothing ? throw(ArgumentError("Element '$name' is not among names of 'individualData'.")) : i
end

"""
    hierarchicalConsensusCalculation(individualData, consensusTree; useBlocks=nothing,
        randomSeed=nothing, saveConsensusData=true, keepIntermediateResults=false, ...)

[`consensusCalculation`](@ref) following a [`newConsensusTree`](@ref): inputs that are trees
are calculated first. `individualData` must be named (a [`MultiData`](@ref), a `NamedTuple`
or a vector of `name => data`). The other options are those of `consensusCalculation`. With
`keepIntermediateResults` the result has a component `inputs` too; otherwise the files of
intermediate results are deleted.

Trees without an analysis name are named by position, such as `Input.2` or `Input.2.1`; R
cannot save those. `useBlocks` works, while R ignores it here.
"""
function hierarchicalConsensusCalculation(individualData, consensusTree::ConsensusTree; useBlocks=nothing,
        randomSeed::Union{Nothing,Integer,RRNG}=nothing, saveCalibratedIndividualData::Bool=false,
        calibratedIndividualDataFilePattern::AbstractString="calibratedIndividualData-%a-Set%s-Block%b.blk",
        saveConsensusData::Bool=true, consensusDataFileNames::AbstractString="consensusData-%a-Block%b.blk",
        getCalibrationSamples::Bool=false, keepIntermediateResults::Bool=false, useDiskCache::Bool=false,
        cacheDir::AbstractString=".", verbose::Integer=1, indent::Integer=0)
    individualData isa AbstractVector && !(eltype(individualData) <: Pair) &&
        throw(ArgumentError("'individualData' must have names."))
    names, sets = _named_sets(individualData)
    used = [_find_set(names, n) for n in consensusTreeInputs(consensusTree)]
    inputs = Dict(names[i] => _as_blocks(sets[i]) for i in used)
    blocks = _use_blocks(useBlocks, BD_nBlocks(inputs[names[used[1]]]))
    if useBlocks !== nothing
        inputs = Dict(n => BlockwiseData(x.external, x.external ? x.data : x.data[blocks],
            x.external ? x.fileNames[blocks] : x.fileNames, x.lengths[blocks],
            x.attributes === nothing ? nothing : x.attributes[blocks], x.metaData[blocks]) for (n, x) in inputs)
    end
    rng, taken = _as_rrng(something(randomSeed, _random_seed())), _input_files(values(inputs))
    function calculate(tree, default, prefix)
        parts = map(enumerate(tree.inputs)) do (i, x)
            x isa String && return x
            label = "$prefix.$i"
            calculate(x, label, label)
        end
        own = something(tree.analysisName, isempty(tree.consensusOptions.analysisName) ? default : tree.consensusOptions.analysisName)
        r = _consensus_calculation([x isa String ? x : "$prefix.$i" for (i, x) in enumerate(tree.inputs)],
            BlockwiseData[x isa String ? inputs[x] : x.consensusData for x in parts], tree.consensusOptions, rng, taken;
            analysisName=own, positions=eachindex(blocks), blockNumbers=blocks, saveCalibrated=saveCalibratedIndividualData,
            calibratedPattern=calibratedIndividualDataFilePattern, save=saveConsensusData, pattern=consensusDataFileNames,
            getSamples=getCalibrationSamples, useDiskCache, cacheDir, verbose=verbose - 1, indent=indent + 1)
        keepIntermediateResults && return merge(r, (inputs=collect(Any, parts),))
        foreach(x -> x isa String || BD_checkAndDeleteFiles(x.consensusData), parts)
        r
    end
    calculate(consensusTree, "", "Input")
end

"""
    simpleConsensusCalculation(individualData, consensusOptions)

Entry-by-entry consensus of a vector or [`MultiData`](@ref) of equally sized arrays (or
numbers), without calibration.
"""
function simpleConsensusCalculation(individualData, consensusOptions::ConsensusOptions)
    xs = _named_sets(individualData)[2]
    isempty(xs) && throw(ArgumentError("No data given."))
    allequal(size.(xs)) || throw(ArgumentError("Argument dimensions are not consistent."))
    first(xs) isa Real && return _combine([[Float64(x)] for x in xs], ones(length(xs)), consensusOptions)[1][1]
    reshape(_combine([_flat(x) for x in xs], ones(length(xs)), consensusOptions)[1], size(xs[1]))
end

"""
    simpleHierarchicalConsensusCalculation(individualData, consensusTree)

[`simpleConsensusCalculation`](@ref) following a [`newConsensusTree`](@ref). `individualData`
must be named, as for [`hierarchicalConsensusCalculation`](@ref).
"""
function simpleHierarchicalConsensusCalculation(individualData, consensusTree::ConsensusTree)
    individualData isa AbstractVector && !(eltype(individualData) <: Pair) &&
        throw(ArgumentError("'individualData' must have names."))
    names, sets = _named_sets(individualData)
    calculate(x::String) = sets[_find_set(names, x)]
    calculate(x::ConsensusTree) = simpleConsensusCalculation([calculate(i) for i in x.inputs], x.consensusOptions)
    calculate(consensusTree)
end

# ---------------------------------------------------------------------------- overlaps

function _lower_triangle(M)
    n = size(M, 1)
    v, k = Vector{Float64}(undef, n * (n - 1) ÷ 2), 0
    @inbounds for j in 1:(n - 1), i in (j + 1):n
        v[k += 1] = M[i, j]
    end
    v
end

"""
    newBlockInformation(blocks, goodSamplesAndGenes) -> (blocks, blockGenes, goodSamplesAndGenes, nGGenes, gBlocks)

Which genes are in which block, in the form used by hierarchical consensus functions. Genes
left out have block 0 (`NA` in R).
"""
newBlockInformation(blocks::AbstractVector, goodSamplesAndGenes) =
    (blocks=blocks, blockGenes=[findall(==(b), blocks) for b in sort(unique(filter(!=(0), blocks)))],
     goodSamplesAndGenes=goodSamplesAndGenes, nGGenes=count(goodSamplesAndGenes.goodGenes),
     gBlocks=blocks[goodSamplesAndGenes.goodGenes])

"""
    individualTOMs(multiExpr, networkOptions; multiWeights=nothing, multiExpr_imputed=nothing,
        checkMissingData=true, blocks=nothing, maxBlockSize=5000, blockSizePenaltyPower=5,
        nPreclusteringCenters=nothing, randomSeed=54321, saveTOMs=true,
        individualTOMFileNames="individualTOM-Set%s-Block%b.tom", verbose=2)
        -> (blockwiseAdjacencies, setNames, nSets, blockInfo, networkOptions)

[`blockwiseIndividualTOMs`](@ref) with [`newNetworkOptions`](@ref), one for all sets or one
per set. The overlaps are [`BlockwiseData`](@ref), one per set, whose blocks are lower
triangles ([`lowerTri2matrix`](@ref)). `multiExpr_imputed` serves to split genes into blocks.
"""
function individualTOMs(multiExpr, networkOptions; multiWeights=nothing, multiExpr_imputed=nothing, checkMissingData::Bool=true,
        blocks=nothing, maxBlockSize::Real=5000, blockSizePenaltyPower::Real=5,
        nPreclusteringCenters::Union{Nothing,Integer}=nothing, randomSeed::Union{Nothing,Integer,RRNG}=54321, saveTOMs::Bool=true,
        individualTOMFileNames::AbstractString="individualTOM-Set%s-Block%b.tom", verbose::Integer=2, indent::Integer=0)
    d = _split_into_blocks(multiExpr, multiWeights; checkMissingData, blocks, maxBlockSize, blockSizePenaltyPower,
                           nPreclusteringCenters, randomSeed, imputed=multiExpr_imputed, weightedCheck=true, verbose, indent)
    nets = _networks(networkOptions, d.names)
    options = _tom_options.(nets)
    levels = sort(unique(d.gBlocks))
    k = length(d.Xs)
    files = saveTOMs ? _tom_files(individualTOMFileNames, d.names, length(levels)) : nothing
    geneNames = something(mtd_colnames(fixDataStructure(multiExpr)), string.(1:length(d.blocks)))[d.gsg.goodGenes]
    out = Vector{Union{Nothing,BlockwiseData}}(nothing, k)
    for (b, l) in enumerate(levels), s in 1:k
        block = findall(==(l), d.gBlocks)
        verbose > 2 && println("  "^indent, "....Working on block ", b, ", set ", s)
        tom = _tom_from_expr(d.Xs[s][:, block], d.WS === nothing ? nothing : d.WS[s][:, block], nets[s].power, options[s];
                             nThreads=nets[s].correlationOptions.nThreads, verbose=verbose - 2, indent=indent + 2)
        n = length(block) * (length(block) - 1) ÷ 2
        saveTOMs && _save_tom(files[s, b], tom)
        out[s] = mergeBlockwiseData(out[s], BlockwiseData(saveTOMs, saveTOMs ? Any[] : Any[_lower_triangle(tom)],
            saveTOMs ? [files[s, b]] : String[], [n], Any[(size=(n,),)], Any[(IDs=geneNames[block],)]))
    end
    (blockwiseAdjacencies=d.single ? out[1] : MultiData([DataSet(x) for x in out], d.names), setNames=d.names, nSets=k,
     blockInfo=newBlockInformation(d.blocks, _single_gsg(d)), networkOptions=MultiData([DataSet(o) for o in nets], d.names))
end

"""
    hierarchicalConsensusTOM(consensusTree; multiExpr=nothing, networkOptions=nothing,
        individualTOMInfo=nothing, multiWeights=nothing, checkMissingData=true, blocks=nothing,
        maxBlockSize=20000, blockSizePenaltyPower=5, nPreclusteringCenters=nothing, randomSeed=12345,
        keepIndividualTOMs=true, individualTOMFileNames="individualTOM-Set%s-Block%b.tom",
        useBlocks=nothing, saveCalibratedIndividualTOMs=false,
        calibratedIndividualTOMFilePattern="calibratedIndividualTOM-Set%s-Block%b.tom",
        saveConsensusTOM=true, consensusTOMFilePattern="consensusTOM-%a-Block%b.tom",
        getCalibrationSamples=false, keepIntermediateResults=saveConsensusTOM, useDiskCache=false,
        cacheDir=".", verbose=1)

Consensus topological overlap by [`hierarchicalConsensusCalculation`](@ref), whose result it
returns together with `individualTOMInfo` and `consensusTree`. The overlaps of each set come
from [`individualTOMs`](@ref), here called with `multiExpr` and `networkOptions` unless its
result is given as `individualTOMInfo`. They are saved with `keepIndividualTOMs`, put in
temporary files with `useDiskCache`, and else held in memory.
"""
function hierarchicalConsensusTOM(consensusTree::ConsensusTree; multiExpr=nothing, networkOptions=nothing, individualTOMInfo=nothing,
        multiWeights=nothing, checkMissingData::Bool=true, blocks=nothing, maxBlockSize::Real=20000,
        blockSizePenaltyPower::Real=5, nPreclusteringCenters::Union{Nothing,Integer}=nothing,
        randomSeed::Union{Nothing,Integer,RRNG}=12345, keepIndividualTOMs::Bool=true,
        individualTOMFileNames::AbstractString="individualTOM-Set%s-Block%b.tom", useBlocks=nothing,
        saveCalibratedIndividualTOMs::Bool=false,
        calibratedIndividualTOMFilePattern::AbstractString="calibratedIndividualTOM-Set%s-Block%b.tom", saveConsensusTOM::Bool=true,
        consensusTOMFilePattern::AbstractString="consensusTOM-%a-Block%b.tom", getCalibrationSamples::Bool=false,
        keepIntermediateResults::Bool=saveConsensusTOM, useDiskCache::Bool=false, cacheDir::AbstractString=".",
        verbose::Integer=1, indent::Integer=0)
    rng = _as_rrng(something(randomSeed, _random_seed()))
    mine = individualTOMInfo === nothing
    if mine
        (multiExpr === nothing || networkOptions === nothing) &&
            throw(ArgumentError("Either 'individualTOMInfo' or 'multiExpr' and 'networkOptions' must be given."))
        individualTOMInfo = individualTOMs(multiExpr, networkOptions; multiWeights, checkMissingData, blocks, maxBlockSize,
            blockSizePenaltyPower, nPreclusteringCenters, randomSeed=rng, saveTOMs=useDiskCache || keepIndividualTOMs,
            individualTOMFileNames=keepIndividualTOMs ? individualTOMFileNames : tempname(cacheDir; cleanup=false) * "-%s-%b",
            verbose, indent)
    end
    adj = individualTOMInfo.blockwiseAdjacencies
    consensus = try
        hierarchicalConsensusCalculation(adj isa BlockwiseData ? MultiData([DataSet(adj)], individualTOMInfo.setNames) : adj,
            consensusTree; useBlocks, randomSeed=rng, saveCalibratedIndividualData=saveCalibratedIndividualTOMs,
            calibratedIndividualDataFilePattern=calibratedIndividualTOMFilePattern, saveConsensusData=saveConsensusTOM,
            consensusDataFileNames=consensusTOMFilePattern, getCalibrationSamples, keepIntermediateResults, useDiskCache, cacheDir,
            verbose, indent)
    finally
        mine && !keepIndividualTOMs && foreach(BD_checkAndDeleteFiles, adj isa BlockwiseData ? (adj,) : data(adj))
    end
    mine && !keepIndividualTOMs && (individualTOMInfo = merge(individualTOMInfo, (blockwiseAdjacencies=nothing,)))
    merge(consensus, (individualTOMInfo=individualTOMInfo, consensusTree=consensusTree))
end

# Values of set `s` in block `b` of a blockwiseIndividualTOMs result.
function _info_values(info, s, b)
    m = count(==(sort(unique(info.gBlocks))[b]), info.gBlocks)
    info.saveTOMs && return _map_block(info.actualTOMFileNames[s, b], m * (m - 1) ÷ 2)
    info.TOMSimilarities === nothing && throw(ArgumentError("'individualTOMInfo' does not contain the topological overlaps."))
    view(info.TOMSimilarities[b], :, s)
end

function _tom_subset(useIndivTOMSubset, info, nSets)
    use = useIndivTOMSubset === nothing ? collect(1:info.nSets) : collect(Int, useIndivTOMSubset)
    nSets === nothing || length(use) == nSets || throw(ArgumentError(
        "Number of sets in individualTOMInfo and in multiExpr do not agree. Use 'useIndivTOMSubset' to select a subset."))
    allunique(use) && all(in(1:info.nSets), use) || throw(ArgumentError(
        "Entries of 'useIndivTOMSubset' must be unique and between 1 and the number of sets in individualTOMInfo."))
    use
end

"""
    consensusTOM(multiExpr=nothing; individualTOMInfo=nothing, useIndivTOMSubset=nothing,
        useBlocks=nothing, networkCalibration="single quantile", calibrationQuantile=0.95,
        sampleForCalibration=true, sampleForCalibrationFactor=1000, consensusQuantile=0,
        useMean=false, setWeights=nothing, saveIndividualTOMs=true, saveConsensusTOMs=true,
        consensusTOMFilePattern="consensusTOM-Block%b.tom", returnTOMs=false,
        saveCalibratedIndividualTOMs=false,
        calibratedIndividualTOMFilePattern="calibratedIndividualTOM-Set%s-Block%b.tom",
        getNetworkCalibrationSamples=false, randomSeed=54321, useDiskCache=false, cacheDir=".",
        verbose=1, kwargs...)

Consensus topological overlap of several sets, block by block, with the options of
[`newConsensusOptions`](@ref). The sets' overlaps are those in `individualTOMInfo`, or else
come from [`blockwiseIndividualTOMs`](@ref), which receives `kwargs`.

The consensus is saved, or returned as `consensusTOM` with `returnTOMs`: one lower triangle
per block. `useBlocks` holds block labels. `useIndivTOMSubset` selects sets, for which R
fails; `setWeights` then still has one weight for every set. Other fields: `TOMFiles`,
`saveConsensusTOMs`, `individualTOMInfo`, `useIndivTOMSubset`, `goodSamplesAndGenes`,
`nGGenes`, `nSets`, `saveCalibratedIndividualTOMs`, `calibratedIndividualTOMFileNames`,
`networkCalibrationSamples`, `consensusQuantile`, `originCount`.
"""
function consensusTOM(multiExpr=nothing; individualTOMInfo=nothing, useIndivTOMSubset=nothing, useBlocks=nothing,
        networkCalibration::AbstractString="single quantile", calibrationQuantile::Real=0.95, sampleForCalibration::Bool=true,
        sampleForCalibrationFactor::Real=1000, consensusQuantile::Real=0, useMean::Bool=false, setWeights=nothing,
        saveIndividualTOMs::Bool=true, saveConsensusTOMs::Bool=true,
        consensusTOMFilePattern::AbstractString="consensusTOM-Block%b.tom", returnTOMs::Bool=false,
        saveCalibratedIndividualTOMs::Bool=false,
        calibratedIndividualTOMFilePattern::AbstractString="calibratedIndividualTOM-Set%s-Block%b.tom",
        getNetworkCalibrationSamples::Bool=false, randomSeed::Union{Nothing,Integer,RRNG}=54321, useDiskCache::Bool=false,
        cacheDir::AbstractString=".", verbose::Integer=1, indent::Integer=0, kwargs...)
    o = newConsensusOptions(; calibration=networkCalibration, calibrationQuantile, sampleForCalibration, sampleForCalibrationFactor,
                            consensusQuantile, useMean)
    getNetworkCalibrationSamples && !(sampleForCalibration && networkCalibration == "single quantile") && throw(ArgumentError(
        "Calibration samples can only be returned with networkCalibration=\"single quantile\" and sampleForCalibration=true."))
    saveConsensusTOMs && !occursin("%b", consensusTOMFilePattern) && throw(ArgumentError(
        "File name for consensus TOM must contain the tag %b, which is replaced by the block number."))
    mine = individualTOMInfo === nothing
    if mine
        multiExpr === nothing && throw(ArgumentError("Either 'individualTOMInfo' or 'multiExpr' must be given."))
        names_ = saveIndividualTOMs || !useDiskCache ? (;) :
            (individualTOMFileNames=tempname(cacheDir; cleanup=false) * "-%s-%b",)
        individualTOMInfo = blockwiseIndividualTOMs(multiExpr; randomSeed, verbose, indent, kwargs..., saveTOMs=saveIndividualTOMs || useDiskCache, names_...)
    elseif !isempty(kwargs)
        throw(ArgumentError("With 'individualTOMInfo' given, there is no use for $(join(keys(kwargs), ", "))."))
    end
    info = individualTOMInfo
    use = _tom_subset(useIndivTOMSubset, info, nothing)
    o = _with_weights(o, setWeights, info.nSets, use)
    levels = sort(unique(info.gBlocks))
    chosen = useBlocks === nothing ? levels : useBlocks isa AbstractVector ? useBlocks : [useBlocks]
    (!isempty(chosen) && allunique(chosen) && issubset(chosen, levels)) ||
        throw(ArgumentError("Entries of 'useBlocks' must be unique and valid block levels."))
    rng = _as_rrng(something(randomSeed, _random_seed()))
    taken = info.saveTOMs ? Set{String}(abspath.(info.actualTOMFileNames)) : Set{String}()
    files, toms, samples, counts = String[], Vector{Float64}[], NamedTuple[], zeros(Int, length(use))
    calibratedFiles = saveCalibratedIndividualTOMs ? _tom_files(calibratedIndividualTOMFilePattern, info.setNames[use], length(levels)) : nothing
    try
        for level in chosen
            b = findfirst(==(level), levels)
            verbose > 1 && println("  "^indent, "..Working on block ", b, ".")
            r = _combine_block([_info_values(info, s, b) for s in use], o, rng; useDiskCache, cacheDir)
            counts .+= r.counts
            getNetworkCalibrationSamples && push!(samples, (sampleIndex=r.sample, TOMSamples=r.samples))
            saveCalibratedIndividualTOMs && networkCalibration != "none" &&
                foreach(s -> _save_block(_claim!(taken, calibratedFiles[s, b]), r.calibrated(s)), eachindex(use))
            if saveConsensusTOMs
                push!(files, _claim!(taken, _process_file_name(consensusTOMFilePattern, "", "", b)))
                _save_block(files[end], r.values)
            end
            returnTOMs && push!(toms, r.values)
        end
    finally
        mine && !saveIndividualTOMs && useDiskCache && foreach(f -> rm(f; force=true), info.actualTOMFileNames)
    end
    gsg = info.goodSamplesAndGenes
    mine && !saveIndividualTOMs && (info = merge(info, (TOMSimilarities=nothing, actualTOMFileNames=nothing, saveTOMs=false)))
    (consensusTOM=returnTOMs ? toms : nothing, TOMFiles=saveConsensusTOMs ? files : nothing, saveConsensusTOMs=saveConsensusTOMs,
     individualTOMInfo=info, useIndivTOMSubset=use,
     goodSamplesAndGenes=gsg.goodSamples isa AbstractVector{Bool} ? gsg : merge(gsg, (goodSamples=gsg.goodSamples[use],)),
     nGGenes=length(info.gBlocks), nSets=length(use), saveCalibratedIndividualTOMs=saveCalibratedIndividualTOMs,
     calibratedIndividualTOMFileNames=calibratedFiles, networkCalibrationSamples=getNetworkCalibrationSamples ? samples : nothing,
     consensusQuantile=consensusQuantile, originCount=counts)
end

# Weights are given for all sets; keep those of the sets in use.
function _with_weights(o, setWeights, nSets, use)
    setWeights === nothing && return o
    length(setWeights) == nSets || throw(ArgumentError("Length of 'setWeights' must equal the number of sets."))
    all(isfinite, setWeights) || throw(ArgumentError("Entries of 'setWeights' must all be finite."))
    ConsensusOptions((f === :setWeights ? Float64.(setWeights[use]) : getfield(o, f) for f in fieldnames(ConsensusOptions))...)
end

"""
    consensusDissTOMandTree(multiExpr, softPower; TOM=nothing) -> (consensusTOM, consTree)

Consensus dissimilarity of signed networks of all genes at once, and its average-linkage
tree. The sets' overlaps are calibrated at their 95% quantile and combined by the minimum.
`TOM` may supply them, as a vector of matrices, which are not changed. `consensusTOM` is
the dissimilarity, one minus the consensus overlap.

R needs at least 201 genes and two sets; here any number will do.
"""
function consensusDissTOMandTree(multiExpr::MultiData, softPower::Real; TOM=nothing)
    overlap(X) = (A = adjacency(X; power=softPower, type="signed"); _setdiag!(A, 0.0); TOMsimilarity(A; TOMType="signed"))
    p = checkSets(multiExpr).nGenes
    toms = TOM === nothing ? (_lower_triangle(overlap(s.data)) for s in multiExpr) : (_lower_triangle(T) for T in TOM)
    xs = collect(Vector{Float64}, toms)
    length(xs[1]) == p * (p - 1) ÷ 2 || throw(ArgumentError("'TOM' does not match the number of genes."))
    v = _combine_block(xs, newConsensusOptions(; calibration="single quantile"), RRNG(12345)).values
    D = _dissimilarity(v, p)
    (consensusTOM=D, consTree=hclust(D; method="average", labels=something(mtd_colnames(multiExpr), string.(1:p))))
end

# One minus the overlap in a lower triangle, as a full matrix.
function _dissimilarity(v, n)
    length(v) == n * (n - 1) ÷ 2 || throw(ArgumentError("The consensus overlap does not have $n genes."))
    D, k = zeros(n, n), 0
    @inbounds for j in 1:(n - 1), i in (j + 1):n
        D[i, j] = D[j, i] = 1 - v[k += 1]
    end
    D
end
