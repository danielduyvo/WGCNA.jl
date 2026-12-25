# Blockwise data, in memory or on disk (R/blockwiseData.R), and the files that hold it.
#
# R stores blocks as .RData. Here a file is an 8-byte tag, three or more little-endian Int64
# (element type, number of dimensions, each dimension) and the raw entries.

const _BLOCK_TAG = b"WGCNAjl1"
const _BLOCK_TYPES = (Float64, Float32, Int64, Int32, Bool)

function _write_header(io, T, dims)
    code = findfirst(==(T), _BLOCK_TYPES)
    code === nothing && throw(ArgumentError("Blocks of $T cannot be saved; use one of $(join(_BLOCK_TYPES, ", "))."))
    write(io, _BLOCK_TAG)
    foreach(v -> write(io, htol(Int64(v))), (code, length(dims), dims...))
end

function _read_header(io, file)
    bad() = throw(ArgumentError("File \"$file\" does not hold WGCNA.jl block data."))
    (filesize(io) >= 24 && read(io, 8) == _BLOCK_TAG) || bad()
    int() = eof(io) ? bad() : Int(ltoh(read(io, Int64)))
    code, nd = int(), int()
    (code in eachindex(_BLOCK_TYPES) && 0 <= nd <= 16) || bad()
    dims = ntuple(_ -> int(), nd)
    T = _BLOCK_TYPES[code]
    filesize(io) - position(io) == prod(dims; init=1) * sizeof(T) || bad()
    T, dims
end

function _save_block(file, x::Array{T}) where {T}
    open(file, "w") do io
        _write_header(io, T, size(x))
        write(io, x)
    end
    nothing
end

"""
    readBlockFile(file) -> Array

Read a block saved by [`newBlockwiseData`](@ref), or a topological overlap saved by
[`blockwiseModules`](@ref) or [`blockwiseIndividualTOMs`](@ref). The latter is the lower
triangle as a vector; [`lowerTri2matrix`](@ref) makes it a matrix. R cannot read these files.
"""
readBlockFile(file::AbstractString) = open(file) do io
    T, dims = _read_header(io, file)
    read!(io, Array{T}(undef, dims))
end

# A symmetric matrix as its lower triangle, one column at a time, so no copy is made.
function _save_tom(file, M::Matrix{Float64})
    n = size(M, 1)
    open(file, "w") do io
        _write_header(io, Float64, (n * (n - 1) ÷ 2,))
        GC.@preserve M for j in 1:(n - 1)
            unsafe_write(io, pointer(M, (j - 1) * n + j + 1), 8 * (n - j))
        end
    end
    nothing
end

function _load_tom(file, n::Int)
    open(file) do io
        T, dims = _read_header(io, file)
        (T == Float64 && dims == (n * (n - 1) ÷ 2,)) ||
            throw(ArgumentError("File \"$file\" does not hold a topological overlap of $n genes."))
        M = Matrix{Float64}(undef, n, n)
        GC.@preserve M for j in 1:(n - 1)
            unsafe_read(io, pointer(M, (j - 1) * n + j + 1), 8 * (n - j))
        end
        @inbounds for j in 1:n
            M[j, j] = 1.0
            for i in (j + 1):n
                M[j, i] = M[i, j]
            end
        end
        M
    end
end

"""
    BlockwiseData

Data split into blocks, held in memory or, when `external`, in files. Made by
[`newBlockwiseData`](@ref); read with [`BD_getData`](@ref).
"""
struct BlockwiseData
    external::Bool
    data::Vector{Any}
    fileNames::Vector{String}
    lengths::Vector{Int}
    attributes::Union{Nothing,Vector{Any}}
    metaData::Vector{Any}
end

"""
    newBlockwiseData(data; external=false, fileNames=nothing, doSave=external,
                     recordAttributes=true, metaData=[]) -> BlockwiseData

Wrap a vector of arrays, one per block. With `external`, blocks go to `fileNames` (existing
files are overwritten) and are not kept in memory; `doSave=false` says the files already
exist. `metaData` has one entry per block. The recorded attribute of a block is its size.
"""
function newBlockwiseData(data::AbstractVector; external::Bool=false, fileNames=nothing, doSave::Bool=external,
                          recordAttributes::Bool=true, metaData=[])
    all(x -> x isa AbstractArray, data) || throw(ArgumentError("'data' must be a vector of arrays, one per block."))
    isempty(metaData) || length(metaData) == length(data) || throw(ArgumentError(
        "If 'metaData' are given, there must be one component per component of 'data'."))
    meta = isempty(metaData) ? Any[NamedTuple() for _ in data] : collect(Any, metaData)
    doSave && !external &&
        @warn "newBlockwiseData: Cannot save when 'external' is not true. Data will not be written to disk."
    if external
        fileNames === nothing && throw(ArgumentError("When 'external' is true, 'fileNames' must be given."))
        length(fileNames) == length(data) || throw(ArgumentError("Length of 'data' and 'fileNames' must be the same."))
        allunique(fileNames) || throw(ArgumentError("'fileNames' must be unique."))
        doSave && foreach((f, x) -> _save_block(f, collect(x)), fileNames, data)
    end
    BlockwiseData(external, external ? Any[] : collect(Any, data), external ? String.(fileNames) : String[],
                  length.(data), recordAttributes ? Any[(size=size(x),) for x in data] : nothing, meta)
end

"Join [`BlockwiseData`](@ref) objects, all external or all in memory. `nothing` arguments are skipped."
function mergeBlockwiseData(args::Union{Nothing,BlockwiseData}...)
    parts = BlockwiseData[a for a in args if a !== nothing]
    isempty(parts) && throw(ArgumentError("No blockwise data given."))
    allequal(p.external for p in parts) || throw(ArgumentError("All arguments must have the same value of 'external'."))
    allequal(p.attributes === nothing for p in parts) ||
        throw(ArgumentError("Either all or none of the arguments must have attributes recorded."))
    join_(f) = reduce(vcat, getfield.(parts, f))
    BlockwiseData(parts[1].external, join_(:data), join_(:fileNames), join_(:lengths),
                  parts[1].attributes === nothing ? nothing : join_(:attributes), join_(:metaData))
end

"""
    addBlockToBlockwiseData(bwData, blockData; external=bwData.external, blockFile=nothing,
                            doSave=external, recordAttributes, metaData=nothing) -> BlockwiseData

`bwData` with one more block, saved to `blockFile` when external.
"""
addBlockToBlockwiseData(bwData::BlockwiseData, blockData::AbstractArray; external::Bool=bwData.external, blockFile=nothing,
                        doSave::Bool=external, recordAttributes::Bool=bwData.attributes !== nothing, metaData=nothing) =
    mergeBlockwiseData(bwData, newBlockwiseData([blockData]; external=external, doSave=doSave,
        fileNames=blockFile === nothing ? nothing : [blockFile], recordAttributes=recordAttributes, metaData=[metaData]))

"Files behind a [`BlockwiseData`](@ref); empty when it is in memory."
BD_actualFileNames(bwData::BlockwiseData) = bwData.fileNames
"Number of blocks."
BD_nBlocks(bwData::BlockwiseData) = length(bwData.lengths)
"Number of entries in each block."
BD_blockLengths(bwData::BlockwiseData) = bwData.lengths

function _bd_blocks(bwData, blocks)
    b = blocks === nothing ? collect(1:BD_nBlocks(bwData)) : blocks isa Integer ? [Int(blocks)] : collect(Int, blocks)
    isempty(b) && throw(ArgumentError("'blocks' must be present."))
    all(in(1:BD_nBlocks(bwData)), b) ||
        throw(ArgumentError("All entries in 'blocks' must be between 1 and $(BD_nBlocks(bwData))."))
    b
end
_bd_simplify(x, simplify) = simplify && length(x) == 1 ? x[1] : x

"Metadata of `blocks` (default all); a single block's is returned unwrapped if `simplify`."
BD_getMetaData(bwData::BlockwiseData; blocks=nothing, simplify::Bool=true) =
    _bd_simplify(bwData.metaData[_bd_blocks(bwData, blocks)], simplify)

"Data of `blocks` (default all), read from disk if external; a single block is returned unwrapped if `simplify`."
function BD_getData(bwData::BlockwiseData; blocks=nothing, simplify::Bool=true)
    b = _bd_blocks(bwData, blocks)
    bwData.external || return _bd_simplify(bwData.data[b], simplify)
    out = Any[readBlockFile(bwData.fileNames[i]) for i in b]
    for (i, x) in zip(b, out)
        length(x) == bwData.lengths[i] ||
            throw(ArgumentError("Block $i in \"$(bwData.fileNames[i])\" does not have the correct length."))
    end
    _bd_simplify(out, simplify)
end

"Delete the files behind external blockwise data. Files already gone are ignored."
function BD_checkAndDeleteFiles(bwData::BlockwiseData)
    foreach(f -> isfile(f) && rm(f), bwData.fileNames)
    nothing
end
