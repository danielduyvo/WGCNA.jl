# Hypergeometric upper-tail (phyper lower.tail=FALSE), optionally log.
function _phyper_upper(q::Int, m::Int, n::Int, k::Int; logp::Bool=false)
    lo = q + 1
    hi = min(m, k)
    if lo > hi
        return logp ? -Inf : 0.0
    end
    # compute probabilities in log space
    total = binomial(m + n, k)
    tail = 0.0
    for i in lo:hi
        if i < 0 || i > m || (k - i) < 0 || (k - i) > n
            continue
        end
        tail += binomial(m, i) * binomial(n, k - i) / total
    end
    if logp
        return tail > 0 ? log(tail) : -Inf
    else
        return tail
    end
end

function overlapTable(labels1, labels2; na_rm::Bool=true, ignore=nothing,
                     levels1=nothing, levels2=nothing, log_p::Bool=false)
    l1 = collect(labels1)
    l2 = collect(labels2)
    length(l1) == length(l2) || throw(ArgumentError("Lengths of labels1 and labels2 must be the same."))
    if na_rm
        keep = [!isnan_or_missing(l1[i]) && !isnan_or_missing(l2[i]) for i in eachindex(l1)]
        l1 = l1[keep]; l2 = l2[keep]
    end
    if levels1 === nothing
        levels1 = sort(unique(l1))
        if ignore !== nothing
            levels1 = [x for x in levels1 if !(x in ignore)]
        end
    end
    if levels2 === nothing
        levels2 = sort(unique(l2))
        if ignore !== nothing
            levels2 = [x for x in levels2 if !(x in ignore)]
        end
    end
    levels1 = collect(levels1)
    levels2 = collect(levels2)
    n1 = length(levels1); n2 = length(levels2)
    countMat = zeros(Int, n1, n2)
    pMat = zeros(Float64, n1, n2)
    expected = zeros(Float64, n1, n2)
    nAll = length(l1)
    if n1 > 0 && n2 > 0
        for m1 in 1:n1
            for m2 in 1:n2
                m1Members = [l1[i] == levels1[m1] for i in eachindex(l1)]
                m2Members = [l2[i] == levels2[m2] for i in eachindex(l2)]
                n1c = sum(m1Members)
                n2c = sum(m2Members)
                n12 = sum(m1Members .& m2Members)
                pMat[m1, m2] = n12 > 0 ? _phyper_upper(n12 - 1, n1c, nAll - n1c, n2c; logp=log_p) : (log_p ? 0.0 : 1.0)
                # R: if (.n12 > 0) phyper(...) else 1-log.p ; for log.p, 1-log.p? R uses 1-log.p (weird). Keep as above approx.
                countMat[m1, m2] = n12
                expected[m1, m2] = n1c * n2c / nAll
            end
        end
    end
    fraction = zeros(Float64, n1, n2)
    for i in 1:n1, j in 1:n2
        fraction[i, j] = expected[i, j] == 0 ? 0.0 : countMat[i, j] / expected[i, j]
    end
    # pMat NA handling
    for i in 1:n1, j in 1:n2
        if isnan(pMat[i, j])
            pMat[i, j] = 1.0
        end
    end
    (countTable=countMat, pTable=pMat, expected=expected, fraction=fraction)
end

function isnan_or_missing(x)
    x === missing && return true
    (x isa Real) && isnan(x)
end

function matchLabels(source, reference; pThreshold::Float64=5e-2, na_rm::Bool=true,
                    ignoreLabels=nothing, extraLabels=nothing)
    srcmat = Matrix{Float64}(source)
    nr, nc = size(srcmat)
    length(reference) == nr || throw(ArgumentError("Number of rows of source must equal length of reference."))
    if ignoreLabels === nothing
        ignoreLabels = isa(reference, AbstractVector{<:Number}) ? [0] : ["grey"]
    end
    if extraLabels === nothing
        extraLabels = isa(reference, AbstractVector{<:Number}) ? collect(1:1000) : standardColors()
    end
    ignoreLabels = collect(ignoreLabels)
    extraLabels = collect(extraLabels)
    result = fill(NaN, nr, nc)
    for col in 1:nc
        src = srcmat[:, col]
        tab = overlapTable(src, reference; na_rm=na_rm, ignore=ignoreLabels)
        cT = tab.countTable; pT = tab.pTable
        if size(cT,1)==0 || size(cT,2)==0
            result[:, col] = src
            continue
        end
        # pOrder: for each column (reference module), order rows by p ascending
        pOrder = zeros(Int, size(pT,1), size(pT,2))
        for j in 1:size(pT,2)
            pOrder[:, j] = sortperm(pT[:, j])  # ascending
        end
        bestOrder = sortperm([minimum(pT[:, j]) for j in 1:size(pT,2)])
        refMods = collect(keys_or_values(tab, 2))  # placeholder
        # refMods from levels2; need extract. We didn't store levels. Re-derive.
        # We'll recompute levels2
        # For simplicity, use column indices as mod labels? R uses levels. Need levels.
        # We'll handle by recomputing levels2
        srcLevels = sort(unique([x for x in src if !(x in ignoreLabels)]))
        refLevels = sort(unique([x for x in reference if !(x in ignoreLabels)]))
        if isa(reference, AbstractVector{<:Number})
            refMods = refLevels
        else
            refMods = refLevels
        end
        sourceMods = srcLevels
        newLabels = Dict{Any,Any}()
        for m in sourceMods
            newLabels[m] = missing
        end
        for rm in 1:length(bestOrder)
            bestInd = 1
            done = false
            while !done && bestInd < length(sourceMods)
                bm = pOrder[bestInd, bestOrder[rm]]
                # bm is row index (1-based) into sourceMods? pOrder contains indices into sourceMods sorted by p.
                # Need map: pOrder[bestInd, col] is index of source module with bestInd-th smallest p.
                bm_mod = sourceMods[pOrder[bestInd, bestOrder[rm]]]
                bp = pT[pOrder[bestInd, bestOrder[rm]], bestOrder[rm]]
                if bp > pThreshold
                    done = true
                elseif !haskey(newLabels, bm_mod) || newLabels[bm_mod] === missing
                    newLabels[bm_mod] = refMods[bestOrder[rm]]
                    done = true
                end
                bestInd += 1
            end
        end
        if length(ignoreLabels) > 0
            for ig in ignoreLabels
                newLabels[ig] = ig
            end
        end
        # unassigned
        unassigned_src = [s for s in src if (haskey(newLabels, s) && newLabels[s] === missing)]
        if !isempty(unassigned_src)
            # assign extraLabels
            nExtra = sum(v === missing for v in values(newLabels))
            avail = [e for e in extraLabels if !(e in refMods) && !(e in ignoreLabels) && !(e in keys(newLabels))]
            k = 1
            for m in sourceMods
                if newLabels[m] === missing
                    if k <= length(avail) && k <= nExtra
                        newLabels[m] = avail[k]
                        k += 1
                    end
                end
            end
        end
        # map back
        for i in 1:nr
            s = src[i]
            if haskey(newLabels, s) && newLabels[s] !== missing
                result[i, col] = newLabels[s]
            else
                result[i, col] = s
            end
        end
    end
    result
end

function keys_or_values(tab, idx)
    # unused placeholder
    collect(1:size(tab.countTable, idx))
end