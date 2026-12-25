# Enrichment of modules in gene lists (R/userListEnrichment.R, R/returnGeneSetsAsList.R). The lists
# that come with R's WGCNA are in data/genelists, one line per category: its name, then its genes.

const _GENE_LISTS = (Brain="BrainLists", Blood="BloodLists", StemCells="SCsLists", HumanBrainRegions="BrainRegionMarkers",
                     Immune="ImmunePathwayLists", PW_Lists="PWLists")

function _builtin_list!(rows, type)
    for line in eachline(joinpath(@__DIR__, "..", "data", "genelists", _GENE_LISTS[type] * ".tsv"))
        category, genes... = split(line, '\t')
        append!(rows, [(String(g), String(category), string(type)) for g in genes])
    end
end

# Fields of one line of a csv file.
function _csv_fields(line)
    out, field, quoted = String[], IOBuffer(), false
    for c in rstrip(line, '\r')
        if c == '"'
            quoted && (quoted = false; continue)
            quoted = true
            position(field) > 0 && print(field, '"')         # a doubled quote
        elseif c == ',' && !quoted
            push!(out, String(take!(field)))
        else
            print(field, c)
        end
    end
    push!(out, String(take!(field)))
end

# A csv file has genes and categories in its first two columns, or in the second and third if the
# second is called Gene. Any other file has the category in its first line and then the genes.
function _user_list!(rows, file, name)
    lines = filter(!isempty, readlines(file))
    isempty(lines) && throw(ArgumentError("$file is empty."))
    if endswith(file, "csv")
        table = _csv_fields.(lines)
        length(table[1]) >= 2 || throw(ArgumentError("$file needs a column of genes and one of categories."))
        k = table[1][2] == "Gene" ? 2 : 1
        append!(rows, [(r[k], r[k + 1] * "__" * name, "User") for r in table[2:end]])
    else
        append!(rows, [(g, lines[1] * "__" * name, "User") for g in lines[2:end]])
    end
end

# All (gene, category, type) requested, without duplicates.
function _gene_lists(fnIn, catNmIn, builtin)
    files = fnIn === nothing ? String[] : fnIn isa AbstractString ? [fnIn] : collect(fnIn)
    names = catNmIn === nothing ? copy(files) : catNmIn isa AbstractString ? [catNmIn] : collect(String, catNmIn)
    if length(names) < length(files)
        @warn "not enough category names. Naming remaining categories with file names."
        append!(names, files[(length(names) + 1):end])
    end
    isempty(files) && !any(builtin) && throw(ArgumentError("Either enter user-defined lists or set one of the use_____ parameters to true."))
    rows = NTuple{3,String}[]
    foreach((f, n) -> _user_list!(rows, f, n), files, names)
    foreach(t -> builtin[t] && _builtin_list!(rows, t), keys(builtin))
    unique(rows)
end

"""
    userListEnrichment(geneR, labelR; fnIn=nothing, catNmIn=fnIn, nameOut="enrichment.csv", useBrainLists=false,
        useBloodAtlases=false, omitCategories="grey", outputCorrectedPvalues=true, useStemCellLists=false, outputGenes=false,
        minGenesInCategory=1, useBrainRegionMarkers=false, useImmunePathwayLists=false, usePalazzoloWang=false)
        -> (pValues, ovGenes, sigOverlaps)

Test the genes `geneR` of each label `labelR` (such as modules) for overlap with gene lists, by Fisher's exact test against all of
`geneR` as background. Labels `omitCategories` and `"background"` are not tested. Lists come from the files `fnIn` and from those published with WGCNA
(`use...`). A file ending in `csv` has a header, then genes and categories in its first two columns; any other has a category in the first line and
its genes below. Category names get the suffix `__` and an entry of `catNmIn`.

`pValues` is a `NamedTuple` of columns `InputCategories`, `UserDefinedCategories`, `Type`, `NumOverlap`, `Pvalues`, `CorrectedPvalues` (Bonferroni), and
`ovGenes` has the shared genes for each of its rows. `sigOverlaps` has the rows below 0.05, corrected or not, from the smallest, with at least
`minGenesInCategory` genes, which are listed if `outputGenes`; if there are any they are also written to the file `nameOut`, unless that is `nothing`.
"""
function userListEnrichment(geneR::AbstractVector, labelR::AbstractVector; fnIn=nothing, catNmIn=fnIn, nameOut="enrichment.csv",
        useBrainLists::Bool=false, useBloodAtlases::Bool=false, omitCategories="grey", outputCorrectedPvalues::Bool=true,
        useStemCellLists::Bool=false, outputGenes::Bool=false, minGenesInCategory::Real=1, useBrainRegionMarkers::Bool=false,
        useImmunePathwayLists::Bool=false, usePalazzoloWang::Bool=false)
    length(geneR) == length(labelR) || throw(ArgumentError("geneR and labelR must have same number of elements."))
    rows = _gene_lists(fnIn, catNmIn, (Brain=useBrainLists, Blood=useBloodAtlases, StemCells=useStemCellLists,
        HumanBrainRegions=useBrainRegionMarkers, Immune=useImmunePathwayLists, PW_Lists=usePalazzoloWang))
    genes = sort(unique(string(g) for g in geneR if !_ismiss(g)))
    number = Dict(g => i for (i, g) in enumerate(genes))
    filter!(r -> haskey(number, r[1]), rows)
    omit = Set(vcat(_r_string.(omitCategories isa AbstractVector ? omitCategories : [omitCategories]), "background"))
    labels = [l for l in sort(unique(l for l in labelR if !_ismiss(l))) if !(_r_string(l) in omit)]
    categories = sort(unique(getindex.(rows, 2)))
    type, content = Dict{String,String}(), Dict(c => Set{Int}() for c in categories)
    for (g, c, t) in rows
        get!(type, c, t)
        push!(content[c], number[g])
    end
    modules = Dict(l => Set{Int}() for l in labels)
    for (g, l) in zip(geneR, labelR)
        _ismiss(g) || _ismiss(l) || haskey(modules, l) && push!(modules[l], number[string(g)])
    end
    nTests = length(labels) * length(categories)
    pairs_ = [(l, c) for l in labels for c in categories]
    shared = [sort!([i for i in content[c] if i in modules[l]]) for (l, c) in pairs_]
    p = [_phyper_upper(length(o) - 1, length(modules[l]), length(genes) - length(modules[l]), length(content[c]))
         for ((l, c), o) in zip(pairs_, shared)]
    corrected = min.(p .* nTests, 1.0)
    pValues = (InputCategories=first.(pairs_), UserDefinedCategories=last.(pairs_), Type=[type[c] for (_, c) in pairs_],
               NumOverlap=length.(shared), Pvalues=p, CorrectedPvalues=corrected)
    ovGenes = [genes[o] for o in shared]
    column = outputCorrectedPvalues ? :CorrectedPvalues : :Pvalues
    v = pValues[column]
    sig = filter(i -> v[i] < 0.05, eachindex(v))
    nSig = length(sig)
    sig = [i for i in sig[sortperm(v[sig]; alg=MergeSort)] if length(shared[i]) >= minGenesInCategory]
    sigOverlaps = map(c -> c[sig], pValues[(:InputCategories, :UserDefinedCategories, :Type, column)])
    outputGenes && (sigOverlaps = merge(sigOverlaps, (NumGenes=length.(shared[sig]), CategoryGenes=[join(ovGenes[i], ", ") for i in sig])))
    if nSig > 0 && nameOut !== nothing
        quoted(x) = x isa Real ? _r_num2str(x) : "\"" * replace(string(x), "\"" => "\"\"") * "\""
        _write_table(nameOut, [quoted.(c) for c in sigOverlaps], quoted.(string.(keys(sigOverlaps))); sep=",")
    end
    (pValues=pValues, ovGenes=ovGenes, sigOverlaps=sigOverlaps)
end

"""
    returnGeneSetsAsList(; fnIn=nothing, catNmIn=fnIn, useBrainLists=false, useBloodAtlases=false, useStemCellLists=false,
        useBrainRegionMarkers=false, useImmunePathwayLists=false, geneSubset=nothing) -> Dict

The gene lists of [`userListEnrichment`](@ref) as vectors of genes, by category and type (`"category__Type"`), optionally only the genes in
`geneSubset`.
"""
function returnGeneSetsAsList(; fnIn=nothing, catNmIn=fnIn, useBrainLists::Bool=false, useBloodAtlases::Bool=false, useStemCellLists::Bool=false,
        useBrainRegionMarkers::Bool=false, useImmunePathwayLists::Bool=false, geneSubset=nothing)
    rows = _gene_lists(fnIn, catNmIn, (Brain=useBrainLists, Blood=useBloodAtlases, StemCells=useStemCellLists,
        HumanBrainRegions=useBrainRegionMarkers, Immune=useImmunePathwayLists))
    geneSubset === nothing || (keep = Set(string.(geneSubset)); filter!(r -> r[1] in keep, rows))
    length(rows) < 2 && throw(ArgumentError("Please include a larger geneSubset, or set geneSubset=nothing."))
    out = Dict{String,Vector{String}}()
    foreach(((g, c, t),) -> push!(get!(out, c * "__" * t, String[]), g), rows)
    out
end

"""
    GOenrichmentAnalysis(args...; kwargs...)

Not available: R's WGCNA replaced this function by an error that recommends the R package anRichment, and so does this one.
"""
GOenrichmentAnalysis(args...; kwargs...) = error("This function is no longer part of WGCNA. We suggest using the replacement function " *
    "enrichmentAnalysis.Entrez in R package anRichment, available from github at https://github.com/plangfelder/anRichment")
