#!/usr/bin/env julia
# Benchmark the M5 label layer against the R run in bench_modulecolor.R.
# Usage: julia --project=. WGCNA.jl/test/benchmark/bench_modulecolor.jl [p] [nmodules]
#
# Run the R script first: it writes the exact label vector both sides process,
# so the checksums below are directly comparable.

using Printf, WGCNA

args = ARGS
p = length(args) >= 1 ? parse(Int, args[1]) : 100_000
nmod = length(args) >= 2 ? parse(Int, args[2]) : 50

here = @__DIR__
path = joinpath(here, "data", @sprintf("bench_labels_%d_%d.txt", p, nmod))
isfile(path) || error("run bench_modulecolor.R first: $path not found")
labels = parse.(Int, readlines(path))

@printf("Julia label layer  p=%d modules=%d\n", p, nmod)

# Warm up (compile) before timing: a cold @elapsed is mostly JIT, not work.
normalizeLabels(labels); labels2colors(labels)

best(f, n=3) = minimum((@elapsed f()) for _ in 1:n)
t_norm = best(() -> normalizeLabels(labels))
nl = normalizeLabels(labels)
t_col = best(() -> labels2colors(nl))
cl = labels2colors(nl)

@printf("  normalizeLabels  %8.4f s\n", t_norm)
@printf("  labels2colors    %8.4f s\n", t_col)
cs = sum(codeunits(join(cl)))
@printf("  checksum norm=%d col=%d\n", sum(nl), cs)
