#!/usr/bin/env julia

using ToricManifolds

data_directory = joinpath(@__DIR__, "..", "data", "cspls")
candidates = load_picard4_candidates(data_directory)

println("Picard-four toric-colorable candidates: ", length(candidates))
for n in sort!(unique(fan_dimension(K) for K in candidates))
    println("  fan dimension ", n, ": ", count(K -> fan_dimension(K) == n, candidates))
end

