#!/usr/bin/env julia

# Export the result of the census as a dataset: the 59 fanlike seeds of Picard
# number 4 with all their fans, and the 15 minimally non-fanlike seeds of
# Picard number at most 4.  The vertices of every seed are renumbered so that
# its minimal non-faces are those printed in the paper, which
# data/paper_numbering.toml lists; seeds carry the census labels, which are the
# labels of the paper.
#
#     julia --project=. scripts/export_dataset.jl [OUTPUT_DIRECTORY]
#
# Writes fanlike_seeds.json, minimally_nonfanlike_seeds.json and
# seeds.md (human readable) into OUTPUT_DIRECTORY (default dataset/).  The
# MRDI files are made from the JSON files by dataset/export_mrdi.jl.

using ToricManifolds
using Nemo: total_degree, ZZRingElem
using TOML
const TM = ToricManifolds

const ROOT = normpath(joinpath(@__DIR__, ".."))
output = isempty(ARGS) ? joinpath(ROOT, "dataset") : abspath(first(ARGS))
numbering_path = joinpath(ROOT, "data", "paper_numbering.toml")

# ---------------------------------------------------------------------------
# The vertex numbering of the paper
# ---------------------------------------------------------------------------

"""The seeds of the paper by label, built from their minimal non-faces as the paper prints them."""
function paper_complexes(path::AbstractString)
    result = Dict{String, SimplicialSphere}()
    for (label, listed) in TOML.parsefile(path)
        d = parse(Int, match(r"^[KL]\^(\d+)_\d+$", label)[1])
        nonfaces = sort!([sort!(Vector{Int}(nonface)) for nonface in listed])
        m = maximum(maximum, nonfaces)
        facets = [face for face in TM._combinations(collect(1:m), d + 1)
                  if !any(nonface -> issubset(nonface, face), nonfaces)]
        K = SimplicialSphere(facets)
        sort(minimal_nonfaces(K)) == nonfaces ||
            error("$label: the listed sets are not the minimal non-faces")
        result[label] = K
    end
    result
end

# ---------------------------------------------------------------------------
# Families in the vertex labels and parameter names of the paper
# ---------------------------------------------------------------------------

"""Rename the parameters `x` (one) or `x0, x1, …` (several), in order."""
function _paper_parameters(pair::CharacteristicPair)
    count = length(pair.parameters)
    names = count == 1 ? ["x"] : ["x$i" for i in 0:count-1]
    record = TM._pair_record(pair)
    renaming = Dict(zip(pair.parameters, names))
    pattern = Regex("\\b(" * join(sort(pair.parameters; by=length, rev=true), "|") * ")\\b")
    record["matrix"] = [[count == 0 ? entry : replace(entry, pattern => name -> renaming[name])
                         for entry in row] for row in record["matrix"]]
    record["parameters"] = names
    TM._pair_from_record(pair.complex, record)
end

_affine(pair::CharacteristicPair) =
    all(entry -> entry isa Union{Integer, ZZRingElem} || total_degree(entry) <= 1, pair.matrix)

"""Transport a census pair to the paper's labels and normalize it at the facet 1..n, as the paper does."""
function _paper_pair(pair::CharacteristicPair, isomorphism, source::SimplicialSphere,
                     K::SimplicialSphere)
    pair.complex == source || error("a family is not given on the census complex of its seed")
    transported = TM._transport_pair(pair, isomorphism, K)
    n = fan_dimension(K)
    collect(1:n) in facets(K) || error("the vertices 1..n do not form a facet of a seed")
    normalized = normalize_at_facet(transported, collect(1:n))
    _affine(normalized) || error("normalizing at 1..n gives entries of degree more than one")
    _paper_parameters(normalized)
end

_matrix_strings(pair::CharacteristicPair) =
    [[replace(string(pair.matrix[row, column]), " " => "") for column in axes(pair.matrix, 2)]
     for row in axes(pair.matrix, 1)]

# ---------------------------------------------------------------------------
# A small JSON writer (objects keep the order of their keys)
# ---------------------------------------------------------------------------

const Object = Vector{Pair{String, Any}}

_json(io::IO, value::AbstractString, indent) = print(io, '"', escape_string(value), '"')
_json(io::IO, value::Integer, indent) = print(io, value)
_json(io::IO, ::Nothing, indent) = print(io, "null")
_json(io::IO, value::Bool, indent) = print(io, value ? "true" : "false")
function _json(io::IO, value::AbstractVector, indent)
    if all(item -> item isa Union{Integer, AbstractString}, value)
        print(io, "[")
        for (i, item) in enumerate(value)
            i > 1 && print(io, ", ")
            _json(io, item, indent)
        end
        print(io, "]")
        return
    end
    print(io, "[")
    for (i, item) in enumerate(value)
        print(io, i > 1 ? ",\n" : "\n", " "^(indent + 2))
        _json(io, item, indent + 2)
    end
    print(io, "\n", " "^indent, "]")
end
function _json(io::IO, value::Object, indent)
    print(io, "{")
    for (i, (key, item)) in enumerate(value)
        print(io, i > 1 ? ",\n" : "\n", " "^(indent + 2), '"', key, "\": ")
        _json(io, item, indent + 2)
    end
    print(io, "\n", " "^indent, "}")
end
write_json(path, value) = open(io -> (_json(io, value, 0); println(io)), path, "w")

# ---------------------------------------------------------------------------
# Export
# ---------------------------------------------------------------------------

config = CensusConfig(cache_directory=get(ENV, "TORIC_CENSUS_CACHE",
                                          joinpath(ROOT, "build", "census-cache")))
census = run_picard4_inductive_census(joinpath(ROOT, "data", "cspls"); config=config)
paper = paper_complexes(numbering_path)

function _seed(index::Int)
    label = census.labels[index]
    haskey(paper, label) || error("$label is not in the paper")
    K = paper[label]
    isomorphism = find_isomorphism(census.candidates[index], K)
    isnothing(isomorphism) && error("$label of the paper is not the census seed $label")
    label, K, isomorphism
end

_seed_object(label, K, name) = Object([
    "label" => label,
    "input_name" => name,
    "dimension" => sphere_dimension(K),
    "fan_dimension" => fan_dimension(K),
    "picard_number" => picard_number(K),
    "vertices" => vertices(K),
    "minimal_nonfaces" => sort(minimal_nonfaces(K); by=face -> (length(face), face)),
    "facets" => facets(K),
])

fanlike = Object[]
for index in census.fanlike
    picard_number(census.candidates[index]) == 4 || continue
    label, K, isomorphism = _seed(index)
    record = census.fans[index]
    all(status -> status.status == :uniform, record.statuses) ||
        error("$label has a family that is not fan-giving for every parameter")
    object = _seed_object(label, K, census.names[index])
    families = Object[]
    for (position, family) in enumerate(record.families)
        pair = _paper_pair(family.pair, isomorphism, census.candidates[index], K)
        (is_characteristic(pair) && is_positive(pair)) || error("$label: transport failed")
        push!(families, Object([
            "name" => "$label-F$position",
            "parameters" => pair.parameters,
            "base_facet" => pair.base_facet,
            "matrix" => _matrix_strings(pair),
        ]))
    end
    push!(object, "families" => families)
    push!(fanlike, object)
end

minimal = Object[]
for index in census.minimally_nonfanlike
    label, K, isomorphism = _seed(index)
    object = _seed_object(label, K, census.names[index])
    positive = census.positivity[index]
    is_complete(positive) || error("$label: incomplete positivity system")
    maps = Object[]
    for (family, status) in zip(positive.families, positive.statuses)
        status.status == :never && status.obstruction.method == :kernel_vector ||
            error("$label: expected an explicit cone overlap")
        pair = _paper_pair(family, isomorphism, census.candidates[index], K)
        (is_characteristic(pair) && is_positive(pair)) || error("$label: transport failed")
        overlap = status.obstruction
        relabelled = sort!([(isomorphism[v], c) for (v, c) in zip(overlap.kernel_vertices, overlap.kernel)])
        push!(maps, Object([
            "parameters" => pair.parameters,
            "base_facet" => pair.base_facet,
            "matrix" => _matrix_strings(pair),
            "cone_overlap" => Object([
                "first_facet" => sort([isomorphism[v] for v in overlap.first_facet]),
                "second_facet" => sort([isomorphism[v] for v in overlap.second_facet]),
                "vertices" => first.(relabelled),
                "coefficients" => [Int(c) for c in last.(relabelled)],
            ]),
        ]))
    end
    push!(object, "positive_characteristic_maps" => maps)
    push!(minimal, object)
end

mkpath(output)
write_json(joinpath(output, "fanlike_seeds.json"), Object([
    "description" => "The 59 fanlike seeds of Picard number 4 and, as integral families of " *
                     "characteristic maps, all their complete non-singular fans up to " *
                     "Davis–Januszkiewicz equivalence and automorphisms of the seed.",
    "seeds" => fanlike,
]))
write_json(joinpath(output, "minimally_nonfanlike_seeds.json"), Object([
    "description" => "The 15 minimally non-fanlike seeds of Picard number at most 4 and " *
                     "all their positive characteristic maps up to Davis–Januszkiewicz " *
                     "equivalence, none of which is fan-giving.",
    "seeds" => minimal,
]))

# Human-readable listing.
function _matrix_block(io::IO, matrix::Vector{Vector{String}})
    widths = [maximum(length(row[column]) for row in matrix) for column in eachindex(first(matrix))]
    println(io, "```text")
    for row in matrix
        println(io, "[ ", join((lpad(entry, width) for (entry, width) in zip(row, widths)), "  "), " ]")
    end
    println(io, "```\n")
end
_nonface(face) = all(<(10), face) ? join(face) : join(v < 10 ? string(v) : string('A' + v - 10) for v in face)

open(joinpath(output, "seeds.md"), "w") do io
    println(io, "# Fanlike seeds of Picard number 4 and minimally non-fanlike seeds of ",
            "Picard number at most 4\n")
    println(io, "Generated by `scripts/export_dataset.jl`; see `README.md` for the conventions. ",
            "Vertices 10, 11, 12 are written A, B, C in minimal non-faces. The columns of a ",
            "matrix are the rays of the vertices 1, …, m, in order.\n")
    println(io, "## Fanlike seeds of Picard number 4\n")
    println(io, "Every family gives a complete non-singular fan for every integer value ",
            "of its parameters.\n")
    for seed in fanlike
        seed_dict = Dict(seed)
        println(io, "### ", seed_dict["label"], " (", seed_dict["input_name"], ")\n")
        println(io, "Minimal non-faces: {", join(_nonface.(seed_dict["minimal_nonfaces"]), ", "), "}\n")
        for family in seed_dict["families"]
            family_dict = Dict(family)
            parameters = family_dict["parameters"]
            println(io, "**", family_dict["name"], "**",
                    isempty(parameters) ? "" : " (" * join(parameters, ", ") * " ∈ ℤ)", "\n")
            _matrix_block(io, family_dict["matrix"])
        end
    end
    println(io, "## Minimally non-fanlike seeds of Picard number at most 4\n")
    for seed in minimal
        seed_dict = Dict(seed)
        println(io, "### ", seed_dict["label"], " (", seed_dict["input_name"], ")\n")
        println(io, "Minimal non-faces: {", join(_nonface.(seed_dict["minimal_nonfaces"]), ", "), "}\n")
        maps = seed_dict["positive_characteristic_maps"]
        if isempty(maps)
            println(io, "No positive characteristic map.\n")
        else
            println(io, length(maps), " positive characteristic maps up to D–J equivalence, ",
                    "none fan-giving:\n")
            for map in maps
                map_dict = Dict(map)
                _matrix_block(io, map_dict["matrix"])
                overlap = Dict(map_dict["cone_overlap"])
                terms = join(((c == 1 ? "" : c == -1 ? "-" : "$c ") * "λ$v"
                              for (v, c) in zip(overlap["vertices"], overlap["coefficients"])
                              if c != 0), " + ")
                println(io, "The cones of {", join(overlap["first_facet"], ", "), "} and {",
                        join(overlap["second_facet"], ", "), "} overlap: ",
                        replace(terms, "+ -" => "- "), " = 0.\n")
            end
        end
    end
end
println("Wrote ", length(fanlike), " fanlike seeds (",
        sum(seed -> length(Dict(seed)["families"]), fanlike), " families) and ",
        length(minimal), " minimally non-fanlike seeds to $output")
