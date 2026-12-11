#!/usr/bin/env julia

# Convert the JSON files of the dataset into Oscar MRDI files, and check them
# with Oscar and polymake, independently of the ToricManifolds package:
#
# - every complex has the minimal non-faces of the JSON file;
# - every family of a fanlike seed is a positive characteristic map over its
#   complex for all values of its parameters: computed over ZZ[parameters], each
#   facet minor is a constant ±1 and the signs agree across every ridge;
# - at several integer values of its parameters, every family gives a complete
#   smooth fan (polymake's check_fan verifies that the cones meet in common faces);
# - every listed map of a minimally non-fanlike seed is a positive characteristic
#   map, satisfies its cone-overlap relation and does not give a fan.
#
# Every matrix is saved over ZZ[parameters], also when there are no parameters, so
# that one `evaluate` specializes them all. A seed record holds the keys of its JSON
# record and `complex`, its SimplicialComplex.
#
#     julia --project=dataset dataset/export_mrdi.jl
#
# Run scripts/export_dataset.jl first: it writes the JSON files.

using Oscar
using JSON
using Random

const DIR = @__DIR__

# ---------------------------------------------------------------------------
# Matrices
# ---------------------------------------------------------------------------

"""Read a polynomial written by scripts/export_dataset.jl (integers, +, -, *, ^)."""
function _polynomial(expression, variables::Dict{Symbol}, R)
    expression isa Integer && return R(expression)
    expression isa Symbol && return variables[expression]
    (expression isa Expr && expression.head == :call) ||
        error("unexpected matrix entry $(repr(expression))")
    operator, arguments = expression.args[1], expression.args[2:end]
    if operator == :^
        return _polynomial(arguments[1], variables, R)^Int(arguments[2])
    end
    terms = [_polynomial(argument, variables, R) for argument in arguments]
    operator == :+ && return sum(terms)
    operator == :* && return prod(terms)
    operator == :- && return length(terms) == 1 ? -terms[1] : terms[1] - terms[2]
    error("unexpected operator $operator")
end

"""
The matrix of a family over ZZ[parameters], also without parameters (a ring with no
variables): then every matrix of the dataset is specialized by the same `evaluate`.
"""
function family_matrix(entries, parameters::Vector{String})
    rows = [String.(row) for row in entries]
    r, c = length(rows), length(first(rows))
    R, generators = polynomial_ring(ZZ, parameters)
    variables = Dict(Symbol(name) => generator for (name, generator) in zip(parameters, generators))
    matrix(R, [_polynomial(Meta.parse(rows[i][j]), variables, R) for i in 1:r, j in 1:c])
end

_strings(M) = [string(M[i, j]) for i in 1:nrows(M), j in 1:ncols(M)]

"""The integer matrix of a family at the given values of its parameters."""
function specialize(M, point::Vector{Int})
    [BigInt(evaluate(M[i, j], ZZ.(point))) for i in 1:nrows(M), j in 1:ncols(M)]
end

# ---------------------------------------------------------------------------
# Checks with polymake
# ---------------------------------------------------------------------------

"""Whether the cones spanned by the columns of `M` on `facet_list` form a complete smooth fan."""
function gives_fan(M::Matrix{BigInt}, facet_list::Vector{Vector{Int}})
    n = size(M, 1)
    allunique(eachcol(M)) || return false
    all(facet -> abs(det(matrix(ZZ, M[:, facet]))) == 1, facet_list) || return false
    try
        Polymake.fan.check_fan(Polymake.Matrix{Polymake.Rational}(permutedims(M)),
                               Polymake.IncidenceMatrix(facet_list))
    catch err
        # Anything but polymake's verdict is a bug of this script, not a property of M.
        occursin("not a fan", sprint(showerror, err)) || rethrow()
        return false
    end
    F = polyhedral_fan(IncidenceMatrix(facet_list), Matrix{Int}(permutedims(M)))
    is_smooth(F) && is_complete(F) && dim(F) == n
end

"""
Whether the columns of `M` form a positive characteristic map over the sphere with
facets `facet_list`: distinct columns, determinant ±1 on every facet, and the two
facets through every ridge on opposite sides of its hyperplane.
"""
function is_positive_characteristic(M::Matrix{BigInt}, facet_list::Vector{Vector{Int}})
    allunique(eachcol(M)) || return false
    all(facet -> abs(det(matrix(ZZ, M[:, facet]))) == 1, facet_list) || return false
    ridges = ridge_apexes(facet_list)
    isnothing(ridges) && return false
    all(det(matrix(ZZ, M[:, [ends[1]; ridge]])) == -det(matrix(ZZ, M[:, [ends[2]; ridge]]))
        for (ridge, ends) in ridges)
end

"""
The two vertices opposite each ridge of the sphere with facets `facet_list`, as a
dictionary ridge => [v, w]; `nothing` if some ridge does not lie in exactly two facets.
"""
function ridge_apexes(facet_list::Vector{Vector{Int}})
    apexes = Dict{Vector{Int}, Vector{Int}}()
    for facet in facet_list, v in facet
        push!(get!(apexes, setdiff(facet, [v]), Int[]), v)
    end
    all(ends -> length(ends) == 2, values(apexes)) ? apexes : nothing
end

"""
Whether the matrix `M` over ZZ[parameters] is a positive characteristic map for every
value of its parameters: on every facet its minor is a constant polynomial ±1, and the
two facets through every ridge lie on opposite sides of it, identically. (A polynomial
equal to ±1 at every integer point is constant, so the facet condition is also necessary.)
"""
function is_positive_identically(M, facet_list::Vector{Vector{Int}})
    unit(d) = is_constant(d) && abs(constant_coefficient(d)) == 1
    all(facet -> unit(det(M[:, facet])), facet_list) || return false
    ridges = ridge_apexes(facet_list)
    isnothing(ridges) && return false
    all(det(M[:, [ends[1]; ridge]]) == -det(M[:, [ends[2]; ridge]]) for (ridge, ends) in ridges)
end

"""Parameter values at which a family is checked: all 0, all 1, all -1 and two random values."""
function sample_values(parameter_count::Int, seed::Int)
    parameter_count == 0 && return [Int[]]
    unique([zeros(Int, parameter_count), ones(Int, parameter_count), -ones(Int, parameter_count),
            rand(Xoshiro(seed), -5:5, parameter_count), rand(Xoshiro(seed + 1), -5:5, parameter_count)])
end

# ---------------------------------------------------------------------------
# Conversion
# ---------------------------------------------------------------------------

"""
The record of a seed: the keys of its JSON record, with `complex`, its `SimplicialComplex`,
added. Each record is self-contained, so it could become one document of an OscarDB
collection, queried on `data.label`, `data.dimension`, `data.picard_number`, ….
"""
function seed_object(seed)
    facet_list = [Int.(facet) for facet in seed["facets"]]
    sort([sort(Int.(collect(face))) for face in minimal_nonfaces(simplicial_complex(facet_list))]) ==
        sort([Int.(face) for face in seed["minimal_nonfaces"]]) ||
        error("$(seed["label"]): the facets and the minimal non-faces disagree")
    Dict{String, Any}(
        "label" => String(seed["label"]),
        "input_name" => String(seed["input_name"]),
        "dimension" => Int(seed["dimension"]),
        "fan_dimension" => Int(seed["fan_dimension"]),
        "picard_number" => Int(seed["picard_number"]),
        "vertices" => Int.(seed["vertices"]),
        "minimal_nonfaces" => [Int.(face) for face in seed["minimal_nonfaces"]],
        "facets" => facet_list,
        # A fresh complex: Oscar saves every property polymake has computed, and the
        # check above computed its Hasse diagram and 0-based faces.
        "complex" => simplicial_complex(facet_list),
    ), facet_list
end

fanlike_json = JSON.parsefile(joinpath(DIR, "fanlike_seeds.json"))
minimal_json = JSON.parsefile(joinpath(DIR, "minimally_nonfanlike_seeds.json"))

checked_fans = 0
fanlike = Dict{String, Any}()
for (position, seed) in enumerate(fanlike_json["seeds"])
    object, facet_list = seed_object(seed)
    families = Dict{String, Any}[]
    for family in seed["families"]
        parameters = String.(family["parameters"])
        M = family_matrix(family["matrix"], parameters)
        is_positive_identically(M, facet_list) ||
            error("$(family["name"]) is not a positive characteristic map for all values of $parameters")
        for point in sample_values(length(parameters), 100 * position)
            N = specialize(M, point)
            is_positive_characteristic(N, facet_list) ||
                error("$(family["name"]) is not a positive characteristic map at $parameters = $point")
            gives_fan(N, facet_list) ||
                error("$(family["name"]) does not give a fan at $parameters = $point")
            global checked_fans += 1
        end
        push!(families, Dict{String, Any}(
            "name" => String(family["name"]),
            "parameters" => parameters,
            "base_facet" => Int.(family["base_facet"]),
            "matrix" => M,
        ))
    end
    # Oscar serializes a tuple, not a vector, of matrices over different rings.
    object["families"] = Tuple(families)
    fanlike[object["label"]] = object
    println(object["label"], ": ", length(families), " families checked")
    flush(stdout)
end

minimal = Dict{String, Any}()
for seed in minimal_json["seeds"]
    object, facet_list = seed_object(seed)
    maps = Dict{String, Any}[]
    for positive in seed["positive_characteristic_maps"]
        parameters = String.(positive["parameters"])
        M = family_matrix(positive["matrix"], parameters)
        overlap = positive["cone_overlap"]
        first_facet, second_facet = Int.(overlap["first_facet"]), Int.(overlap["second_facet"])
        overlap_vertices, coefficients = Int.(overlap["vertices"]), Int.(overlap["coefficients"])
        (first_facet in facet_list && second_facet in facet_list) ||
            error("$(seed["label"]): the cone overlap does not name two facets")
        sort(overlap_vertices) == sort(union(first_facet, second_facet)) ||
            error("$(seed["label"]): the cone overlap does not use the two facets")
        signs_ok = all(coefficients[i] >= 0 for (i, v) in enumerate(overlap_vertices)
                       if v ∉ second_facet) &&
                   all(coefficients[i] <= 0 for (i, v) in enumerate(overlap_vertices)
                       if v ∉ first_facet) &&
                   any(coefficients[i] != 0 for (i, v) in enumerate(overlap_vertices)
                       if (v ∈ first_facet) != (v ∈ second_facet))
        relation = sum(coefficients[i] * M[:, v] for (i, v) in enumerate(overlap_vertices))
        (signs_ok && iszero(relation)) ||
            error("$(seed["label"]): the cone overlap relation does not hold")
        is_positive_identically(M, facet_list) ||
            error("$(seed["label"]): a listed map is not a positive characteristic map")
        for point in sample_values(length(parameters), 1)
            N = specialize(M, point)
            is_positive_characteristic(N, facet_list) ||
                error("$(seed["label"]): a listed map is not a positive characteristic map at $point")
            !gives_fan(N, facet_list) ||
                error("$(seed["label"]): a positive map gives a fan at $point")
        end
        push!(maps, Dict{String, Any}(
            "parameters" => parameters,
            "base_facet" => Int.(positive["base_facet"]),
            "matrix" => M,
            "cone_overlap" => Dict{String, Any}(
                "first_facet" => first_facet,
                "second_facet" => second_facet,
                "vertices" => overlap_vertices,
                "coefficients" => coefficients,
            ),
        ))
    end
    # Oscar 1.9 cannot serialize an empty tuple, or an empty vector of dictionaries,
    # inside a dictionary: the key is left out when there is no map.
    object["positive_characteristic_map_count"] = length(maps)
    isempty(maps) || (object["positive_characteristic_maps"] = Tuple(maps))
    minimal[object["label"]] = object
end

save(joinpath(DIR, "fanlike_seeds.mrdi"), fanlike)
save(joinpath(DIR, "minimally_nonfanlike_seeds.mrdi"), minimal)

# Round trip.
for (name, original) in (("fanlike_seeds.mrdi", fanlike), ("minimally_nonfanlike_seeds.mrdi", minimal))
    loaded = load(joinpath(DIR, name))
    keys(loaded) == keys(original) || error("$name: the labels do not survive the round trip")
    for (label, seed) in original
        keys(loaded[label]) == keys(seed) || error("$name: $label has other keys after loading")
        Set(facets(loaded[label]["complex"])) == Set(facets(seed["complex"])) ||
            error("$name: $label has other facets after loading")
        key = haskey(seed, "families") ? "families" : "positive_characteristic_maps"
        [_strings(f["matrix"]) for f in get(loaded[label], key, ())] ==
            [_strings(f["matrix"]) for f in get(seed, key, ())] ||
            error("$name: $label has other matrices after loading")
    end
end

println("Oscar ", pkgversion(Oscar), ": wrote fanlike_seeds.mrdi (", length(fanlike), " seeds, ",
        sum(seed -> length(seed["families"]), values(fanlike)), " families, ",
        checked_fans, " fans checked) and minimally_nonfanlike_seeds.mrdi (", length(minimal),
        " seeds, ", sum(seed -> seed["positive_characteristic_map_count"], values(minimal)),
        " positive maps)")
