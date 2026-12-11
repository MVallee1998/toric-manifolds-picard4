"""Boundary complex of an `m`-gon with cyclic vertex order `1,…,m`."""
function polygon(m::Integer)
    m >= 3 || throw(ArgumentError("a polygon needs at least three vertices"))
    edges = [[i, i + 1] for i in 1:m-1]
    push!(edges, [1, m])
    SimplicialSphere(edges)
end

function _polynomial_pair(name::String,
                          K::SimplicialSphere,
                          R,
                          parameters,
                          raw::AbstractMatrix;
                          base_facet=[1, 2])
    T = elem_type(R)
    M = Matrix{T}(undef, size(raw)...)
    for i in axes(raw, 1), j in axes(raw, 2)
        M[i, j] = R(raw[i, j])
    end
    pair = CharacteristicPair(K, M;
                              base_facet=base_facet,
                              parameters=String.(parameters))
    FanFamily(name, normalize_at_facet(pair, base_facet))
end

function _surface_blowup(family::FanFamily, edge_start::Int, target_size::Int)
    pair = family.pair
    source_size = length(vertices(pair.complex))
    target_size == source_size + 1 || throw(ArgumentError("a blowup adds one ray"))
    1 <= edge_start <= source_size || throw(BoundsError())
    next_vertex = edge_start == source_size ? 1 : edge_start + 1
    ordered_columns = [pair.matrix[:, _column_index(pair.complex, vertex)]
                       for vertex in 1:source_size]
    exceptional = ordered_columns[edge_start] + ordered_columns[next_vertex]
    rays = Vector{typeof(first(ordered_columns))}()
    if edge_start == source_size
        append!(rays, ordered_columns)
        push!(rays, exceptional)
    else
        append!(rays, ordered_columns[1:edge_start])
        push!(rays, exceptional)
        append!(rays, ordered_columns[edge_start+1:end])
    end
    M = hcat(rays...)
    K = polygon(target_size)
    lifted = CharacteristicPair(K, M;
                                base_facet=[1, 2],
                                parameters=pair.parameters)
    FanFamily("$(family.name)-blowup-$edge_start",
              normalize_at_facet(lifted, [1, 2]))
end

const _HIGHER_SURFACE_CACHE = Dict{Int, Any}()

function _higher_surface_families(m::Int)
    haskey(_HIGHER_SURFACE_CACHE, m) && return _HIGHER_SURFACE_CACHE[m]
    cached_sizes = [size for size in keys(_HIGHER_SURFACE_CACHE) if size < m]
    starting_size = isempty(cached_sizes) ? 6 : maximum(cached_sizes)
    families = starting_size == 6 ? surface_families(6) :
               _HIGHER_SURFACE_CACHE[starting_size]
    for target_size in starting_size+1:m
        blown_up = FanFamily[]
        for family in families, edge_start in 1:target_size-1
            push!(blown_up, _surface_blowup(family, edge_start, target_size))
        end
        pairs = deduplicate_families([family.pair for family in blown_up])
        families = [FanFamily("polygon-$(target_size)-$(index)", pair)
                    for (index, pair) in enumerate(pairs)]
        _HIGHER_SURFACE_CACHE[target_size] = families
    end
    families
end

"""
    surface_families(m)

The fan-giving characteristic pairs on the boundary of an `m`-gon. Entries
named `x` are integer indeterminates. The representatives through six rays are
the surface starting data in the preprint: one family for the triangle,
quadrilateral and pentagon, and three for the hexagon, up to fan isomorphism.
For larger polygons, all equivariant blowups are generated recursively,
quotiented, and cached in memory; this supplies higher-Picard induction data
without a hard-coded ray limit.
"""
function surface_families(m::Integer)
    m >= 3 || throw(ArgumentError("a fan surface needs at least three rays"))
    m > 6 && return _higher_surface_families(Int(m))
    K = polygon(m)
    if m == 3
        pair = CharacteristicPair(K, [1 0 -1; 0 1 -1]; base_facet=[1, 2])
        return FanFamily[FanFamily("triangle", pair)]
    end

    R, (x,) = polynomial_ring(ZZ, ["x"])
    if m == 4
        return FanFamily[_polynomial_pair(
            "hirzebruch", K, R, ["x"], [1 0 -1 x; 0 1 0 -1])]
    elseif m == 5
        return FanFamily[_polynomial_pair(
            "pentagon", K, R, ["x"], [1 0 -1 -1 x; 0 1 1 0 -1])]
    end

    FanFamily[
        _polynomial_pair(
            "hexagon-I", K, R, ["x"],
            [1 1 0 -1 -1 x; 0 1 1 1 0 -1]),
        _polynomial_pair(
            "hexagon-II", K, R, ["x"],
            [1 0 -1 -1 -1 x; 0 1 2 1 0 -1]),
        _polynomial_pair(
            "hexagon-III", K, R, ["x"],
            [1 0 -1 -1 x-1 x; 0 1 1 0 -1 -1]),
    ]
end

"""
    bott_family(K; name="Bott")

Return the complete upper-triangular Bott normal form on a crosspolytope
boundary of arbitrary dimension.  The vertex labels and opposite pairs are
recovered from `K`, so the construction is not tied to the Picard-four data.
"""
function bott_family(K::SimplicialSphere; name::AbstractString="Bott")
    rank = fan_dimension(K)
    length(vertices(K)) == 2rank ||
        throw(ArgumentError("a crosspolytope boundary has twice as many vertices as its rank"))
    isnothing(find_isomorphism(K, crosspolytope_boundary(rank))) || begin
        base = first(K.facets)
        opposites = Int[]
        for vertex in base
            candidates = [other for other in K.vertices
                          if other != vertex &&
                             !any(facet -> vertex in facet && other in facet, K.facets)]
            length(candidates) == 1 ||
                throw(ArgumentError("could not recover a unique opposite for $vertex"))
            push!(opposites, first(candidates))
        end
        parameters = ["a$(row)_$(column)" for column in 2:rank for row in 1:column-1]
        ring, variables = polynomial_ring(ZZ, parameters)
        M = fill(zero(ring), rank, length(K.vertices))
        for (row, vertex) in enumerate(base)
            M[row, _column_index(K, vertex)] = one(ring)
        end
        parameter_index = 1
        for column in 1:rank
            target = _column_index(K, opposites[column])
            M[column, target] = -one(ring)
            for row in 1:column-1
                M[row, target] = variables[parameter_index]
                parameter_index += 1
            end
        end
        pair = CharacteristicPair(K, M; base_facet=base, parameters=parameters)
        return FanFamily(String(name), pair)
    end
    throw(ArgumentError("the complex is not a crosspolytope boundary"))
end
