"""
    SimplicialSphere(facets)

A finite pure simplicial complex represented by its facets.  Vertex labels are
positive integers, but they need not be consecutive (links retain the labels of
their parent complex).

The classification data consist of PL spheres, hence the name.  The constructor
checks purity and the facet representation; it deliberately does not attempt an
expensive PL-sphere recognition.
"""
struct SimplicialSphere
    facets::Vector{Vector{Int}}
    vertices::Vector{Int}

    function SimplicialSphere(raw_facets::AbstractVector)
        isempty(raw_facets) && throw(ArgumentError("a complex needs at least one facet"))
        fs = [sort!(unique!(Int.(collect(f)))) for f in raw_facets]
        any(isempty, fs) && throw(ArgumentError("facets must be nonempty"))
        any(v -> v < 1, Iterators.flatten(fs)) &&
            throw(ArgumentError("vertex labels must be positive"))
        r = length(first(fs))
        all(f -> length(f) == r, fs) || throw(ArgumentError("the complex is not pure"))
        sort!(fs)
        unique!(fs)
        verts = sort!(unique!(reduce(vcat, fs)))
        new(fs, verts)
    end
end

facets(K::SimplicialSphere) = K.facets
vertices(K::SimplicialSphere) = K.vertices
fan_dimension(K::SimplicialSphere) = length(first(K.facets))
sphere_dimension(K::SimplicialSphere) = fan_dimension(K) - 1
picard_number(K::SimplicialSphere) = length(K.vertices) - fan_dimension(K)

Base.:(==)(K::SimplicialSphere, L::SimplicialSphere) =
    K.vertices == L.vertices && K.facets == L.facets
Base.hash(K::SimplicialSphere, h::UInt) = hash((K.vertices, K.facets), h)

function Base.show(io::IO, K::SimplicialSphere)
    print(io,
          "SimplicialSphere(dim=", sphere_dimension(K),
          ", vertices=", length(K.vertices),
          ", facets=", length(K.facets), ")")
end

function _combinations(xs::AbstractVector{T}, k::Integer) where T
    k < 0 && return Vector{Vector{T}}()
    k == 0 && return [T[]]
    k > length(xs) && return Vector{Vector{T}}()
    result = Vector{Vector{T}}()
    work = Vector{T}(undef, k)
    function visit(start::Int, depth::Int)
        if depth > k
            push!(result, copy(work))
            return
        end
        last = length(xs) - (k - depth)
        for i in start:last
            work[depth] = xs[i]
            visit(i + 1, depth + 1)
        end
    end
    visit(1, 1)
    result
end

_contains_sorted(container::AbstractVector{Int}, subset::AbstractVector{Int}) =
    all(v -> v in container, subset)

"""Return all `k`-element faces in lexicographic order."""
function faces(K::SimplicialSphere, k::Integer)
    0 <= k <= fan_dimension(K) || throw(ArgumentError("invalid face cardinality $k"))
    k == 0 && return [Int[]]
    seen = Dict{Tuple, Nothing}()
    for facet in K.facets, face in _combinations(facet, k)
        seen[Tuple(face)] = nothing
    end
    sort!([collect(Int, key) for key in keys(seen)])
end

"""Test whether `sigma` is a face of `K`."""
function _is_face(K::SimplicialSphere, sigma::AbstractVector{Int})
    isempty(sigma) || any(f -> _contains_sorted(f, sigma), K.facets)
end

"""
    link(K, sigma; relabel_vertices=false)

Return the simplicial link of `sigma`.  By default original vertex labels are
preserved.  With `relabel_vertices=true`, labels become `1:m` in increasing old
label order.
"""
function link(K::SimplicialSphere,
              sigma::AbstractVector{<:Integer};
              relabel_vertices::Bool=false)
    s = sort!(unique!(Int.(collect(sigma))))
    _is_face(K, s) || throw(ArgumentError("$s is not a face"))
    linked = Vector{Vector{Int}}()
    sset = Set(s)
    for facet in K.facets
        _contains_sorted(facet, s) || continue
        push!(linked, [v for v in facet if v ∉ sset])
    end
    isempty(linked) && throw(ArgumentError("the link has no nonempty facets"))
    L = SimplicialSphere(linked)
    relabel_vertices ? first(relabel(L)) : L
end

link(K::SimplicialSphere, vertex::Integer; kwargs...) = link(K, [vertex]; kwargs...)

"""
    relabel(K, ordered_vertices=vertices(K))

Relabel `ordered_vertices[i]` as `i`.  The returned dictionary records the map
from old labels to new labels.
"""
function relabel(K::SimplicialSphere,
                 ordered_vertices::AbstractVector{<:Integer}=K.vertices)
    order = Int.(collect(ordered_vertices))
    sort(order) == K.vertices || throw(ArgumentError("the vertex order is incomplete"))
    old_to_new = Dict(old => new for (new, old) in enumerate(order))
    fs = [[old_to_new[v] for v in facet] for facet in K.facets]
    SimplicialSphere(fs), old_to_new
end

"""Decode the bit-mask facet format used by the CSPLS database."""
function _decode_facets(masks::AbstractVector{<:Integer})
    result = Vector{Vector{Int}}()
    for raw in masks
        raw > 0 || throw(ArgumentError("facet masks must be positive"))
        mask = Int(raw)
        facet = Int[]
        while mask != 0
            bit = trailing_zeros(mask) + 1
            push!(facet, bit)
            mask &= mask - 1
        end
        push!(result, facet)
    end
    result
end

"""
    load_cspls(path)

Read one CSPLS file.  Each nonempty line is a JSON-style integer array whose
entries are bit masks encoding the facets of one sphere.
"""
function load_cspls(path::AbstractString)
    result = SimplicialSphere[]
    for line in eachline(path)
        isempty(strip(line)) && continue
        masks = parse.(Int, [m.match for m in eachmatch(r"\d+", line)])
        push!(result, SimplicialSphere(_decode_facets(masks)))
    end
    result
end

"""Boundary complex of the `n`-dimensional crosspolytope."""
function crosspolytope_boundary(n::Integer)
    n >= 1 || throw(ArgumentError("the dimension must be positive"))
    pairs = [[2i - 1, 2i] for i in 1:n]
    facets = Vector{Vector{Int}}()
    function choose(i::Int, facet::Vector{Int})
        if i > n
            push!(facets, copy(facet))
            return
        end
        for vertex in pairs[i]
            push!(facet, vertex)
            choose(i + 1, facet)
            pop!(facet)
        end
    end
    choose(1, Int[])
    SimplicialSphere(facets)
end

"""
    load_picard4_candidates(data_directory)

Load the 3,152 non-suspension records in the CSPLS files and add the omitted
four-dimensional crosspolytope boundary.  The resulting 3,153 complexes are the
complete toric-colorable Picard-four input stated in the preprint.
"""
function load_picard4_candidates(data_directory::AbstractString)
    paths = sort!(filter(path -> startswith(basename(path), "CSPLS_"),
                         readdir(data_directory; join=true)))
    candidates = reduce(vcat, (load_cspls(path) for path in paths); init=SimplicialSphere[])
    cross = crosspolytope_boundary(4)
    any(K -> !isnothing(find_isomorphism(K, cross)), candidates) || push!(candidates, cross)
    sort!(candidates; by=K -> (fan_dimension(K), length(K.facets), K.facets))
    candidates
end

"""
    is_seed(K)

Return `true` exactly when `K` is not a simplicial wedge.  A pair of vertices
is a wedge pair when every facet contains at least one of them and some facet
contains both.  Requiring the latter condition is important: in a suspension
every facet contains exactly one suspension vertex, but a suspension can still
be a seed (the four-crosspolytope boundary is the Picard-four example).
"""
function is_seed(K::SimplicialSphere)
    for pair in _combinations(K.vertices, 2)
        all(f -> pair[1] in f || pair[2] in f, K.facets) || continue
        if any(f -> pair[1] in f && pair[2] in f, K.facets)
            return false
        end
    end
    true
end

"""
    load_facet_lists(path)

Read one simplicial complex per line, each written as a nested list of facets
such as `[[1, 2], [2, 3], [3, 1]]`.
"""
function load_facet_lists(path::AbstractString)
    result = SimplicialSphere[]
    for (line_number, line) in enumerate(eachline(path))
        isempty(strip(line)) && continue
        raw_facets = Vector{Vector{Int}}()
        for match in eachmatch(r"\[[\d,\s]+\]", line)
            entries = parse.(Int, [m.match for m in eachmatch(r"\d+", match.match)])
            isempty(entries) || push!(raw_facets, entries)
        end
        isempty(raw_facets) &&
            throw(ArgumentError("no facets found on line $line_number of $path"))
        push!(result, SimplicialSphere(raw_facets))
    end
    result
end

function _cofacet_count(K::SimplicialSphere, sigma::AbstractVector{Int})
    count(f -> _contains_sorted(f, sigma), K.facets)
end

function _vertex_signature(K::SimplicialSphere, v::Int)
    degree = _cofacet_count(K, [v])
    codegrees = sort!([_cofacet_count(K, sort([v, w])) for w in K.vertices if w != v])
    (degree, Tuple(codegrees))
end

"""
    find_isomorphisms(K, L; limit=typemax(Int))

Return simplicial isomorphisms as dictionaries carrying vertex labels of `K` to
vertex labels of `L`.  The backtracking uses all partial cofacet counts, which
is effective for the small Picard-four complexes and remains correct for
neighborly examples where graph invariants alone contain little information.
"""
function find_isomorphisms(K::SimplicialSphere,
                           L::SimplicialSphere;
                           limit::Integer=typemax(Int))
    fan_dimension(K) == fan_dimension(L) || return Dict{Int, Int}[]
    length(K.vertices) == length(L.vertices) || return Dict{Int, Int}[]
    length(K.facets) == length(L.facets) || return Dict{Int, Int}[]
    limit >= 1 || return Dict{Int, Int}[]

    signatures_K = Dict(v => _vertex_signature(K, v) for v in K.vertices)
    signatures_L = Dict(v => _vertex_signature(L, v) for v in L.vertices)
    candidates = Dict(v => [w for w in L.vertices if signatures_K[v] == signatures_L[w]]
                      for v in K.vertices)
    any(isempty, values(candidates)) && return Dict{Int, Int}[]

    order = sort(K.vertices;
                 by=v -> (length(candidates[v]), -first(signatures_K[v]), v))
    assignment = Dict{Int, Int}()
    used = Set{Int}()
    rank = fan_dimension(K)
    target_facets = Set(Tuple(f) for f in L.facets)
    result = Dict{Int, Int}[]

    function compatible(source::Int, target::Int)
        previous = collect(keys(assignment))
        max_size = min(rank - 1, length(previous))
        for k in 0:max_size, subset in _combinations(previous, k)
            source_face = sort!([subset; source])
            target_face = sort!([[assignment[v] for v in subset]; target])
            _cofacet_count(K, source_face) == _cofacet_count(L, target_face) || return false
        end
        true
    end

    function search(depth::Int)
        if depth > length(order)
            mapped = Set(Tuple(sort!([assignment[v] for v in f])) for f in K.facets)
            if mapped == target_facets
                push!(result, copy(assignment))
                return length(result) >= limit
            end
            return false
        end
        source = order[depth]
        for target in candidates[source]
            target in used && continue
            compatible(source, target) || continue
            assignment[source] = target
            push!(used, target)
            stop = search(depth + 1)
            delete!(used, target)
            delete!(assignment, source)
            stop && return true
        end
        false
    end

    search(1)
    result
end

"""Return one simplicial isomorphism, or `nothing` when none exists."""
function find_isomorphism(K::SimplicialSphere, L::SimplicialSphere)
    result = find_isomorphisms(K, L; limit=1)
    isempty(result) ? nothing : first(result)
end

"""Return the inclusion-minimal nonfaces of a finite simplicial complex."""
function minimal_nonfaces(K::SimplicialSphere)
    result = Vector{Vector{Int}}()
    for size in 2:length(K.vertices)
        for candidate in _combinations(K.vertices, size)
            _is_face(K, candidate) && continue
            all(i -> _is_face(K, [candidate[j] for j in eachindex(candidate) if j != i]),
                eachindex(candidate)) || continue
            push!(result, candidate)
        end
    end
    result
end

_is_crosspolytope(K::SimplicialSphere) =
    length(vertices(K)) == 2fan_dimension(K) &&
    !isnothing(find_isomorphism(K, crosspolytope_boundary(fan_dimension(K))))
