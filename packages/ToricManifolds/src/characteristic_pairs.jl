"""
    CharacteristicPair(K, matrix; base_facet=first(facets(K)), parameters=[])

A characteristic-map candidate whose columns follow `vertices(K)`.  Entries may
be integers or multivariate polynomials.  `base_facet` is ordered: after
normalization, its columns are the identity in precisely this order.
"""
struct CharacteristicPair{T}
    complex::SimplicialSphere
    matrix::Matrix{T}
    base_facet::Vector{Int}
    parameters::Vector{String}

    function CharacteristicPair(K::SimplicialSphere,
                                M::AbstractMatrix{T};
                                base_facet::AbstractVector{<:Integer}=first(K.facets),
                                parameters::AbstractVector{<:AbstractString}=String[]) where T
        size(M) == (fan_dimension(K), length(K.vertices)) ||
            throw(DimensionMismatch("expected a $(fan_dimension(K))×$(length(K.vertices)) matrix"))
        base = Int.(collect(base_facet))
        sort(base) in K.facets || throw(ArgumentError("the base is not a facet"))
        new{T}(K, Matrix{T}(M), base, String.(parameters))
    end
end

struct FanFamily{T}
    name::String
    pair::CharacteristicPair{T}
end

function Base.show(io::IO, pair::CharacteristicPair)
    print(io,
          "CharacteristicPair(dim=", fan_dimension(pair.complex),
          ", rays=", length(vertices(pair.complex)),
          ", parameters=", pair.parameters, ")")
end

_column_index(K::SimplicialSphere, vertex::Int) = begin
    i = findfirst(==(vertex), K.vertices)
    isnothing(i) && throw(ArgumentError("unknown vertex $vertex"))
    i
end

function _minor(M::AbstractMatrix, rows::AbstractVector{Int}, cols::AbstractVector{Int})
    M[rows, cols]
end

function _exact_div(a::Integer, b::Integer)
    q, r = divrem(a, b)
    iszero(r) || throw(ArgumentError("non-exact division in Bareiss determinant"))
    q
end
_exact_div(a, b) = divexact(a, b)

"""Fraction-free determinant over integers or a polynomial integral domain."""
function _det_bareiss(M::AbstractMatrix)
    n, m = size(M)
    n == m || throw(DimensionMismatch("determinants require a square matrix"))
    n == 0 && return 1
    n == 1 && return M[1, 1]
    A = copy(M)
    sign = 1
    previous = one(A[1, 1])
    for k in 1:n-1
        pivot_row = findfirst(i -> !iszero(A[i, k]), k:n)
        isnothing(pivot_row) && return zero(A[1, 1])
        pivot_row = k - 1 + pivot_row
        if pivot_row != k
            A[k, :], A[pivot_row, :] = copy(A[pivot_row, :]), copy(A[k, :])
            sign = -sign
        end
        pivot = A[k, k]
        for i in k+1:n, j in k+1:n
            numerator = A[i, j] * pivot - A[i, k] * A[k, j]
            A[i, j] = k == 1 ? numerator : _exact_div(numerator, previous)
        end
        for i in k+1:n
            A[i, k] = zero(A[i, k])
        end
        previous = pivot
    end
    sign * A[n, n]
end

function _facet_matrix(pair::CharacteristicPair, facet::AbstractVector{Int})
    indices = [_column_index(pair.complex, v) for v in facet]
    pair.matrix[:, indices]
end

"""
    universal_pair(K; base_facet=first(facets(K)), prefix="x")

Construct `[I | A]` over a multivariate integer polynomial ring.  One variable
is introduced for every entry outside the ordered base facet.
"""
function universal_pair(K::SimplicialSphere;
                        base_facet::AbstractVector{<:Integer}=first(K.facets),
                        prefix::AbstractString="x")
    base = Int.(collect(base_facet))
    sort(base) in K.facets || throw(ArgumentError("the base is not a facet"))
    outside = [v for v in K.vertices if v ∉ Set(base)]
    names = ["$(prefix)_$(v)_$(row)" for v in outside for row in 1:fan_dimension(K)]
    R, variables = polynomial_ring(ZZ, names)
    T = elem_type(R)
    M = fill(zero(R), fan_dimension(K), length(K.vertices))
    for (row, vertex) in enumerate(base)
        M[row, _column_index(K, vertex)] = one(R)
    end
    i = 1
    for vertex in outside, row in 1:fan_dimension(K)
        M[row, _column_index(K, vertex)] = variables[i]
        i += 1
    end
    CharacteristicPair(K, M; base_facet=base, parameters=names)
end

function _permutation_sign(from::AbstractVector{Int}, to::AbstractVector{Int})
    sort(from) == sort(to) || throw(ArgumentError("not permutations of the same facet"))
    p = [findfirst(==(v), from) for v in to]
    inversions = sum(p[i] > p[j] for i in eachindex(p) for j in i+1:length(p))
    iseven(inversions) ? 1 : -1
end

"""
    orientation(K; base_facet=first(facets(K)), base_sign=1)

Orient all sorted facets by propagation across ridges.  The result is aligned
with `facets(K)` and stores the determinant sign required for positivity.
"""
function orientation(K::SimplicialSphere;
                     base_facet::AbstractVector{<:Integer}=first(K.facets),
                     base_sign::Integer=1)
    base = sort(Int.(collect(base_facet)))
    base_index = findfirst(==(base), K.facets)
    isnothing(base_index) && throw(ArgumentError("the base is not a facet"))
    signs = zeros(Int, length(K.facets))
    signs[base_index] = sign(base_sign)
    queue = [base_index]
    while !isempty(queue)
        i = popfirst!(queue)
        f = K.facets[i]
        for (j, g) in enumerate(K.facets)
            signs[j] != 0 && continue
            ridge = intersect(f, g)
            length(ridge) == fan_dimension(K) - 1 || continue
            pos_f = findfirst(v -> v ∉ ridge, f)
            pos_g = findfirst(v -> v ∉ ridge, g)
            signs[j] = signs[i] * (-1)^(pos_f + pos_g - 1)
            push!(queue, j)
        end
    end
    any(iszero, signs) && throw(ArgumentError("the facet adjacency graph is disconnected"))
    signs
end

function _pair_orientation(pair::CharacteristicPair)
    sorted_base = sort(pair.base_facet)
    determinant = _det_bareiss(_facet_matrix(pair, sorted_base))
    if determinant == one(determinant)
        base_sign = 1
    elseif determinant == -one(determinant)
        base_sign = -1
    else
        throw(ArgumentError("the base facet is not identically unimodular"))
    end
    orientation(pair.complex; base_facet=sorted_base, base_sign=base_sign)
end

"""Return one positivity equation `det(λ_σ)-o(σ)` per facet."""
function determinant_equations(pair::CharacteristicPair; unique_only::Bool=true)
    signs = _pair_orientation(pair)
    equations = [_det_bareiss(_facet_matrix(pair, facet)) - signs[i]
                 for (i, facet) in enumerate(pair.complex.facets)]
    equations = [e for e in equations if !iszero(e)]
    if unique_only
        result = eltype(equations)[]
        for equation in equations
            (equation in result || -equation in result) || push!(result, equation)
        end
        return result
    end
    equations
end

"""Check the non-singularity condition identically over all parameters."""
function is_characteristic(pair::CharacteristicPair)
    all(facet -> begin
            d = _det_bareiss(_facet_matrix(pair, facet))
            d == one(d) || d == -one(d)
        end,
        pair.complex.facets)
end

"""Check positivity identically over all parameters."""
function is_positive(pair::CharacteristicPair)
    signs = _pair_orientation(pair)
    all(item -> begin
            i, facet = item
            _det_bareiss(_facet_matrix(pair, facet)) == signs[i]
        end,
        enumerate(pair.complex.facets))
end

function _unimodular_inverse(M::AbstractMatrix)
    n, m = size(M)
    n == m || throw(DimensionMismatch("the base matrix must be square"))
    determinant = _det_bareiss(M)
    (determinant == one(determinant) || determinant == -one(determinant)) ||
        throw(ArgumentError("the chosen facet is not identically unimodular"))
    result = similar(M)
    if n == 1
        result[1, 1] = determinant
        return result
    end
    all_rows = collect(1:n)
    all_cols = collect(1:n)
    for i in 1:n, j in 1:n
        rows = [r for r in all_rows if r != j]
        cols = [c for c in all_cols if c != i]
        result[i, j] = determinant * (-1)^(i + j) * _det_bareiss(M[rows, cols])
    end
    result
end

"""Normalize a pair so that the given ordered facet becomes the identity."""
function normalize_at_facet(pair::CharacteristicPair,
                            ordered_facet::AbstractVector{<:Integer})
    base = Int.(collect(ordered_facet))
    sort(base) in pair.complex.facets || throw(ArgumentError("the base is not a facet"))
    B = _facet_matrix(pair, base)
    normalized = _unimodular_inverse(B) * pair.matrix
    CharacteristicPair(pair.complex, normalized;
                       base_facet=base,
                       parameters=pair.parameters)
end

"""
    projected_pair(pair, sigma; relabel_vertices=false)

Compute the projected characteristic pair on `link(K,sigma)` using a containing
facet as a unimodular basis.
"""
function projected_pair(pair::CharacteristicPair,
                        sigma::AbstractVector{<:Integer};
                        relabel_vertices::Bool=false)
    s = sort!(unique!(Int.(collect(sigma))))
    containing = findfirst(f -> _contains_sorted(f, s), pair.complex.facets)
    isnothing(containing) && throw(ArgumentError("$s is not a face"))
    facet = pair.complex.facets[containing]
    ordered = [s; [v for v in facet if v ∉ Set(s)]]
    normalized = normalize_at_facet(pair, ordered)
    L = link(pair.complex, s)
    kept_rows = length(s)+1:fan_dimension(pair.complex)
    kept_columns = [_column_index(pair.complex, v) for v in L.vertices]
    projected = normalized.matrix[kept_rows, kept_columns]
    base = [v for v in facet if v ∉ Set(s)]
    if relabel_vertices
        relabeled, old_to_new = relabel(L)
        return CharacteristicPair(relabeled, projected;
                                  base_facet=[old_to_new[v] for v in base],
                                  parameters=pair.parameters)
    end
    CharacteristicPair(L, projected; base_facet=base, parameters=pair.parameters)
end

projected_pair(pair::CharacteristicPair, vertex::Integer; kwargs...) =
    projected_pair(pair, [vertex]; kwargs...)

"""Substitute integer values for every parameter of a polynomial family."""
function specialize(pair::CharacteristicPair, values::AbstractVector{<:Integer})
    length(values) == length(pair.parameters) ||
        throw(DimensionMismatch("expected $(length(pair.parameters)) parameter values"))
    isempty(pair.parameters) && return pair
    M = Matrix{BigInt}(undef, size(pair.matrix)...)
    substitutions = BigInt.(values)
    for i in axes(M, 1), j in axes(M, 2)
        M[i, j] = BigInt(evaluate(pair.matrix[i, j], substitutions))
    end
    CharacteristicPair(pair.complex, M; base_facet=pair.base_facet)
end

function specialize(pair::CharacteristicPair, values::AbstractDict)
    ordered = [values[name] for name in pair.parameters]
    specialize(pair, ordered)
end
