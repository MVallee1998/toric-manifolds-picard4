function _permuted_pair(pair::CharacteristicPair, automorphism::Dict{Int, Int})
    K = pair.complex
    Set(keys(automorphism)) == Set(K.vertices) ||
        throw(ArgumentError("the automorphism has the wrong domain"))
    inverse = Dict(target => source for (source, target) in automorphism)
    M = similar(pair.matrix)
    for target in K.vertices
        M[:, _column_index(K, target)] = pair.matrix[:, _column_index(K, inverse[target])]
    end
    CharacteristicPair(K, M;
                       base_facet=[automorphism[v] for v in pair.base_facet],
                       parameters=pair.parameters)
end

function _affine_coordinates(pair::CharacteristicPair)
    parameter_count = length(pair.parameters)
    entries = collect(pair.matrix)
    constants = zeros(BigInt, length(entries))
    coefficients_matrix = zeros(BigInt, length(entries), parameter_count)
    for (row, entry) in enumerate(entries)
        if entry isa Integer || entry isa ZZRingElem
            constants[row] = BigInt(entry)
            continue
        end
        total_degree(entry) <= 1 || return nothing
        for (coefficient, exponents) in zip(coefficients(entry), exponent_vectors(entry))
            c = BigInt(coefficient)
            degree = sum(exponents)
            if degree == 0
                constants[row] += c
            elseif degree == 1
                column = findfirst(==(1), exponents)
                coefficients_matrix[row, column] += c
            else
                return nothing
            end
        end
    end
    constants, coefficients_matrix
end

function _homogeneous_affine_generators(pair::CharacteristicPair)
    data = _affine_coordinates(pair)
    isnothing(data) && return nothing
    constants, coefficients_matrix = data
    ambient_dimension = length(constants) + 1
    generators = zeros(BigInt, ambient_dimension, size(coefficients_matrix, 2) + 1)
    generators[1:end-1, 1] = constants
    generators[end, 1] = 1
    generators[1:end-1, 2:end] = coefficients_matrix
    generators
end

function _row_lattice_signature(rows::AbstractMatrix{<:Integer})
    H = hnf(matrix(ZZ, BigInt.(rows)))
    result = Tuple[]
    for i in 1:nrows(H)
        row = Tuple(BigInt(H[i, j]) for j in 1:ncols(H))
        any(x -> !iszero(x), row) && push!(result, row)
    end
    Tuple(result)
end

function _affine_lattice_contains(container::AbstractMatrix{<:Integer},
                                  contained::AbstractMatrix{<:Integer})
    container_rows = transpose(container)
    contained_rows = transpose(contained)
    _row_lattice_signature(vcat(container_rows, contained_rows)) ==
        _row_lattice_signature(container_rows)
end

function _polynomial_coefficient_vectors(pair::CharacteristicPair,
                                         origin::Vector{BigInt})
    entries = collect(pair.matrix)
    length(entries) == length(origin) || throw(DimensionMismatch())
    parameter_count = length(pair.parameters)
    coefficients_by_monomial = Dict{Tuple, Vector{BigInt}}()
    zero_exponents = Tuple(zeros(Int, parameter_count))
    coefficients_by_monomial[zero_exponents] = -copy(origin)
    for (coordinate, entry) in enumerate(entries)
        if entry isa Integer || entry isa ZZRingElem
            coefficients_by_monomial[zero_exponents][coordinate] += BigInt(entry)
            continue
        end
        for (coefficient, exponents) in zip(coefficients(entry), exponent_vectors(entry))
            key = Tuple(Int.(exponents))
            vector = get!(coefficients_by_monomial, key,
                          zeros(BigInt, length(entries)))
            vector[coordinate] += BigInt(coefficient)
        end
    end
    collect(values(coefficients_by_monomial))
end

function _polynomial_family_in_affine_lattice(container::CharacteristicPair,
                                               contained::CharacteristicPair)
    data = _affine_coordinates(container)
    isnothing(data) && return false
    origin, directions = data
    coefficient_vectors = _polynomial_coefficient_vectors(contained, origin)
    required = isempty(coefficient_vectors) ?
               zeros(BigInt, length(origin), 0) : hcat(coefficient_vectors...)
    if size(directions, 2) == 0
        return all(iszero, required)
    end
    _affine_lattice_contains(directions, required)
end

"""
    affine_family_contains(container, contained; up_to_automorphism=true)

Decide containment of two integral affine characteristic-pair families.  Both
are normalized at the same facet, and parameter images are compared as affine
lattices over `ZZ`.  With `up_to_automorphism`, all automorphisms of the support
are allowed on the container.
"""
function affine_family_contains(container::CharacteristicPair,
                                contained::CharacteristicPair;
                                up_to_automorphism::Bool=true)
    container.complex == contained.complex || return false
    K = container.complex
    automorphisms = up_to_automorphism ? find_isomorphisms(K, K) :
                                        [Dict(v => v for v in K.vertices)]
    for automorphism in automorphisms
        transformed = _permuted_pair(container, automorphism)
        # Try the transformed family's own identity facet first.  This keeps
        # the container affine and, whenever the two chosen bases correspond,
        # keeps the contained family affine as well.  Normalizing both sides at
        # an unrelated canonical facet can introduce spurious products of
        # parameters and used to hide even literal duplicate families.
        bases = Vector{Vector{Int}}([transformed.base_facet])
        for facet in K.facets
            any(base -> sort(base) == facet, bases) || push!(bases, facet)
        end
        for base in bases
            normalized_container = normalize_at_facet(transformed, base)
            normalized_contained = normalize_at_facet(contained, base)
            _polynomial_family_in_affine_lattice(normalized_container,
                                                 normalized_contained) && return true
        end
    end
    false
end

"""Remove equal or special-case affine families, optionally modulo symmetries."""
function deduplicate_families(families::AbstractVector{<:CharacteristicPair};
                              up_to_automorphism::Bool=true)
    families[_deduplicated_indices(families; up_to_automorphism=up_to_automorphism)]
end

function _deduplicated_indices(families::AbstractVector{<:CharacteristicPair};
                               up_to_automorphism::Bool=true)
    keep = trues(length(families))
    for i in eachindex(families)
        for j in eachindex(families)
            i == j && continue
            affine_family_contains(families[j], families[i];
                                   up_to_automorphism=up_to_automorphism) || continue
            reverse_containment = affine_family_contains(families[i], families[j];
                                                          up_to_automorphism=up_to_automorphism)
            if !reverse_containment || j < i
                keep[i] = false
                break
            end
        end
    end
    findall(keep)
end
