"""A positivity system obtained by lifting one classified characteristic pair from a link."""
struct ExtensionProblem{T}
    complex::SimplicialSphere
    vertex::Int
    link_family::String
    link_isomorphism::Dict{Int, Int}
    pair::CharacteristicPair{T}
    equations::Vector{T}
    inherited_parameters::Vector{String}
    lift_parameters::Vector{String}
end

function Base.show(io::IO, problem::ExtensionProblem)
    print(io,
          "ExtensionProblem(vertex=", problem.vertex,
          ", link=", repr(problem.link_family),
          ", equations=", length(problem.equations),
          ", unknowns=", length(problem.lift_parameters), ")")
end

function _embed_entry(entry, target_ring, target_parameters, has_parameters::Bool)
    has_parameters ? evaluate(entry, target_parameters) : target_ring(entry)
end

"""
    extension_problems(K, vertex, link_families; all_isomorphisms=true)

Normalize at a facet through `vertex`, glue every compatible classified link
pair into the lower block, and return the remaining determinant-orientation
systems.  This is the characteristic-pair form of the link induction described
in the preprint.

No bounded enumeration is used: parameters already present in a link remain
indeterminates, and every as-yet unconstrained entry receives a new integer
indeterminate.
"""
function extension_problems(K::SimplicialSphere,
                            vertex::Integer,
                            link_families::AbstractVector;
                            all_isomorphisms::Bool=true)
    v = Int(vertex)
    v in K.vertices || throw(ArgumentError("unknown vertex $v"))
    actual_link = link(K, v)
    containing_facets = [f for f in K.facets if v in f]
    isempty(containing_facets) && throw(ArgumentError("the vertex belongs to no facet"))
    full_base_sorted = first(containing_facets)
    link_base = [u for u in full_base_sorted if u != v]
    full_base = [v; link_base]
    rank = fan_dimension(K)
    link_vertices = Set(actual_link.vertices)
    result = ExtensionProblem[]

    for family in link_families
        isomorphisms = find_isomorphisms(actual_link, family.pair.complex;
                                         limit=all_isomorphisms ? typemax(Int) : 1)
        for isomorphism in isomorphisms
            target_base = [isomorphism[u] for u in link_base]
            normalized_link = normalize_at_facet(family.pair, target_base)

            family_token = replace(family.name, r"[^A-Za-z0-9_]" => "_")
            inherited = ["link_$(family_token)_$(name)"
                         for name in family.pair.parameters]
            free_positions = Tuple{Int, Int}[]
            for u in K.vertices
                u in full_base && continue
                if u in link_vertices
                    push!(free_positions, (u, 1))
                else
                    append!(free_positions, [(u, row) for row in 1:rank])
                end
            end
            lift_names = ["lift_$(u)_$(row)" for (u, row) in free_positions]
            names = [inherited; lift_names]
            isempty(names) && throw(ArgumentError("the extension unexpectedly has no variables"))
            R, variables = polynomial_ring(ZZ, names)
            T = elem_type(R)
            inherited_vars = variables[1:length(inherited)]
            lift_vars = variables[length(inherited)+1:end]
            lift_by_position = Dict(position => lift_vars[i]
                                    for (i, position) in enumerate(free_positions))

            M = fill(zero(R), rank, length(K.vertices))
            for (row, u) in enumerate(full_base)
                M[row, _column_index(K, u)] = one(R)
            end

            has_inherited = !isempty(family.pair.parameters)
            for u in actual_link.vertices
                u in link_base && continue
                source_vertex = isomorphism[u]
                source_column = _column_index(normalized_link.complex, source_vertex)
                target_column = _column_index(K, u)
                M[1, target_column] = lift_by_position[(u, 1)]
                for lower_row in 1:rank-1
                    entry = normalized_link.matrix[lower_row, source_column]
                    M[lower_row + 1, target_column] =
                        _embed_entry(entry, R, inherited_vars, has_inherited)
                end
            end

            for u in K.vertices
                (u in full_base || u in link_vertices) && continue
                column = _column_index(K, u)
                for row in 1:rank
                    M[row, column] = lift_by_position[(u, row)]
                end
            end

            pair = CharacteristicPair(K, M;
                                      base_facet=full_base,
                                      parameters=names)
            equations = determinant_equations(pair)
            push!(result,
                  ExtensionProblem(K,
                                   v,
                                   family.name,
                                   isomorphism,
                                   pair,
                                   equations,
                                   inherited,
                                   lift_names))
        end
    end
    result
end
