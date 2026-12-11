# All positive characteristic maps over a simplicial sphere, from the whole
# determinant = orientation system.  This needs no link data and no choice of
# vertex: it is the direct form of the statement "K admits no positive
# characteristic map" (or "K admits exactly these, and none is fan-giving").

"""
All positive characteristic maps over `complex` up to Davis–Januszkiewicz
equivalence (the action of `GL(n, ℤ)`), obtained by solving the whole positivity
system of the matrix `[I | X]`: the columns of `base_facet` form the identity
and every other entry is an integer unknown.  Since the columns of any facet of
a characteristic map form a basis of `ℤⁿ`, every positive characteristic map
over `complex` is equivalent to exactly one integral solution.

- `equation_count`: the number of distinct determinant equations;
- `families[i]`: the integral solutions of one component, as a characteristic
  pair with integer parameters (none if the solution is rigid), and
  `statuses[i]` its fan-giving status (see [`FamilyFanStatus`](@ref));
- `unresolved`: the equations of nonlinear components whose integral points
  were not determined.  The list of positive maps is complete exactly when
  this is empty.

Built by [`positive_characteristic_maps`](@ref) and rechecked by
[`verify_positivity_certificate`](@ref).
"""
struct PositivityCertificate
    complex::SimplicialSphere
    base_facet::Vector{Int}
    equation_count::Int
    families::Vector{CharacteristicPair}
    statuses::Vector{FamilyFanStatus}
    unresolved::Vector{Vector{String}}
end

function Base.show(io::IO, certificate::PositivityCertificate)
    print(io, "PositivityCertificate(", length(certificate.families),
          " positive families, ",
          count(status -> status.status in (:uniform, :partial, :fan_exists),
                certificate.statuses), " with a fan")
    isempty(certificate.unresolved) ||
        print(io, ", ", length(certificate.unresolved), " unresolved components")
    print(io, ")")
end

"""Whether `certificate` lists every positive characteristic map."""
is_complete(certificate::PositivityCertificate) = isempty(certificate.unresolved)

function _whole_positivity_system(K::SimplicialSphere, base_facet::AbstractVector{<:Integer})
    pair = universal_pair(K; base_facet=base_facet)
    equations = determinant_equations(pair)
    pair, equations, _solve_positivity_system(pair, equations)
end

"""
    positive_characteristic_maps(K; base_facet=first(facets(K)), timeout_ms=30_000)

Solve the whole positivity system of `K` exactly (minimal primes over `QQ` and
their integral points, as in [`solve_extension`](@ref)) and classify every
resulting family with [`classify_fan_family`](@ref).  Returns a
[`PositivityCertificate`](@ref).  No link data is used, so the result does not
depend on the fans of lower-dimensional seeds.
"""
function positive_characteristic_maps(K::SimplicialSphere;
                                      base_facet::AbstractVector{<:Integer}=first(K.facets),
                                      timeout_ms::Integer=30_000)
    base = Int.(collect(base_facet))
    _, equations, components = _whole_positivity_system(K, base)
    families = CharacteristicPair[component.pair for component in components
                                  if !isnothing(component.pair)]
    statuses = FamilyFanStatus[classify_fan_family(family; timeout_ms=timeout_ms)
                               for family in families]
    unresolved = [component.equations for component in components
                  if isnothing(component.pair)]
    PositivityCertificate(K, base, length(equations), families, statuses, unresolved)
end

function _verify_fan_status(pair::CharacteristicPair, status::FamilyFanStatus;
                            timeout_ms::Integer)
    if status.status == :never
        return !isnothing(status.obstruction) &&
               verify_cone_overlap(pair, status.obstruction; timeout_ms=timeout_ms)
    elseif status.status == :uniform
        return isempty(pair.parameters) ? is_fan_giving(pair) :
               check_fan_family(pair; timeout_ms=timeout_ms,
                                integer_parameters=true).status == :proved
    elseif status.status in (:partial, :fan_exists)
        return !isnothing(status.witness) &&
               length(status.witness) == length(pair.parameters) &&
               is_fan_giving(specialize(pair, status.witness))
    end
    status.status == :undecided
end

"""
    verify_positivity_certificate(certificate; timeout_ms=30_000)

Recheck a [`PositivityCertificate`](@ref) from scratch: rebuild and re-solve the
whole positivity system, check that the equation count, the families (in
order) and the unresolved components agree with the certificate, and recheck
every fan status on the re-solved families: each cone-overlap obstruction of a
`:never` family, the uniform proof of a `:uniform` one and the fan witness of a
`:partial` or `:fan_exists` one.  Completeness is the separate condition
[`is_complete`](@ref).
"""
function verify_positivity_certificate(certificate::PositivityCertificate;
                                       timeout_ms::Integer=30_000)
    length(certificate.families) == length(certificate.statuses) || return false
    _, equations, components = _whole_positivity_system(certificate.complex,
                                                        certificate.base_facet)
    length(equations) == certificate.equation_count || return false
    solved = CharacteristicPair[component.pair for component in components
                                if !isnothing(component.pair)]
    unresolved = [component.equations for component in components
                  if isnothing(component.pair)]
    unresolved == certificate.unresolved || return false
    length(solved) == length(certificate.families) || return false
    all(_pair_fingerprint(first) == _pair_fingerprint(second)
        for (first, second) in zip(solved, certificate.families)) || return false
    all(_verify_fan_status(pair, status; timeout_ms=timeout_ms)
        for (pair, status) in zip(solved, certificate.statuses))
end
