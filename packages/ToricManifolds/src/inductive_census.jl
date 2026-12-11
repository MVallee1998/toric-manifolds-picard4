# The inductive census of the preprint: the fanlike seeds 𝔎 (with all their
# fans) and the minimally non-fanlike seeds 𝔏 (with certificates) are both
# *outputs*.  Both start empty, and every toric-colorable seed is examined in
# increasing dimension:
#
#   1. if a face link of K is isomorphic to a member of 𝔏, K is in neither set;
#   2. otherwise every link of K is fanlike, and all characteristic maps over a
#      vertex link are lifted to K and solved for positivity;
#   3. no fan-giving specialization ⇒ K joins 𝔏 with a certificate,
#      otherwise K joins 𝔎 with its fan families.
#
# Each member of 𝔏 is also checked against its whole positivity system
# (positivity.jl), which needs no link data.

"""A face of a seed whose link is the member `name` of 𝔏."""
struct LinkObstruction
    name::String
    face::Vector{Int}
end

function _complex_signature(K::SimplicialSphere)
    vertex_signatures = sort!([_vertex_signature(K, vertex) for vertex in K.vertices])
    (fan_dimension(K), length(K.vertices), length(K.facets), Tuple(vertex_signatures))
end

function _minimal_link_index(named_minimals)
    result = Dict{Int, Dict{Any, Vector{Tuple{String, SimplicialSphere}}}}()
    for (name, K) in named_minimals
        by_signature = get!(result, fan_dimension(K),
                            Dict{Any, Vector{Tuple{String, SimplicialSphere}}}())
        push!(get!(by_signature, _complex_signature(K),
                  Tuple{String, SimplicialSphere}[]), (name, K))
    end
    result
end

function _minimal_nonfanlike_link(K::SimplicialSphere, target_index)
    for target_rank in sort!(collect(keys(target_index)); rev=true)
        face_size = fan_dimension(K) - target_rank
        face_size < 0 && continue
        candidate_faces = face_size == 0 ? [Int[]] : faces(K, face_size)
        for face in candidate_faces
            linked = isempty(face) ? K : link(K, face)
            targets = get(target_index[target_rank], _complex_signature(linked), nothing)
            isnothing(targets) && continue
            for (name, target) in targets
                isnothing(find_isomorphism(linked, target)) ||
                    return LinkObstruction(name, face)
            end
        end
    end
    nothing
end

"""
    cyclic_polytope_boundary(d, m)

Boundary complex of the cyclic `d`-polytope with `m` vertices, from Gale's
evenness condition.
"""
function cyclic_polytope_boundary(d::Integer, m::Integer)
    (d >= 2 && m > d) || throw(ArgumentError("need d ≥ 2 and m > d"))
    result = Vector{Vector{Int}}()
    for candidate in _combinations(collect(1:m), d)
        members = Set(candidate)
        outside = [v for v in 1:m if v ∉ members]
        even = all(iseven(count(s -> i < s < j, candidate))
                   for (position, i) in enumerate(outside)
                   for j in outside[position+1:end])
        even && push!(result, candidate)
    end
    SimplicialSphere(result)
end

"""
    low_picard_seeds()

The five toric-colorable seeds of Picard number at most three (preprint,
Section 3): the boundaries of a segment, a square, a pentagon, the
3-crosspolytope, and the cyclic 4-polytope with seven vertices.  The Picard-four
input data omit them, but they are needed as links: `∂C⁴(7)` is minimally
non-fanlike.
"""
function low_picard_seeds()
    Tuple{String, SimplicialSphere}[
        ("segment", SimplicialSphere([[1], [2]])),
        ("square", polygon(4)),
        ("pentagon", polygon(5)),
        ("octahedron", crosspolytope_boundary(3)),
        ("cyclic_4_7", cyclic_polytope_boundary(4, 7)),
    ]
end

"""
Fans of one fanlike complex found by the inductive census.

The families are complete: every complete non-singular fan on `complex` is, up
to an automorphism of `complex` and `GL(n, ℤ)`, an integral specialization of
one of `families` that gives a fan.  `statuses[i]` records which
specializations of `families[i]` do (see [`FamilyFanStatus`](@ref)).
"""
struct FanlikeRecord
    name::String
    complex::SimplicialSphere
    source::Symbol
    vertex::Union{Nothing, Int}
    link_name::Union{Nothing, String}
    problem_count::Int
    component_count::Int
    rejected_count::Int
    families::Vector{FanFamily}
    statuses::Vector{FamilyFanStatus}
end

function Base.show(io::IO, record::FanlikeRecord)
    print(io, record.name, " (fanlike, ", length(record.families), " families, ",
          record.source, ")")
end

"""
Proof that a complex whose vertex links are all fanlike supports no complete
non-singular fan.

A fan on `complex`, normalized to the identity on a facet through `vertex`,
projects to a fan on the link of `vertex`, which is a specialization of one of
`link_families` (the complete fan families of that link found earlier in the
census) under one of the link identifications.  This gives `problem_count`
positivity systems.  `empty_problem_count` of them have no integral solution;
the integral solutions of the others are the positive families `components`,
and `obstructions[i]` certifies that no integral specialization of
`components[i]` gives a fan.  [`verify_nonfanlike_certificate`](@ref) rebuilds
and re-solves the systems and rechecks every obstruction.
"""
struct NonfanlikeCertificate
    name::String
    complex::SimplicialSphere
    vertex::Int
    link_name::String
    link_families::Vector{FanFamily}
    problem_count::Int
    empty_problem_count::Int
    components::Vector{CharacteristicPair}
    obstructions::Vector{ConeOverlap}
end

function Base.show(io::IO, certificate::NonfanlikeCertificate)
    print(io, certificate.name, " (minimally non-fanlike: vertex ", certificate.vertex,
          ", link ", certificate.link_name, ", ", certificate.problem_count,
          " systems, ", length(certificate.components), " positive components)")
end

"""
Result of [`run_inductive_census`](@ref).  Indices refer to `candidates`.

- `names[i]`: the input name of candidate `i`;
- `labels[i]`: the label the census gives to the members of 𝔏 and to the
  fanlike seeds of the largest Picard number in the input: `L^d_i` and
  `K^d_i`, where `d` is the dimension of the sphere and `i` counts each class
  from 0 in processing order (by fan dimension, Picard number, then input
  position).  Records, families and certificates are named by these labels;
- `fanlike` (𝔎) and `fans[i]`: the fanlike seeds and all their fans;
- `minimally_nonfanlike` (𝔏) and `certificates[i]`: the minimally
  non-fanlike seeds and why they are not fanlike;
- `positivity[i]`: for each member of 𝔏, all its positive characteristic maps
  from the whole positivity system (see [`PositivityCertificate`](@ref));
- `obstructions[i]`: the other seeds, each with a face whose link is a member
  of 𝔏 (named by its label);
- `auxiliary`: fans of non-seed links (wedges) computed on demand.

`fanlike` and `minimally_nonfanlike` are in processing order.
"""
struct InductiveCensus
    candidates::Vector{SimplicialSphere}
    names::Vector{String}
    labels::Dict{Int, String}
    fanlike::Vector{Int}
    fans::Dict{Int, FanlikeRecord}
    minimally_nonfanlike::Vector{Int}
    certificates::Dict{Int, NonfanlikeCertificate}
    positivity::Dict{Int, PositivityCertificate}
    obstructions::Dict{Int, LinkObstruction}
    auxiliary::Vector{FanlikeRecord}
end

mutable struct _InductiveState
    config::CensusConfig
    memo::Vector{FanlikeRecord}
    auxiliary::Vector{FanlikeRecord}
end

"""Carry a pair along a simplicial isomorphism `pair.complex → target`."""
function _transport_pair(pair::CharacteristicPair, isomorphism::AbstractDict,
                         target::SimplicialSphere)
    K = pair.complex
    M = similar(pair.matrix, size(pair.matrix, 1), length(target.vertices))
    for vertex in K.vertices
        M[:, _column_index(target, isomorphism[vertex])] =
            pair.matrix[:, _column_index(K, vertex)]
    end
    CharacteristicPair(target, M;
                       base_facet=[isomorphism[v] for v in pair.base_facet],
                       parameters=pair.parameters)
end

const _UNIFORM = FamilyFanStatus(:uniform, nothing, nothing)

# Statuses of families with at least one verified fan specialization.
const _WITH_FAN = (:uniform, :partial, :fan_exists)

function _record_match(K::SimplicialSphere, memo::Vector{FanlikeRecord})
    for record in memo
        fan_dimension(record.complex) == fan_dimension(K) || continue
        length(vertices(record.complex)) == length(vertices(K)) || continue
        length(facets(record.complex)) == length(facets(K)) || continue
        isnothing(find_isomorphism(K, record.complex)) || return record
    end
    nothing
end

"""Segments, polygons and crosspolytopes, whose fans are classical."""
function _base_case_record(K::SimplicialSphere, name::String)
    n = fan_dimension(K)
    if n == 1
        length(vertices(K)) == 2 ||
            throw(ArgumentError("a zero-dimensional sphere has two vertices"))
        pair = CharacteristicPair(K, reshape(BigInt[1, -1], 1, 2))
        return FanlikeRecord(name, K, :segment, nothing, nothing, 0, 0, 0,
                             [FanFamily("$(name)-F1", pair)], [_UNIFORM])
    elseif n == 2
        m = length(vertices(K))
        isomorphism = find_isomorphism(polygon(m), K)
        isnothing(isomorphism) &&
            throw(ArgumentError("a one-dimensional sphere must be a polygon"))
        families = [FanFamily("$(name)-F$index",
                              _transport_pair(family.pair, isomorphism, K))
                    for (index, family) in enumerate(surface_families(m))]
        return FanlikeRecord(name, K, :surface, nothing, nothing, 0, 0, 0,
                             families, fill(_UNIFORM, length(families)))
    elseif _is_crosspolytope(K)
        return FanlikeRecord(name, K, :bott, nothing, nothing, 0, 0, 0,
                             [bott_family(K; name="$(name)-F1-Bott")], [_UNIFORM])
    end
    nothing
end

"""Undo wedges: the link of one vertex of a wedge pair is the unwedged complex."""
function _seed_reduction(L::SimplicialSphere)
    while true
        pair = nothing
        for candidate in _combinations(L.vertices, 2)
            all(f -> candidate[1] in f || candidate[2] in f, L.facets) || continue
            any(f -> candidate[1] in f && candidate[2] in f, L.facets) || continue
            pair = candidate
            break
        end
        isnothing(pair) && return L
        L = link(L, pair[1])
    end
end

function _known_link_record(L::SimplicialSphere, state::_InductiveState)
    record = _record_match(L, state.memo)
    isnothing(record) || return record
    name = fan_dimension(L) == 1 ? "segment" :
           fan_dimension(L) == 2 ? "polygon-$(length(vertices(L)))" :
           "crosspolytope-$(fan_dimension(L))"
    _base_case_record(L, name)
end

function _link_cost(L::SimplicialSphere, record::FanlikeRecord)
    isempty(record.families) && return typemax(Int)
    isomorphisms = find_isomorphisms(L, first(record.families).pair.complex)
    Base.checked_mul(length(record.families), length(isomorphisms))
end

"""
Keep a complete set of families: uniformly fan-giving ones first, then the
other families with a fan (and undecided ones) that are not special cases of a
family already kept.  Families without any fan specialization are dropped.
"""
function _representative_families(pairs::Vector{CharacteristicPair},
                                   statuses::Vector{FamilyFanStatus})
    kept = Int[]
    for status in (_WITH_FAN..., :undecided)
        group = findall(s -> s.status == status, statuses)
        group = filter(i -> !any(j -> affine_family_contains(pairs[j], pairs[i]), kept),
                       group)
        append!(kept, group[_deduplicated_indices(pairs[group])])
    end
    kept
end

function _inductive_attempt(K::SimplicialSphere, vertex::Int,
                            link_record::FanlikeRecord, name::String,
                            state::_InductiveState)
    config = state.config
    problems = extension_problems(K, vertex, link_record.families;
                                  all_isomorphisms=true)
    length(problems) <= config.max_problems_per_seed ||
        return (kind=:incomplete, reason="$(length(problems)) problems exceed the limit")
    components = SolutionComponent[]
    empty_count = 0
    for (index, problem) in enumerate(problems)
        solved = _solve_problem_cached(problem, config)
        isempty(solved) && (empty_count += 1)
        append!(components, solved)
        length(components) <= config.max_components_per_seed ||
            return (kind=:incomplete, reason="component limit")
        config.progress && index % 25 == 0 &&
            println(stderr, "  $name at vertex $vertex: $index / $(length(problems)) systems")
    end
    unresolved = count(component -> isnothing(component.pair), components)
    unresolved == 0 ||
        return (kind=:incomplete, reason="$unresolved unresolved nonlinear components")

    pairs = CharacteristicPair[component.pair for component in components]
    statuses = [classify_fan_family(pair; timeout_ms=config.fan_timeout_ms)
                for pair in pairs]
    fan_count = count(s -> s.status in _WITH_FAN, statuses)
    undecided = count(s -> s.status == :undecided, statuses)
    if fan_count == 0
        undecided == 0 ||
            return (kind=:incomplete, reason="$undecided components with undecided fans")
        certificate = NonfanlikeCertificate(
            name, K, vertex, link_record.name, link_record.families,
            length(problems), empty_count, pairs,
            ConeOverlap[status.obstruction for status in statuses])
        return (kind=:nonfanlike, certificate=certificate)
    end

    kept = _representative_families(pairs, statuses)
    families = [FanFamily("$(name)-F$position", pairs[index])
                for (position, index) in enumerate(kept)]
    record = FanlikeRecord(name, K, :extension, vertex, link_record.name,
                           length(problems), length(pairs),
                           count(s -> s.status == :never, statuses),
                           families, statuses[kept])
    (kind=:fanlike, record=record)
end

"""
Decide whether `K` is fanlike from the fans of one of its vertex links,
assuming every link of `K` is fanlike.  The first vertex whose extension is
completely solved decides; the others are only tried when resource limits,
nonlinear components or undecided fan questions leave an attempt incomplete.
"""
function _classify_by_extension!(K::SimplicialSphere, name::String,
                                 state::_InductiveState)
    base = _base_case_record(K, name)
    isnothing(base) || return (kind=:fanlike, record=base)

    options = [(vertex=vertex, link=link(K, vertex)) for vertex in vertices(K)]
    known = []
    unknown = []
    for option in options
        record = _known_link_record(option.link, state)
        isnothing(record) ? push!(unknown, option) :
                            push!(known, merge(option, (record=record,)))
    end
    # A larger-Picard link fixes more of the matrix and gives far simpler
    # systems; the number of systems only breaks ties.
    sort!(known; by=option -> (-picard_number(option.link),
                               _link_cost(option.link, option.record)))
    sort!(unknown; by=option -> (picard_number(option.link),
                                 length(vertices(option.link)),
                                 length(facets(option.link)), option.vertex))

    # Every vertex link must be a wedge of a fanlike seed classified earlier.
    # This holds when the input contains all lower-dimensional seeds (a seed
    # whose links include a non-fanlike one is rejected by step 1), so a
    # violation means the input is incomplete and the result could be wrong.
    for option in unknown
        reduced = _seed_reduction(option.link)
        isnothing(_known_link_record(reduced, state)) &&
            error("the link of vertex $(option.vertex) in $name is a wedge of a seed " *
                  "$reduced that was not classified as fanlike earlier: the input " *
                  "list of seeds is incomplete or inconsistent")
    end

    failures = String[]
    for option in [known; unknown]
        record = hasproperty(option, :record) ? option.record :
                 _auxiliary_record!(option.link, state)
        state.config.progress &&
            println(stderr, "$name: extending vertex $(option.vertex) from $(record.name)")
        attempt = _inductive_attempt(K, option.vertex, record, name, state)
        attempt.kind == :incomplete || return attempt
        push!(failures, "vertex $(option.vertex) ($(record.name)): $(attempt.reason)")
    end
    (kind=:incomplete, reason=join(failures, "\n"))
end

"""
Fans of a non-seed link, computed on demand.  When the candidate list contains
every seed of lower dimension, such a link (a wedge of a fanlike seed) is
fanlike; anything else means that the input list is incomplete.
"""
function _auxiliary_record!(L::SimplicialSphere, state::_InductiveState)
    is_seed(L) && error("a link $L is a seed that was not classified as fanlike " *
                        "earlier: the list of seeds is incomplete or inconsistent")
    name = "aux-r$(fan_dimension(L))-p$(picard_number(L))-" *
           _complex_fingerprint(L)[1:10]
    result = _classify_by_extension!(L, name, state)
    result.kind == :fanlike ||
        error("the non-seed link $name is $(result.kind) although no face link is " *
              "minimally non-fanlike: the list of seeds is incomplete" *
              (result.kind == :incomplete ? ":\n$(result.reason)" : ""))
    push!(state.memo, result.record)
    push!(state.auxiliary, result.record)
    result.record
end

"""
    run_inductive_census(candidates; names, config, whole_system=true)

Classify a list of toric-colorable seeds that contains, for every seed in the
list, all toric-colorable seeds of lower dimension and at most its Picard
number.  The list of seeds is the only input: 𝔎, its fans, 𝔏 and the
certificates all start empty.  Seeds are processed by
increasing dimension:

1. If a face of `K` has a link isomorphic to a member of 𝔏, then `K` is in
   neither set.  This is the same as asking whether some link is a wedge of a
   member of 𝔏, because in a `J`-construction `M(J)` the link of the extra
   wedge copies is `M` itself.
2. Otherwise all links of `K` are fanlike.  The fans of a vertex link are
   lifted to `K`, the positivity systems are solved, and each positive family
   is classified with [`classify_fan_family`](@ref).
3. If no family has a fan specialization, `K` joins 𝔏 with a
   [`NonfanlikeCertificate`](@ref); otherwise `K` joins 𝔎 with a
   [`FanlikeRecord`](@ref) of all its fans.

With `whole_system=true`, every new member of 𝔏 is also checked against its
whole positivity system, with [`positive_characteristic_maps`](@ref): this
lists all its positive characteristic maps without using link data.  A family
with a fan there would contradict step 2 and stops the run.

Extension systems are checkpointed in `config.cache_directory`, if it is set.
"""
function run_inductive_census(candidates::AbstractVector{<:SimplicialSphere};
                              names::AbstractVector{<:AbstractString}=
                                  ["S$index" for index in eachindex(candidates)],
                              config::CensusConfig=CensusConfig(),
                              whole_system::Bool=true)
    candidate_vector = collect(SimplicialSphere, candidates)
    length(names) == length(candidate_vector) ||
        throw(DimensionMismatch("one name per candidate is required"))
    order = sortperm(eachindex(candidate_vector);
                     by=index -> (fan_dimension(candidate_vector[index]),
                                  picard_number(candidate_vector[index]), index))
    state = _InductiveState(config, FanlikeRecord[], FanlikeRecord[])
    top_picard = maximum(picard_number, candidate_vector; init=0)
    labels = Dict{Int, String}()
    fanlike = Int[]
    fans = Dict{Int, FanlikeRecord}()
    minimal = Int[]
    certificates = Dict{Int, NonfanlikeCertificate}()
    positivity = Dict{Int, PositivityCertificate}()
    obstructions = Dict{Int, LinkObstruction}()
    named_minimals = Tuple{String, SimplicialSphere}[]
    minimal_index = _minimal_link_index(named_minimals)

    for (position, index) in enumerate(order)
        K = candidate_vector[index]
        name = String(names[index])
        witness = _minimal_nonfanlike_link(K, minimal_index)
        if !isnothing(witness)
            obstructions[index] = witness
        else
            result = _classify_by_extension!(K, name, state)
            if result.kind == :fanlike
                record = result.record
                if picard_number(K) == top_picard
                    count_labelled = count(i -> haskey(labels, i) &&
                                                startswith(labels[i], "K^"), fanlike)
                    labels[index] = "K^$(sphere_dimension(K))_$count_labelled"
                    record = _relabel(record, labels[index])
                end
                push!(fanlike, index)
                fans[index] = record
                push!(state.memo, record)
            elseif result.kind == :nonfanlike
                labels[index] = "L^$(sphere_dimension(K))_$(length(minimal))"
                push!(minimal, index)
                certificates[index] = _relabel(result.certificate, labels[index])
                if whole_system
                    positive = positive_characteristic_maps(K; timeout_ms=config.fan_timeout_ms)
                    any(status -> status.status in _WITH_FAN, positive.statuses) &&
                        error("$name has no fan by its vertex links, but its whole " *
                              "positivity system has a family with a fan: $positive")
                    positivity[index] = positive
                end
                push!(named_minimals, (labels[index], K))
                minimal_index = _minimal_link_index(named_minimals)
            else
                error("could not classify $name:\n$(result.reason)")
            end
            config.progress &&
                println(stderr, "$name: ", result.kind == :fanlike ? "fanlike" :
                                "minimally non-fanlike",
                        haskey(labels, index) ? " ($(labels[index]))" : "")
        end
        config.progress && position % 100 == 0 &&
            println(stderr, "inductive census: $position / $(length(order)); ",
                    "$(length(fanlike)) fanlike, $(length(minimal)) minimally non-fanlike")
    end
    InductiveCensus(candidate_vector, String.(names), labels, fanlike, fans, minimal,
                    certificates, positivity, obstructions, state.auxiliary)
end

function _relabel(record::FanlikeRecord, label::String)
    families = [FanFamily("$label-F$position", family.pair)
                for (position, family) in enumerate(record.families)]
    FanlikeRecord(label, record.complex, record.source, record.vertex, record.link_name,
                  record.problem_count, record.component_count, record.rejected_count,
                  families, record.statuses)
end

_relabel(certificate::NonfanlikeCertificate, label::String) =
    NonfanlikeCertificate(label, certificate.complex, certificate.vertex,
                          certificate.link_name, certificate.link_families,
                          certificate.problem_count, certificate.empty_problem_count,
                          certificate.components, certificate.obstructions)

"""
    run_picard4_inductive_census(cspls_directory; config)

The inductive census on all toric-colorable seeds of Picard number at most four:
the five seeds of [`low_picard_seeds`](@ref) and the 3,153 Picard-four inputs.
Picard-four seeds are named `C<i>` after their index in
`load_picard4_candidates`.  The members of 𝔏 and the Picard-four members of 𝔎
are also labelled `L^d_i` and `K^d_i` (see [`InductiveCensus`](@ref)); these
labels depend only on the input order, so they are reproducible.
"""
function run_picard4_inductive_census(cspls_directory::AbstractString;
                                      config::CensusConfig=CensusConfig(),
                                      whole_system::Bool=true)
    low = low_picard_seeds()
    picard4 = load_picard4_candidates(cspls_directory)
    candidates = [last.(low); picard4]
    names = [first.(low); ["C$index" for index in eachindex(picard4)]]
    run_inductive_census(candidates; names=names, config=config, whole_system=whole_system)
end

"""
    minimal_nonfanlike_link(K, census)

A face of `K` whose link is a member of the census's 𝔏, as a
[`LinkObstruction`](@ref), or `nothing`.  By the classification, a PL sphere `K`
of Picard number at most four that supports a characteristic map is not
fanlike exactly when such a face exists, provided the census covers every seed
of Picard number at most that of `K` and dimension at most that of `K` (as
[`run_picard4_inductive_census`](@ref) does).  The face link that witnesses
non-fanlikeness is a seed, but for a wedge it has lower dimension than `K`.
"""
function minimal_nonfanlike_link(K::SimplicialSphere, census::InductiveCensus)
    named = [(census.labels[index], census.candidates[index])
             for index in census.minimally_nonfanlike]
    _minimal_nonfanlike_link(K, _minimal_link_index(named))
end

"""
    verify_nonfanlike_certificate(certificate; timeout_ms=30_000)

Recheck a [`NonfanlikeCertificate`](@ref) from scratch: rebuild the lifted
positivity systems from the stored link families, re-solve every one of them
with `solve_extension` (bypassing the checkpoint cache), check that the counts
of systems, of systems without integral solution and of positive components,
and the components themselves, agree with the certificate, and recheck every
cone-overlap obstruction.  The completeness of the link families is the
census result for the link and is not rechecked here.
"""
function verify_nonfanlike_certificate(certificate::NonfanlikeCertificate;
                                       timeout_ms::Integer=30_000)
    K = certificate.complex
    length(certificate.components) == length(certificate.obstructions) || return false
    isempty(certificate.link_families) && return false
    L = link(K, certificate.vertex)
    all(family -> !isnothing(find_isomorphism(L, family.pair.complex)),
        certificate.link_families) || return false
    problems = extension_problems(K, certificate.vertex, certificate.link_families;
                                  all_isomorphisms=true)
    length(problems) == certificate.problem_count || return false
    solved = CharacteristicPair[]
    empty_count = 0
    for problem in problems
        components = solve_extension(problem)
        any(component -> isnothing(component.pair), components) && return false
        isempty(components) && (empty_count += 1)
        append!(solved, [component.pair for component in components])
    end
    empty_count == certificate.empty_problem_count || return false
    length(solved) == length(certificate.components) || return false
    all(_pair_fingerprint(first) == _pair_fingerprint(second)
        for (first, second) in zip(solved, certificate.components)) || return false
    # The obstructions are checked on the re-solved pairs, whose complex is K,
    # not on the stored ones: the fingerprint compares only the matrices.
    all(verify_cone_overlap(pair, overlap; timeout_ms=timeout_ms)
        for (pair, overlap) in zip(solved, certificate.obstructions))
end

_nonface_string(face) = all(<(10), face) ? join(face) : "{" * join(face, ",") * "}"

function _overlap_markdown(overlap::ConeOverlap)
    if overlap.method == :kernel_vector
        "cones of `$(overlap.first_facet)` and `$(overlap.second_facet)` overlap: " *
        "`$(_linear_relation(overlap.kernel_vertices, overlap.kernel)) = 0`"
    elseif overlap.method == :separation_smt
        "cones of `$(overlap.first_facet)` and `$(overlap.second_facet)` overlap for " *
        "every real parameter value (Z3: no separating functional)"
    else
        "no integral parameter value separates all pairs of cones (Z3)"
    end
end

function _markdown_ray_matrix(pair::CharacteristicPair)
    lines = String[]
    for vertex in vertices(pair.complex)
        column = _column_index(pair.complex, vertex)
        push!(lines, "v$vertex = (" *
                     join((string(pair.matrix[row, column])
                           for row in axes(pair.matrix, 1)), ", ") * ")")
    end
    join(lines, "\n")
end

"""`Σ c_v·λ_v` with the vertices in increasing order, e.g. `λ1 + 3·λ3 − λ8`."""
function _linear_relation(vertices, coefficients)
    text = ""
    for (vertex, coefficient) in sort!(collect(zip(vertices, coefficients)))
        iszero(coefficient) && continue
        magnitude = abs(coefficient) == 1 ? "" : "$(abs(coefficient))·"
        sign = coefficient < 0 ? (isempty(text) ? "−" : " − ") : (isempty(text) ? "" : " + ")
        text *= "$sign$(magnitude)λ$vertex"
    end
    text
end

function _write_pair_list(io::IO, pairs, descriptions)
    for (position, (pair, description)) in enumerate(zip(pairs, descriptions))
        parameters = isempty(pair.parameters) ? "" :
                     " (parameters " * join(("`$name`" for name in pair.parameters), ", ") * ")"
        println(io, "$position. ", description, parameters)
        println(io, "\n   ```text")
        for line in split(_markdown_ray_matrix(pair), '\n')
            println(io, "   ", line)
        end
        println(io, "   ```")
    end
end

function _positivity_description(status::FamilyFanStatus)
    status.status == :never && return _overlap_markdown(status.obstruction)
    status.status == :undecided && return "fan-givingness undecided"
    "has a fan (`$(status.status)`)"
end

function _write_positivity(io::IO, positive::PositivityCertificate)
    print(io, "Whole positivity system (identity on facet `$(positive.base_facet)`, ",
          "$(positive.equation_count) equations): ")
    total = length(positive.families)
    rigid = all(pair -> isempty(pair.parameters), positive.families)
    if total == 0
        println(io, is_complete(positive) ? "**no positive characteristic map**.\n" :
                    "no integral family found.\n")
    else
        what = rigid ? (total == 1 ? "positive characteristic map" :
                                     "positive characteristic maps") :
                       (total == 1 ? "family of positive characteristic maps" :
                                     "families of positive characteristic maps")
        none = all(status -> status.status == :never, positive.statuses)
        println(io, "**$total $what** up to Davis–Januszkiewicz equivalence",
                none ? ", none of them fan-giving:\n" : ":\n")
        _write_pair_list(io, positive.families, _positivity_description.(positive.statuses))
        println(io)
    end
    if !is_complete(positive)
        println(io, "The list is **incomplete**: $(length(positive.unresolved)) nonlinear ",
                "components were not resolved:\n")
        for equations in positive.unresolved
            println(io, "- `", join(equations, ", "), "`")
        end
        println(io)
    end
end

function _family_count(positive::PositivityCertificate)
    total = length(positive.families)
    rigid = all(pair -> isempty(pair.parameters), positive.families)
    noun = rigid ? (total == 1 ? "map" : "maps") : (total == 1 ? "family" : "families")
    "$total $noun"
end

function _write_positivity_summary(io::IO, census::InductiveCensus)
    isempty(census.positivity) && return
    indices = [index for index in census.minimally_nonfanlike
               if haskey(census.positivity, index)]
    none = [index for index in indices if isempty(census.positivity[index].families) &&
                                        is_complete(census.positivity[index])]
    some = [index for index in indices if !isempty(census.positivity[index].families)]
    incomplete = [index for index in indices if !is_complete(census.positivity[index])]
    never = all(status -> status.status == :never,
                (status for index in some for status in census.positivity[index].statuses))
    println(io, "- Whole positivity systems of the members of 𝔏: **$(length(none))** admit ",
            "no positive characteristic map",
            isempty(some) ? "" :
            "; **$(length(some))** admit some" *
            (never ? ", none of them fan-giving: " : " (fan-givingness not settled for all): ") *
            join(("$(_seed_label(census, index)): " *
                  _family_count(census.positivity[index]) for index in some), ", "))
    isempty(incomplete) ||
        println(io, "- Whole positivity systems left incomplete: ",
                join((_seed_label(census, index) for index in incomplete), ", "))
end

function _write_family_summary(io::IO, census::InductiveCensus)
    isempty(census.fanlike) && return
    total = sum(index -> length(census.fans[index].families), census.fanlike; init=0)
    not_uniform = [index for index in census.fanlike
                   if any(status -> status.status != :uniform, census.fans[index].statuses)]
    println(io, "- Fan families of 𝔎: **$total**",
            isempty(not_uniform) ?
            ", all fan-giving for every integer value of their parameters" :
            "; not proved fan-giving for every parameter: " *
            join(("$(_seed_label(census, index)) (" *
                  join(unique(string(status.status) for status in census.fans[index].statuses
                              if status.status != :uniform), ", ") * ")"
                  for index in not_uniform), ", "))
end

function _seed_label(census::InductiveCensus, index::Int)
    name = census.names[index]
    haskey(census.labels, index) ? "`$(census.labels[index])` ($name)" : name
end

"""
    write_inductive_census_report(path, census; generator=nothing, input_names=nothing)

Write a Markdown report of an inductive census.  If given, `generator` names the
script that produced it and `input_names` explains the input names of the seeds.
"""
function write_inductive_census_report(path::AbstractString, census::InductiveCensus;
                                       generator::Union{Nothing, AbstractString}=nothing,
                                       input_names::Union{Nothing, AbstractString}=nothing)
    mkpath(dirname(abspath(path)))
    candidates = census.candidates
    open(path, "w") do io
        println(io, "# Inductive census of fanlike and minimally non-fanlike seeds\n")
        println(io, isnothing(generator) ? "" : "Generated by `$generator`. ",
                "The fanlike seeds 𝔎 with ",
                "their fans and the minimally non-fanlike seeds 𝔏 with certificates ",
                "are outputs of the run: all four start empty, and the only input is ",
                "the list of toric-colorable seeds.\n")
        println(io, "Members of 𝔏 are labelled `L^d_i` and the fanlike seeds of the ",
                "largest Picard number `K^d_i`, where `d` is the dimension of the sphere ",
                "and `i` counts each class from 0 in processing order. The input name ",
                "follows in parentheses",
                isnothing(input_names) ? "" : " ($input_names)", ".\n")
        println(io, "Seeds are processed by increasing dimension. A seed with a face ",
                "link in 𝔏 is in neither set. Otherwise all its links are fanlike: the ",
                "fans of a vertex link are lifted, the positivity systems solved, and ",
                "each positive family classified. No fan specialization puts the seed ",
                "in 𝔏, otherwise in 𝔎.\n")
        isempty(census.positivity) ||
            println(io, "Each member of 𝔏 is also checked against its whole positivity ",
                    "system: the characteristic matrix `[I | X]`, with the identity on one ",
                    "facet and every other entry unknown, is solved exactly for ",
                    "determinant = orientation on every facet. This lists all positive ",
                    "characteristic maps up to Davis–Januszkiewicz equivalence without ",
                    "using any link data.\n")

        println(io, "## Run result\n")
        println(io, "- Input seeds: **$(length(candidates))**")
        println(io, "- Fanlike (𝔎): **$(length(census.fanlike))**")
        println(io, "- Minimally non-fanlike (𝔏): **$(length(census.minimally_nonfanlike))**")
        println(io, "- Rejected by a face link in 𝔏: **$(length(census.obstructions))**")
        println(io, "- Non-seed links solved on demand: **$(length(census.auxiliary))**")
        _write_family_summary(io, census)
        _write_positivity_summary(io, census)
        println(io)
        keys_pn = sort!(unique((picard_number(K), fan_dimension(K)) for K in candidates))
        println(io, "| Picard `p` | fan dimension `n` | seeds | 𝔎 | 𝔏 | rejected |")
        println(io, "|---:|---:|---:|---:|---:|---:|")
        for (p, n) in keys_pn
            selected = [index for index in eachindex(candidates)
                        if picard_number(candidates[index]) == p &&
                           fan_dimension(candidates[index]) == n]
            println(io, "| $p | $n | $(length(selected)) | ",
                    count(in(census.fanlike), selected), " | ",
                    count(in(census.minimally_nonfanlike), selected), " | ",
                    count(index -> haskey(census.obstructions, index), selected), " |")
        end
        println(io)

        println(io, "## Minimally non-fanlike seeds (𝔏)\n")
        isempty(census.minimally_nonfanlike) && println(io, "None.\n")
        for index in census.minimally_nonfanlike
            certificate = census.certificates[index]
            K = certificate.complex
            println(io, "### ", _seed_label(census, index), "\n")
            println(io, "Picard number $(picard_number(K)), dimension $(sphere_dimension(K)), ",
                    "$(length(vertices(K))) vertices, $(length(facets(K))) facets. ",
                    "Minimal non-faces: `{",
                    join(_nonface_string.(minimal_nonfaces(K)), ", "), "}`.\n")
            print(io, "Certificate: every fan projects at vertex $(certificate.vertex) ",
                  "to a fan on its link `$(certificate.link_name)` (families: ",
                  join(("`$(family.name)`" for family in certificate.link_families), ", "),
                  "). ")
            if isempty(certificate.components)
                println(io, "None of the $(certificate.problem_count) lifted positivity ",
                        "systems has an integral solution.\n")
            else
                println(io, "Of the $(certificate.problem_count) lifted positivity systems, ",
                        "$(certificate.empty_problem_count) have no integral solution; the ",
                        "others have $(length(certificate.components)) positive integral ",
                        "components, none of which contains a fan:\n")
            end
            _write_pair_list(io, certificate.components,
                             _overlap_markdown.(certificate.obstructions))
            println(io)
            haskey(census.positivity, index) &&
                _write_positivity(io, census.positivity[index])
        end

        if !isempty(census.obstructions)
            println(io, "## Rejections by a face link in 𝔏\n")
            println(io, "First witness found for each rejected seed.\n")
            println(io, "| member of 𝔏 | rejected seeds |")
            println(io, "|:---|---:|")
            counts = Dict{String, Int}()
            for witness in values(census.obstructions)
                counts[witness.name] = get(counts, witness.name, 0) + 1
            end
            for index in census.minimally_nonfanlike
                label = census.labels[index]
                haskey(counts, label) || continue
                println(io, "| ", _seed_label(census, index), " | $(counts[label]) |")
            end
            println(io)
        end

        println(io, "## Fanlike seeds (𝔎) and their fans\n")
        println(io, "| seed | `p` | `n` | rays | facets | source | link | systems | components | rejected | families |")
        println(io, "|:---|---:|---:|---:|---:|:---|:---|---:|---:|---:|---:|")
        for index in census.fanlike
            record = census.fans[index]
            K = record.complex
            println(io, "| ", _seed_label(census, index),
                    " | $(picard_number(K)) | $(fan_dimension(K)) | $(length(vertices(K))) ",
                    "| $(length(facets(K))) | $(record.source) | ",
                    something(record.link_name, "—"), " | $(record.problem_count) ",
                    "| $(record.component_count) | $(record.rejected_count) ",
                    "| $(length(record.families)) |")
        end
        println(io)
        for index in census.fanlike
            println(io, "### ", _seed_label(census, index), "\n")
            _write_fan_record(io, census.fans[index])
        end

        if !isempty(census.auxiliary)
            println(io, "## Fans of non-seed links computed on demand\n")
            println(io, "These wedges of fanlike seeds occur as vertex links; their fans ",
                    "are used by the extensions and certificates above.\n")
            for record in census.auxiliary
                K = record.complex
                println(io, "### $(record.name)\n")
                println(io, "Picard number $(picard_number(K)), dimension ",
                        "$(sphere_dimension(K)); extended from `",
                        something(record.link_name, "—"), "`.\n")
                _write_fan_record(io, record)
            end
        end
    end
    path
end

function _witness_string(pair::CharacteristicPair, witness)
    join(("$name = $value" for (name, value) in zip(pair.parameters, witness)), ", ")
end

function _family_description(family::FanFamily, status::FamilyFanStatus)
    if status.status == :uniform
        isempty(family.pair.parameters) ? "fan-giving" : "fan-giving for all parameters"
    elseif status.status == :partial
        "fan-giving for some parameters (e.g. `$(_witness_string(family.pair, status.witness))`) but not for all"
    elseif status.status == :fan_exists
        "fan-giving for some parameters (e.g. `$(_witness_string(family.pair, status.witness))`); whether for all is undecided"
    else
        "fan-givingness undecided (kept so that the fans of later seeds stay complete)"
    end
end

function _write_fan_record(io::IO, record::FanlikeRecord)
    println(io, "Minimal non-faces: `{",
            join(_nonface_string.(minimal_nonfaces(record.complex)), ", "), "}`.\n")
    println(io, "Facets: `", join(("[" * join(facet, ", ") * "]"
                                   for facet in facets(record.complex)), ", "), "`\n")
    for (family, status) in zip(record.families, record.statuses)
        parameters = isempty(family.pair.parameters) ? "none" :
                     join(("`$name ∈ ℤ`" for name in family.pair.parameters), ", ")
        println(io, "#### $(family.name)\n")
        println(io, "Parameters: $parameters; $(_family_description(family, status)).\n")
        println(io, "```text")
        println(io, _markdown_ray_matrix(family.pair))
        println(io, "```\n")
    end
end
