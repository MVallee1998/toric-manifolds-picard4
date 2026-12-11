#!/usr/bin/env julia

# Check the paper against the census.  The data of the paper is read from its
# LaTeX source: the table of minimally non-fanlike seeds, the 59 seeds of the
# appendix with their symmetry groups and fan-giving characteristic maps, the
# distribution tables and the claims of the applications section.  Everything
# is recomputed, either directly or by running the census, and every label of
# the paper must be the label the census gives to the same seed.  The minimal
# non-faces printed in the paper must be those of data/paper_numbering.toml,
# which fixes the vertex numbering of the dataset.
#
#     julia --project=. scripts/verify_paper.jl [PAPER.tex] [--mapping OUT.toml]
#                                               [--numbering OUT.toml]
#
# PAPER.tex defaults to paper/Toric manifold of Picard number 4.tex, the
# authors' working copy, which the public repository does not contain; pass
# the source of the paper from arXiv instead.
#
# --mapping writes, for every seed of the paper, the census label of the same
# seed (used to relabel the paper).  --numbering writes the minimal non-faces
# that the paper prints, in the format of data/paper_numbering.toml (to update
# that file after a revision of the paper).  The script exits with an error if
# any check fails.

using ToricManifolds
using TOML
const TM = ToricManifolds

const ROOT = normpath(joinpath(@__DIR__, ".."))

mapping_path = nothing
numbering_output = nothing
positional = String[]
let arguments = copy(ARGS)
    while !isempty(arguments)
        argument = popfirst!(arguments)
        if argument == "--mapping"
            global mapping_path = abspath(popfirst!(arguments))
        elseif argument == "--numbering"
            global numbering_output = abspath(popfirst!(arguments))
        else
            push!(positional, argument)
        end
    end
end
paper_path = isempty(positional) ?
             joinpath(ROOT, "paper", "Toric manifold of Picard number 4.tex") :
             abspath(first(positional))
isfile(paper_path) ||
    error("no LaTeX source at $paper_path: pass the path of the source of the paper " *
          "(for instance from arXiv) as the first argument")
const NUMBERING_PATH = joinpath(ROOT, "data", "paper_numbering.toml")
text = read(paper_path, String)
appendix_start = findfirst("\\appendix", text)
isnothing(appendix_start) && error("no appendix in $paper_path")
body = text[1:prevind(text, first(appendix_start))]
appendix = text[first(appendix_start):end]

const FAILURES = String[]
function check(ok::Bool, message::AbstractString)
    println(ok ? "  ok    " : "  FAIL  ", message)
    ok || push!(FAILURES, message)
    ok
end
note(message::AbstractString) = println("  note  ", message)
section(title::AbstractString) = println("\n== ", title)

# ---------------------------------------------------------------------------
# Reading the LaTeX source
# ---------------------------------------------------------------------------

const LABEL = r"\\c([KL])\^\{?(\d+)\}?_\{?(\d+)\}?"
_label(match::RegexMatch) = "$(match[1])^$(match[2])_$(match[3])"
_labels(fragment::AbstractString) = [_label(match) for match in eachmatch(LABEL, fragment)]

_vertex(c::Char) = '1' <= c <= '9' ? Int(c - '0') :
                   'A' <= c <= 'C' ? Int(c - 'A') + 10 :
                   error("unknown vertex $(repr(c))")

"""Minimal non-faces written as `{135, 1A, …}` (A, B, C stand for 10, 11, 12)."""
_nonfaces(list::AbstractString) =
    sort!([sort!([_vertex(c) for c in word])
           for word in strip.(split(list, ',')) if !isempty(word)])

"""The complex with vertices 1..m and the given minimal non-faces, in fan dimension n."""
function _complex(nonfaces::Vector{Vector{Int}}, n::Int)
    m = maximum(maximum, nonfaces)
    facets = [face for face in TM._combinations(collect(1:m), n)
              if !any(nonface -> issubset(nonface, face), nonfaces)]
    SimplicialSphere(facets)
end

_permutation(list::AbstractString) = [_vertex(only(strip(entry))) for entry in split(list, ',')]

function _entry(raw::AbstractString)
    entry = replace(raw, r"\\[,;!]" => "", "~" => "")
    entry = replace(entry, r"x_\{?(\d+)\}?" => s"x\1")
    entry = replace(entry, r"\s+" => "")
    replace(entry, r"(\d)(x)" => s"\1*\2")
end

_rows(matrix_body::AbstractString) =
    [[_entry(entry) for entry in split(row, '&')]
     for row in strip.(split(matrix_body, "\\\\")) if !isempty(row)]

_matrices(fragment::AbstractString) =
    [_rows(match[1]) for match in eachmatch(r"\\begin\{bmatrix\}(.*?)\\end\{bmatrix\}"s, fragment)]

"""The pair `[I | X]` with the identity on the vertices 1..n."""
function _pair(K::SimplicialSphere, rows::Vector{Vector{String}}; identity::Bool=true)
    n = fan_dimension(K)
    m = length(vertices(K))
    width = identity ? m - n : m
    length(rows) == n && all(row -> length(row) == width, rows) ||
        error("expected a $n × $width matrix, got $(length(rows)) rows of lengths $(length.(rows))")
    full = [[identity && j <= n ? (i == j ? "1" : "0") : rows[i][identity ? j - n : j]
             for j in 1:m] for i in 1:n]
    parameters = sort!(unique([match.match for row in full for entry in row
                               for match in eachmatch(r"x\d*", entry)]))
    TM._pair_from_record(K, Dict("parameters" => parameters, "matrix" => full,
                                 "base_facet" => collect(1:n)))
end

"""
Cells of the rows of a tabular: the body between the first and the second rule
(`part=2`), or the rows after the second `\\midrule` (`part=3`).  The tabular
is the last one before `anchor` (a caption label), or with `after=true` the
first one after it.
"""
function _table(anchor::AbstractString; after::Bool=false, part::Int=2)
    position = findfirst(anchor, text)
    isnothing(position) && error("table $anchor not found")
    start = after ? findnext("\\begin{tabular}", text, first(position)) :
                    findprev("\\begin{tabular}", text, first(position))
    stop = findnext("\\end{tabular}", text, first(start))
    tabular = text[first(start):last(stop)]
    middle = split(tabular, "\\midrule")[part]
    middle = split(middle, r"\\bottomrule|\\midrule")[1]
    rows = Vector{Vector{String}}()
    for line in split(replace(middle, "\\tabularnewline" => "\\\\"), "\\\\")
        cells = [strip(replace(cell, r"%.*" => "", "\$" => "")) for cell in split(line, '&')]
        length(cells) > 1 && push!(rows, cells)
    end
    rows
end
_count(cell::AbstractString) = isempty(cell) ? 0 : parse(Int, cell)

# ---------------------------------------------------------------------------
# The census
# ---------------------------------------------------------------------------

section("Census")
config = CensusConfig(cache_directory=get(ENV, "TORIC_CENSUS_CACHE",
                                          joinpath(ROOT, "build", "census-cache")))
census = run_picard4_inductive_census(joinpath(ROOT, "data", "cspls"); config=config)
picard4_fanlike = [index for index in census.fanlike
                   if picard_number(census.candidates[index]) == 4]
note("$(length(census.fanlike)) fanlike seeds ($(length(picard4_fanlike)) of Picard number 4), " *
     "$(length(census.minimally_nonfanlike)) minimally non-fanlike")

function _census_match(K::SimplicialSphere, indices)
    for index in indices
        C = census.candidates[index]
        fan_dimension(C) == fan_dimension(K) || continue
        length(vertices(C)) == length(vertices(K)) || continue
        length(facets(C)) == length(facets(K)) || continue
        isnothing(find_isomorphism(K, C)) || return index
    end
    nothing
end

mapping = Dict{String, String}()
printed_nonfaces = Dict{String, Vector{Vector{Int}}}()

function _check_seed(label::String, nonfaces::Vector{Vector{Int}}, indices, used::Set{Int})
    printed_nonfaces[label] = nonfaces
    d = parse(Int, match(r"\^(\d+)_", label)[1])
    K = _complex(nonfaces, d + 1)
    check(sort(minimal_nonfaces(K)) == nonfaces && vertices(K) == collect(1:length(vertices(K))),
          "$label: the listed sets are exactly the minimal non-faces of a complex on " *
          "1..$(length(vertices(K))) of dimension $d")
    index = _census_match(K, indices)
    check(!isnothing(index) && !(index in used),
          "$label: isomorphic to a census seed not matched before" *
          (isnothing(index) ? "" : " ($(census.names[index]))"))
    if !isnothing(index)
        push!(used, index)
        mapping[label] = census.labels[index]
        check(census.labels[index] == label,
              "$label: the census labels this seed $(census.labels[index])")
    end
    K, index
end

# ---------------------------------------------------------------------------
# Minimally non-fanlike seeds
# ---------------------------------------------------------------------------

section("Minimally non-fanlike seeds (Section 5)")
rows = _table("label{table:minimally_non-fanlike_seeds}")
for row in rows
    p = parse(Int, row[1])
    counts = Dict(bucket => count(index -> picard_number(census.candidates[index]) == p &&
                                           test(fan_dimension(census.candidates[index])),
                                  census.minimally_nonfanlike)
                  for (bucket, test) in (("1,2,3", n -> n <= 3), ("4", ==(4)),
                                         ("5", ==(5)), (">5", n -> n > 5)))
    claimed = _count.(row[2:6])
    computed = [counts["1,2,3"], counts["4"], counts["5"], counts[">5"],
                count(index -> picard_number(census.candidates[index]) == p,
                      census.minimally_nonfanlike)]
    check(claimed == computed,
          "Table of minimally non-fanlike seeds, p = $p: $claimed (census $computed)")
end

minimal_rows = [(_label(match), _nonfaces(match[4]))
                for match in eachmatch(r"\$\\c(L)\^\{?(\d+)\}?_\{?(\d+)\}?\$\s*&\s*\$\\\{([0-9A-C,\s]*)\\\}\$",
                                       body)]
check(length(minimal_rows) == 15 && length(unique(first.(minimal_rows))) == 15,
      "the table of minimal non-faces lists 15 distinct seeds")
check(first.(minimal_rows) ==
      ["L^$(parse(Int, match(r"\^(\d+)_", label)[1]))_$(i - 1)"
       for (i, label) in enumerate(first.(minimal_rows))],
      "the table lists L^d_0, …, L^d_14 in order")
paper_minimal = Dict{String, Tuple{SimplicialSphere, Union{Nothing, Int}}}()
used = Set{Int}()
for (label, nonfaces) in minimal_rows
    paper_minimal[label] = _check_seed(label, nonfaces, census.minimally_nonfanlike, used)
end
check(length(used) == length(census.minimally_nonfanlike),
      "every census member of 𝔏 appears in the table")

cyclic_label = _labels(match(r"In particular, (\$\\cL[^$]*\$) is \$\\partial C\^\{4\}\(7\)\$", body)[1])
check(!isnothing(find_isomorphism(paper_minimal[only(cyclic_label)][1],
                                  cyclic_polytope_boundary(4, 7))),
      "$(only(cyclic_label)) is the boundary of the cyclic polytope C⁴(7)")
named = match(r"while (\$\\cL[^$]*\$) and (\$\\cL[^$]*\$) are known as the Br\S+?ckner sphere~\\cite\{[^}]*\} and the Barnette sphere", body)
if isnothing(named)
    check(false, "the sentence naming the Brückner and Barnette spheres was found")
else
    # Reference complexes taken from the literature, not from the paper.  Barnette's
    # sphere: the facets in Ewald, Combinatorial convexity and algebraic geometry,
    # p. 87.  Brückner's sphere: the link of a vertex of Kühnel's 9-vertex complex
    # projective plane, whose facets are the 12 below and their images under
    # v ↦ v + 3 (mod 9).
    barnette_sphere = SimplicialSphere([
        [1, 2, 4, 5], [2, 3, 5, 6], [1, 3, 4, 6], [1, 2, 3, 7], [4, 5, 6, 7], [1, 2, 4, 7],
        [2, 4, 5, 7], [2, 3, 5, 7], [3, 5, 6, 7], [1, 3, 6, 7], [1, 4, 6, 7], [1, 2, 3, 8],
        [4, 5, 6, 8], [1, 2, 5, 8], [1, 4, 5, 8], [2, 3, 6, 8], [2, 5, 6, 8], [1, 3, 4, 8],
        [3, 4, 6, 8]])
    cp2_base = [[1, 2, 4, 5, 6], [2, 3, 4, 5, 6], [1, 3, 4, 5, 6], [1, 2, 4, 5, 9],
                [2, 3, 5, 6, 7], [1, 3, 4, 6, 8], [2, 3, 4, 6, 9], [1, 3, 4, 5, 7],
                [1, 2, 5, 6, 8], [1, 3, 5, 6, 9], [1, 2, 4, 6, 7], [2, 3, 4, 5, 8]]
    cp2 = SimplicialSphere([[mod1(v + 3k, 9) for v in facet] for facet in cp2_base for k in 0:2])
    euler_characteristic(K) = sum((-1)^(k - 1) * length(faces(K, k)) for k in 1:fan_dimension(K))
    function is_pseudomanifold(K)
        ridges = Dict{Vector{Int}, Int}()
        for facet in facets(K), v in facet
            ridge = setdiff(facet, [v])
            ridges[ridge] = get(ridges, ridge, 0) + 1
        end
        all(==(2), values(ridges))
    end
    check(length(facets(cp2)) == 36 && length(faces(cp2, 3)) == binomial(9, 3) &&
          is_pseudomanifold(cp2) && euler_characteristic(cp2) == 3,
          "the reference CP²₉ is a 3-neighborly pseudomanifold with 36 facets and χ = 3")
    brueckner_sphere = link(cp2, 9; relabel_vertices=true)
    for (name, reference, fvector) in (("Brückner", brueckner_sphere, [8, 28, 40, 20]),
                                       ("Barnette", barnette_sphere, [8, 27, 38, 19]))
        check(is_pseudomanifold(reference) &&
              [length(faces(reference, k)) for k in 1:4] == fvector,
              "the reference $name sphere is a pseudomanifold with f-vector $fvector")
    end
    for (position, name, reference) in ((1, "Brückner", brueckner_sphere),
                                        (2, "Barnette", barnette_sphere))
        local label = only(_labels(named[position]))
        check(!isnothing(find_isomorphism(paper_minimal[label][1], reference)),
              "$label is the $name sphere (isomorphic to the reference complex)")
        others = [other for (other, (K, _)) in paper_minimal if other != label &&
                  !isnothing(find_isomorphism(K, reference))]
        check(isempty(others), "no other member of the 𝔏 table is the $name sphere")
    end
end

remark = match(r"However, the seeds (\$\\cL[^$]*\$) and (\$\\cL[^$]*\$) are exceptional", body)
exceptional = isnothing(remark) ? String[] : [only(_labels(remark[1])), only(_labels(remark[2]))]
check(length(exceptional) == 2, "the remark on positivity names two exceptional seeds")
for (label, (_, index)) in sort!(collect(paper_minimal); by=first)
    isnothing(index) && continue
    positive = census.positivity[index]
    if label in exceptional
        check(is_complete(positive) && !isempty(positive.families) &&
              all(status -> status.status == :never, positive.statuses),
              "$label admits positive characteristic maps ($(length(positive.families)) up to " *
              "D–J equivalence, whole positivity system), none fan-giving")
    else
        check(is_complete(positive) && isempty(positive.families),
              "$label admits no positive characteristic map (whole positivity system)")
    end
end
check(occursin("for some \$0 \\leq i \\leq 14\$", body) && length(minimal_rows) == 15,
      "Theorem (characterization): the members of 𝔏 are indexed by 0 ≤ i ≤ 14")

# ---------------------------------------------------------------------------
# Numbers of seeds
# ---------------------------------------------------------------------------

section("Numbers of seeds (Introduction and Section 5)")
candidates = load_picard4_candidates(joinpath(ROOT, "data", "cspls"))
check(occursin("there are exactly \$3153\$ such seeds", body) && length(candidates) == 3153,
      "3153 seeds of Picard number 4 support a characteristic map")
check(occursin("there exist exactly \$59\$ fanlike seeds", body) && length(picard4_fanlike) == 59,
      "exactly 59 fanlike seeds of Picard number 4")
for row in _table("label{theorem: classification}"; after=true)
    p = parse(Int, row[1])
    of_picard = [K for K in census.candidates if picard_number(K) == p]
    claimed = _count.(row[2:end])
    computed = [[count(K -> fan_dimension(K) == n, of_picard) for n in 1:11];
                count(K -> fan_dimension(K) > 11, of_picard); length(of_picard)]
    check(claimed == computed,
          "Theorem (toric colorable seeds), p = $p: $claimed (census input $computed)")
end
check(occursin("when \$p=3\$ there are three toric colorable seeds, but only two of them are fanlike", body) &&
      count(K -> picard_number(K) == 3, census.candidates) == 3 &&
      count(index -> picard_number(census.candidates[index]) == 3, census.fanlike) == 2,
      "of the three toric colorable seeds of Picard number 3, two are fanlike")
check(occursin("fanlike seeds with Picard number~\$2 \\leq p \\leq 4\$ is as follows", body),
      "Theorem (number of fanlike seeds) counts the Picard numbers 2 ≤ p ≤ 4")
count_rows = _table("begin{theorem}\\label{theorem:number_fanlike_seeds}"; after=true)
check([parse(Int, row[1]) for row in count_rows] == 2:4,
      "Theorem (number of fanlike seeds) has one row for each p = 2, 3, 4")
for row in count_rows
    p = parse(Int, row[1])
    claimed = _count.(row[2:end])
    computed = [[count(index -> picard_number(census.candidates[index]) == p &&
                                fan_dimension(census.candidates[index]) == n, census.fanlike)
                 for n in 2:8];
                count(index -> picard_number(census.candidates[index]) == p &&
                               fan_dimension(census.candidates[index]) > 8, census.fanlike);
                count(index -> picard_number(census.candidates[index]) == p, census.fanlike)]
    check(claimed == computed,
          "Theorem (number of fanlike seeds), p = $p: $claimed (census $computed)")
end

# ---------------------------------------------------------------------------
# The appendix
# ---------------------------------------------------------------------------

section("Appendix: fanlike seeds of Picard number 4")
block_pattern = r"\\cM\(\\cK\^\{?(\d+)\}?_\{?(\d+)\}?\)\s*=\s*\\\{([0-9A-C,\s]*)\\\}"
block_matches = collect(eachmatch(block_pattern, appendix))
check(length(block_matches) == 59, "the appendix has 59 seeds")
check(["K^$(match[1])_$(match[2])" for match in block_matches] ==
      ["K^$(match[1])_$(i - 1)" for (i, match) in enumerate(block_matches)],
      "the appendix lists K^d_0, …, K^d_58 in order")
check(occursin("for \$0 \\leq i \\leq 58\$", appendix), "the appendix indexes the seeds by 0 ≤ i ≤ 58")

struct PaperSeed
    label::String
    complex::SimplicialSphere
    census_index::Union{Nothing, Int}
    families::Vector{CharacteristicPair}
end
seeds = PaperSeed[]
used = Set{Int}()

function _bott_family(K::SimplicialSphere)
    # The upper triangular matrices with -1 on the diagonal, after the identity.
    rows = [[j < i ? "0" : j == i ? "-1" : "x$i$j" for j in 1:4] for i in 1:4]
    _pair(K, rows)
end

const DESCRIPTIONS = [
    ("boundary complex of a hexagon", () -> polygon(6)),
    ("boundary complex of a pentagonal bipyramid", () -> SimplicialSphere([
        [1, 2, 3], [1, 2, 6], [1, 3, 4], [1, 4, 5], [1, 5, 6],
        [2, 3, 7], [2, 6, 7], [3, 4, 7], [4, 5, 7], [5, 6, 7]])),
    ("boundary complex of a \$4\$-crosspolytope", () -> crosspolytope_boundary(4)),
    ("boundary complex of the dual of the vertex cut of a \$3\$-cube", () -> begin
        # Cutting a vertex of the cube is a stellar subdivision of a facet of
        # the octahedron.
        octahedron = crosspolytope_boundary(3)
        subdivided = first(facets(octahedron))
        apex = maximum(vertices(octahedron)) + 1
        SimplicialSphere([[facet for facet in facets(octahedron) if facet != subdivided];
                          [sort([setdiff(subdivided, [v]); apex]) for v in subdivided]])
    end),
]

for (phrase, _) in DESCRIPTIONS
    check(count(phrase, appendix) == 1, "the appendix describes one seed as the $phrase")
end
symmetry_checked = Ref(0)
for (position, block_match) in enumerate(block_matches)
    local label = "K^$(block_match[1])_$(block_match[2])"
    stop = position < length(block_matches) ?
           prevind(appendix, block_matches[position + 1].offset) : lastindex(appendix)
    block = appendix[block_match.offset:stop]
    K, index = _check_seed(label, _nonfaces(block_match[3]), picard4_fanlike, used)
    n = fan_dimension(K)
    check(collect(1:n) in facets(K), "$label: the first $n vertices form a facet")

    for (phrase, builder) in DESCRIPTIONS
        occursin(phrase, block) || continue
        check(!isnothing(find_isomorphism(K, builder())), "$label: it is the $phrase")
    end

    automorphisms = Set([[automorphism[v] for v in vertices(K)]
                         for automorphism in find_isomorphisms(K, K)])
    symmetry = match(r"symmetric group(.*?)(fan-giving characteristic maps|\\end\{itemize\})"s, block)
    if isnothing(symmetry)
        note("$label: no symmetric group given ($(length(automorphisms)) automorphisms)")
    else
        symmetry_checked[] += 1
        listed = Set(_permutation(match[1]) for match in eachmatch(r"\[([0-9A-C,\s]+)\]", symmetry[1]))
        if !isempty(listed)
            check(listed == automorphisms,
                  "$label: the listed symmetric group is the automorphism group " *
                  "($(length(listed)) listed, $(length(automorphisms)) automorphisms)")
        elseif occursin("is trivial", symmetry[1])
            check(length(automorphisms) == 1, "$label: the symmetric group is trivial")
        elseif occursin("rotations and reflections", symmetry[1])
            check(length(automorphisms) == 12 && length(vertices(K)) == 6,
                  "$label: the symmetric group is the dihedral group of the hexagon")
        elseif occursin("direct product of two groups", symmetry[1])
            check(length(automorphisms) == 20 &&
                  all(automorphism -> Set(automorphism[[1, 7]]) == Set([1, 7]), automorphisms) &&
                  vertices(link(K, 1)) == [2, 3, 4, 5, 6],
                  "$label: the symmetric group is S({1,7}) × the dihedral group of the " *
                  "pentagon on {2,…,6}")
        else
            check(false, "$label: the symmetric group could not be read")
        end
    end

    matrices = _matrices(block)
    families = CharacteristicPair[]
    if isempty(matrices)
        if occursin("upper triangular matrices whose diagonals are \$-1\$", block)
            push!(families, _bott_family(K))
            check(occursin("so they have six indeterminates", block),
                  "$label: the Bott family has six indeterminates")
        else
            check(false, "$label: no characteristic maps found")
        end
    else
        for rows in matrices
            push!(families, _pair(K, rows))
        end
    end
    for (number, pair) in enumerate(families)
        name = "$label, map $number ($(length(pair.parameters)) parameters)"
        if !(is_characteristic(pair) && is_positive(pair))
            check(false, "$name: characteristic and positive for all parameters")
            continue
        end
        proved = isempty(pair.parameters) ? is_fan_giving(pair) :
                 check_fan_family(pair; timeout_ms=120_000,
                                  integer_parameters=true).status == :proved
        check(proved, "$name: fan-giving for every integer value of the parameters")
    end

    for i in eachindex(families), j in eachindex(families)
        i == j && continue
        affine_family_contains(families[j], families[i]) &&
            note("$label: map $i is contained in map $j up to symmetry")
    end

    if !isnothing(index)
        record = census.fans[index]
        isomorphism = find_isomorphism(record.complex, K)
        transported = [TM._transport_pair(family.pair, isomorphism, K)
                       for family in record.families]
        for (number, family) in enumerate(families)
            check(any(pair -> affine_family_contains(pair, family), transported),
                  "$label, map $number lies in a census family up to symmetry")
        end
        for (number, pair) in enumerate(transported)
            covered = any(family -> affine_family_contains(family, pair), families)
            check(covered,
                  "$label: census family $(record.families[number].name) " *
                  "($(length(pair.parameters)) parameters) lies in a listed map up to symmetry")
        end
    end
    push!(seeds, PaperSeed(label, K, index, families))
end
check(length(used) == 59, "every census fanlike seed of Picard number 4 appears in the appendix")
check(symmetry_checked[] == 58, "a symmetric group is given and checked for 58 seeds " *
                                "(all but the crosspolytope)")
check(sum(length(seed.families) for seed in seeds) ==
      count("\\begin{bmatrix}", appendix) + 1,
      "every matrix of the appendix is a checked characteristic map (plus the Bott family)")
seed_by_label = Dict(seed.label => seed for seed in seeds)

section("Appendix: distribution of the characteristic maps")
rows = _table("label{table:char_maps}")
claimed = Dict{Tuple{Int, Int}, Int}()
for row in rows
    κ = tryparse(Int, row[1])
    isnothing(κ) && continue
    for (column, n) in enumerate(2:8)
        claimed[(κ, n)] = _count(row[column + 1])
    end
    check(_count(row[9]) == 0, "Table of characteristic maps, κ = $κ: none for n > 8")
    check(_count(row[10]) == sum(_count.(row[2:9])),
          "Table of characteristic maps, κ = $κ: the row total $(row[10]) is the sum of the row")
end
computed = Dict{Tuple{Int, Int}, Int}()
for seed in seeds, family in seed.families
    key = (length(family.parameters), fan_dimension(seed.complex))
    computed[key] = get(computed, key, 0) + 1
end
census_computed = Dict{Tuple{Int, Int}, Int}()
for index in picard4_fanlike, family in census.fans[index].families
    key = (length(family.pair.parameters), fan_dimension(census.candidates[index]))
    census_computed[key] = get(census_computed, key, 0) + 1
end
for κ in sort!(unique(first.(collect(keys(merge(claimed, computed, census_computed))))))
    claimed_row = [get(claimed, (κ, n), 0) for n in 2:8]
    computed_row = [get(computed, (κ, n), 0) for n in 2:8]
    check(claimed_row == computed_row,
          "Table of characteristic maps, κ = $κ: $claimed_row (appendix $computed_row)")
    census_row = [get(census_computed, (κ, n), 0) for n in 2:8]
    census_row == computed_row || note("census families with κ = $κ: $census_row")
end
totals = only(_table("label{table:char_maps}"; part=3))
claimed_totals = _count.(totals[2:end])
computed_totals = [[sum(get(computed, (κ, n), 0) for κ in 0:20) for n in 2:8]; 0;
                   sum(values(computed))]
check(claimed_totals == computed_totals,
      "Table of characteristic maps, totals: $claimed_totals (appendix $computed_totals)")
maximum_parameters = maximum(length(family.parameters) for seed in seeds for family in seed.families)
holders = [seed.label for seed in seeds
           if any(family -> length(family.parameters) == maximum_parameters, seed.families)]
claim = match(r"the maximum number of indeterminates is \$(\d+)\$ and appears only for (\$\\cK[^$]*\$)", appendix)
check(!isnothing(claim) && parse(Int, claim[1]) == maximum_parameters &&
      holders == _labels(claim[2]),
      "the maximum number of indeterminates is $maximum_parameters, only for $(join(holders, ", "))")

# ---------------------------------------------------------------------------
# Applications
# ---------------------------------------------------------------------------

section("Applications (Section 6)")
batyrev = match(r"For instance, \$\|\\cM\(((?:\\c)?K[^)]*)\)\| = (\d+)\$", body)
if isnothing(batyrev)
    check(false, "the example of Proposition (answer to Batyrev) was found")
else
    local label = only(_labels(replace(batyrev[1], r"^K" => "\\cK")))
    K = seed_by_label[label].complex
    check(sphere_dimension(K) == 3 && length(minimal_nonfaces(K)) == parse(Int, batyrev[2]) > 9,
          "|M($label)| = $(length(minimal_nonfaces(K))) > 9 for a fanlike seed of dimension 3")
end

fanlike_by_picard = Dict(p => [census.candidates[index] for index in census.fanlike
                               if picard_number(census.candidates[index]) == p] for p in 1:4)
N(n, p) = maximum((length(minimal_nonfaces(K)) for K in fanlike_by_picard[p]
                   if fan_dimension(K) <= n); init=0)
for row in _table("label{table:boundBatyrev}")
    p = parse(Int, row[1])
    for (column, n) in enumerate(2:8)
        cell = replace(row[column + 1], "\\geq" => "≥", " " => "")
        if p <= 4
            check(cell == string(N(n, p)), "N($n, $p) = $(N(n, p)) (table: $cell)")
        elseif n <= 3
            check(cell == string((p - 1) * (p + 2) ÷ 2),
                  "N($n, $p) = (p-1)(p+2)/2 = $((p - 1) * (p + 2) ÷ 2) (table: $cell)")
        else
            check(cell == "≥$(N(n, p - 1) + p)",
                  "N($n, $p) ≥ N($n, $(p - 1)) + $p = $(N(n, p - 1) + p) (table: $cell)")
        end
    end
    cell = replace(row[end], "\\geq" => "≥", " " => "")
    expected = p <= 4 ? string(maximum(N(n, p) for n in 2:12)) :
               "≥$(maximum(N(n, p - 1) for n in 2:12) + p)"
    check(cell == expected, "N_$p: $expected (table: $cell)")
end

neighborly_sentence = match(r"we have identified three with \$n \\geq 4\$ that are neighborly: (.*?), see Appendix"s, body)
check(!isnothing(neighborly_sentence), "the sentence on neighborly seeds with n ≥ 4 was found")
claimed_neighborly = isnothing(neighborly_sentence) ? String[] : _labels(neighborly_sentence[1])
# Every complex of dimension at most 2 is trivially neighborly (⌊n/2⌋ = 1 for n ≤ 3), which is
# why the paper restricts to n ≥ 4; the question of
# Gretenkort, Kleinschmidt and Sturmfels concerns n ≥ 4.
neighborly = [seed.label for seed in seeds if fan_dimension(seed.complex) >= 4 &&
              all(nonface -> length(nonface) > fan_dimension(seed.complex) ÷ 2,
                  minimal_nonfaces(seed.complex))]
check(sort(claimed_neighborly) == sort(neighborly) && length(neighborly) == 3,
      "the neighborly fanlike seeds are $(join(neighborly, ", ")) (paper: $(join(claimed_neighborly, ", ")))")
check(all(label -> sphere_dimension(seed_by_label[label].complex) == 4, neighborly),
      "the neighborly seeds have dimension 4")

"""Whether the complete fan of a rigid pair is projective (strictly convex support function)."""
function _is_projective(pair::CharacteristicPair)
    K = pair.complex
    M = BigInt.(pair.matrix)
    n = fan_dimension(K)
    lines = ["(set-logic QF_LRA)"]
    append!(lines, ["(declare-const h$v Real)" for v in vertices(K)])
    for (i, f) in enumerate(facets(K)), g in facets(K)[i+1:end]
        length(intersect(f, g)) == n - 1 || continue
        for (σ, other) in ((f, only(setdiff(g, f))), (g, only(setdiff(f, g))))
            basis = M[:, [TM._column_index(K, v) for v in σ]]
            coefficients = Rational{BigInt}.(basis) \ Rational{BigInt}.(M[:, TM._column_index(K, other)])
            all(isinteger, coefficients) || error("not unimodular")
            terms = ["(* $(c < 0 ? "(- $(-numerator(c)))" : numerator(c)) h$v)"
                     for (c, v) in zip(coefficients, σ)]
            push!(lines, "(assert (> h$other (+ 0 $(join(terms, " ")))))")
        end
    end
    push!(lines, "(check-sat)")
    result = TM._smt_results(TM._run_z3(join(lines, "\n")))
    only(result) == "sat" ? true : only(result) == "unsat" ? false :
        error("Z3 could not decide projectivity")
end

"""The number of D–J classes (orbits of `GL(n, ℤ)`) of the rigid families, over all symmetries."""
function _dj_classes(K::SimplicialSphere, families)
    base = first(facets(K))
    classes = Set{Matrix{BigInt}}()
    for family in families, automorphism in find_isomorphisms(K, K)
        permuted = TM._permuted_pair(family, automorphism)
        push!(classes, BigInt.(normalize_at_facet(permuted, base).matrix))
    end
    length(classes)
end

numbers = Dict("one" => 1, "two" => 2, "three" => 3, "four" => 4, "five" => 5, "six" => 6)
projectivity_claims = collect(eachmatch(r"the (\w+) toric manifolds \(up to D--J equivalence\) supported by (\$\\cK[^$]*\$) are (projective|non-projective)", body))
check(length(projectivity_claims) == 2, "the projectivity theorem makes two claims")
for claim in eachmatch(r"the (\w+) toric manifolds \(up to D--J equivalence\) supported by (\$\\cK[^$]*\$) are (projective|non-projective)", body)
    local label = only(_labels(claim[2]))
    seed = seed_by_label[label]
    rigid = all(family -> isempty(family.parameters), seed.families)
    classes = rigid ? _dj_classes(seed.complex, seed.families) : -1
    check(classes == numbers[claim[1]],
          "$label supports $(claim[1]) toric manifolds up to D–J equivalence ($classes)")
    projective = [_is_projective(family) for family in seed.families]
    check(all(==(claim[3] == "projective"), projective),
          "$label: every fan is $(claim[3]) (wall-crossing support function, Z3)")
end

display = match(r"\\cM\((\\cK[^)]*)\) = \\\{([0-9A-C,\s]*)\\\}\.\s*\\\]\s*Up to fan isomorphism, there is only one fan:"s, body)
if isnothing(display)
    check(false, "the explicit polytope example was found")
else
    local label = only(_labels(display[1]))
    seed = seed_by_label[label]
    check(_nonfaces(display[2]) == sort(minimal_nonfaces(seed.complex)),
          "$label: the minimal non-faces agree with the appendix")
    check(length(seed.families) == 1 && isempty(only(seed.families).parameters),
          "$label: up to fan isomorphism there is only one fan")
    after = body[display.offset:end]
    fan = _pair(seed.complex, first(_matrices(after)); identity=false)
    check(is_fan_giving(fan) && affine_family_contains(only(seed.families), fan),
          "$label: the displayed matrix is that fan")
    array = match(r"\\begin\{array\}\{r+\}(.*?)\\end\{array\}"s, after)
    rational(entry) = begin
        entry = replace(entry, r"\s+" => "")
        fraction = match(r"^(-?)\\frac\{(\d+)\}\{(\d+)\}$", entry)
        isnothing(fraction) ? Rational{BigInt}(parse(BigInt, entry)) :
            (fraction[1] == "-" ? -1 : 1) * parse(BigInt, fraction[2]) // parse(BigInt, fraction[3])
    end
    points = [rational(entry) for row in strip.(split(array[1], "\\\\")) if !isempty(row)
              for entry in split(row, '&')]
    n, m = fan_dimension(seed.complex), length(vertices(seed.complex))
    P = permutedims(reshape(points, m, n))
    rays = Rational{BigInt}.(fan.matrix)
    on_rays = all(1:m) do v
        positions = findall(!iszero, rays[:, v])
        t = P[first(positions), v] / rays[first(positions), v]
        t > 0 && P[:, v] == t .* rays[:, v]
    end
    check(on_rays, "$label: every vertex of the polytope lies on its ray")
    supporting = all(facets(seed.complex)) do facet
        normal = transpose(P[:, facet]) \ ones(Rational{BigInt}, n)
        all(v -> v in facet || sum(normal .* P[:, v]) < 1, 1:m)
    end
    check(supporting, "$label: for each facet, the other vertices lie strictly on the side " *
                      "of the origin, so the polytope is simplicial with boundary $label")
end

flag_sentence = match(r"exactly three of them are both flag and fanlike: (.*?)\.\r?\n"s, body)
claimed_flag = isnothing(flag_sentence) ? String[] : _labels(flag_sentence[1])
flag = [seed.label for seed in seeds
        if all(nonface -> length(nonface) == 2, minimal_nonfaces(seed.complex))]
check(sort(claimed_flag) == sort(flag),
      "the flag fanlike seeds are $(join(flag, ", ")) (paper: $(join(claimed_flag, ", ")))")
if !isnothing(flag_sentence)
    for (phrase, builder) in (("the boundary of a hexagon", () -> polygon(6)),
                              ("the boundary of a pentagonal bipyramid", DESCRIPTIONS[2][2]),
                              ("the boundary of a \$4\$-crosspolytope", () -> crosspolytope_boundary(4)))
        described = match(Regex("(\\\$\\\\cK[^\$]*\\\$) \\($(replace(phrase, "\$" => "\\\$"))\\)"),
                          flag_sentence[1])
        check(!isnothing(described) &&
              !isnothing(find_isomorphism(seed_by_label[only(_labels(described[1]))].complex,
                                          builder())),
              "flag seed described as $phrase")
    end
end

# ---------------------------------------------------------------------------
# Vertex numbering of the dataset
# ---------------------------------------------------------------------------

"""The order of the paper: the table of 𝔏, then the appendix, each by index."""
_paper_order(label::AbstractString) =
    (startswith(label, "L") ? 0 : 1, parse(Int, match(r"_(\d+)$", label)[1]))

function _write_numbering(io::IO, numbering::Dict{String, Vector{Vector{Int}}})
    print(io, """
        # The vertex numbering of the seeds of the paper: for each label, the minimal
        # non-faces of the seed on the vertices 1, …, m, as the paper prints them (the
        # table of minimally non-fanlike seeds L^d_i, and the appendix for the fanlike
        # seeds K^d_i of Picard number 4).  scripts/export_dataset.jl numbers the
        # vertices of the dataset this way.  scripts/verify_paper.jl checks that the
        # paper prints these sets, and writes this file with --numbering.

        """)
    for label in sort!(collect(keys(numbering)); by=_paper_order)
        nonfaces = sort(numbering[label]; by=nonface -> (length(nonface), nonface))
        println(io, '"', label, "\" = [",
                join(("[" * join(nonface, ", ") * "]" for nonface in nonfaces), ", "), "]")
    end
end

section("Vertex numbering of the dataset")
if check(isfile(NUMBERING_PATH), "data/paper_numbering.toml exists")
    numbering = Dict(label => sort!([sort!(Vector{Int}(nonface)) for nonface in sets])
                     for (label, sets) in TOML.parsefile(NUMBERING_PATH))
    differing = sort!([label for label in union(keys(numbering), keys(printed_nonfaces))
                       if get(numbering, label, nothing) != get(printed_nonfaces, label, nothing)];
                      by=_paper_order)
    check(isempty(differing),
          "the paper prints the minimal non-faces of data/paper_numbering.toml for its " *
          "$(length(printed_nonfaces)) seeds" *
          (isempty(differing) ? "" : " (they differ for $(join(differing, ", ")))"))
end

# ---------------------------------------------------------------------------
# Labels used in the text
# ---------------------------------------------------------------------------

section("Labels in the text")
known = Set([first.(minimal_rows); [seed.label for seed in seeds]])
check(count(LABEL, text) >= length(known) == 74,
      "the labels of the text were found ($(count(LABEL, text)) occurrences of $(length(known)) labels)")
bare = [match.match for match in eachmatch(r"(?<![A-Za-z\\])[KL]\^\{?\d+\}?_\{?\d+\}?", text)]
check(isempty(bare), "every seed label is written with \\cK or \\cL" *
                     (isempty(bare) ? "" : " (bare: $(join(bare, ", ")))"))
for match in eachmatch(LABEL, text)
    local label = _label(match)
    check(label in known, "the label $label at offset $(match.offset) is a seed of the paper")
end

if !isnothing(mapping_path)
    open(mapping_path, "w") do io
        TOML.print(io, mapping; sorted=true)
    end
    note("wrote the label mapping to $mapping_path")
end
if !isnothing(numbering_output)
    open(io -> _write_numbering(io, printed_nonfaces), numbering_output, "w")
    note("wrote the minimal non-faces printed in the paper to $numbering_output")
end

println()
if isempty(FAILURES)
    println("All checks passed.")
else
    println("$(length(FAILURES)) checks failed:")
    foreach(failure -> println("  - ", failure), FAILURES)
    exit(1)
end
