const _Q = Rational{BigInt}

function _rational_nullspace(M::AbstractMatrix{<:Integer})
    rows, cols = size(M)
    A = _Q.(M)
    pivot_columns = Int[]
    pivot_row = 1
    for column in 1:cols
        pivot_row > rows && break
        selected = findfirst(r -> !iszero(A[r, column]), pivot_row:rows)
        isnothing(selected) && continue
        selected = pivot_row - 1 + selected
        if selected != pivot_row
            A[pivot_row, :], A[selected, :] = copy(A[selected, :]), copy(A[pivot_row, :])
        end
        pivot = A[pivot_row, column]
        A[pivot_row, :] ./= pivot
        for r in 1:rows
            r == pivot_row && continue
            coefficient = A[r, column]
            iszero(coefficient) && continue
            A[r, :] .-= coefficient .* A[pivot_row, :]
        end
        push!(pivot_columns, column)
        pivot_row += 1
    end

    free_columns = [c for c in 1:cols if c ∉ Set(pivot_columns)]
    N = zeros(_Q, cols, length(free_columns))
    for (j, free) in enumerate(free_columns)
        N[free, j] = 1
        for (r, pivot) in enumerate(pivot_columns)
            N[pivot, j] = -A[r, free]
        end
    end
    N
end

function _normalize_inequality(a::Vector{_Q}, b::_Q)
    scale = findfirst(x -> !iszero(x), a)
    magnitude = isnothing(scale) ? abs(b) : abs(a[scale])
    iszero(magnitude) ? (a, b) : (a ./ magnitude, b / magnitude)
end

function _simplify_inequalities(inequalities)
    bounds = Dict{Tuple, _Q}()
    for (raw_a, raw_b) in inequalities
        a, b = _normalize_inequality(raw_a, raw_b)
        if all(iszero, a)
            b < 0 && return nothing
            continue
        end
        key = Tuple(a)
        bounds[key] = haskey(bounds, key) ? min(bounds[key], b) : b
    end
    [(collect(_Q, key), bound) for (key, bound) in bounds]
end

"""
Fourier–Motzkin elimination followed by back-substitution: return a rational
point of `{z : a⋅z ≤ b}` or `nothing` when the system is infeasible.  The
eliminated systems are kept, so every coordinate is chosen inside the
projection guaranteed by the Fourier–Motzkin theorem.
"""
function _feasible_point(inequalities, dimension::Int)
    current = _simplify_inequalities(inequalities)
    isnothing(current) && return nothing
    levels = Vector{Vector{Tuple{Vector{_Q}, _Q}}}(undef, dimension)
    for variable in dimension:-1:1
        levels[variable] = current
        positive = Tuple{Vector{_Q}, _Q}[]
        negative = Tuple{Vector{_Q}, _Q}[]
        next = Tuple{Vector{_Q}, _Q}[]
        for (a, b) in current
            coefficient = a[variable]
            if coefficient > 0
                push!(positive, (a, b))
            elseif coefficient < 0
                push!(negative, (a, b))
            else
                push!(next, (a[1:variable-1], b))
            end
        end
        for (ap, bp) in positive, (an, bn) in negative
            cp = ap[variable]
            cn = an[variable]
            combined = (-cn) .* ap .+ cp .* an
            push!(next, (combined[1:variable-1], (-cn) * bp + cp * bn))
        end
        current = _simplify_inequalities(next)
        isnothing(current) && return nothing
    end
    point = zeros(_Q, dimension)
    for variable in 1:dimension
        lower = nothing
        upper = nothing
        for (a, b) in levels[variable]
            coefficient = a[variable]
            iszero(coefficient) && continue
            rest = b
            for k in 1:variable-1
                rest -= a[k] * point[k]
            end
            bound = rest / coefficient
            if coefficient > 0
                upper = isnothing(upper) ? bound : min(upper, bound)
            else
                lower = isnothing(lower) ? bound : max(lower, bound)
            end
        end
        value = zero(_Q)
        !isnothing(lower) && value < lower && (value = lower)
        !isnothing(upper) && value > upper && (value = upper)
        point[variable] = value
    end
    point
end

function _primitive_integer_vector(x::AbstractVector{_Q})
    scale = reduce(lcm, (denominator(entry) for entry in x); init=one(BigInt))
    integral = [numerator(entry * scale) for entry in x]
    divisor = reduce(gcd, integral; init=zero(BigInt))
    iszero(divisor) ? integral : integral .÷ divisor
end

"""
Return a primitive integer vector `x` with `M*x = 0`, `x_i ≥ 0` on
`first_only`, `x_i ≤ 0` on `second_only`, and some nonzero coordinate there,
or `nothing` when no such vector exists.
"""
function _bad_kernel_vector(M::AbstractMatrix{<:Integer},
                            first_only::Vector{Int},
                            second_only::Vector{Int})
    N = _rational_nullspace(M)
    dimension = size(N, 2)
    dimension == 0 && return nothing
    inequalities = Tuple{Vector{_Q}, _Q}[]
    for i in first_only
        push!(inequalities, (-collect(N[i, :]), 0//1)) # x_i >= 0
    end
    for i in second_only
        push!(inequalities, (collect(N[i, :]), 0//1))  # x_i <= 0
    end

    # A nonzero bad kernel vector has a nonzero coordinate outside the common
    # face.  Homogeneity lets us normalize one such coordinate to ±1.
    for (indices, sign) in ((first_only, -1), (second_only, 1))
        for i in indices
            trial = copy(inequalities)
            push!(trial, (sign .* collect(N[i, :]), -1//1))
            point = _feasible_point(trial, dimension)
            isnothing(point) || return _primitive_integer_vector(N * point)
        end
    end
    nothing
end

_bad_intersection_exists(M::AbstractMatrix{<:Integer},
                         first_only::Vector{Int},
                         second_only::Vector{Int}) =
    !isnothing(_bad_kernel_vector(M, first_only, second_only))

function _facet_pair_layout(K::SimplicialSphere, f::Vector{Int}, g::Vector{Int})
    common = intersect(f, g)
    first_only_vertices = [v for v in f if v ∉ common]
    second_only_vertices = [v for v in g if v ∉ common]
    union_vertices = [common; first_only_vertices; second_only_vertices]
    offset = length(common)
    first_only = collect(offset+1:offset+length(first_only_vertices))
    second_only = collect(offset+length(first_only_vertices)+1:length(union_vertices))
    union_vertices, first_only, second_only
end

function _integer_matrix(pair::CharacteristicPair)
    all(x -> x isa Integer || x isa ZZRingElem, pair.matrix) ||
        throw(ArgumentError("specialize all indeterminates before checking fan-givingness"))
    BigInt.(pair.matrix)
end

"""
    fan_obstruction(pair)

Apply the facet-pair kernel criterion from the preprint using exact rational
linear arithmetic.  Return `nothing` for a fan-giving pair, or a named tuple
describing the first failed prerequisite or pair of cones.  A cone
intersection carries an explicit witness: `kernel` holds integer coefficients
for `kernel_vertices` with `Σ kernel[i] λ(kernel_vertices[i]) = 0`,
nonnegative on `first_facet ∖ second_facet`, nonpositive on
`second_facet ∖ first_facet`, and not zero there.
"""
function fan_obstruction(pair::CharacteristicPair)
    M = _integer_matrix(pair)
    is_characteristic(pair) || return (kind=:non_singular,)
    is_positive(pair) || return (kind=:orientation,)
    K = pair.complex
    for i in 1:length(K.facets)-1, j in i+1:length(K.facets)
        f = K.facets[i]
        g = K.facets[j]
        union_vertices, first_only, second_only = _facet_pair_layout(K, f, g)
        # Positivity already separates two facets across a common ridge.
        length(first_only) == 1 && continue
        columns = [_column_index(K, v) for v in union_vertices]
        kernel = _bad_kernel_vector(M[:, columns], first_only, second_only)
        isnothing(kernel) && continue
        return (kind=:cone_intersection, first_facet=f, second_facet=g,
                kernel_vertices=union_vertices, kernel=kernel)
    end
    nothing
end

"""Return whether a concrete characteristic pair gives a complete fan."""
is_fan_giving(pair::CharacteristicPair) = isnothing(fan_obstruction(pair))

struct ParametricFanCheck
    status::Symbol
    first_facet::Union{Nothing, Vector{Int}}
    second_facet::Union{Nothing, Vector{Int}}
end

function Base.show(io::IO, check::ParametricFanCheck)
    print(io, "ParametricFanCheck(", check.status)
    if !isnothing(check.first_facet)
        print(io, ", facets=", check.first_facet, "/", check.second_facet)
    end
    print(io, ")")
end

_smt_symbol(name::AbstractString) = "|" * replace(name, "|" => "_") * "|"

function _smt_sum(terms::Vector{String})
    isempty(terms) ? "0" : length(terms) == 1 ? first(terms) : "(+ " * join(terms, " ") * ")"
end

function _smt_product(factors::Vector{String})
    isempty(factors) ? "1" : length(factors) == 1 ? first(factors) : "(* " * join(factors, " ") * ")"
end

_smt_integer(value::Integer) = value < 0 ? "(- $(-BigInt(value)))" : string(value)

function _smt_polynomial(polynomial, variables::Vector{String})
    polynomial isa Integer && return _smt_integer(polynomial)
    polynomial isa ZZRingElem && return _smt_integer(BigInt(polynomial))
    terms = String[]
    for (coefficient, exponents) in zip(coefficients(polynomial),
                                        exponent_vectors(polynomial))
        c = BigInt(coefficient)
        factors = String[]
        abs(c) != 1 && push!(factors, string(abs(c)))
        for (i, exponent) in enumerate(exponents)
            exponent == 0 && continue
            # Repeated products rather than `^`, which Z3 rejects under (QF_)NRA.
            append!(factors, fill(variables[i], exponent))
        end
        term = _smt_product(factors)
        c < 0 && (term = "(- $term)")
        push!(terms, term)
    end
    _smt_sum(terms)
end

function _parametric_smt(pair::CharacteristicPair;
                         timeout_ms::Integer=30_000,
                         integer_parameters::Bool=false)
    K = pair.complex
    parameter_symbols = _smt_symbol.(pair.parameters)
    lines = String[
        integer_parameters ? "(set-logic ALL)" : "(set-logic NRA)",
        "(set-option :timeout $(Int(timeout_ms)))",
    ]
    parameter_sort = integer_parameters ? "Int" : "Real"
    append!(lines, ["(declare-fun $symbol () $parameter_sort)"
                    for symbol in parameter_symbols])
    tested_pairs = Tuple{Vector{Int}, Vector{Int}}[]
    pair_number = 0
    for i in 1:length(K.facets)-1, j in i+1:length(K.facets)
        pair_number += 1
        f = K.facets[i]
        g = K.facets[j]
        common = intersect(f, g)
        first_only_vertices = [v for v in f if v ∉ common]
        second_only_vertices = [v for v in g if v ∉ common]
        union_vertices = [common; first_only_vertices; second_only_vertices]
        kernel_symbols = [_smt_symbol("kernel_$(pair_number)_$(q)")
                          for q in eachindex(union_vertices)]
        append!(lines, ["(declare-fun $symbol () Real)" for symbol in kernel_symbols])
        constraints = String[]
        for row in 1:fan_dimension(K)
            summands = String[]
            for (q, vertex) in enumerate(union_vertices)
                entry = pair.matrix[row, _column_index(K, vertex)]
                coefficient = _smt_polynomial(entry, parameter_symbols)
                push!(summands, "(* $coefficient $(kernel_symbols[q]))")
            end
            push!(constraints, "(= $(_smt_sum(summands)) 0)")
        end
        offset = length(common)
        for q in offset+1:offset+length(first_only_vertices)
            push!(constraints, "(>= $(kernel_symbols[q]) 0)")
        end
        for q in offset+length(first_only_vertices)+1:length(union_vertices)
            push!(constraints, "(<= $(kernel_symbols[q]) 0)")
        end
        nonzero = ["(not (= $symbol 0))" for symbol in kernel_symbols]
        push!(constraints, "(or $(join(nonzero, " ")))")
        push!(lines, "(push 1)")
        push!(lines, "(assert (and $(join(constraints, " "))))")
        push!(lines, "(check-sat)")
        push!(lines, "(pop 1)")
        push!(tested_pairs, (f, g))
    end
    push!(lines, "(exit)")
    join(lines, "\n"), tested_pairs
end

"""
    check_fan_family(pair; timeout_ms=30_000, integer_parameters=false)

Use Z3's nonlinear real arithmetic solver to search simultaneously over the
family parameters and the kernel vector in the facet-pair criterion. With the
default real parameters, an `unsat` result for every pair proves
fan-givingness for all real—and therefore all integer—parameter values;
`:real_counterexample` is deliberately inconclusive for the integer family.
With `integer_parameters=true`, parameters are declared as SMT integers, so
both `:proved` and `:counterexample` refer exactly to the integral family.
`:unknown` is never promoted to a proof.
"""
function check_fan_family(pair::CharacteristicPair;
                          timeout_ms::Integer=30_000,
                          integer_parameters::Bool=false)
    isempty(pair.parameters) &&
        return is_fan_giving(pair) ? ParametricFanCheck(:proved, nothing, nothing) :
                                    ParametricFanCheck(:counterexample, nothing, nothing)
    is_characteristic(pair) || return ParametricFanCheck(:not_characteristic, nothing, nothing)
    is_positive(pair) || return ParametricFanCheck(:not_positive, nothing, nothing)
    script, tested_pairs = _parametric_smt(pair;
                                           timeout_ms=timeout_ms,
                                           integer_parameters=integer_parameters)
    output = _run_z3(script)
    results = _smt_results(output)
    (isempty(_smt_errors(output)) && length(results) == length(tested_pairs)) ||
        return ParametricFanCheck(:solver_error, nothing, nothing)
    for (result, (first_facet, second_facet)) in zip(results, tested_pairs)
        result == "unsat" && continue
        status = result == "sat" ?
                 (integer_parameters ? :counterexample : :real_counterexample) : :unknown
        return ParametricFanCheck(status, first_facet, second_facet)
    end
    ParametricFanCheck(:proved, nothing, nothing)
end

# ---------------------------------------------------------------------------
# Deciding which integral specializations of a family give fans
# ---------------------------------------------------------------------------

"""
A certificate that two maximal cones of a characteristic pair overlap.

- `:kernel_vector`: `kernel` holds integer coefficients for `kernel_vertices`
  (common vertices first) such that `Σ kernel[i] λ(kernel_vertices[i]) = 0`
  identically in the family parameters, with nonnegative entries on
  `first_facet ∖ second_facet`, nonpositive entries on
  `second_facet ∖ first_facet`, and a nonzero entry there.  This is the
  violated condition of the facet-pair lemma and can be checked by hand.
- `:separation_smt`: no real parameter value admits a linear functional
  separating the two cones (Z3, nonlinear real arithmetic).
- `:existence_smt`: no integer parameter value admits separating functionals
  for all facet pairs simultaneously (Z3); no single facet pair is named.
"""
struct ConeOverlap
    method::Symbol
    first_facet::Vector{Int}
    second_facet::Vector{Int}
    kernel_vertices::Vector{Int}
    kernel::Vector{BigInt}
end

function Base.show(io::IO, overlap::ConeOverlap)
    print(io, "ConeOverlap(", overlap.method)
    isempty(overlap.first_facet) ||
        print(io, ", facets=", overlap.first_facet, "/", overlap.second_facet)
    isempty(overlap.kernel) ||
        print(io, ", kernel=", Dict(zip(overlap.kernel_vertices, overlap.kernel)))
    print(io, ")")
end

"""
Fan-giving status of an identically positive characteristic family over `ℤ`.

- `:uniform`: every integral specialization gives a fan.
- `:partial`: some but not all do: `witness` is an integral specialization,
  verified exactly, that gives a fan, and Z3 found an integral specialization
  with overlapping cones.
- `:fan_exists`: `witness` gives a fan (verified exactly), but whether all
  specializations do is undecided (the uniform proof timed out).
- `:never`: no integral specialization gives a fan; see `obstruction`.
- `:undecided`: the available methods did not settle the question.
"""
struct FamilyFanStatus
    status::Symbol
    witness::Union{Nothing, Vector{BigInt}}
    obstruction::Union{Nothing, ConeOverlap}
end

function Base.show(io::IO, status::FamilyFanStatus)
    print(io, "FamilyFanStatus(", status.status)
    isnothing(status.witness) || isempty(status.witness) ||
        print(io, ", witness=", status.witness)
    isnothing(status.obstruction) || print(io, ", ", status.obstruction)
    print(io, ")")
end

"""Result of asking whether some integral specialization of a family gives a fan."""
struct FanExistenceCheck
    status::Symbol
    values::Union{Nothing, Vector{BigInt}}
end

FanExistenceCheck(status::Symbol) = FanExistenceCheck(status, nothing)

function Base.show(io::IO, check::FanExistenceCheck)
    print(io, "FanExistenceCheck(", check.status)
    isnothing(check.values) || print(io, ", values=", check.values)
    print(io, ")")
end

"""
Run Z3 on an SMT-LIB script and return its output.  Z3 exits with status 1
after any `(error ...)`, including the harmless "model is not available"
answer to `get-value` after `unsat`/`unknown`, so the exit status is ignored
and errors are read from the output with `_smt_errors`.
"""
function _run_z3(script::AbstractString)
    command = ignorestatus(`$(z3_jll.z3()) -in -smt2`)
    read(pipeline(command; stdin=IOBuffer(script)), String)
end

_smt_errors(output::AbstractString) =
    [line for line in strip.(split(output, '\n'))
     if startswith(line, "(error") && !occursin("model is not available", line)]

_smt_results(output::AbstractString) =
    filter(line -> line in ("sat", "unsat", "unknown"), strip.(split(output, '\n')))

_nonadjacent_facet_pairs(K::SimplicialSphere) =
    [(K.facets[i], K.facets[j]) for i in 1:length(K.facets)-1
     for j in i+1:length(K.facets)
     if length(setdiff(K.facets[i], K.facets[j])) >= 2]

"""
Assertions stating that `separators` (one per row) define a linear functional
vanishing on the common face of `f` and `g`, at least 1 on the rest of `f` and
at most -1 on the rest of `g`.  By the separation lemma for simplicial cones,
such a functional exists exactly when the two cones meet in their common face.
"""
function _separation_assertions(pair::CharacteristicPair, f, g,
                                parameter_symbols::Vector{String},
                                separators::Vector{String})
    K = pair.complex
    union_vertices, first_only, second_only = _facet_pair_layout(K, f, g)
    assertions = String[]
    for (q, vertex) in enumerate(union_vertices)
        column = _column_index(K, vertex)
        value = _smt_sum([_smt_product([_smt_polynomial(pair.matrix[row, column],
                                                         parameter_symbols),
                                        separators[row]])
                          for row in 1:fan_dimension(K)])
        relation = q in first_only ? "(>= $value 1)" :
                   q in second_only ? "(<= $value (- 1))" : "(= $value 0)"
        push!(assertions, "(assert $relation)")
    end
    assertions
end

function _uniform_overlap_smt(pair::CharacteristicPair, facet_pairs;
                              timeout_ms::Integer=30_000)
    isempty(facet_pairs) && return String[]
    parameter_symbols = _smt_symbol.(pair.parameters)
    separators = [_smt_symbol("separator_$row") for row in 1:fan_dimension(pair.complex)]
    lines = String["(set-logic QF_NRA)", "(set-option :timeout $(Int(timeout_ms)))"]
    append!(lines, ["(declare-fun $symbol () Real)"
                    for symbol in [parameter_symbols; separators]])
    for (f, g) in facet_pairs
        push!(lines, "(push 1)")
        append!(lines, _separation_assertions(pair, f, g, parameter_symbols, separators))
        push!(lines, "(check-sat)")
        push!(lines, "(pop 1)")
    end
    push!(lines, "(exit)")
    output = _run_z3(join(lines, "\n"))
    results = _smt_results(output)
    (isempty(_smt_errors(output)) && length(results) == length(facet_pairs)) ? results :
        fill("unknown", length(facet_pairs))
end

function _fan_existence_smt(pair::CharacteristicPair; timeout_ms::Integer=30_000)
    parameter_symbols = _smt_symbol.(pair.parameters)
    lines = String["(set-logic ALL)", "(set-option :timeout $(Int(timeout_ms)))"]
    append!(lines, ["(declare-fun $symbol () Int)" for symbol in parameter_symbols])
    # Giving each facet pair its own separating functional turns the existence
    # of a fan specialization into one existential formula.  Pairs across a
    # common ridge are separated by positivity and need no functional.
    for (number, (f, g)) in enumerate(_nonadjacent_facet_pairs(pair.complex))
        separators = [_smt_symbol("separator_$(number)_$row")
                      for row in 1:fan_dimension(pair.complex)]
        append!(lines, ["(declare-fun $symbol () Real)" for symbol in separators])
        append!(lines, _separation_assertions(pair, f, g, parameter_symbols, separators))
    end
    push!(lines, "(check-sat)")
    isempty(parameter_symbols) ||
        push!(lines, "(get-value (" * join(parameter_symbols, " ") * "))")
    push!(lines, "(exit)")
    join(lines, "\n")
end

function _parse_smt_values(output::AbstractString, names::Vector{String})
    values = Dict{String, BigInt}()
    for match in eachmatch(r"\(\|([^|]*)\|\s+(\(\s*-\s*\d+\s*\)|\d+)\)", output)
        digits = replace(match.captures[2], r"[()\s]" => "")
        values[match.captures[1]] = parse(BigInt, digits)
    end
    all(name -> haskey(values, name), names) || return nothing
    [values[name] for name in names]
end

"""
    find_fan_specialization(pair; timeout_ms=30_000)

Decide whether a positive characteristic family contains at least one integral
fan-giving specialization, with one existential SMT formula whose integer
variables are the family parameters and whose real variables are separating
functionals for every pair of maximal cones.  The result status is `:exists`
(with the parameter values of Z3's model), `:none`, `:unknown`, or
`:solver_error`.
"""
function find_fan_specialization(pair::CharacteristicPair; timeout_ms::Integer=30_000)
    isempty(pair.parameters) &&
        return FanExistenceCheck(is_fan_giving(pair) ? :exists : :none, BigInt[])
    is_characteristic(pair) || return FanExistenceCheck(:not_characteristic)
    is_positive(pair) || return FanExistenceCheck(:not_positive)
    output = _run_z3(_fan_existence_smt(pair; timeout_ms=timeout_ms))
    results = _smt_results(output)
    (isempty(_smt_errors(output)) && length(results) == 1) ||
        return FanExistenceCheck(:solver_error)
    results[1] == "unsat" && return FanExistenceCheck(:none)
    results[1] == "unknown" && return FanExistenceCheck(:unknown)
    FanExistenceCheck(:exists, _parse_smt_values(output, pair.parameters))
end

_constant_entry(entry::Integer) = BigInt(entry)
_constant_entry(entry::ZZRingElem) = BigInt(entry)
_constant_entry(entry) = is_constant(entry) ? BigInt(constant_coefficient(entry)) : nothing

function _constant_columns(pair::CharacteristicPair, vertex_list::Vector{Int})
    K = pair.complex
    M = Matrix{BigInt}(undef, fan_dimension(K), length(vertex_list))
    for (q, vertex) in enumerate(vertex_list), row in 1:fan_dimension(K)
        value = _constant_entry(pair.matrix[row, _column_index(K, vertex)])
        isnothing(value) && return nothing
        M[row, q] = value
    end
    M
end

function _constant_overlap(pair::CharacteristicPair, facet_pairs)
    for (f, g) in facet_pairs
        union_vertices, first_only, second_only = _facet_pair_layout(pair.complex, f, g)
        M = _constant_columns(pair, union_vertices)
        isnothing(M) && continue
        kernel = _bad_kernel_vector(M, first_only, second_only)
        isnothing(kernel) && continue
        return ConeOverlap(:kernel_vector, f, g, union_vertices, kernel)
    end
    nothing
end

function _nearby_fan_specialization(pair::CharacteristicPair;
                                    radius::Integer=1, max_points::Integer=243)
    dimension = length(pair.parameters)
    width = 2radius + 1
    if big(width)^dimension <= max_points
        points = (collect(point) for point in
                  Iterators.product(ntuple(_ -> -radius:radius, dimension)...))
    else
        # A deterministic spread of sample points in the same box.
        points = ([mod(hash((sample, k)), width) - radius for k in 1:dimension]
                  for sample in 1:max_points)
    end
    for point in points
        is_fan_giving(specialize(pair, point)) && return BigInt.(point)
    end
    nothing
end

"""
    classify_fan_family(pair; timeout_ms=30_000, search_radius=1, search_points=243)

Classify an identically positive characteristic family by which of its
integral specializations give complete non-singular fans; see
[`FamilyFanStatus`](@ref).  The methods are tried from cheapest and most
explicit to most general:

1. a concrete pair is decided exactly, with an explicit overlapping-cone
   kernel vector when it is not fan-giving;
2. Z3 proves uniform fan-givingness over `ℤ` (`check_fan_family`);
3. a pair of maximal cones whose rays do not involve the parameters and
   overlap gives an explicit uniform `:kernel_vector` obstruction;
4. small parameter values are tried exactly to find a fan specialization;
5. Z3 looks for one pair of cones that overlaps for all real parameters;
6. Z3 decides the existence of a fan specialization globally.

`:never` therefore always carries a certificate, and `:partial` and
`:fan_exists` always carry an exactly verified witness.
"""
function classify_fan_family(pair::CharacteristicPair;
                             timeout_ms::Integer=30_000,
                             search_radius::Integer=1,
                             search_points::Integer=243)
    if isempty(pair.parameters)
        obstruction = fan_obstruction(pair)
        isnothing(obstruction) && return FamilyFanStatus(:uniform, nothing, nothing)
        obstruction.kind == :cone_intersection ||
            throw(ArgumentError("expected a positive characteristic pair, found $(obstruction.kind)"))
        return FamilyFanStatus(:never, nothing,
                               ConeOverlap(:kernel_vector, obstruction.first_facet,
                                           obstruction.second_facet,
                                           obstruction.kernel_vertices, obstruction.kernel))
    end
    (is_characteristic(pair) && is_positive(pair)) ||
        throw(ArgumentError("expected an identically positive characteristic family"))
    check = check_fan_family(pair; timeout_ms=timeout_ms, integer_parameters=true)
    check.status == :proved && return FamilyFanStatus(:uniform, nothing, nothing)

    facet_pairs = _nonadjacent_facet_pairs(pair.complex)
    if !isnothing(check.first_facet)
        failing = (check.first_facet, check.second_facet)
        facet_pairs = [[failing]; filter(!=(failing), facet_pairs)]
    end
    overlap = _constant_overlap(pair, facet_pairs)
    isnothing(overlap) || return FamilyFanStatus(:never, nothing, overlap)

    witness = _nearby_fan_specialization(pair; radius=search_radius,
                                         max_points=search_points)
    with_fan = check.status == :counterexample ? :partial : :fan_exists
    isnothing(witness) || return FamilyFanStatus(with_fan, witness, nothing)

    results = _uniform_overlap_smt(pair, facet_pairs; timeout_ms=timeout_ms)
    uniform = findfirst(==("unsat"), results)
    if !isnothing(uniform)
        f, g = facet_pairs[uniform]
        return FamilyFanStatus(:never, nothing,
                               ConeOverlap(:separation_smt, f, g, Int[], BigInt[]))
    end

    existence = find_fan_specialization(pair; timeout_ms=timeout_ms)
    existence.status == :none &&
        return FamilyFanStatus(:never, nothing,
                               ConeOverlap(:existence_smt, Int[], Int[], Int[], BigInt[]))
    if existence.status == :exists && !isnothing(existence.values) &&
       is_fan_giving(specialize(pair, existence.values))
        return FamilyFanStatus(with_fan, existence.values, nothing)
    end
    FamilyFanStatus(:undecided, nothing, nothing)
end

"""
    verify_cone_overlap(pair, overlap; timeout_ms=30_000)

Independently recheck a [`ConeOverlap`](@ref) certificate for a family.  The
named facets must be facets of `pair.complex`.  A kernel-vector certificate is
checked by exact polynomial arithmetic; the SMT certificates are re-derived
with a fresh solver call.
"""
function verify_cone_overlap(pair::CharacteristicPair, overlap::ConeOverlap;
                             timeout_ms::Integer=30_000)
    K = pair.complex
    if overlap.method == :kernel_vector
        (overlap.first_facet in K.facets && overlap.second_facet in K.facets) || return false
        union_vertices, first_only, second_only =
            _facet_pair_layout(K, overlap.first_facet, overlap.second_facet)
        union_vertices == overlap.kernel_vertices || return false
        x = overlap.kernel
        all(q -> x[q] >= 0, first_only) || return false
        all(q -> x[q] <= 0, second_only) || return false
        any(q -> !iszero(x[q]), [first_only; second_only]) || return false
        for row in 1:fan_dimension(K)
            total = sum(pair.matrix[row, _column_index(K, vertex)] * x[q]
                        for (q, vertex) in enumerate(union_vertices))
            iszero(total) || return false
        end
        return true
    elseif overlap.method == :separation_smt
        # Unsatisfiability only means "no fan" for two distinct facets of K:
        # arbitrary vertex sets with positively dependent rays are unsat too.
        f, g = overlap.first_facet, overlap.second_facet
        (f in K.facets && g in K.facets && f != g) || return false
        return _uniform_overlap_smt(pair, [(f, g)]; timeout_ms=timeout_ms) == ["unsat"]
    elseif overlap.method == :existence_smt
        return find_fan_specialization(pair; timeout_ms=timeout_ms).status == :none
    end
    false
end
