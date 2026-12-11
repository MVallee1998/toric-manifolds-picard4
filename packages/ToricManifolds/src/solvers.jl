import Singular

"""One irreducible affine component of an extension's positivity system."""
struct SolutionComponent
    equations::Vector{String}
    pair::Union{Nothing, CharacteristicPair}
    free_parameters::Vector{String}
    integral_affine::Bool
end

function Base.show(io::IO, component::SolutionComponent)
    print(io,
          "SolutionComponent(free=", component.free_parameters,
          ", integral_affine=", component.integral_affine,
          ", parametrized=", !isnothing(component.pair), ")")
end

function _to_singular_polynomial(polynomial, target_ring)
    result = zero(target_ring)
    target_generators = gens(target_ring)
    for (coefficient, exponents) in zip(coefficients(polynomial),
                                        exponent_vectors(polynomial))
        term = target_ring(BigInt(coefficient))
        for i in eachindex(target_generators)
            term *= target_generators[i]^exponents[i]
        end
        result += term
    end
    result
end

function _ideal_subset(first, second)
    basis = Singular.std(second)
    all(g -> iszero(Singular.reduce(g, basis)), gens(first))
end

function _minimal_prime_components(components)
    primes = [Singular.std(component[2]) for component in components]
    keep = trues(length(primes))
    for i in eachindex(primes), j in eachindex(primes)
        i == j && continue
        # I_j ⊂ I_i implies V(I_i) is contained in another component.
        if _ideal_subset(primes[j], primes[i]) && !_ideal_subset(primes[i], primes[j])
            keep[i] = false
            break
        elseif i > j && _ideal_subset(primes[j], primes[i]) && _ideal_subset(primes[i], primes[j])
            keep[i] = false
            break
        end
    end
    primes[keep]
end

function _unit_monomial_branch(ideal)
    for polynomial in gens(Singular.std(ideal))
        terms = collect(zip(coefficients(polynomial), exponent_vectors(polynomial)))
        length(terms) == 2 || continue
        constant_index = findfirst(term -> sum(term[2]) == 0, terms)
        isnothing(constant_index) && continue
        monomial_index = 3 - constant_index
        constant_coefficient = _singular_rational(terms[constant_index][1])
        monomial_coefficient = _singular_rational(terms[monomial_index][1])
        abs(constant_coefficient) == 1 || continue
        abs(monomial_coefficient) == 1 || continue
        exponents = terms[monomial_index][2]
        variables = findall(>(0), exponents)
        isempty(variables) && continue
        sum(exponents[variables]) >= 2 || continue
        target = -constant_coefficient / monomial_coefficient
        return variables, exponents[variables], Int(target)
    end
    nothing
end

function _integer_constant(polynomial)
    result = 0//1
    for (coefficient, exponents) in zip(coefficients(polynomial),
                                        exponent_vectors(polynomial))
        sum(exponents) == 0 || continue
        result += _singular_rational(coefficient)
    end
    denominator(result) == 1 ? numerator(result) : nothing
end

function _has_integral_coefficients(polynomial)
    all(coefficient -> denominator(_singular_rational(coefficient)) == 1,
        coefficients(polynomial))
end

function _signed_divisors(value::Int)
    value == 0 && return Int[]
    positive = [d for d in 1:abs(value) if value % d == 0]
    sort!([positive; -positive])
end

function _factor_value_tuples(target::Int, count::Int)
    count == 1 && return [[target]]
    result = Vector{Vector{Int}}()
    for divisor in _signed_divisors(target)
        target % divisor == 0 || continue
        for tail in _factor_value_tuples(div(target, divisor), count - 1)
            push!(result, [divisor; tail])
        end
    end
    result
end

function _constant_factor_branches(ideal, ring)
    for polynomial in gens(Singular.std(ideal))
        constant = _integer_constant(polynomial)
        isnothing(constant) && continue
        constant == 0 && continue
        nonconstant = polynomial - ring(constant)
        iszero(nonconstant) && continue
        factorization = Singular.factor(nonconstant)
        unit_constant = _integer_constant(factorization.unit)
        isnothing(unit_constant) && continue
        unit = unit_constant // 1
        target = (-constant) // 1 / unit
        denominator(target) == 1 || continue
        factors = typeof(nonconstant)[]
        valid = true
        for (factor, exponent) in factorization
            valid &= _has_integral_coefficients(factor)
            append!(factors, fill(factor, exponent))
        end
        valid || continue
        length(factors) >= 2 || continue
        tuples = _factor_value_tuples(Int(numerator(target)), length(factors))
        return [[factors[i] - values[i] for i in eachindex(factors)]
                for values in tuples]
    end
    nothing
end

function _signed_big_divisors(value::BigInt)
    iszero(value) && return BigInt[]
    absolute = abs(value)
    positive = BigInt[]
    divisor = BigInt(1)
    while divisor * divisor <= absolute
        if mod(absolute, divisor) == 0
            push!(positive, divisor)
            quotient = div(absolute, divisor)
            quotient == divisor || push!(positive, quotient)
        end
        divisor += 1
    end
    sort!([positive; -positive])
end

"""
Recognize an integral bilinear equation

    a*x*y + b*x + c*y + d = 0

and replace it by its complete integer decomposition.  The identity

    (a*x + c)(a*y + b) = b*c - a*d

turns a nonzero right-hand side into finitely many divisor branches.  If the
right-hand side vanishes, the integer locus is the union of the two linear
factors.  This is deliberately an integer refinement: the corresponding
rational hypersurface is usually irreducible and therefore invisible to
minimal-prime decomposition over `QQ`.
"""
function _bilinear_integer_branches(ideal, ring)
    ring_variables = gens(ring)
    for polynomial in gens(Singular.std(ideal))
        terms = collect(zip(coefficients(polynomial), exponent_vectors(polynomial)))
        used = sort!(unique(reduce(vcat,
            (findall(>(0), exponents) for (_, exponents) in terms);
            init=Int[])))
        length(used) == 2 || continue
        x_index, y_index = used
        all(terms) do (_, exponents)
            exponents[x_index] <= 1 && exponents[y_index] <= 1 &&
                all(index -> index == x_index || index == y_index ||
                             iszero(exponents[index]), eachindex(exponents))
        end || continue

        coefficients_by_power = Dict{Tuple{Int, Int}, _Q}()
        for (coefficient, exponents) in terms
            power = (Int(exponents[x_index]), Int(exponents[y_index]))
            coefficients_by_power[power] =
                get(coefficients_by_power, power, 0//1) +
                _singular_rational(coefficient)
        end
        a_q = get(coefficients_by_power, (1, 1), 0//1)
        iszero(a_q) && continue
        b_q = get(coefficients_by_power, (1, 0), 0//1)
        c_q = get(coefficients_by_power, (0, 1), 0//1)
        d_q = get(coefficients_by_power, (0, 0), 0//1)
        denominator_lcm = foldl(lcm,
                                denominator.((a_q, b_q, c_q, d_q)); init=BigInt(1))
        a, b, c, d = (BigInt(numerator(q * denominator_lcm))
                      for q in (a_q, b_q, c_q, d_q))
        common = gcd(gcd(abs(a), abs(b)), gcd(abs(c), abs(d)))
        if common > 1
            a, b, c, d = div.((a, b, c, d), common)
        end

        target = b * c - a * d
        branches = Vector{Vector{eltype(ring_variables)}}()
        if iszero(target)
            mod(-c, a) == 0 &&
                push!(branches, [ring_variables[x_index] - div(-c, a)])
            mod(-b, a) == 0 &&
                push!(branches, [ring_variables[y_index] - div(-b, a)])
        else
            for first_factor in _signed_big_divisors(target)
                second_factor = div(target, first_factor)
                mod(first_factor - c, a) == 0 || continue
                mod(second_factor - b, a) == 0 || continue
                x_value = div(first_factor - c, a)
                y_value = div(second_factor - b, a)
                push!(branches,
                      [ring_variables[x_index] - x_value,
                       ring_variables[y_index] - y_value])
            end
        end
        return branches
    end
    nothing
end

"""
Split the exceptional cubic integer surface

    x*y*z - y + z - 1 = 0

(up to a nonzero rational scalar and a permutation of the variables) into
five affine lines/planes and five isolated points.  This surface occurs in
the polygon-to-threefold extension.  Its rational prime is irreducible, but
its integer points have the finite affine decomposition below.

Completeness follows from `(x*y+1)z=y+1`: the denominator divides both
`y+1` and `x-1`.  Outside `x in {-2,-1,0,1,2}` or `y in {-1,0,1}`, its
absolute value is larger than `abs(x-1)`; checking those exceptional values
gives precisely these branches.
"""
function _exceptional_cubic_integer_branches(ideal, ring)
    ring_variables = gens(ring)
    for polynomial in gens(Singular.std(ideal))
        terms = collect(zip(coefficients(polynomial), exponent_vectors(polynomial)))
        used = sort!(unique(reduce(vcat,
            (findall(>(0), exponents) for (_, exponents) in terms);
            init=Int[])))
        length(used) == 3 || continue
        all(terms) do (_, exponents)
            all(exponent -> exponent <= 1, exponents) &&
                (sum(exponents) in (0, 1, 3))
        end || continue

        coefficient(exponents) = sum(_singular_rational(value)
            for (value, powers) in terms if Tuple(Int.(powers)) == Tuple(exponents);
            init=0//1)
        triple_exponents = zeros(Int, length(ring_variables))
        triple_exponents[used] .= 1
        scale = coefficient(triple_exponents)
        iszero(scale) && continue
        coefficient(zeros(Int, length(ring_variables))) == -scale || continue

        linear = Dict(index => begin
            exponents = zeros(Int, length(ring_variables))
            exponents[index] = 1
            coefficient(exponents)
        end for index in used)
        x_index = findfirst(index -> iszero(linear[index]), used)
        isnothing(x_index) && continue
        x_index = used[x_index]
        y_candidates = [index for index in used if linear[index] == -scale]
        z_candidates = [index for index in used if linear[index] == scale]
        length(y_candidates) == 1 && length(z_candidates) == 1 || continue
        y_index, z_index = only(y_candidates), only(z_candidates)
        length(Set((x_index, y_index, z_index))) == 3 || continue

        x, y, z = ring_variables[x_index], ring_variables[y_index], ring_variables[z_index]
        branches = Vector{Vector{eltype(ring_variables)}}([
            [x - 1, z - 1],
            [x - 1, y + 1],
            [x, z - y - 1],
            [y + 1, z],
            [y, z - 1],
        ])
        for (x_value, y_value, z_value) in
            ((-3, 1, -1), (-2, 1, -2), (-2, 2, -1),
             (-1, 2, -3), (-1, 3, -2))
            push!(branches, [x - x_value, y - y_value, z - z_value])
        end
        return branches
    end
    nothing
end

function _refine_children(basis, ring, branches)
    refined = typeof(basis)[]
    for constraints in branches
        child = Singular.Ideal(ring, [gens(basis); constraints])
        child_basis = Singular.std(child)
        any(isone, gens(child_basis)) && continue
        if _ideal_subset(child_basis, basis) && _ideal_subset(basis, child_basis)
            push!(refined, child_basis)
        else
            child_decomposition = Singular.LibPrimdec.primdecGTZ(ring, child_basis)
            child_primes = _minimal_prime_components(child_decomposition)
            for prime in child_primes
                append!(refined, _refine_integer_units(prime, ring))
            end
        end
    end
    refined
end

function _refine_integer_units(ideal, ring)
    basis = Singular.std(ideal)
    any(isone, gens(basis)) && return typeof(basis)[]
    branch = _unit_monomial_branch(basis)
    if isnothing(branch)
        bilinear_branches = _bilinear_integer_branches(basis, ring)
        !isnothing(bilinear_branches) &&
            return _refine_children(basis, ring, bilinear_branches)
        cubic_branches = _exceptional_cubic_integer_branches(basis, ring)
        !isnothing(cubic_branches) &&
            return _refine_children(basis, ring, cubic_branches)
        factor_branches = _constant_factor_branches(basis, ring)
        isnothing(factor_branches) && return [basis]
        return _refine_children(basis, ring, factor_branches)
    end
    variable_indices, exponents, target = branch
    ring_variables = gens(ring)
    sign_choices = Iterators.product(fill((-1, 1), length(variable_indices))...)
    branches = Vector{Vector{eltype(ring_variables)}}()
    for signs in sign_choices
        product_sign = prod(signs[i]^exponents[i] for i in eachindex(exponents))
        product_sign == target || continue
        constraints = [ring_variables[variable_indices[i]] - signs[i]
                       for i in eachindex(variable_indices)]
        push!(branches, constraints)
    end
    _refine_children(basis, ring, branches)
end

function _unique_ideals(ideals)
    result = eltype(ideals)[]
    for ideal in ideals
        any(other -> _ideal_subset(ideal, other) && _ideal_subset(other, ideal), result) ||
            push!(result, ideal)
    end
    result
end

_singular_rational(value) =
    BigInt(numerator(value)) // BigInt(denominator(value))

function _linear_system(ideal, variable_count::Int)
    equations = gens(Singular.std(ideal))
    linear_equations = [polynomial for polynomial in equations
                        if total_degree(polynomial) <= 1]
    isempty(linear_equations) && !all(iszero, equations) && return nothing
    ring = parent(first(equations))
    while true
        linear_basis = Singular.std(Singular.Ideal(ring, linear_equations))
        residuals = [Singular.reduce(polynomial, linear_basis)
                     for polynomial in equations]
        any(polynomial -> !iszero(polynomial) && total_degree(polynomial) > 1,
            residuals) && return nothing
        new_linear = [polynomial for polynomial in residuals if !iszero(polynomial)]
        isempty(new_linear) && begin
            linear_equations = collect(gens(linear_basis))
            break
        end
        append!(linear_equations, new_linear)
    end
    C = zeros(_Q, length(linear_equations), variable_count)
    rhs = zeros(_Q, length(linear_equations))
    for (row, polynomial) in enumerate(linear_equations)
        for (coefficient, exponents) in zip(coefficients(polynomial),
                                            exponent_vectors(polynomial))
            c = _singular_rational(coefficient)
            degree = sum(exponents)
            if degree == 0
                rhs[row] -= c
            elseif degree == 1
                column = findfirst(==(1), exponents)
                C[row, column] += c
            else
                return nothing
            end
        end
    end
    # `std` is a Gröbner basis, but not necessarily a reduced one.  It can
    # retain expressions such as `u + x*y` alongside `x-2` and `y+1` even
    # though the component is affine.  Solve its linear part and verify that
    # every remaining polynomial vanishes after that substitution.
    C, rhs
end

function _rref_affine(C::Matrix{_Q}, rhs::Vector{_Q})
    A = hcat(copy(C), copy(rhs))
    rows, variables = size(C)
    pivots = Int[]
    pivot_row = 1
    for column in 1:variables
        pivot_row > rows && break
        selected = findfirst(r -> !iszero(A[r, column]), pivot_row:rows)
        isnothing(selected) && continue
        selected = pivot_row - 1 + selected
        if selected != pivot_row
            A[pivot_row, :], A[selected, :] = copy(A[selected, :]), copy(A[pivot_row, :])
        end
        A[pivot_row, :] ./= A[pivot_row, column]
        for row in 1:rows
            row == pivot_row && continue
            coefficient = A[row, column]
            iszero(coefficient) && continue
            A[row, :] .-= coefficient .* A[pivot_row, :]
        end
        push!(pivots, column)
        pivot_row += 1
    end
    for row in 1:rows
        all(iszero, A[row, 1:variables]) && !iszero(A[row, end]) && return nothing
    end
    free = [i for i in 1:variables if i ∉ Set(pivots)]
    A, pivots, free
end

function _integer_affine_lattice(C::Matrix{_Q}, rhs::Vector{_Q})
    equation_count, variable_count = size(C)
    if equation_count == 0
        return zeros(BigInt, variable_count), Matrix{BigInt}(I, variable_count, variable_count)
    end
    integer_coefficients = zeros(BigInt, equation_count, variable_count)
    integer_rhs = zeros(BigInt, equation_count)
    for row in 1:equation_count
        denominators = [denominator(value) for value in C[row, :]]
        push!(denominators, denominator(rhs[row]))
        scale = foldl(lcm, denominators; init=BigInt(1))
        for column in 1:variable_count
            integer_coefficients[row, column] = numerator(C[row, column] * scale)
        end
        integer_rhs[row] = numerator(rhs[row] * scale)
        values = collect(abs.(integer_coefficients[row, :]))
        push!(values, abs(integer_rhs[row]))
        common = foldl(gcd, values; init=BigInt(0))
        if common > 1
            integer_coefficients[row, :] .= div.(integer_coefficients[row, :], common)
            integer_rhs[row] = div(integer_rhs[row], common)
        end
    end

    coefficient_matrix = matrix(ZZ, integer_coefficients)
    rhs_matrix = matrix(ZZ, reshape(integer_rhs, equation_count, 1))
    diagonal, left_transform, right_transform = snf_with_transform(coefficient_matrix)
    transformed_rhs = left_transform * rhs_matrix
    diagonal_count = min(equation_count, variable_count)
    rank = count(index -> !iszero(diagonal[index, index]), 1:diagonal_count)
    for index in 1:rank
        mod(transformed_rhs[index, 1], diagonal[index, index]) == 0 || return nothing
    end
    for row in rank+1:equation_count
        iszero(transformed_rhs[row, 1]) || return nothing
    end

    transformed_particular = zero_matrix(ZZ, variable_count, 1)
    for index in 1:rank
        transformed_particular[index, 1] =
            div(transformed_rhs[index, 1], diagonal[index, index])
    end
    particular_matrix = right_transform * transformed_particular
    particular = [BigInt(particular_matrix[row, 1]) for row in 1:variable_count]
    direction_count = variable_count - rank
    directions = zeros(BigInt, variable_count, direction_count)
    for column in 1:direction_count, row in 1:variable_count
        directions[row, column] = BigInt(right_transform[row, rank + column])
    end
    particular, directions
end

function _parametrize_component(system_pair::CharacteristicPair, component)
    variable_count = length(system_pair.parameters)
    system = _linear_system(component, variable_count)
    equations = string.(gens(Singular.std(component)))
    isnothing(system) && return SolutionComponent(equations, nothing, String[], false)
    C, rhs = system
    lattice = _integer_affine_lattice(C, rhs)
    isnothing(lattice) && return nothing
    particular, directions = lattice
    direction_count = size(directions, 2)
    free_names = ["integer_$index" for index in 1:direction_count]

    if direction_count == 0
        pair = specialize(system_pair, particular)
        return SolutionComponent(equations, pair, String[], true)
    end

    R, free_variables = polynomial_ring(ZZ, free_names)
    substitutions = [R(particular[row]) for row in 1:variable_count]
    for row in 1:variable_count
        for column in 1:direction_count
            substitutions[row] += directions[row, column] * free_variables[column]
        end
    end
    T = elem_type(R)
    M = Matrix{T}(undef, size(system_pair.matrix)...)
    for i in axes(M, 1), j in axes(M, 2)
        M[i, j] = evaluate(system_pair.matrix[i, j], substitutions)
    end
    pair = CharacteristicPair(system_pair.complex, M;
                              base_facet=system_pair.base_facet,
                              parameters=free_names)
    SolutionComponent(equations, pair, free_names, true)
end

"""
    solve_extension(problem)

Compute the minimal prime decomposition over `QQ` of the positivity ideal.  A
linear component with integral affine coordinates is converted back into a
parameterized characteristic pair over `ZZ`.  Nonlinear or non-integral
components are retained explicitly, with `pair === nothing`, so they cannot be
silently mistaken for a completed integer classification.
"""
solve_extension(problem::ExtensionProblem) =
    _solve_positivity_system(problem.pair, problem.equations)

"""
Integral solutions of `equations` (polynomials in `pair.parameters`) as
characteristic pairs obtained by substituting them into `pair`; see
[`solve_extension`](@ref).
"""
function _solve_positivity_system(system_pair::CharacteristicPair, system_equations)
    isempty(system_equations) &&
        return [SolutionComponent(String[], system_pair, system_pair.parameters, true)]
    names = system_pair.parameters
    ring, _ = Singular.polynomial_ring(Singular.QQ, names; ordering=:lex)
    equations = [_to_singular_polynomial(equation, ring) for equation in system_equations]
    ideal = Singular.Ideal(ring, equations)
    decomposition = Singular.LibPrimdec.primdecGTZ(ring, ideal)
    components = _minimal_prime_components(decomposition)
    integer_components = _unique_ideals(reduce(vcat,
        (_refine_integer_units(component, ring) for component in components);
        init=typeof(first(components))[]))
    result = SolutionComponent[]
    for component in integer_components
        parametrized = _parametrize_component(system_pair, component)
        isnothing(parametrized) || push!(result, parametrized)
    end
    result
end
