# Run configuration and safe textual checkpoints of individual lifted
# positivity systems.  A checkpoint stores the solved components of one lifted
# system and is keyed by fingerprints of the sphere, the link identification
# and the lifted matrix, so a resumed run reuses exactly the systems it would
# solve.

const _CACHE_VERSION = 1

"""
Resource and checkpoint controls for [`run_inductive_census`](@ref).

- `cache_directory`: where the solved lifted systems (extension problems) are
  checkpointed; `nothing`, the default, disables checkpoints.  Whole positivity
  systems and fan classifications are always recomputed;
- `resume`, `write_cache`: read and write checkpoints;
- `fan_timeout_ms`: Z3 time limit for each fan question;
- `max_problems_per_seed`, `max_components_per_seed`: give up a vertex beyond
  these sizes and try the next one;
- `progress`: print progress to `stderr`.
"""
Base.@kwdef struct CensusConfig
    cache_directory::Union{Nothing, String} = nothing
    resume::Bool = true
    write_cache::Bool = true
    fan_timeout_ms::Int = 30_000
    max_problems_per_seed::Int = 250_000
    max_components_per_seed::Int = 1_000_000
    progress::Bool = false
end

function _complex_fingerprint(K::SimplicialSphere)
    payload = join((join(facet, ",") for facet in K.facets), ";")
    bytes2hex(sha1(payload))[1:20]
end

function _pair_fingerprint(pair::CharacteristicPair)
    entries = join((string(entry) for entry in pair.matrix), ";")
    payload = join(pair.parameters, ",") * "|" * entries
    bytes2hex(sha1(payload))[1:20]
end

function _problem_fingerprint(problem::ExtensionProblem)
    mapping = join(("$source:$target" for (source, target) in
                    sort!(collect(problem.link_isomorphism))), ",")
    payload = _complex_fingerprint(problem.complex) * "|$(problem.vertex)|" *
              problem.link_family * "|" * mapping * "|" *
              _pair_fingerprint(problem.pair)
    bytes2hex(sha1(payload))[1:24]
end

function _pair_record(pair::CharacteristicPair)
    Dict{String, Any}(
        "parameters" => copy(pair.parameters),
        "base_facet" => copy(pair.base_facet),
        "matrix" => [[string(pair.matrix[row, column])
                      for column in axes(pair.matrix, 2)]
                     for row in axes(pair.matrix, 1)],
    )
end

function _pair_from_record(K::SimplicialSphere, record::AbstractDict)
    parameters = String.(record["parameters"])
    rows = record["matrix"]
    row_count = length(rows)
    column_count = length(first(rows))
    row_count == fan_dimension(K) || throw(DimensionMismatch("cached fan rank mismatch"))
    column_count == length(vertices(K)) ||
        throw(DimensionMismatch("cached ray count mismatch"))
    if isempty(parameters)
        matrix_entries = Matrix{BigInt}(undef, row_count, column_count)
        variables = Dict{Symbol, BigInt}()
        for row in 1:row_count, column in 1:column_count
            matrix_entries[row, column] = _evaluate_expression(
                Meta.parse(String(rows[row][column])), variables, BigInt)
        end
    else
        ring, generators = polynomial_ring(ZZ, parameters)
        variables = Dict(Symbol(name) => generator
                         for (name, generator) in zip(parameters, generators))
        T = elem_type(ring)
        matrix_entries = Matrix{T}(undef, row_count, column_count)
        for row in 1:row_count, column in 1:column_count
            matrix_entries[row, column] = _evaluate_expression(
                Meta.parse(String(rows[row][column])), variables, ring)
        end
    end
    CharacteristicPair(K, matrix_entries;
                       base_facet=Int.(record["base_facet"]),
                       parameters=parameters)
end

function _write_toml_atomic(path::AbstractString, record::AbstractDict)
    mkpath(dirname(path))
    temporary, io = mktemp(dirname(path))
    try
        TOML.print(io, record; sorted=true)
        close(io)
        mv(temporary, path; force=true)
    catch
        isopen(io) && close(io)
        isfile(temporary) && rm(temporary)
        rethrow()
    end
end

function _problem_cache_path(config::CensusConfig, problem::ExtensionProblem)
    isnothing(config.cache_directory) && return nothing
    joinpath(config.cache_directory, "problems", _complex_fingerprint(problem.complex),
             "$(_problem_fingerprint(problem)).toml")
end

function _write_problem_cache(path::AbstractString, components::Vector{SolutionComponent})
    records = Dict{String, Any}[]
    for component in components
        record = Dict{String, Any}(
            "equations" => component.equations,
            "free_parameters" => component.free_parameters,
            "integral_affine" => component.integral_affine,
        )
        isnothing(component.pair) || (record["pair"] = _pair_record(component.pair))
        push!(records, record)
    end
    _write_toml_atomic(path, Dict{String, Any}(
        "cache_version" => _CACHE_VERSION,
        "components" => records,
    ))
end

function _read_problem_cache(path::AbstractString, K::SimplicialSphere)
    isfile(path) || return nothing
    record = TOML.parsefile(path)
    get(record, "cache_version", 0) == _CACHE_VERSION || return nothing
    components = SolutionComponent[]
    for item in get(record, "components", Any[])
        pair = haskey(item, "pair") ? _pair_from_record(K, item["pair"]) : nothing
        push!(components,
              SolutionComponent(String.(item["equations"]), pair,
                                String.(item["free_parameters"]),
                                Bool(item["integral_affine"])))
    end
    components
end

function _solve_problem_cached(problem::ExtensionProblem, config::CensusConfig)
    path = _problem_cache_path(config, problem)
    if config.resume && !isnothing(path)
        cached = _read_problem_cache(path, problem.complex)
        isnothing(cached) || return cached
    end
    components = solve_extension(problem)
    config.write_cache && !isnothing(path) && _write_problem_cache(path, components)
    components
end

"""Evaluate an integer polynomial expression read back from a checkpoint."""
function _evaluate_expression(expression, variables, coerce)
    expression isa Integer && return coerce(expression)
    expression isa Symbol &&
        return get(variables, expression) do
            throw(ArgumentError("unknown variable $expression"))
        end
    expression isa Expr && expression.head == :call ||
        throw(ArgumentError("unsupported expression $expression"))
    operation = first(expression.args)
    arguments = [_evaluate_expression(argument, variables, coerce)
                 for argument in expression.args[2:end]]
    if operation == :+
        return reduce(+, arguments)
    elseif operation == :-
        return length(arguments) == 1 ? -first(arguments) : reduce(-, arguments)
    elseif operation == :*
        return reduce(*, arguments)
    end
    throw(ArgumentError("unsupported operation $operation"))
end
