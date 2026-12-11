#!/usr/bin/env julia

# Inductive census of all toric-colorable seeds of Picard number at most four.
# The fanlike seeds 𝔎, their fans, the minimally non-fanlike seeds 𝔏 and their
# certificates all start empty and are produced by the run; the only input is
# the list of toric-colorable seeds.  Each member of 𝔏 is also checked against
# its whole positivity system, and every certificate is re-verified from
# scratch before the report is written.

using ToricManifolds

const ROOT = normpath(joinpath(@__DIR__, ".."))
const CSPLS = joinpath(ROOT, "data", "cspls")

output = isempty(ARGS) ? joinpath(ROOT, "CENSUS.md") : abspath(first(ARGS))
config = CensusConfig(
    cache_directory=get(ENV, "TORIC_CENSUS_CACHE", joinpath(ROOT, "build", "census-cache")),
    resume=get(ENV, "TORIC_RESUME", "true") == "true",
    write_cache=true,
    fan_timeout_ms=parse(Int, get(ENV, "TORIC_FAN_TIMEOUT_MS", "30000")),
    max_problems_per_seed=parse(Int, get(ENV, "TORIC_MAX_PROBLEMS", "250000")),
    max_components_per_seed=parse(Int, get(ENV, "TORIC_MAX_COMPONENTS", "1000000")),
    progress=true,
)

println("Running the inductive census on all toric-colorable seeds of Picard number ≤ 4…")
census = run_picard4_inductive_census(CSPLS; config=config)
label(index) = haskey(census.labels, index) ?
               "$(census.labels[index]) ($(census.names[index]))" : census.names[index]

for index in census.minimally_nonfanlike
    certificate = census.certificates[index]
    verify_nonfanlike_certificate(certificate; timeout_ms=config.fan_timeout_ms) ||
        error("the certificate of $(label(index)) does not verify")
end
println("All $(length(census.minimally_nonfanlike)) non-fanlikeness certificates re-verified ",
        "(lifted systems rebuilt and re-solved without the cache, obstructions rechecked).")
for index in census.minimally_nonfanlike
    positive = census.positivity[index]
    verify_positivity_certificate(positive; timeout_ms=config.fan_timeout_ms) ||
        error("the whole positivity system of $(label(index)) does not verify")
    is_complete(positive) ||
        error("the whole positivity system of $(label(index)) has unresolved components")
end
println("All $(length(census.minimally_nonfanlike)) whole positivity systems re-solved and ",
        "complete, every fan obstruction rechecked.")

write_inductive_census_report(output, census; generator="scripts/run_census.jl",
                              input_names="`C<i>` is the `i`-th Picard-four candidate of " *
                                          "`load_picard4_candidates`")

println("Fanlike seeds (𝔎): $(length(census.fanlike)), of which ",
        count(index -> haskey(census.labels, index), census.fanlike),
        " of Picard number 4; minimally non-fanlike seeds (𝔏): ",
        "$(length(census.minimally_nonfanlike)); rejected by a link in 𝔏: ",
        "$(length(census.obstructions)).")
families = sum(index -> length(census.fans[index].families), census.fanlike; init=0)
not_uniform = [index for index in census.fanlike
               if any(status -> status.status != :uniform, census.fans[index].statuses)]
println("Fan families of 𝔎: $families, ",
        isempty(not_uniform) ? "all fan-giving for every integer value of their parameters." :
        "WARNING: not proved fan-giving for every parameter on " *
        join((label(index) for index in not_uniform), ", ") *
        " (e.g. a Z3 timeout; see the report).")
positive = [index for index in census.minimally_nonfanlike
            if !isempty(census.positivity[index].families)]
println("Positive characteristic maps of 𝔏 (whole system): none for ",
        "$(length(census.minimally_nonfanlike) - length(positive)) seeds",
        isempty(positive) ? "." :
        "; " * join(("$(length(census.positivity[index].families)) for $(label(index))"
                     for index in positive), ", ") *
        (all(status -> status.status == :never,
             (status for index in positive for status in census.positivity[index].statuses)) ?
         ", none fan-giving." : " (fan-givingness of some undecided)."))
println("Wrote $output")
