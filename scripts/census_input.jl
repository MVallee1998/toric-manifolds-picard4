#!/usr/bin/env julia

# Inductive census of an arbitrary list of toric-colorable seeds, for example of
# Picard number five or six.  The census needs, for every seed, all
# toric-colorable seeds of lower dimension and at most the same Picard number,
# and stops with an error if one is missing.  With --with-picard4, the seeds of
# Picard number at most four (the input of scripts/run_census.jl) are added
# before those of the file, so the file only needs the seeds of higher Picard
# number.
#
#     julia --project=. scripts/census_input.jl [--with-picard4] FACET_LIST [REPORT.md]

using ToricManifolds

with_picard4 = "--with-picard4" in ARGS
arguments = filter(!=("--with-picard4"), ARGS)
1 <= length(arguments) <= 2 ||
    error("usage: julia --project=. scripts/census_input.jl [--with-picard4] " *
          "FACET_LIST [REPORT.md]")

input = abspath(arguments[1])
report = length(arguments) == 2 ? abspath(arguments[2]) :
         joinpath(dirname(input), "$(splitext(basename(input))[1])-census.md")
root = normpath(joinpath(@__DIR__, ".."))
seeds = load_facet_lists(input)
complexes = SimplicialSphere[]
names = String[]
if with_picard4
    low = low_picard_seeds()
    picard4 = load_picard4_candidates(joinpath(root, "data", "cspls"))
    append!(complexes, last.(low), picard4)
    append!(names, first.(low), ["C$index" for index in eachindex(picard4)])
end
append!(complexes, seeds)
append!(names, ["S$index" for index in eachindex(seeds)])

config = CensusConfig(
    cache_directory=get(ENV, "TORIC_CENSUS_CACHE",
                        joinpath(root, "build", "input-census-cache")),
    resume=get(ENV, "TORIC_RESUME", "true") == "true",
    write_cache=true,
    fan_timeout_ms=parse(Int, get(ENV, "TORIC_FAN_TIMEOUT_MS", "30000")),
    max_problems_per_seed=parse(Int, get(ENV, "TORIC_MAX_PROBLEMS", "250000")),
    max_components_per_seed=parse(Int, get(ENV, "TORIC_MAX_COMPONENTS", "1000000")),
    progress=true,
)

census = run_inductive_census(complexes; names=names, config=config)
for index in census.minimally_nonfanlike
    verify_nonfanlike_certificate(census.certificates[index];
                                  timeout_ms=config.fan_timeout_ms) ||
        error("the certificate of $(census.labels[index]) does not verify")
    verify_positivity_certificate(census.positivity[index];
                                  timeout_ms=config.fan_timeout_ms) ||
        error("the whole positivity system of $(census.labels[index]) does not verify")
end
input_names = (with_picard4 ? "`C<i>` is the `i`-th Picard-four candidate of " *
                              "`load_picard4_candidates`, " : "") *
              "`S<i>` is the `i`-th seed of the input file"
write_inductive_census_report(report, census; generator="scripts/census_input.jl",
                              input_names=input_names)
incomplete = count(index -> !is_complete(census.positivity[index]),
                   census.minimally_nonfanlike)
println("Fanlike seeds (𝔎): $(length(census.fanlike)); minimally non-fanlike seeds (𝔏): ",
        "$(length(census.minimally_nonfanlike)); rejected by a link in 𝔏: ",
        "$(length(census.obstructions)).")
families = sum(index -> length(census.fans[index].families), census.fanlike; init=0)
not_uniform = [census.names[index] for index in census.fanlike
               if any(status -> status.status != :uniform, census.fans[index].statuses)]
println("Fan families of 𝔎: $families", isempty(not_uniform) ?
        ", all fan-giving for every integer value of their parameters." :
        "; not proved fan-giving for every parameter on " * join(not_uniform, ", ") * ".")
incomplete == 0 ||
    println("Whole positivity systems with unresolved nonlinear components: $incomplete ",
            "(the classification by vertex links does not depend on them).")
println("Report: $report")
