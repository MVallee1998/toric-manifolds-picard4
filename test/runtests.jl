# The tests on the census input, data/cspls.  Run them from the root of the
# project with
#
#     julia --project=. test/runtests.jl
#
# The tests of the package ToricManifolds itself need no data:
#
#     julia --project=. -e 'using Pkg; Pkg.test("ToricManifolds")'
using Test
using ToricManifolds

const CSPLS = joinpath(@__DIR__, "..", "data", "cspls")

@testset "the CSPLS input" begin
    candidates = load_picard4_candidates(CSPLS)
    @test length(candidates) == 3153
    @test count(K -> fan_dimension(K) == 4, candidates) == 21
end

@testset "whole positivity systems of the minimally non-fanlike seeds" begin
    # The 15 minimally non-fanlike seeds L^3_0, …, L^4_14 in census order: only
    # L^3_1 (C10) and L^3_6 (C21) admit positive characteristic maps (two each
    # up to D-J equivalence, none fan-giving); the others admit none.
    candidates = load_picard4_candidates(CSPLS)
    minimal = [cyclic_polytope_boundary(4, 7);
               candidates[[10, 11, 14, 17, 20, 21, 22, 23, 24, 25, 26, 81, 110, 156]]]
    results = [positive_characteristic_maps(K; timeout_ms=10_000) for K in minimal]
    @test all(is_complete, results)
    @test [length(result.families) for result in results] ==
          [0, 2, 0, 0, 0, 0, 2, 0, 0, 0, 0, 0, 0, 0, 0]
    @test all(status -> status.status == :never,
              (status for result in results for status in result.statuses))
    @test all(pair -> isempty(pair.parameters),
              (pair for result in results for pair in result.families))
    @test all(verify_positivity_certificate, results[[1, 2, 7]])
    # The package tests use L^3_1 in this vertex labelling.
    relabelled = SimplicialSphere([
        [1,2,3,4], [1,2,3,8], [1,2,4,8], [1,3,4,5], [1,3,5,6],
        [1,3,6,7], [1,3,7,8], [1,4,5,6], [1,4,6,7], [1,4,7,8],
        [2,3,4,6], [2,3,6,8], [2,4,6,7], [2,4,7,8], [2,6,7,8],
        [3,4,5,6], [3,6,7,8],
    ])
    @test !isnothing(find_isomorphism(relabelled, minimal[2]))
end
