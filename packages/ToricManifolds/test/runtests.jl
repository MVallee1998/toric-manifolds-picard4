# The tests of the package.  They read no data file; the tests on the census
# input of the Picard-4 project are in that project's test/runtests.jl.
using Test
using ToricManifolds

@testset "simplicial complexes and the facet-list input" begin
    K = polygon(6)
    @test sphere_dimension(K) == 1
    @test picard_number(K) == 4
    @test length(find_isomorphisms(K, K)) == 12
    @test is_seed(K)
    @test is_seed(crosspolytope_boundary(4))

    wedged_square = SimplicialSphere([
        [1, 2, 3], [1, 2, 5], [1, 3, 4], [1, 4, 5],
        [2, 3, 4], [2, 4, 5],
    ])
    @test !is_seed(wedged_square)

    # The facet-list input format of scripts/census_input.jl.
    mktempdir() do directory
        path = joinpath(directory, "seeds.txt")
        write(path, "[[1, 2], [2, 3], [3, 1]]\n\n[[1,2],[2,3],[3,4],[4,1]]\n" *
                    "[[1, 2, 3], [1, 2, 4], [1, 3, 4], [2, 3, 4]]\n")
        loaded = load_facet_lists(path)
        @test length(loaded) == 3
        @test !isnothing(find_isomorphism(loaded[1], polygon(3)))
        @test !isnothing(find_isomorphism(loaded[2], polygon(4)))
        @test sphere_dimension(loaded[3]) == 2 && length(facets(loaded[3])) == 4
        write(path, "no facets here\n")
        @test_throws ArgumentError load_facet_lists(path)
    end
end

@testset "surface starting pairs" begin
    for m in 3:6, family in surface_families(m)
        @test is_characteristic(family.pair)
        @test is_positive(family.pair)
        for value in (-2, 0, 3)
            concrete = specialize(family.pair,
                                  fill(value, length(family.pair.parameters)))
            @test is_fan_giving(concrete)
        end
    end
end

@testset "starting families, lattices and checkpoints" begin
    heptagon_families = surface_families(7)
    @test length(heptagon_families) == 5
    @test all(family -> is_characteristic(family.pair) && is_positive(family.pair),
              heptagon_families)

    @test check_fan_family(bott_family(crosspolytope_boundary(4)).pair;
                           timeout_ms=10_000).status == :proved
    rank_five_bott = bott_family(crosspolytope_boundary(5))
    @test length(rank_five_bott.pair.parameters) == 10
    @test is_characteristic(rank_five_bott.pair)
    @test is_positive(rank_five_bott.pair)

    rationals = Rational{BigInt}
    empty_lattice = ToricManifolds._integer_affine_lattice(
        reshape(rationals[3], 1, 1), rationals[-1])
    @test isnothing(empty_lattice)
    particular, directions = ToricManifolds._integer_affine_lattice(
        reshape(rationals[2, -1], 1, 2), rationals[0])
    @test reshape(BigInt[2, -1], 1, 2) * particular == BigInt[0]
    @test reshape(BigInt[2, -1], 1, 2) * directions == zeros(BigInt, 1, 1)

    # A solved positivity system is checkpointed and read back unchanged.
    bipyramid = SimplicialSphere([
        [1, 2, 3], [1, 2, 6], [1, 3, 4], [1, 4, 5], [1, 5, 6],
        [2, 3, 7], [2, 6, 7], [3, 4, 7], [4, 5, 7], [5, 6, 7],
    ])
    problem = first(extension_problems(bipyramid, 1, surface_families(5)))
    mktempdir() do cache
        solved = ToricManifolds._solve_problem_cached(
            problem, CensusConfig(cache_directory=cache, resume=false))
        @test !isempty(readdir(joinpath(cache, "problems")))
        resumed = ToricManifolds._solve_problem_cached(
            problem, CensusConfig(cache_directory=cache, write_cache=false))
        @test ToricManifolds._pair_fingerprint.(c.pair for c in resumed) ==
              ToricManifolds._pair_fingerprint.(c.pair for c in solved)

        # The checkpoint is really read back, and only when resuming.
        path = ToricManifolds._problem_cache_path(CensusConfig(cache_directory=cache),
                                                  problem)
        @test isfile(path)
        component_summary(components) = [(c.equations, c.free_parameters, c.integral_affine,
                                c.pair.base_facet, ToricManifolds._pair_fingerprint(c.pair))
                               for c in components]
        cached = ToricManifolds._read_problem_cache(path, problem.complex)
        @test !isnothing(cached) && component_summary(cached) == component_summary(solved)
        ToricManifolds._write_problem_cache(path, ToricManifolds.SolutionComponent[])
        @test isempty(ToricManifolds._solve_problem_cached(
            problem, CensusConfig(cache_directory=cache, write_cache=false)))
        @test component_summary(ToricManifolds._solve_problem_cached(
            problem, CensusConfig(cache_directory=cache, resume=false,
                                  write_cache=false))) == component_summary(solved)
    end
end

@testset "characteristic-pair link extension" begin
    # The pentagonal bipyramid in the worked example of the preprint.
    K = SimplicialSphere([
        [1, 2, 3], [1, 2, 6], [1, 3, 4], [1, 4, 5], [1, 5, 6],
        [2, 3, 7], [2, 6, 7], [3, 4, 7], [4, 5, 7], [5, 6, 7],
    ])
    problems = extension_problems(K, 1, surface_families(5))
    @test length(problems) == 10 # the ten dihedral identifications of the link

    components = solve_extension(first(problems))
    @test length(components) == 5
    @test all(component -> component.integral_affine, components)
    @test all(component -> !isnothing(component.pair), components)
    @test length(deduplicate_families([component.pair for component in components])) == 3
    for component in components
        @test is_characteristic(component.pair)
        @test is_positive(component.pair)
        @test check_fan_family(component.pair; timeout_ms=10_000).status == :proved
        concrete = specialize(component.pair,
                              zeros(Int, length(component.free_parameters)))
        @test is_fan_giving(concrete)
    end
end

@testset "positive does not imply fan-giving" begin
    # A positive characteristic map over L^3_1 (C10 in another vertex labelling),
    # one of the two minimally non-fanlike seeds that admit positive maps.
    K = SimplicialSphere([
        [1,2,3,4], [1,2,3,8], [1,2,4,8], [1,3,4,5], [1,3,5,6],
        [1,3,6,7], [1,3,7,8], [1,4,5,6], [1,4,6,7], [1,4,7,8],
        [2,3,4,6], [2,3,6,8], [2,4,6,7], [2,4,7,8], [2,6,7,8],
        [3,4,5,6], [3,6,7,8],
    ])
    M = [
        1 0 0 0  0 -1 -1  1;
        0 1 0 0 -1  1 -1  0;
        0 0 1 0 -2  1  0 -1;
        0 0 0 1 -1  0  1 -1;
    ]
    pair = CharacteristicPair(K, M)
    @test is_characteristic(pair)
    @test is_positive(pair)
    obstruction = fan_obstruction(pair)
    @test obstruction.kind == :cone_intersection
    @test !is_fan_giving(pair)
end

@testset "explicit non-fan certificates" begin
    K = SimplicialSphere([
        [1,2,3,4], [1,2,3,8], [1,2,4,8], [1,3,4,5], [1,3,5,6],
        [1,3,6,7], [1,3,7,8], [1,4,5,6], [1,4,6,7], [1,4,7,8],
        [2,3,4,6], [2,3,6,8], [2,4,6,7], [2,4,7,8], [2,6,7,8],
        [3,4,5,6], [3,6,7,8],
    ])
    M = [
        1 0 0 0  0 -1 -1  1;
        0 1 0 0 -1  1 -1  0;
        0 0 1 0 -2  1  0 -1;
        0 0 0 1 -1  0  1 -1;
    ]
    pair = CharacteristicPair(K, M)
    status = classify_fan_family(pair)
    @test status.status == :never
    @test status.obstruction.method == :kernel_vector
    @test verify_cone_overlap(pair, status.obstruction)
    tampered = ConeOverlap(:kernel_vector, status.obstruction.first_facet,
                           status.obstruction.second_facet,
                           status.obstruction.kernel_vertices,
                           -status.obstruction.kernel)
    @test !verify_cone_overlap(pair, tampered)

    # A separation certificate must name two facets: in the standard square fan
    # the vertex sets {1, 3} and {2} cannot be separated either.
    square = CharacteristicPair(polygon(4), [1 0 -1 0; 0 1 0 -1])
    @test is_fan_giving(square)
    @test ToricManifolds._uniform_overlap_smt(square, [([1, 3], [2])]) == ["unsat"]
    @test !verify_cone_overlap(square, ConeOverlap(:separation_smt, [1, 3], [2],
                                                   Int[], BigInt[]))
    @test !verify_cone_overlap(square, ConeOverlap(:separation_smt, [1, 2], [3, 4],
                                                   Int[], BigInt[]))

    hexagon = first(surface_families(6)).pair
    @test classify_fan_family(hexagon; timeout_ms=10_000).status == :uniform

    # A positive octagon family whose rays wind twice around the origin: no
    # specialization is a fan.  Z3 answers `unsat` to the existence question
    # and then refuses `get-value`, which must not be mistaken for a failure.
    R, (x,) = ToricManifolds.Nemo.polynomial_ring(ToricManifolds.Nemo.ZZ, ["x"])
    twice = CharacteristicPair(polygon(8),
                               R.([1 0 -1 0 1 0 -1 0; 0 1 0 -1 0 1 0 -1]) .+
                               [0 0 0 0 0 0 0 x; 0 0 0 0 0 0 0 0];
                               parameters=["x"])
    @test find_fan_specialization(twice; timeout_ms=10_000).status == :none
    @test verify_cone_overlap(twice, ConeOverlap(:existence_smt, Int[], Int[], Int[],
                                                 BigInt[]); timeout_ms=10_000)
    winding = classify_fan_family(twice; timeout_ms=10_000)
    @test winding.status == :never
    @test verify_cone_overlap(twice, winding.obstruction)

    # Squared parameters must be accepted by Z3's nonlinear real arithmetic.
    squared = CharacteristicPair(polygon(4), [R(1) R(0) R(-1) x^2; R(0) R(1) R(0) R(-1)];
                                 parameters=["x"])
    @test check_fan_family(squared; timeout_ms=10_000).status == :proved
    @test classify_fan_family(squared; timeout_ms=10_000).status == :uniform
    @test ToricManifolds._uniform_overlap_smt(squared, [([1, 2], [3, 4])];
                                              timeout_ms=10_000) == ["sat"]
end

@testset "whole positivity systems" begin
    # L^3_1 (C10 in the vertex labelling of the earlier testsets) admits two
    # positive characteristic maps up to D-J equivalence, both rigid and
    # neither fan-giving; the positive map shown earlier is one of them.  The
    # Picard-4 project tests all 15 minimally non-fanlike seeds of its input.
    relabelled = SimplicialSphere([
        [1,2,3,4], [1,2,3,8], [1,2,4,8], [1,3,4,5], [1,3,5,6],
        [1,3,6,7], [1,3,7,8], [1,4,5,6], [1,4,6,7], [1,4,7,8],
        [2,3,4,6], [2,3,6,8], [2,4,6,7], [2,4,7,8], [2,6,7,8],
        [3,4,5,6], [3,6,7,8],
    ])
    L1 = positive_characteristic_maps(relabelled; timeout_ms=10_000)
    @test is_complete(L1)
    @test length(L1.families) == 2
    @test all(status -> status.status == :never, L1.statuses)
    @test all(pair -> isempty(pair.parameters), L1.families)
    @test verify_positivity_certificate(L1)
    exceptional = [1 0 0 0 0 -1 -1 1; 0 1 0 0 -1 1 -1 0;
                   0 0 1 0 -2 1 0 -1; 0 0 0 1 -1 0 1 -1]
    @test any(pair -> ToricManifolds._integer_matrix(pair) == exceptional, L1.families)

    tamper(c; kwargs...) = PositivityCertificate(
        c.complex, c.base_facet, get(kwargs, :equation_count, c.equation_count),
        get(kwargs, :families, c.families), get(kwargs, :statuses, c.statuses),
        get(kwargs, :unresolved, c.unresolved))
    @test !verify_positivity_certificate(tamper(L1; families=L1.families[1:1],
                                                statuses=L1.statuses[1:1]))
    @test !verify_positivity_certificate(tamper(L1; equation_count=L1.equation_count + 1))
    @test !verify_positivity_certificate(tamper(L1; unresolved=[["x_5_1"]]))
    forged = ToricManifolds.FamilyFanStatus(
        :never, nothing, ConeOverlap(:separation_smt, vertices(L1.complex), Int[],
                                     Int[], BigInt[]))
    @test !verify_positivity_certificate(tamper(L1; statuses=[forged; L1.statuses[2:end]]))
    claimed_fan = ToricManifolds.FamilyFanStatus(:uniform, nothing, nothing)
    @test !verify_positivity_certificate(tamper(L1; statuses=[claimed_fan; L1.statuses[2:end]]))

    # Fan-giving and non-fan-giving positive maps side by side: five uniform
    # pentagon families and five rigid pentagons winding twice around the origin.
    pentagon = positive_characteristic_maps(polygon(5); timeout_ms=10_000)
    @test is_complete(pentagon)
    @test sort([status.status for status in pentagon.statuses]) ==
          [fill(:never, 5); fill(:uniform, 5)]
    @test verify_positivity_certificate(pentagon; timeout_ms=10_000)

    # Positive hexagons form a nonlinear family, which is reported, not dropped.
    hexagon = positive_characteristic_maps(polygon(6))
    @test !is_complete(hexagon) && length(hexagon.unresolved) == 1
    @test verify_positivity_certificate(hexagon)
end

@testset "inductive census from empty 𝔎 and 𝔏" begin
    low = low_picard_seeds()
    @test [picard_number(K) for (_, K) in low] == [1, 2, 3, 3, 3]
    @test all(is_seed(K) for (_, K) in low)

    bipyramid = SimplicialSphere([
        [1, 2, 3], [1, 2, 6], [1, 3, 4], [1, 4, 5], [1, 5, 6],
        [2, 3, 7], [2, 6, 7], [3, 4, 7], [4, 5, 7], [5, 6, 7],
    ])
    candidates = [last.(low); polygon(6); bipyramid]
    names = [first.(low); "hexagon"; "bipyramid"]
    tamper(c; kwargs...) = NonfanlikeCertificate(
        c.name, c.complex, c.vertex, c.link_name,
        get(kwargs, :link_families, c.link_families),
        get(kwargs, :problem_count, c.problem_count),
        get(kwargs, :empty_problem_count, c.empty_problem_count),
        get(kwargs, :components, c.components),
        get(kwargs, :obstructions, c.obstructions))
    mktempdir() do cache
        config = CensusConfig(cache_directory=cache)
        census = run_inductive_census(candidates; names=names, config=config)
        @test census.names[census.minimally_nonfanlike] == ["cyclic_4_7"]
        @test Set(census.names[census.fanlike]) ==
              Set(["segment", "square", "pentagon", "octahedron", "hexagon", "bipyramid"])
        # Labels: all of 𝔏, and the fanlike seeds of the largest Picard number.
        @test census.labels == Dict(findfirst(==("cyclic_4_7"), names) => "L^3_0",
                                    findfirst(==("hexagon"), names) => "K^1_0",
                                    findfirst(==("bipyramid"), names) => "K^2_1")
        @test census.fans[findfirst(==("bipyramid"), names)].name == "K^2_1"
        @test isempty(census.obstructions)
        certificate = census.certificates[findfirst(==("cyclic_4_7"), names)]
        @test certificate.problem_count == certificate.empty_problem_count > 0
        @test verify_nonfanlike_certificate(certificate)
        @test collect(keys(census.positivity)) == census.minimally_nonfanlike
        cyclic_positivity = census.positivity[findfirst(==("cyclic_4_7"), names)]
        @test isempty(cyclic_positivity.families) && is_complete(cyclic_positivity)
        @test verify_positivity_certificate(cyclic_positivity)

        # The classification as a criterion: a suspension of ∂C⁴(7) has it as
        # the link of a vertex, the bipyramid has no link in 𝔏.
        cyclic = cyclic_polytope_boundary(4, 7)
        cyclic_suspension = SimplicialSphere([[facet; apex] for facet in facets(cyclic)
                                              for apex in (8, 9)])
        witness = minimal_nonfanlike_link(cyclic_suspension, census)
        @test witness.name == "L^3_0" && length(witness.face) == 1
        @test isnothing(minimal_nonfanlike_link(bipyramid, census))
        # Verification re-solves the systems, so wrong counts or missing link
        # families are detected.
        @test !verify_nonfanlike_certificate(tamper(certificate; link_families=FanFamily[]))
        @test !verify_nonfanlike_certificate(
            tamper(certificate; link_families=certificate.link_families[1:1]))
        @test !verify_nonfanlike_certificate(
            tamper(certificate; empty_problem_count=certificate.empty_problem_count - 1))
        record = census.fans[findfirst(==("bipyramid"), names)]
        @test length(record.families) == 3
        @test all(status -> status.status == :uniform, record.statuses)
        report = joinpath(cache, "report.md")
        write_inductive_census_report(report, census)
        text = read(report, String)
        @test occursin("### `K^2_1` (bipyramid)", text)
        @test occursin("#### K^2_1-F3", text)
        @test occursin("### `L^3_0` (cyclic_4_7)", text)
        @test occursin(r"Fan families of 𝔎: \*\*\d+\*\*, all fan-giving", text)
        @test !occursin("Generated by", text)

        # L^3_1 (C10) at a vertex with a six-vertex link, a wedge of the pentagon
        # whose fans the census computed for cyclic_4_7: here some lifted systems
        # have positive integral solutions, but none of them gives a fan.  These
        # are the facets of C10 in the census input.
        K = SimplicialSphere([
            [1,2,3,4], [1,2,3,5], [1,2,4,6], [1,2,5,7], [1,2,6,8], [1,2,7,8],
            [1,3,4,5], [1,4,5,7], [1,4,6,7], [1,6,7,8], [2,3,4,6], [2,3,5,6],
            [2,5,6,7], [2,6,7,8], [3,4,5,7], [3,4,6,7], [3,5,6,7],
        ])
        v = first(filter(u -> length(vertices(link(K, u))) == 6, vertices(K)))
        link_record = only(filter(r -> !isnothing(find_isomorphism(link(K, v), r.complex)),
                                  census.auxiliary))
        state = ToricManifolds._InductiveState(config, FanlikeRecord[], FanlikeRecord[])
        local with_components
        for _ in 1:2  # solved, then read back from the checkpoint cache
            attempt = ToricManifolds._inductive_attempt(K, v, link_record, "C10", state)
            @test attempt.kind == :nonfanlike
            with_components = attempt.certificate
            @test (with_components.problem_count, with_components.empty_problem_count,
                   length(with_components.components)) == (12, 8, 4)
            @test all(o -> o.method == :kernel_vector, with_components.obstructions)
            @test all(verify_cone_overlap(pair, o) for (pair, o) in
                      zip(with_components.components, with_components.obstructions))
            @test verify_nonfanlike_certificate(with_components)
        end
        components = with_components.components
        obstructions = with_components.obstructions
        @test !verify_nonfanlike_certificate(
            tamper(with_components; components=[components[1:3]; components[1:1]]))
        @test !verify_nonfanlike_certificate(
            tamper(with_components; components=components[1:3],
                   obstructions=obstructions[1:3]))
        first_overlap = first(obstructions)
        negated = ConeOverlap(:kernel_vector, first_overlap.first_facet,
                              first_overlap.second_facet, first_overlap.kernel_vertices,
                              -first_overlap.kernel)
        forged = ConeOverlap(:separation_smt, vertices(K), Int[], Int[], BigInt[])
        for overlap in (negated, forged)
            @test !verify_nonfanlike_certificate(
                tamper(with_components; obstructions=[overlap; obstructions[2:end]]))
        end

        single = InductiveCensus([K], ["C10"], Dict(1 => "L^3_1"), Int[],
                                 Dict{Int, FanlikeRecord}(), [1],
                                 Dict(1 => with_components),
                                 Dict(1 => positive_characteristic_maps(K)),
                                 Dict{Int, ToricManifolds.LinkObstruction}(),
                                 FanlikeRecord[])
        report = joinpath(cache, "report.md")
        write_inductive_census_report(report, single)
        text = read(report, String)
        @test occursin("8 have no integral solution", text)
        @test occursin("4 positive integral components", text)
        @test occursin("**2 positive characteristic maps** up to Davis–Januszkiewicz " *
                       "equivalence, none of them fan-giving", text)
        @test occursin("**0** admit no positive characteristic map; **1** admit some", text)
        @test count("overlap: `", text) == 6
        @test occursin("### `L^3_1` (C10)", text)
    end

    # A seed with the bipyramid as a vertex link cannot be classified when the
    # bipyramid itself is missing from the input.
    suspension = SimplicialSphere([[facet; vertex] for facet in facets(bipyramid)
                                   for vertex in (8, 9)])
    mktempdir() do cache
        @test_throws ErrorException run_inductive_census(
            [suspension]; config=CensusConfig(cache_directory=cache))
    end
end
