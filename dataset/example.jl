# Load the dataset with Oscar and build toric manifolds from its families.
#
#     julia --project=dataset dataset/example.jl   (from the repository)
#     julia --project=. example.jl                 (from this folder)

using Oscar

# Every matrix of the dataset is over ZZ[parameters], also without parameters
# (a ring with no variables), so the same two functions serve every family.
"""The integer matrix of a family at integer values of its parameters, in order."""
characteristic_map(family, point) =
    map_entries(entry -> evaluate(entry, ZZ.(point)), family["matrix"])
"""The fan of a family at `point`: one maximal cone per facet, the rays are the columns."""
family_fan(seed, family, point) =
    polyhedral_fan(IncidenceMatrix(seed["facets"]), transpose(characteristic_map(family, point)))

fanlike = load(joinpath(@__DIR__, "fanlike_seeds.mrdi"))   # label => seed record
seed = fanlike["K^3_8"]
K = seed["complex"]                                       # a SimplicialComplex
println(seed["label"], ": dimension ", seed["dimension"], ", vertices ", seed["vertices"],
        ", minimal non-faces ", seed["minimal_nonfaces"])
# The families give all fans up to D–J equivalence and the automorphisms of K.
println("|Aut(K)| = ", order(automorphism_group(K)))

family = seed["families"][1]
println(family["name"], ", parameters ", family["parameters"], ":")
show(stdout, MIME("text/plain"), family["matrix"])        # over ZZ[x0, …, x5]
println()
# Every facet minor is a constant polynomial ±1: the family is a positive
# characteristic map for all values of its parameters.
println("facet minors: ", unique(det(family["matrix"][:, facet]) for facet in seed["facets"]))

# Every integer choice of the parameters gives a complete non-singular fan.
point = 1:length(family["parameters"])                    # here x0 = 1, x1 = 2, …
X = normal_toric_variety(family_fan(seed, family, point))
println("smooth: ", is_smooth(X), ", complete: ", is_complete(X),
        ", projective: ", is_projective(X), ", Betti numbers: ",
        [Int(betti_number(X, i)) for i in 0:2:2dim(X)])

# The same code serves families with and without parameters.
seed = fanlike["K^3_9"]
for family in seed["families"]
    F = family_fan(seed, family, zeros(Int, length(family["parameters"])))
    println(family["name"], " (parameters ", family["parameters"], ") at 0: complete ",
            is_complete(F), ", smooth ", is_smooth(F))
end

minimal = load(joinpath(@__DIR__, "minimally_nonfanlike_seeds.mrdi"))
for label in sort(collect(keys(minimal)))
    nonfanlike = minimal[label]
    nonfanlike["positive_characteristic_map_count"] == 0 && continue
    println(label, ": ", nonfanlike["positive_characteristic_map_count"],
            " positive characteristic maps, none fan-giving")
    for positive in nonfanlike["positive_characteristic_maps"]
        overlap = positive["cone_overlap"]
        relation = sum(c * positive["matrix"][:, v] for (v, c) in zip(overlap["vertices"], overlap["coefficients"]))
        println("  the cones of ", overlap["first_facet"], " and ", overlap["second_facet"],
                " overlap: the relation holds: ", iszero(relation))
    end
end
