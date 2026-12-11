#!/usr/bin/env julia

using ToricManifolds

K = SimplicialSphere([
    [1, 2, 3], [1, 2, 6], [1, 3, 4], [1, 4, 5], [1, 5, 6],
    [2, 3, 7], [2, 6, 7], [3, 4, 7], [4, 5, 7], [5, 6, 7],
])

problems = extension_problems(K, 1, surface_families(5))
problem = first(problems)
println(problem)
println("positivity equations:")
foreach(equation -> println("  ", equation, " = 0"), problem.equations)

solutions = solve_extension(problem)
println("\nminimal affine components: ", length(solutions))
for (i, solution) in enumerate(solutions)
    println("  ", i, ": free integer parameters = ", solution.free_parameters)
    println("     equations = ", solution.equations)
end

