# Toric manifolds of Picard number 4

This is a Julia implementation of the characteristic-pair/link computation in
the preprint *Complete non-singular toric varieties with Picard number 4* by
Suyoung Choi, Hyeontae Jang, and Mathieu Vallée. It is ordinary source code (no
notebooks) and uses exact arithmetic throughout.

The repository is self-contained. Its only input is the database of
toric-colorable seeds in `data/cspls`. Everything else is computed by the
census: the fanlike seeds 𝔎 and their fans, the minimally non-fanlike seeds 𝔏,
and the certificates. The one other data file,
[`data/paper_numbering.toml`](data/paper_numbering.toml), lists the minimal
non-faces of the 74 seeds as the paper prints them. It only fixes the vertex
numbering of the exported dataset and plays no part in the census.

It contains:

- the input database of 3,153 toric-colorable Picard-four candidates (3,152
  CSPLS records plus the separately handled 4-crosspolytope boundary), and the
  five toric-colorable seeds of Picard number at most three, including the
  cyclic polytope boundary `∂C⁴(7)`;
- pure simplicial-complex operations: links, relabeling, minimal non-faces and
  exact simplicial isomorphism search;
- fan-giving characteristic pairs with integer indeterminates for all toric
  surfaces, and the all-rank Bott form for crosspolytopes, which start the
  induction;
- automatic lifting of a link pair to `[I | A]` on a seed;
- determinant/orientation equation generation;
- minimal-prime decomposition of the positivity system, exact Smith-normal-form
  solution of its integer affine lattices, and conversion back to
  parameterized characteristic pairs;
- integer-only splitting of product, bilinear divisor, and exceptional cubic
  equations that are irreducible over `QQ` but have a finer integral
  decomposition;
- an exact implementation of the facet-pair kernel criterion, to check that a
  concrete positive characteristic pair gives a fan;
- a nonlinear-arithmetic (Z3) proof that a whole indeterminate family is
  fan-giving, with integer or (more strongly) real parameters;
- a classification of positive families into uniformly, partially and never
  fan-giving. A "never" family comes with a checkable certificate: an explicit
  integer vector in the kernel of two overlapping cones whenever possible,
  otherwise a Z3 proof;
- affine-lattice containment modulo simplicial automorphisms, used to remove
  duplicate families and special cases;
- the inductive census, which starts from empty lists of fanlike seeds, fans,
  minimally non-fanlike seeds and certificates, and produces all four;
- an exact solution of the whole positivity system of a seed. It lists all
  positive characteristic maps up to Davis–Januszkiewicz equivalence without
  any link data, and decides for each one whether it gives a fan;
- textual checkpoints of every solved lifted system, which a restarted run
  reuses; and
- a deterministic Markdown report of the census.

The code is the Julia package `ToricManifolds`, in `packages/ToricManifolds`.
The environment at the root of the repository (`Project.toml` and
`Manifest.toml`) loads it together with the scripts, data and tests at the
top level.

The package tests reproduce the five positive-map families of the
pentagonal-bipyramid example from the preprint. They also detect the cone
overlap in one of the exceptional positive but non-fan-giving pairs. They need
no data. The tests in `test/` check the input database and the whole
positivity systems of the 15 minimally non-fanlike seeds.

## Setup

Use Julia 1.11 or newer. From the root of the repository:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. -e 'using Pkg; Pkg.test("ToricManifolds")'   # the package tests
julia --project=. test/runtests.jl                              # the tests on the data
```

The algebraic backend is `Singular.jl`. `Nemo.jl` provides integer polynomial
arithmetic, and the bundled Z3 binary proves parameter-uniform statements.
`Manifest.toml` pins the versions that produced the results: Julia 1.13.5,
Nemo 0.58.0, Singular.jl 0.29.0 and Z3 5.5.0.

## The census

Inspect the input distribution:

```sh
julia --project=. scripts/inspect_candidates.jl
```

Reproduce the paper's pentagonal-bipyramid link calculation:

```sh
julia --project=. scripts/reproduce_bipyramid.jl
```

Run the census and regenerate [`CENSUS.md`](CENSUS.md):

```sh
julia --project=. scripts/run_census.jl CENSUS.md
```

The only input is the list of 3,158 toric-colorable seeds of Picard number at
most four. The fanlike seeds 𝔎 (with a dictionary of their fans) and the
minimally non-fanlike seeds 𝔏 (with a dictionary of certificates) start empty.
The seeds are processed by increasing dimension:

1. if a face link is isomorphic to a member of 𝔏 (equivalently, a link is a
   wedge of a member of 𝔏), the seed is rejected with that face as witness;
2. otherwise all its links are fanlike, so all fans of a vertex link are lifted,
   the positivity systems solved, and every positive family classified;
3. if no family contains a fan, the seed joins 𝔏 with its certificate,
   otherwise it joins 𝔎 with its fans.

Every member of 𝔏 is then checked a second way, through its whole positivity
system. The characteristic matrix is normalized to `[I | X]`, with the
identity on one facet and every other entry an integer unknown, and
"determinant = orientation" is solved exactly on every facet. This lists all
positive characteristic maps up to Davis–Januszkiewicz equivalence, uses no
link data, and does not depend on a choice of vertex. A family with a fan here
would contradict the classification and stops the run.

Fans of non-seed links (wedges) are computed on demand. Before writing the
report, the script rebuilds and re-solves, without the cache, every lifted
system of every member of 𝔏 and every whole positivity system, and rechecks
every fan obstruction. It stops if any check fails.

The run takes about four minutes. The lifted systems are checkpointed in
`build/census-cache`; whole positivity systems and fan checks are always
recomputed. Delete that directory, or set `TORIC_RESUME=false`, to solve
everything from scratch.

### Labels

The census labels the members of 𝔏 `L^d_i` and the Picard-four members of 𝔎
`K^d_i`. Here `d` is the dimension of the sphere and `i` counts each class from
0 in processing order: by fan dimension, then Picard number, then input
position. The labels depend only on the order of the input, so every run gives
the same ones. Picard-four seeds also keep their input name `C<i>`, their index
in `load_picard4_candidates`.

### Result

- 3,158 input seeds: 5 of Picard number at most three and 3,153 of Picard
  number four;
- 15 minimally non-fanlike seeds: `L^3_0` = `∂C⁴(7)` (Picard number three), 11
  of Picard number four in fan dimension 4 (`L^3_1`–`L^3_11`) and 3 in fan
  dimension 5 (`L^4_12`–`L^4_14`). For each one, no system lifted from the fans
  of the chosen vertex link has a positive integral solution that gives a fan;
- the whole positivity systems of these 15: 13 admit no positive characteristic
  map at all. `L^3_1` (`C10`) and `L^3_6` (`C21`) admit exactly two each, both
  rigid and neither fan-giving; each comes with an explicit integer vector in
  two overlapping cones. Whether these maps lift from the fans of a vertex link
  depends on the vertex: for `L^3_1` they lift at four of its eight vertices,
  but not at the vertex the census happens to choose;
- 63 fanlike seeds: segment, square, pentagon, octahedron, and 59 of Picard
  number four, `K^1_0`–`K^7_58`, distributed as `1, 4, 10, 16, 18, 9, 1` in
  fan dimensions 2 through 8;
- 3,080 seeds rejected by a face link in 𝔏; and
- 134 fan families, all proved fan-giving for every integer parameter.

## The paper

The revised version of the paper uses the census labels; earlier versions
number the seeds differently. `scripts/verify_paper.jl` checks the LaTeX source
of the paper against the census. The source is not part of this repository:
download the revised version from
[arXiv:2504.18134](https://arxiv.org/abs/2504.18134) and run:

```sh
julia --project=. scripts/verify_paper.jl path/to/source.tex
```

The script reads the LaTeX source directly and checks:

- the table of the 15 minimally non-fanlike seeds;
- for each of the 59 seeds of the appendix, its minimal non-faces and its
  symmetric group;
- every characteristic map of the appendix: it must be positive and
  fan-giving for every integer value of its indeterminates;
- that the census and the appendix contain each other's families, up to
  symmetry;
- all distribution tables and the bounds `N(n, p)`;
- the neighborly and flag seeds, the projectivity and D–J counts of the
  neighborly seeds, and the explicit polytope;
- the remark on positive characteristic maps, against the whole positivity
  systems;
- that the minimal non-faces it prints are those of
  `data/paper_numbering.toml`, the vertex numbering of the dataset;
- that every label in the text is the census label of the seed it names.

It stops with an error if any check fails. After a revision of the paper that
renumbers vertices, `--numbering data/paper_numbering.toml` rewrites that file
from the source.

## The dataset

[`dataset/`](dataset/) holds the result of the census in a form meant for
reuse: the 59 fanlike seeds of Picard number 4 with all their families, and
the 15 minimally non-fanlike seeds with their positive characteristic maps and
cone-overlap certificates. Labels and vertex numbers are those of the paper;
the vertex numbers come from `data/paper_numbering.toml`.
The data come as plain JSON, as Oscar MRDI files and as a Markdown listing;
[`dataset/README.md`](dataset/README.md) explains the conventions and how to
load them. The dataset is deposited on Zenodo:
[doi:10.5281/zenodo.25093604](https://doi.org/10.5281/zenodo.25093604).
To regenerate:

```sh
julia --project=dataset -e 'using Pkg; Pkg.instantiate()'
julia --project=. scripts/export_dataset.jl          # JSON files and seeds.md
julia --project=dataset dataset/export_mrdi.jl       # MRDI files, checked with polymake
```

The last command uses a separate environment that pins Oscar 1.9.0 under
Julia 1.13.5. It checks 415 fans with polymake and takes about 55 minutes and
4 GB of memory. The MRDI files contain random identifiers, so the checksums in
`dataset/SHA256SUMS` describe the deposited files only.

## API

The building blocks:

```julia
using ToricManifolds

K = first(load_cspls("data/cspls/CSPLS_3_7"))
v = 4
L = link(K, v)
problems = extension_problems(K, v, surface_families(length(vertices(L))))
components = solve_extension(first(problems))
```

`solve_extension` never hides a hard algebraic branch. An integer affine locus
gives a parameterized `CharacteristicPair`. An empty congruence locus is proved
empty and removed. A nonlinear component that is still unresolved is returned
with `pair === nothing` and its equations retained, and the census refuses to
classify a seed while such a component remains.

The census returns its four outputs directly:

```julia
census = run_picard4_inductive_census("data/cspls")
census.fanlike                 # 𝔎, as indices into census.candidates
census.fans[i].families        # all fans of a fanlike seed
census.minimally_nonfanlike    # 𝔏
census.certificates[i]         # why a minimally non-fanlike seed has no fan
census.labels[i]               # "L^3_1", "K^4_29", …
verify_nonfanlike_certificate(census.certificates[i])  # rebuild, re-solve, recheck
census.positivity[i]           # all positive maps of a member of 𝔏, whole system

positive = positive_characteristic_maps(K)  # any seed, no link data
positive.families, positive.statuses        # the maps and whether they give fans
is_complete(positive)                       # false if a nonlinear component remains
verify_positivity_certificate(positive)
minimal_nonfanlike_link(K, census)          # a face of K whose link is in 𝔏
```

Both census functions take a `CensusConfig` for the cache location, resource
caps and solver timeout. By default nothing is cached;
`CensusConfig(cache_directory="build/census-cache")` checkpoints the lifted
systems as the scripts do.

## Picard five and six

The census itself is not specific to Picard number four.
`run_inductive_census` accepts any list of seeds that contains, for every seed,
all toric-colorable seeds of lower dimension and at most the same Picard
number. Before solving a seed it checks that every vertex link is a wedge of a
segment, polygon, crosspolytope or fanlike seed classified earlier. Otherwise
it stops with an error, since the input is then incomplete and the seed could
be misclassified. Starting families exist for polygons with any number of rays
and for crosspolytopes of every rank (the Bott form).

For a file with one facet list per line, run:

```sh
julia --project=. scripts/census_input.jl --with-picard4 path/to/seeds.txt report.md
```

With `--with-picard4`, the 3,158 seeds of Picard number at most four are added
before those of the file, so the file only needs the seeds of higher Picard
number. The resource caps and cache location can be adjusted with
`TORIC_MAX_PROBLEMS`, `TORIC_MAX_COMPONENTS`, `TORIC_FAN_TIMEOUT_MS`,
`TORIC_CENSUS_CACHE` and `TORIC_RESUME`.

No higher-Picard seed database is included in this repository, so no
Picard-five or Picard-six result is claimed here. The whole positivity system
is solved by the same exact solver. For larger seeds it can leave nonlinear
components unresolved (already the hexagon has one), which `is_complete`
reports. The classification by vertex links does not depend on it.

## How to cite

Please cite the paper:

> S. Choi, H. Jang, M. Vallée, *Complete non-singular toric varieties with
> Picard number 4*, [arXiv:2504.18134](https://arxiv.org/abs/2504.18134).

For the data, cite the dataset,
[doi:10.5281/zenodo.25093604](https://doi.org/10.5281/zenodo.25093604). Each
release of this repository is also archived on Zenodo, with its own DOI.
[`CITATION.cff`](CITATION.cff) holds the citation metadata.

## License

The code is released under the MIT license; see [`LICENSE`](LICENSE). The
files of [`dataset/`](dataset/) are licensed under CC BY 4.0; see
[`dataset/README.md`](dataset/README.md).
