# Complete non-singular toric varieties with Picard number 4: dataset

This dataset accompanies the paper *Complete non-singular toric varieties with
Picard number 4* by Suyoung Choi, Hyeontae Jang and Mathieu Vallée
([arXiv:2504.18134](https://arxiv.org/abs/2504.18134)). It contains:

- the **59 fanlike seeds of Picard number 4**, each with families of
  characteristic maps. Up to Davis–Januszkiewicz equivalence and the
  automorphisms of the seed, these families give all its complete non-singular
  fans;
- the **15 minimally non-fanlike seeds** of Picard number at most 4. For each,
  the dataset lists all its positive characteristic maps (only `L^3_1` and
  `L^3_6` have any) and, for every such map, a certificate that it gives no fan.

Every toric manifold of Picard number 4 is supported by a sphere `K(J)`
obtained from one of the 59 fanlike seeds `K` by wedge operations. Its
characteristic map is determined, up to D–J equivalence, by its projections: a
compatible collection of fan-giving characteristic maps over `K`, assembled by
the puzzle method of Choi and Park; see the paper. This dataset lists the fans
over the seeds themselves, not those over the spheres `K(J)`.

The labels are those of the revised version of the paper. Earlier versions of
the preprint number the seeds differently.

## Files

| File | Content |
|---|---|
| `fanlike_seeds.json` | the 59 fanlike seeds and their families, as plain JSON |
| `minimally_nonfanlike_seeds.json` | the 15 minimally non-fanlike seeds, their positive characteristic maps and certificates, as plain JSON |
| `fanlike_seeds.mrdi` | the same data as `fanlike_seeds.json`, for [Oscar](https://www.oscar-system.org) |
| `minimally_nonfanlike_seeds.mrdi` | the same data as `minimally_nonfanlike_seeds.json`, for Oscar |
| `seeds.md` | everything above, written out for reading |
| `example.jl` | loads the MRDI files with Oscar and builds a toric variety |
| `export_mrdi.jl`, `Project.toml`, `Manifest.toml` | the script and the Julia environment that made the MRDI files from the JSON files |
| `SHA256SUMS` | SHA-256 checksums of the deposited files other than this README (`sha256sum -c SHA256SUMS`) |

## Conventions

**Seeds.** Each seed `K` is a PL sphere of dimension `n − 1` on the vertices
`1, …, m`; its Picard number is `p = m − n`. Being a *seed* means that `K`
cannot be obtained from another PL sphere by a wedge operation. Wedge
operations keep the Picard number, and every PL sphere comes from a seed by a
sequence of them.

**Characteristic maps.** A characteristic map over `K` is an integer `n × m`
matrix. Column `j` is the ray `λ_j` of vertex `j`, and for every facet `σ` of
`K` the columns `λ_j`, `j ∈ σ`, form a basis of `ℤ^n`. It is fan-giving if the
cones spanned by these columns, one for each facet, form a complete fan. That
fan is then non-singular and defines a toric manifold. Two characteristic maps
are Davis–Januszkiewicz (D–J) equivalent if one is `A·Λ` for some
`A ∈ GL(n, ℤ)`.

A PL sphere is *toric-colorable* if it has a characteristic map. It is
*fanlike* if it has a fan-giving one, that is, if it is the underlying complex
of a complete non-singular fan. It is *minimally non-fanlike* if it is
toric-colorable and not fanlike, but the link of every vertex is fanlike; such
a sphere is always a seed.

**Labels.** Seeds are labelled as in the paper:

- `K^d_i` for the fanlike seeds of Picard number 4;
- `L^d_i` for the minimally non-fanlike seeds.

Here `d = n − 1` is the dimension of the sphere. The index `i` numbers the
seeds of each kind (`K` and `L` separately) from 0, in the order in which the
census examines them: by dimension, then by Picard number, then by position in
its input. The vertices are numbered as in the paper: the minimal non-faces of
every seed are exactly those printed there (Table 2 for the `L^d_i`, Appendix A
for the `K^d_i`). The paper writes the vertices 10, 11 and 12 as A, B and C;
this dataset uses the numbers, except in `seeds.md`.

**Families.** A family is a matrix that depends on integer parameters, named
`x` if there is one and `x0, x1, …` if there are several. Each entry is an
integer or an affine expression in the parameters with integer coefficients,
such as `x0+1` or `2*x0-2*x1+1`. So every integer value of the parameters gives
an integer matrix, and the census proves that each of these matrices is a
fan-giving characteristic map. In every family, and in every positive
characteristic map below, the vertices `1, …, n` form a facet and the first `n`
columns are the identity matrix, as in the paper; `base_facet` records this
facet, `[1, …, n]`. As polynomials in the parameters, the facet minors of every
family are constants `±1`. So each family is a positive characteristic map for
all values of its parameters, not only at the points tested.

Every fan-giving characteristic map over a fanlike seed is D–J equivalent to a
map obtained as follows: take an integer specialization of one of the families
of the seed, then permute its columns by an automorphism of the seed. The
families are those of the census, which `scripts/verify_paper.jl` in the
repository checks against the paper's appendix: each list contains the other up
to these equivalences. The matrices need not be printed identically, and a D–J
class can come from several families or several parameter values. The dataset
does not list the automorphism groups: the paper's appendix prints them, and
Oscar computes them with `automorphism_group(K)`.

**Positive maps and certificates.** For a minimally non-fanlike seed, the
dataset lists all positive characteristic maps up to D–J equivalence. They come
from an exact solution of the whole positivity system (determinant equal to the
orientation sign on every facet). Each map has a `cone_overlap` with:

- two facets `σ` (`first_facet`) and `τ` (`second_facet`);
- integer `coefficients` `c_v` for the `vertices` `v ∈ σ ∪ τ`.

These satisfy `Σ c_v λ_v = 0`, with `c_v ≥ 0` on `σ ∖ τ`, `c_v ≤ 0` on
`τ ∖ σ`, and `c_v ≠ 0` for some `v` in the symmetric difference. Then the cones
of `σ` and `τ` share a point outside their common face, so the map gives no
fan. The relation can be checked by hand.

## JSON format

Both JSON files hold an object with `description` and `seeds`. Each seed has:

| Key | Value |
|---|---|
| `label` | `"K^3_8"`, `"L^3_10"`, … |
| `input_name` | `"C<i>"` for a seed of Picard number 4: its index `i`, counted from 1, in the list of the 3153 toric-colorable seeds of Picard number 4 that the census reads (`load_picard4_candidates` in the repository); `"cyclic_4_7"` for `∂C^4(7)` |
| `dimension`, `fan_dimension`, `picard_number` | `n − 1`, `n`, `p` |
| `vertices` | `[1, …, m]` |
| `minimal_nonfaces`, `facets` | lists of vertex lists |

A seed of `fanlike_seeds.json` also has `families`, a list of objects with:

- `name`, e.g. `"K^3_8-F1"`;
- `parameters`;
- `base_facet`;
- `matrix`: `n` rows of `m` strings. Each string is built from integers, the
  parameter names, `+`, `-` and `*`, such as `"-1"`, `"x0+1"` or
  `"2*x0-2*x1+1"`, and parses as a Python or Julia expression.

A seed of `minimally_nonfanlike_seeds.json` also has
`positive_characteristic_maps`. Each is an object with `parameters`,
`base_facet`, `matrix` and the `cone_overlap` described above (`first_facet`,
`second_facet`, `vertices`, `coefficients`).

For example, in Python:

```python
import json
seeds = {s["label"]: s for s in json.load(open("fanlike_seeds.json"))["seeds"]}
family = seeds["K^3_8"]["families"][0]
print(family["parameters"], family["matrix"])
```

## Oscar

The MRDI files are Oscar's serialization format; load them with `load`. Each
file holds a dictionary from labels to seed records. A seed record has every key
of the JSON seed (`label`, `input_name`, `dimension`, `fan_dimension`,
`picard_number`, `vertices`, `minimal_nonfaces`, `facets`) and `complex`, the
seed as an Oscar `SimplicialComplex`. It also has:

- `families` (fanlike seeds), a tuple of dictionaries with the keys of the JSON
  file;
- `positive_characteristic_map_count` (minimally non-fanlike seeds) and, when
  it is not 0, `positive_characteristic_maps`, a tuple of dictionaries with the
  keys of the JSON file.

Every `matrix` is an Oscar matrix over the polynomial ring `ZZ[parameters]`.
When there are no parameters, it is over `ZZ[]`, a polynomial ring with no
variables. So `evaluate` specializes every family in the same way, and
polynomial algebra applies to a whole family at once. For example, the facet
minors `det(M[:, σ])` are the constants `±1`.

Tuples, not vectors, hold the families, because Oscar saves a vector only if all
its matrices are over the same ring. Oscar 1.9 cannot save an empty tuple inside
a dictionary, so `positive_characteristic_maps` is absent when there is no map.

```julia
using Oscar
fanlike = load("fanlike_seeds.mrdi")
seed = fanlike["K^3_8"]
family = seed["families"][1]          # parameters x0, …, x5
point = ZZ.([1, 2, 3, 4, 5, 6])       # ZZRingElem[] for a family without parameters
M = map_entries(entry -> evaluate(entry, point), family["matrix"])
X = normal_toric_variety(polyhedral_fan(IncidenceMatrix(seed["facets"]), transpose(M)))
is_smooth(X), is_complete(X), is_projective(X)
```

`example.jl` runs this example and the same code on families with and without
parameters. `export_mrdi.jl` rebuilds the MRDI files from the JSON files. Along
the way it checks the data with Oscar and polymake, independently of the code of
the census:

- every complex has the listed minimal non-faces;
- every family, and every listed map of a minimally non-fanlike seed, is a
  positive characteristic map for all values of its parameters. Over
  `ZZ[parameters]`, its facet minors are constants `±1`, and the two facets
  through every ridge lie on opposite sides of it;
- at several integer values of its parameters, every family gives a complete
  smooth fan, checked with polymake's `check_fan`;
- every listed map of a minimally non-fanlike seed satisfies its cone-overlap
  relation and gives no fan.

## Requirements

The MRDI files were written with Oscar 1.9.0 under Julia 1.13.5; `Manifest.toml`
pins these versions. With another Julia version, run `Pkg.resolve()` first;
Oscar may then resolve to a newer version, which can load files written by
older ones. From the folder that holds these files:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. example.jl        # about 1 minute and 3 GB of memory
julia --project=. export_mrdi.jl    # about 55 minutes and 4 GB; rewrites the two .mrdi files
```

The MRDI files contain identifiers that Oscar draws at random, so a rebuilt
file differs byte for byte from the deposited one; `SHA256SUMS` describes the
deposited files.

## Provenance

The data come from the inductive census of the Julia package `ToricManifolds`,
at <https://github.com/MVallee1998/toric-manifolds-picard4>. Its only input is the
list of toric-colorable seeds of Picard number at most 4. That repository
supersedes github.com/Hyeontae1112/toric_manifolds_with_Picard_number_4, which
earlier versions of the paper cite and which numbers the seeds differently.

To regenerate the files from a clone of the repository, run from its root:

```sh
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=dataset -e 'using Pkg; Pkg.instantiate()'
julia --project=. scripts/export_dataset.jl          # JSON and seeds.md
julia --project=dataset dataset/export_mrdi.jl       # MRDI files
```

`scripts/export_dataset.jl` runs the census, using its cache in
`build/census-cache` when present. It takes the vertex numbering from
`data/paper_numbering.toml`, which lists the minimal non-faces of the 74 seeds
as the paper prints them. `scripts/verify_paper.jl` checks every claim of the
paper about these seeds against the same census, and that the paper prints the
minimal non-faces of that file.

## How to cite

Please cite the paper:

> S. Choi, H. Jang, M. Vallée, *Complete non-singular toric varieties with
> Picard number 4*, arXiv:2504.18134.

and this dataset by its DOI,
[10.5281/zenodo.25093604](https://doi.org/10.5281/zenodo.25093604).

## License

The files of this dataset are licensed under the
[Creative Commons Attribution 4.0 International license (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).
You may share and adapt them for any purpose, provided you give appropriate
credit (cite the paper and the dataset as above), link to the license and
indicate any changes you made.
