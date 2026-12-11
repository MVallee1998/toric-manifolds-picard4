# ToricManifolds

A Julia package for complete non-singular fans over toric-colorable seeds, in
exact arithmetic. It provides:

- simplicial spheres: links, minimal non-faces, seeds, exact isomorphism search,
  and readers for the CSPLS and facet-list formats;
- characteristic pairs with integer indeterminates, and the starting families
  of polygons and crosspolytopes;
- lifting of link pairs, and exact solution of positivity systems;
- fan checks, with certificates for families that never give a fan;
- the inductive census of fanlike and minimally non-fanlike seeds.

It was written for the Picard-4 census of S. Choi, H. Jang and M. Vallée,
*Complete non-singular toric varieties with Picard number 4*
([arXiv:2504.18134](https://arxiv.org/abs/2504.18134)). The README of that
project describes the API and the census.

The package holds no data, and its tests read none. Run them from any
environment that uses the package:

```sh
julia --project=. -e 'using Pkg; Pkg.test("ToricManifolds")'
```

The code is released under the MIT license; see [`LICENSE`](LICENSE).
