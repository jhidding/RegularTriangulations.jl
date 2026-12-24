# RegularTriangulations.jl

Regular triangulations (weighted Delaunay triangulations) in three dimensions, in
pure Julia: the duals of power diagrams.

![A slice of a power diagram](docs/src/fig/power_diagram.svg)

- exact predicates and symbolic perturbation, so that degenerate input (such as
  lattices) gives a correct triangulation
- weighted lattices in a periodic box, triangulated as a whole or in blocks, in parallel
- navigation from cell to cell: across faces, around edges and around vertices
- Delaunay triangulations without weights, and the faces and volumes of Voronoi and power cells
- no dependencies outside the standard library

```julia
using RegularTriangulations

points = [Tuple(rand(3)) for _ in 1:1000]
T = triangulate(points, 0.01 .* rand(1000))
tetrahedra(T)

D = triangulate(points)   # no weights: the Delaunay triangulation
cell_volumes(D)           # volumes of the Voronoi cells, Inf for unbounded ones
```

The package is written as literate Julia with [Entangled](https://entangled.github.io):
the sources in `src/` and `test/` are generated from the chapters in `docs/src/`.

```sh
uv run entangled tangle               # generate src/ and test/ from docs/src/
julia --project=test test/runtests.jl # run the tests
uv run brei figures                   # make the figures
julia --project=docs docs/make.jl     # build the documentation
```
