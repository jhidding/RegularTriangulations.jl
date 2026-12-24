RegularTriangulations.jl
========================

A *regular triangulation*, also known as a weighted Delaunay triangulation, is the dual of a *power diagram*: a Voronoi diagram in which each point has a weight that makes its cell larger or smaller. This package computes regular triangulations of weighted points in three dimensions, and of weighted lattices in a periodic box.

CGAL has regular triangulations, but there was no Julia library that computes them in three dimensions, let alone periodic ones. This one is written in pure Julia: an incremental algorithm with exact predicates and symbolic perturbation, which is guaranteed to give the correct triangulation for any input, including highly degenerate lattices. It was first written for the adhesion model of cosmic structure formation, in [StructureFormation.jl](https://github.com/jhidding/StructureFormation.jl), where the vertices of the power diagram are the nodes of the cosmic web.

- [Tutorial](@ref): from a handful of points to the power diagram of a periodic box. Start here.
- [Predicates](@ref): power diagrams, and the two geometric tests on which everything is built.
- [Triangulation](@ref): the incremental algorithm for any set of weighted points.
- [Periodic triangulations](@ref): lattices in a periodic box, triangulated as a whole or in blocks.
- [Navigation](@ref): from cell to cell, across faces, around edges and around vertices.
- [Voronoi cells](@ref): the faces and volumes of Voronoi and power cells.
- [Example: a slice of a power diagram](@ref): from a triangulation to its power diagram.

Usage
-----

Points are tuples of three `Float64`s. `triangulate` takes the points and their weights:

```julia
using RegularTriangulations

points = [Tuple(rand(3)) for _ in 1:1000]
weights = 0.01 .* rand(1000)
T = triangulate(points, weights)

tetrahedra(T)       # quadruples of point numbers
T.hidden[1:1000]    # points with an empty power cell
```

Without weights, `triangulate(points)` gives the Delaunay triangulation, the dual of the Voronoi diagram:

```julia
T = triangulate(points)
cell_volumes(T)                      # Inf for the unbounded cells on the outside
power_cell(T, VertexIndex(T), 1)     # the faces of one cell
```

For a lattice of ``N^3`` points in a periodic box of size ``L``, `periodic_triangulation` takes the weights as an array, and a length ``s`` that bounds their gradient, ``|\nabla w| \le 2s``. With `box_triangulation`, the lattice is not repeated periodically.

```julia
box = LatticeBox(32, 1.0)
x = (0:31) ./ 32
w = [0.02 * cospi(2x) * cospi(2y) * cospi(2z) for x in x, y in x, z in x]
P = periodic_triangulation(box, w, 0.02π)

P.tetrahedra                       # quadruples of lattice indices
power_vertex(P, P.tetrahedra[1])   # the vertex of the power diagram
P.neighbours[1]                    # the tetrahedra across its four faces
```

The functions of the [Navigation](@ref) chapter work for both kinds of triangulation. For instance, the faces of the power diagram are dual to the edges of the triangulation, and their corners are dual to the cells around the edge:

```julia
foreach_edge(P) do a, b, ring, closed
    polygon = [power_vertex(P, c) for c in ring]
end

index = VertexIndex(P)
cells_around(P, index, (0, 0, 0))        # all cells with this vertex
vertex_neighbours(P, index, (0, 0, 0))   # the vertices that share an edge with it
```

The module
----------

This project uses Entangled: the code in `src` and `test` is generated from these pages.

```julia
#| file: src/RegularTriangulations.jl
module RegularTriangulations

using LinearAlgebra: norm, dot
using Random: Xoshiro, shuffle!

export orient, power_test, Triangulation, triangulate, tetrahedra, validate, orthocentre
export LatticeBox, PeriodicTriangulation, periodic_triangulation, box_triangulation, power_vertex
export face_neighbours
export Cell, cell, cells, is_far, neighbour, canonical, edge_ring, foreach_edge, foreach_triangle
export VertexIndex, cells_around, vertex_neighbours
export foreach_face, PowerCell, power_cell, cell_volume, cell_volumes

const Point = NTuple{3,Float64}

<<predicates>>
<<structure>>
<<locate>>
<<insert>>
<<validate>>
<<periodic>>
<<navigation>>
<<voronoi>>

end
```

Each chapter has its own test file; the test runner includes them all.

```julia
#| file: test/runtests.jl
using Test

@testset "RegularTriangulations" begin
    include("predicates.jl")
    include("triangulation.jl")
    include("periodic.jl")
    include("navigation.jl")
    include("voronoi.jl")
    include("tutorial.jl")
end
```
