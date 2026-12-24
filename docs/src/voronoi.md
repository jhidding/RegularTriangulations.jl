Voronoi cells
=============

The dual of a triangulation without weights is the *Voronoi diagram*: the cell of a point is the part of space that is closer to it than to any other point. With weights, it is the power diagram. All the pieces are in the triangulation, and with the steps of the [Navigation](@ref) chapter we can put the cells together. The functions in this chapter work for points with and without weights, and for periodic lattices.

```julia
#| id: voronoi
<<voronoi-faces>>
<<voronoi-cells>>
<<voronoi-volumes>>
```

Faces
-----

The face between the cells of ``\mathbf{a}`` and ``\mathbf{b}`` is dual to the edge ``\mathbf{ab}``, and its corners are the orthocentres of the cells around that edge, in order. We orient the corners such that they go counterclockwise when seen from ``\mathbf{b}``. For this we use the *area vector* of the polygon, which has the area as its length and is perpendicular to the face: it must point from ``\mathbf{a}`` to ``\mathbf{b}``.

The cells of points on the outside of a `Triangulation` are unbounded. In the triangulation, they are closed off by the four far vertices, at more than ten times the size of the point set. So a face that has a corner at a cell with a far vertex is not bounded, and that corner is not a real one: it only tells in which direction the face continues. All other corners are exact, up to rounding. In rare cases, a cell that is bounded but reaches as far out as that is counted as unbounded.

```julia
#| id: voronoi-faces
# the position of a vertex
point(P::PeriodicTriangulation, v) = lattice_point(P.box, v)

cross3(a, b) = (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])

"The area of a polygon, as a vector in the direction of its normal."
function area_vector(polygon)
    A = (0.0, 0.0, 0.0)
    for i in 2:length(polygon)-1
        A = A .+ cross3(polygon[i] .- polygon[1], polygon[i + 1] .- polygon[1])
    end
    return A ./ 2
end

# put the corners of the face dual to `ab` in `polygon`; true if the face is bounded
function face_polygon!(polygon, T, ring, closed, a, b)
    empty!(polygon)
    bounded = closed
    for c in ring
        push!(polygon, power_vertex(T, c))
        bounded &= !is_far(T, c)
    end
    dot(area_vector(polygon), point(T, b) .- point(T, a)) < 0 && reverse!(polygon)
    return bounded
end

"""
    foreach_face(f, T; select = (a, b) -> true)

Call `f(a, b, polygon, bounded)` for every face of the Voronoi or power diagram,
between the cells of `a` and `b`, for which `select(a, b)` is true. The vector
`polygon` has the positions of the corners, counterclockwise when seen from `b`.
It is reused: copy it to keep it.

If a face is not `bounded`, some of its corners are missing or stand for a
direction in which the face continues to infinity.
"""
function foreach_face(f, T; select = (a, b) -> true)
    polygon = Point[]
    foreach_edge(T; select) do a, b, ring, closed
        bounded = face_polygon!(polygon, T, ring, closed, a, b)
        f(a, b, polygon, bounded)
    end
end
```

A single cell
-------------

For a single cell, we go through the neighbours of the point, and walk around each edge. We need a `VertexIndex` to find the first tetrahedron.

```julia
#| id: voronoi-cells
"""
    PowerCell

A cell of the Voronoi or power diagram, from [`power_cell`](@ref): the position of
its point `site`, the `neighbours` with which it shares a face, the corners of
these `faces`, counterclockwise when seen from outside, and whether the cell is
`bounded`. A hidden point has a cell without faces.
"""
struct PowerCell{V}
    site::Point
    neighbours::Vector{V}
    faces::Vector{Vector{Point}}
    bounded::Bool
end

"""
    power_cell(T, index::VertexIndex, v)

The cell of the point `v` in the Voronoi or power diagram, see [`PowerCell`](@ref).
In a periodic triangulation, `v` can be any copy of a lattice point.
"""
function power_cell(T, index::VertexIndex, v)
    V = vertex_type(T)
    neighbours, faces = V[], Vector{Point}[]
    around = cells_around(T, index, v)
    bounded = !any(c -> is_far(T, c), around)
    ring = Cell{V}[]
    seen = Set{V}()
    for c in around, w in c.vertices
        (w == v || is_far(T, w) || w in seen) && continue
        push!(seen, w)
        closed = walk_ring!(ring, T, c, v, w)::Bool
        polygon = Point[]
        bounded &= face_polygon!(polygon, T, ring, closed, v, w)
        push!(neighbours, w)
        push!(faces, polygon)
    end
    return PowerCell{V}(point(T, v), neighbours, faces, bounded)
end
```

Volumes
-------

A convex cell is the union of the pyramids that have a face as their base and the point ``\mathbf{q}`` as their top. If ``\mathbf{A}`` is the outward area vector of a face, and ``\mathbf{p}`` any point on it, the volume of the pyramid is ``\mathbf{A}\cdot(\mathbf{p} - \mathbf{q}) / 3``. With weights, the point can lie outside its own cell. The volume of some pyramids is then negative, and the sum is still correct.

To compute the volumes of all cells, we do not need to construct any of them. We go through the faces once, and add the pyramids on both sides to the volumes of the two cells. In a periodic lattice, a cell may share a face with a copy of itself; then it gets both pyramids, as it should.

```julia
#| id: voronoi-volumes
"""
    cell_volume(c::PowerCell)

The volume of a cell: infinite if it is unbounded, and zero for a hidden point.
"""
cell_volume(c::PowerCell) =
    c.bounded ? sum(p -> dot(area_vector(p), p[1] .- c.site), c.faces; init = 0.0) / 3 : Inf

# where the volume of `v` is stored
slot(::Triangulation, v) = v
slot(P::PeriodicTriangulation, v) = CartesianIndex(mod.(v, P.box.N) .+ 1)

"""
    cell_volumes(T)

The volumes of all cells of the Voronoi or power diagram: a vector for a
`Triangulation`, and an `N × N × N` array for a `PeriodicTriangulation`. Unbounded
cells have an infinite volume, and hidden points have volume zero.
"""
function cell_volumes(T)
    volumes = empty_volumes(T)
    foreach_face(T) do a, b, polygon, bounded
        i, j = slot(T, a), slot(T, b)
        if bounded
            A = area_vector(polygon)
            volumes[i] += dot(A, polygon[1] .- point(T, a)) / 3
            volumes[j] += dot(A, point(T, b) .- polygon[1]) / 3
        else
            volumes[i] = volumes[j] = Inf
        end
    end
    return volumes
end

empty_volumes(P::PeriodicTriangulation) = zeros(size(P.weights))
function empty_volumes(T::Triangulation)
    visible = [!T.hidden[v] for v in 1:npoints(T)]
    # a single point has all of space, but no faces
    return count(visible) == 1 ? ifelse.(visible, Inf, 0.0) : zeros(npoints(T))
end
```

Example: density of a point set
-------------------------------

The inverse of the volume of its Voronoi cell is a simple estimate of the density at each point. It has no smoothing length: the cells are small where the points are close together. Here we take a uniform background with two clusters of points, and draw the cells in the slice ``x_3 = 1/2``, coloured by density relative to the mean. The unbounded cells on the outside are white.

To cut a cell with the plane, we collect the points where the plane cuts the sides of its faces. The cut is a convex polygon, so we get its corners in order by sorting them by angle around their mean.

```julia
#| file: docs/scripts/voronoi_density.jl
#| classes: [task]
#| creates: [docs/src/fig/voronoi_density.svg]
#| requires: [src/RegularTriangulations.jl]
#| collect: figures
#| description: Plot a slice of a Voronoi diagram, coloured by density
using RegularTriangulations
using Random
using CairoMakie

rng = Xoshiro(3)
z = 0.5
cluster(n, centre, σ) = [centre .+ σ .* Tuple(randn(rng, 3)) for _ in 1:n]
points = [[Tuple(rand(rng, 3)) for _ in 1:3000];
          cluster(1500, (0.3, 0.35, 0.5), 0.06);
          cluster(1500, (0.7, 0.65, 0.5), 0.1)]
T = triangulate(points)
index = VertexIndex(T)

"The polygon in which the plane x₃ = z cuts a cell."
function cut(cell, z)
    corners = Point2f[]
    for face in cell.faces, (p, q) in zip(face, circshift(face, -1))
        (p[3] < z) == (q[3] < z) && continue
        x = p .+ (z - p[3]) / (q[3] - p[3]) .* (q .- p)
        push!(corners, Point2f(x[1], x[2]))
    end
    isempty(corners) && return corners
    centre = sum(corners) / length(corners)
    return sort(corners, by = x -> atan(x[2] - centre[2], x[1] - centre[1]))
end

polygons, densities = Vector{Point2f}[], Float64[]
for v in eachindex(points)
    cell = power_cell(T, index, v)
    cell.bounded || continue
    polygon = cut(cell, z)
    length(polygon) < 3 && continue
    push!(polygons, polygon)
    push!(densities, 1 / (cell_volume(cell) * length(points)))
end

fig = Figure(size = (780, 700))
ax = Axis(fig[1, 1], aspect = DataAspect(), xlabel = "x₁", ylabel = "x₂",
          title = "Voronoi cells of $(length(points)) points, slice at x₃ = $z")
plot = poly!(ax, polygons, color = densities, colorscale = log10, colormap = :viridis,
             colorrange = (0.1, 100), strokecolor = :white, strokewidth = 0.5)
Colorbar(fig[1, 2], plot, label = "density / mean density")
limits!(ax, 0, 1, 0, 1)

mkpath("docs/src/fig")
save("docs/src/fig/voronoi_density.svg", fig)
```

![Slice of a Voronoi diagram, coloured by the inverse of the volume of the cells.](fig/voronoi_density.svg)

Tests
-----

```julia
#| file: test/voronoi.jl
using Test
using Random
using LinearAlgebra: dot
using RegularTriangulations
using RegularTriangulations: RegularTriangulations as RT

@testset "Voronoi cells" begin
    <<test-voronoi>>
end
```

A lattice without weights has cubes as its cells, except on the outside, where they are unbounded. We also rotate the lattice, so that it is no longer exactly degenerate, and the triangulation has many nearly flat tetrahedra. The volumes should not notice.

```julia
#| id: test-voronoi
@testset "Cubes" begin
    turn((x, y, z)) = (cos(0.3) * x - sin(0.3) * y, sin(0.3) * x + cos(0.3) * y, z)
    tilt((x, y, z)) = (x, cos(0.3) * y - sin(0.3) * z, sin(0.3) * y + cos(0.3) * z)
    lattice = [(0.1i, 0.1j, 0.1k) for i in 0:5, j in 0:5, k in 0:5]
    inside = [all(1 .<= Tuple(I) .- 1 .<= 4) for I in CartesianIndices(lattice)]
    for points in (vec(lattice), vec(tilt.(turn.(lattice))))
        T = triangulate(points)
        volumes = reshape(cell_volumes(T), size(lattice))
        @test all(v -> isapprox(v, 1e-3; rtol = 1e-8), volumes[inside])
        @test all(==(Inf), volumes[.!inside])
    end
end
```

In a periodic box, the volumes add up to that of the box, with or without hidden points. The cell of a copy of a point is a copy of its cell.

```julia
#| id: test-voronoi
@testset "Periodic lattices" begin
    N, L = 6, 12.0
    x = (0:N-1) ./ N
    Φ = [cospi(2x + 0.3) + cospi(2y + 4z) + cospi(2x - 2y + 0.7) for x in x, y in x, z in x]
    for w in (zeros(N, N, N), 2.0 .* Φ, 12.0 .* Φ)
        P = periodic_triangulation(LatticeBox(N, L), w, 0.0; margin = L / 2 + 4)
        volumes = cell_volumes(P)
        @test sum(volumes) ≈ L^3
        @test all(>=(-1e-9), volumes)
        @test all(iszero, volumes[P.hidden])
        index = VertexIndex(P)
        for I in CartesianIndices(w)
            c = power_cell(P, index, Tuple(I) .- 1 .+ (N, 0, -2N))
            @test c.bounded
            @test cell_volume(c) ≈ volumes[I] atol = 1e-8
        end
    end
end
```

For random points we check the definition: a corner of a cell is as close to its point as to its neighbours, and no point is closer. The faces are oriented outward, and the volumes from the faces are those of the single cells. As an independent check, we estimate the volumes with random positions: the fraction of these for which a point is the closest must agree with its volume.

```julia
#| id: test-voronoi
@testset "Random points" begin
    rng = Xoshiro(5)
    n = 200
    points = [Tuple(rand(rng, 3)) for _ in 1:n]
    for weights in (zeros(n), 0.02 .* rand(rng, n))
        T = iszero(weights) ? triangulate(points) : triangulate(points, weights)
        index = VertexIndex(T)
        volumes = cell_volumes(T)
        power(x, v) = sum(abs2, x .- points[v]) - weights[v]
        @test 0 < count(isfinite, volumes) < n
        @test iszero.(volumes) == T.hidden[1:n]
        for v in 1:n
            c = power_cell(T, index, v)
            @test c.site == points[v]
            @test Set(c.neighbours) == Set(vertex_neighbours(T, index, v))
            @test isfinite(volumes[v]) == c.bounded
            c.bounded || continue
            @test cell_volume(c) ≈ volumes[v]
            for (w, face) in zip(c.neighbours, c.faces)
                @test dot(RT.area_vector(face), points[w] .- points[v]) >= 0
                @test all(face) do x
                    p = power(x, v)
                    isapprox(p, power(x, w); atol = 1e-8) && all(u -> power(x, u) > p - 1e-8, 1:n)
                end
            end
        end
        # cells that lie within the unit cube, against random positions
        inside = [isfinite(volumes[v]) && !T.hidden[v] &&
                  all(face -> all(x -> all(0 .<= x .<= 1), face), power_cell(T, index, v).faces) for v in 1:n]
        m = 200_000
        hits = zeros(Int, n)
        for _ in 1:m
            x = Tuple(rand(rng, 3))
            hits[argmin(v -> power(x, v), 1:n)] += 1
        end
        @test count(inside) > 20
        @test all(v -> abs(hits[v] / m - volumes[v]) < 5 * sqrt(volumes[v] / m) + 1e-5, findall(inside))
    end
end
```

A single point has all of space, two points have half of it each, and of two points in the same place the first has nothing. The volumes do not allocate memory for every face, of which there are about 15,000 here.

```julia
#| id: test-voronoi
@testset "Few points, and allocations" begin
    a, b = (0.0, 0.0, 0.0), (1.0, 0.0, 0.0)
    @test cell_volumes(triangulate([a])) == [Inf]
    @test cell_volumes(triangulate([a, b])) == [Inf, Inf]
    @test cell_volumes(triangulate([a, a, b])) == [0.0, Inf, Inf]
    rng = Xoshiro(6)
    T = triangulate([Tuple(rand(rng, 3)) for _ in 1:2000])
    cell_volumes(T)
    @test @allocated(cell_volumes(T)) < 400_000
end
```
