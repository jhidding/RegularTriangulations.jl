Tutorial
========

This tutorial goes from a handful of points to the power diagram of a periodic box, in four steps: Delaunay triangulations and Voronoi cells, navigation, weights, and periodic lattices. The later chapters explain how it all works; here we only use it. You can paste the code blocks into the Julia REPL one after the other.

Delaunay triangulations
-----------------------

Points are tuples of three `Float64`s. We scatter some in the unit cube, and triangulate them:

```julia
#| id: tutorial
using RegularTriangulations
using Random

rng = Xoshiro(42)
n = 500
points = [Tuple(rand(rng, 3)) for _ in 1:n]
T = triangulate(points)
```

This is the *Delaunay triangulation*. It fills the convex hull of the points with tetrahedra, such that the sphere through the four corners of a tetrahedron never has another point inside. That makes the tetrahedra connect points that are close together. We get them as quadruples of point numbers:

```julia
#| id: tutorial
tets = tetrahedra(T)
corners = map(v -> points[v], tets[1])
```

The centre of the sphere through the corners comes from `orthocentre`, together with its squared radius. The function also takes the weights of the corners, which are zero for now. For any tetrahedron, all other points are at least as far from the centre as the corners:

```julia
#| id: tutorial
centre, r² = orthocentre(corners, (0.0, 0.0, 0.0, 0.0))
distance²(x, y) = sum(abs2, x .- y)
closest = minimum(v -> distance²(centre, points[v]), 1:n)   # equal to r², up to rounding
```

The Voronoi tessellation
------------------------

The *Voronoi cell* of a point is the part of space that is closer to it than to any other point. Together the cells form the *Voronoi tessellation*, and it is the *dual* of the triangulation. Everything in the one has a counterpart in the other:

| triangulation | Voronoi tessellation |
|:--|:--|
| a point | a cell |
| an edge ``ab`` | the face between the cells of ``a`` and ``b`` |
| a triangle | an edge, where three cells meet |
| a tetrahedron | a corner, where four cells meet: the centre of the sphere |

So we do not need to compute the tessellation separately: it can be read off from the triangulation. We take the point closest to the middle of the cube, and look at its cell. To find the tetrahedra around a point we need a `VertexIndex`, which we make once:

```julia
#| id: tutorial
index = VertexIndex(T)
v = argmin(v -> distance²(points[v], (0.5, 0.5, 0.5)), 1:n)
c = power_cell(T, index, v)

c.neighbours      # the points whose cells touch this one
c.faces[1]        # the corners of the face shared with c.neighbours[1]
cell_volume(c)
```

The name `power_cell` will make sense once we add weights; without weights, it is the Voronoi cell.

![A Voronoi cell, with the edges of the triangulation to its neighbours.](fig/tutorial_cell.png)

For the volumes of all cells there is a function that does not construct them one by one. The cells on the outside go on forever, so their volume is infinite:

```julia
#| id: tutorial
volumes = cell_volumes(T)
bounded = filter(isfinite, volumes)
```

The inverse of the volume is an estimate of the density of points, see the example in [Voronoi cells](@ref).

Finding your way
----------------

So far we asked for things by point number. For many applications we want to *move* through the triangulation instead. The simplest way is from point to point, with `vertex_neighbours`. As an example, we look for the point closest to a position ``\mathbf{x}``, without looking at all points. We start anywhere, and keep stepping to the neighbour that is closest to ``\mathbf{x}``:

```julia
#| id: tutorial
function walk(distance, T, index, v)
    while true
        w = argmin(distance, vertex_neighbours(T, index, v))
        distance(w) < distance(v) || return v
        v = w
    end
end

x = (0.2, 0.7, 0.4)
found = walk(v -> distance²(x, points[v]), T, index, 1)
```

This cannot get stuck. If ``\mathbf{x}`` is not in the cell of ``v``, then it lies on the wrong side of one of the faces of that cell, and the point on the other side of that face is closer. So when no neighbour is closer, we have arrived.

### From tetrahedron to tetrahedron

The basic step is smaller: from a tetrahedron to the next, across one of its faces. Our position is a `Cell`, a tetrahedron with its number and its vertices. (Take care: this is a cell of the triangulation, not of the Voronoi tessellation.) The function `neighbour` steps across the face *opposite* the vertex that we name by its place, from 1 to 4:

```julia
#| id: tutorial
here = cells_around(T, index, v)[1]
there = neighbour(T, here, 1)
intersect(here.vertices, there.vertices)   # the three vertices of the shared face
```

On the outside, the triangulation is enclosed by four extra points far away, so there is always a next cell. The function `is_far` tells which cells have such a far vertex. To go through all cells, use `cells`:

```julia
#| id: tutorial
count(c -> !is_far(T, c), cells(T)) == length(tets)
```

### Around an edge

The most useful walk is around an edge. The tetrahedra around the edge ``ab`` form a ring, and the centres of their spheres are the corners of the face between the cells of ``a`` and ``b``, in the right order:

```julia
#| id: tutorial
a, b = v, c.neighbours[1]
ring, closed = edge_ring(T, index, a, b)
polygon = [power_vertex(T, d) for d in ring]
```

These are the same corners as those of `c.faces[1]`, though they may start at a different one, or go the other way around.

### All edges and triangles

The functions `foreach_edge` and `foreach_triangle` visit every edge and every triangle once, and hand us the cells around it. Here we collect the lengths of the edges of the Voronoi tessellation, which run between the centres on either side of a triangle. We leave out the triangles on the convex hull, where one of the two cells is far:

```julia
#| id: tutorial
lengths = Float64[]
foreach_triangle(T) do triangle, c, d
    (is_far(T, c) || is_far(T, d)) && return
    push!(lengths, sqrt(distance²(power_vertex(T, c), power_vertex(T, d))))
end
```

For the faces of the Voronoi tessellation there is `foreach_face`, which is `foreach_edge` with the polygon already made. With it we can draw a slice through the tessellation. The plane ``x_3 = z`` cuts a face in a line segment, of which the ends lie where the plane cuts two sides of the polygon:

```julia
#| id: tutorial
function cut(polygon, z)
    ends = NTuple{2,Float64}[]
    for (p, q) in zip(polygon, circshift(polygon, -1))
        (p[3] < z) == (q[3] < z) && continue
        x = p .+ (z - p[3]) / (q[3] - p[3]) .* (q .- p)
        push!(ends, (x[1], x[2]))
    end
    return ends   # two points, or none
end

function slice(T, z)
    segments = NTuple{2,Float64}[]
    foreach_face(T) do a, b, polygon, bounded
        append!(segments, cut(polygon, z))
    end
    return segments
end

voronoi_slice = slice(T, 0.5)
```

The result is on the left in the figure of the next section. Often only some of the edges matter, for instance the long ones. All these functions take a `select` function, which decides from the vertices alone, before any walking is done:

```julia
#| id: tutorial
long = Tuple{Int,Int}[]
foreach_edge(T; select = (a, b) -> distance²(points[a], points[b]) > 0.2^2) do a, b, ring, closed
    push!(long, (a, b))
end
```

One warning: the vectors `ring` and `polygon` that these functions hand us are reused for the next edge. If you want to keep one, store a `copy`.

Adding weights
--------------

Now we give every point a weight, and pass the weights to `triangulate`:

```julia
#| id: tutorial
weights = 0.03 .* rand(rng, n) .^ 2
Tw = triangulate(points, weights)
index_w = VertexIndex(Tw)
```

Instead of the squared distance to a point, we now use the *power distance*, ``|\mathbf{x} - \mathbf{q}|^2 - w``. A point with a larger weight wins more space from its neighbours. The cells are now *power cells*, together they form the *power diagram*, and the dual is called the *regular triangulation*. The faces between the cells are still flat, and everything that we did above still works:

```julia
#| id: tutorial
power_volumes = cell_volumes(Tw)
power_slice = slice(Tw, 0.5)
```

![The same points without weights, and with weights.](fig/tutorial_weights.svg)

It is only the differences between the weights that count: adding the same number to all of them changes nothing. If all weights are equal, we are back at the Delaunay triangulation.

There is one thing that does not happen without weights. A point can lose all of its space to its neighbours. Such a point is *hidden*: it is not a vertex of the triangulation, its cell is empty, and it has no neighbours. The triangulation keeps a list of flags:

```julia
#| id: tutorial
hidden = findall(Tw.hidden[1:n])
all(v -> isempty(cells_around(Tw, index_w, v)), hidden)
```

Two other things to be aware of are that a point may lie outside its own cell, and that the walk to the closest point must start at a visible point. Apart from that, the walk works as before, if we give it the power distance. It then finds the cell that ``\mathbf{x}`` is in:

```julia
#| id: tutorial
start = findfirst(!, Tw.hidden)
found_w = walk(v -> distance²(x, points[v]) - weights[v], Tw, index_w, start)
```

Periodic boxes
--------------

In a simulation, the points are often a lattice in a periodic box, with weights that are given by a smooth function. A periodic box has no outside, so there are no unbounded cells. We describe the lattice by the number of points along each side and the size of the box:

```julia
#| id: tutorial
N, L = 32, 1.0
box = LatticeBox(N, L)
```

The points are at ``\mathbf{j}\,L/N``, where the *lattice index* ``\mathbf{j}`` is a triple of integers that starts at `(0, 0, 0)`. The weights are an ``N \times N \times N`` array. For these we take a sum of random waves that fit in the box:

```julia
#| id: tutorial
waves = [(Tuple(rand(rng, -2:2, 3)), rand(rng)) for _ in 1:20]
wave_sum(x) = sum(cospi(2 * (sum(m .* x) + phase)) for (m, phase) in waves)
W = [wave_sum((i, j, k) ./ N) for i in 0:N-1, j in 0:N-1, k in 0:N-1]
```

The function `periodic_triangulation` takes the box, the weights, and one more number. To triangulate the box, it has to add copies of the points around it, and to know how many, it needs a bound ``s`` on how fast the weights vary: ``|\nabla w| \le 2s``. The gradient of a wave ``\cos(2\pi\,\mathbf{m}\cdot\mathbf{x})`` is at most ``2\pi|\mathbf{m}|``, so for the sum of the waves we have

```julia
#| id: tutorial
s = sum(π * sqrt(sum(abs2, m)) for (m, _) in waves)

weak, strong = 0.0004, 0.004
P₁ = periodic_triangulation(box, weak .* W, weak * s)
P₂ = periodic_triangulation(box, strong .* W, strong * s)
```

If you do not know a good bound, it is safe to take it too large. That costs time, but only up to a point: no more than about half a box of copies is ever needed on each side.

![A slice of the power diagram for weak and for strong weights.](fig/tutorial_periodic.png)

With weak weights we still recognise the lattice, with its cells pushed around. With strong weights, more than half of the points are hidden. Where a whole region of points is hidden, the points on either side of it become neighbours, and share a face. In the figure, we draw a face thicker and in red if it lies between points that are more than two lattice spacings apart. These are the walls between the larger cells of a foam-like structure. In cosmology, this is the *adhesion model* of the cosmic web, and the weights grow with time.

### The same tools

A vertex of a periodic triangulation is a lattice index rather than a point number. Otherwise, the functions are the same:

```julia
#| id: tutorial
index_p = VertexIndex(P₂)
periodic_volumes = cell_volumes(P₂)     # an N × N × N array
sum(periodic_volumes)                   # the volume of the box
count(P₂.hidden) / N^3                  # the fraction of hidden points
```

The arrays start counting at one, so the volume of the cell of ``\mathbf{j}`` is `periodic_volumes[(j .+ 1)...]`.

The only thing that is new is what happens at the sides of the box. The indices that we get are *unwrapped*: if a tetrahedron sticks out of the box on the right, it has vertices with an index of ``N`` or more, instead of small ones on the left. So we can always compute positions as `j .* (L / N)`, without thinking about the periodicity. We only need to wrap an index to look something up in an array. The walk shows both:

```julia
#| id: tutorial
wrap(j) = mod.(j, N) .+ 1
power_distance(x, j) = distance²(x, j .* (L / N)) - strong * W[wrap(j)...]

start_p = Tuple(findfirst(!, P₂.hidden)) .- 1
y = (1.9, -0.3, 0.5)                    # outside the box
found_p = walk(j -> power_distance(y, j), P₂, index_p, start_p)
```

The walk crosses the sides of the box without noticing, and ends at the copy of a lattice point that has ``\mathbf{y}`` in its cell. The functions that visit every edge, triangle or face visit only one of its copies. Here we compute which part of the area of all faces is in the long ones:

```julia
#| id: tutorial
function face_area(polygon)
    cross(a, b) = (a[2] * b[3] - a[3] * b[2], a[3] * b[1] - a[1] * b[3], a[1] * b[2] - a[2] * b[1])
    triangles = (cross(polygon[i] .- polygon[1], polygon[i + 1] .- polygon[1]) for i in 2:length(polygon)-1)
    return sqrt(sum(abs2, reduce((a, b) -> a .+ b, triangles))) / 2
end

function total_area(P; select = (a, b) -> true)
    areas = Float64[]
    foreach_face((a, b, polygon, bounded) -> push!(areas, face_area(polygon)), P; select)
    return sum(areas)
end

is_long(a, b) = distance²(a, b) > 2^2
total_area(P₂; select = is_long) / total_area(P₂)
```

If your lattice is not periodic, use `box_triangulation(box, w)`. It has no copies and no far vertices, so cells on the outside may have no neighbour, and the ring around an edge may be open. Points that are not on a lattice can only be triangulated without periodicity.

Where to go next
----------------

- [Navigation](@ref) and [Voronoi cells](@ref) have all functions that we used here, with their details.
- [Predicates](@ref) and [Triangulation](@ref) explain the algorithm, and why the result can be trusted for degenerate input such as a lattice.
- [Periodic triangulations](@ref) explains the margin of copies, and how to use several threads for large boxes.

The figures
-----------

The script for the figures runs all code blocks of this tutorial, and then draws the results.

```julia
#| file: docs/scripts/tutorial.jl
#| classes: [task]
#| creates:
#|   - docs/src/fig/tutorial_cell.png
#|   - docs/src/fig/tutorial_weights.svg
#|   - docs/src/fig/tutorial_periodic.png
#| requires: [src/RegularTriangulations.jl]
#| collect: figures
#| description: Plot the figures of the tutorial
using CairoMakie

<<tutorial>>

mkpath("docs/src/fig")
<<tutorial-figures>>
```

The cell in the middle of the cube, with its neighbours:

```julia
#| id: tutorial-figures
let fig = Figure(size = (640, 560), figure_padding = (50, 20, 20, 20))
    ax = Axis3(fig[1, 1], aspect = :data, title = "Voronoi cell with $(length(c.neighbours)) neighbours",
               xlabel = "x₁", ylabel = "x₂", zlabel = "x₃")
    for w in c.neighbours
        lines!(ax, [Point3f(c.site), Point3f(points[w])], color = (:gray, 0.6), linewidth = 1)
    end
    for face in c.faces
        fan = [i + k for i in 1:length(face)-2, k in (0, 1, 2)]
        fan[:, 1] .= 1
        mesh!(ax, Point3f.(face), fan, color = (:steelblue, 0.15), transparency = true, shading = NoShading)
        lines!(ax, Point3f.([face; face[1:1]]), color = :steelblue, linewidth = 2)
    end
    scatter!(ax, [Point3f(points[w]) for w in c.neighbours], color = :black, markersize = 8)
    scatter!(ax, [Point3f(c.site)], color = :crimson, markersize = 14)
    save("docs/src/fig/tutorial_cell.png", fig, px_per_unit = 2)
end
```

The slices with and without weights:

```julia
#| id: tutorial-figures
let fig = Figure(size = (1000, 520))
    for (i, (segments, title)) in enumerate(((voronoi_slice, "Voronoi tessellation"), (power_slice, "Power diagram")))
        ax = Axis(fig[1, i], aspect = DataAspect(), xlabel = "x₁", ylabel = "x₂", title = "$title, slice at x₃ = 0.5")
        linesegments!(ax, Point2f.(segments), color = :black, linewidth = 1.2)
        limits!(ax, 0, 1, 0, 1)
    end
    save("docs/src/fig/tutorial_weights.svg", fig)
end
```

For the periodic box we draw a bit more than one period, with the box itself outlined. Each face is given once, so we also try its copies in the neighbouring boxes.

```julia
#| id: tutorial-figures
function periodic_slice(P, z; select = (a, b) -> true)
    segments = Point2f[]
    foreach_face(P; select) do a, b, polygon, bounded
        for k in -2:2
            ends = cut(polygon, z + k * L)
            for i in -2:2, j in -2:2
                append!(segments, [Point2f(p .+ (i, j) .* L) for p in ends])
            end
        end
    end
    lo, hi = -0.2L, 1.2L
    visible = [i for i in 1:2:length(segments) if
               all(a -> max(segments[i][a], segments[i + 1][a]) > lo && min(segments[i][a], segments[i + 1][a]) < hi, 1:2)]
    return [segments[k] for i in visible for k in (i, i + 1)]
end

let fig = Figure(size = (1000, 520)), z = 0.51
    for (i, (P, title)) in enumerate(((P₁, "Weak weights"), (P₂, "Strong weights")))
        ax = Axis(fig[1, i], aspect = DataAspect(), xlabel = "x₁", ylabel = "x₂", title = "$title, slice at x₃ = $z")
        linesegments!(ax, periodic_slice(P, z; select = !is_long), color = :gray40, linewidth = 0.4)
        linesegments!(ax, periodic_slice(P, z; select = is_long), color = :crimson, linewidth = 1.8)
        poly!(ax, Rect2f(0, 0, L, L), color = :transparent, strokecolor = :steelblue, strokewidth = 2)
        limits!(ax, -0.2, 1.2, -0.2, 1.2)
    end
    save("docs/src/fig/tutorial_periodic.png", fig, px_per_unit = 2)
end
```

Tests
-----

The test runs the same code blocks, and checks what the text says about them.

```julia
#| file: test/tutorial.jl
module Tutorial

using Test

<<tutorial>>

@testset "Tutorial" begin
    # Delaunay triangulation and Voronoi cells
    @test closest ≈ r²
    @test c.bounded && cell_volume(c) ≈ volumes[v]
    @test 0 < length(bounded) < n
    # navigation
    @test found == argmin(v -> distance²(x, points[v]), 1:n)
    @test length(intersect(here.vertices, there.vertices)) == 3
    @test count(c -> !is_far(T, c), cells(T)) == length(tets)
    @test closed && Set(polygon) == Set(c.faces[1])
    @test !isempty(lengths) && !isempty(long)
    @test iseven(length(voronoi_slice))
    # weights
    @test !isempty(hidden) && all(v -> isempty(cells_around(Tw, index_w, v)), hidden)
    @test all(iszero, power_volumes[hidden])
    @test found_w == argmin(v -> distance²(x, points[v]) - weights[v], 1:n)
    @test Set(Set.(tetrahedra(triangulate(points, fill(0.7, n))))) == Set(Set.(tets))
    # periodic boxes
    @test sum(periodic_volumes) ≈ L^3
    @test count(P₁.hidden) < count(P₂.hidden)
    copies = [Tuple(I) .- 1 .+ N .* shift for I in CartesianIndices(W) for shift in Iterators.product(0:2, -2:1, -1:1)]
    @test found_p == argmin(j -> power_distance(y, j), copies)
    @test 0 < total_area(P₂; select = is_long) < total_area(P₂)
end

end
```
