Example: a slice of a power diagram
===================================

The triangulation contains everything we need to draw the power diagram. Each vertex of the diagram is the orthocentre of a tetrahedron, and each face is a convex polygon, dual to an edge of the triangulation: its corners are the orthocentres of the cells around the edge, which we get in order from `foreach_edge` (see [Navigation](@ref)).

To draw a slice, we cut the diagram with a plane ``x_3 = z``, which cuts a face in a line segment. The ends of the segment are the points where the plane cuts the sides of the polygon. Since the polygon is convex, there are either two of these or none. The rings include the cells with a far vertex, so the cells on the outside, which are unbounded, are drawn too.

We take random points in the unit cube with random weights. The circles are the cuts of the plane through the spheres around the points, with squared radius ``w``. Where the circles of two neighbouring cells intersect, the line between the cells runs through the intersections, since both power distances are zero there. The open circles belong to points that are hidden: their spheres are covered by those of their neighbours.

```julia
#| file: docs/scripts/power_diagram.jl
#| classes: [task]
#| creates: [docs/src/fig/power_diagram.svg]
#| requires: [src/RegularTriangulations.jl]
#| collect: figures
#| description: Plot a slice of a power diagram
using RegularTriangulations
using Random
using CairoMakie

rng = Xoshiro(1)
n, z = 400, 0.5
points = [Tuple(rand(rng, 3)) for _ in 1:n]
weights = 0.02 .* rand(rng, n) .^ 2
T = triangulate(points, weights)

# cut the faces of the diagram with the plane
segments = NTuple{2,Point2f}[]
foreach_edge(T) do a, b, ring, closed
    polygon = [power_vertex(T, c) for c in ring]
    cuts = Point2f[]
    for (p, q) in zip(polygon, circshift(polygon, -1))
        (p[3] < z) == (q[3] < z) && continue
        x = p .+ (z - p[3]) / (q[3] - p[3]) .* (q .- p)
        push!(cuts, Point2f(x[1], x[2]))
    end
    length(cuts) == 2 && push!(segments, (cuts[1], cuts[2]))
end

in_slice = [i for i in 1:n if weights[i] > (points[i][3] - z)^2]
circle(i) = Circle(Point2f(points[i][1], points[i][2]), sqrt(weights[i] - (points[i][3] - z)^2))
visible = filter(i -> !T.hidden[i], in_slice)
hidden = filter(i -> T.hidden[i], in_slice)

fig = Figure(size = (700, 700))
ax = Axis(fig[1, 1], aspect = DataAspect(), xlabel = "x₁", ylabel = "x₂",
          title = "Power diagram of $n points, slice at x₃ = $z")
poly!(ax, circle.(visible), color = (:steelblue, 0.25), strokecolor = :steelblue, strokewidth = 0.5)
poly!(ax, circle.(hidden), color = :transparent, strokecolor = :crimson, strokewidth = 1)
linesegments!(ax, segments, color = :black, linewidth = 1.5)
limits!(ax, 0, 1, 0, 1)

mkpath("docs/src/fig")
save("docs/src/fig/power_diagram.svg", fig)
```

![Slice of a power diagram, with the spheres of the points.](fig/power_diagram.svg)
