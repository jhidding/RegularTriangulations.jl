Example: a slice of a power diagram
===================================

The triangulation contains everything we need to draw the power diagram. Each vertex of the diagram is the orthocentre of a tetrahedron, and each edge of the diagram is the dual of a triangle: it runs between the orthocentres of the two tetrahedra that share the triangle. The faces of the diagram are convex polygons, dual to the edges of the triangulation.

To draw a slice, we cut the diagram with a plane ``x_3 = z``. The plane cuts an edge of the diagram in a point, if the orthocentres at its ends lie on either side, and it cuts a face in a line segment. So for each edge of the triangulation, we collect the points where the plane cuts the edges of the dual face. Since the face is convex, there are either two of these, the ends of the segment, or none. We include the tetrahedra with a far vertex, so that the cells on the outside, which are unbounded, are drawn too.

We take random points in the unit cube with random weights. The circles are the cuts of the plane through the spheres around the points, with squared radius ``w``. Where the circles of two neighbouring cells intersect, the line between the cells runs through the intersections, since both power distances are zero there. The open circles belong to points that are hidden: their spheres are covered by those of their neighbours.

```julia
#| file: docs/scripts/power_diagram.jl
#| classes: [task]
#| creates: [docs/src/fig/power_diagram.svg]
#| requires: [src/RegularTriangulations.jl]
#| collect: figures
#| description: Plot a slice of a power diagram
using RegularTriangulations
using RegularTriangulations: point, weight
using Random
using CairoMakie

rng = Xoshiro(1)
n, z = 400, 0.5
points = [Tuple(rand(rng, 3)) for _ in 1:n]
weights = 0.02 .* rand(rng, n) .^ 2
T = triangulate(points, weights)

# the orthocentres on either side of each triangle
duals = Dict{NTuple{3,Int},Vector{NTuple{3,Float64}}}()
for tet in tetrahedra(T; far = true)
    c, _ = orthocentre(map(v -> point(T, v), tet), map(v -> weight(T, v), tet))
    for k in 1:4
        face = Tuple(sort([Int(tet[j]) for j in 1:4 if j != k]))
        push!(get!(duals, face, []), c)
    end
end

# cut the edges of the diagram, and collect the cuts per edge of the triangulation
cuts = Dict{NTuple{2,Int},Vector{Point2f}}()
for ((a, b, c), ends) in duals
    length(ends) == 2 || continue
    p, q = ends
    (p[3] < z) == (q[3] < z) && continue
    x = p .+ (z - p[3]) / (q[3] - p[3]) .* (q .- p)
    for edge in ((a, b), (a, c), (b, c))
        push!(get!(cuts, edge, []), Point2f(x[1], x[2]))
    end
end
segments = [(s[1], s[2]) for s in values(cuts) if length(s) == 2]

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
