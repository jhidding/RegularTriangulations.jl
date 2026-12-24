# ~/~ begin <<docs/src/example.md#docs/scripts/power_diagram.jl>>[init]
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
# ~/~ end
