# ~/~ begin <<docs/src/voronoi.md#docs/scripts/voronoi_density.jl>>[init]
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
# ~/~ end
