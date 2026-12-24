# ~/~ begin <<docs/src/tutorial.md#docs/scripts/tutorial.jl>>[init]
using CairoMakie

# ~/~ begin <<docs/src/tutorial.md#tutorial>>[init]
using RegularTriangulations
using Random

rng = Xoshiro(42)
n = 500
points = [Tuple(rand(rng, 3)) for _ in 1:n]
T = triangulate(points)
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial>>[1]
tets = tetrahedra(T)
corners = map(v -> points[v], tets[1])
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial>>[2]
centre, r² = orthocentre(corners, (0.0, 0.0, 0.0, 0.0))
distance²(x, y) = sum(abs2, x .- y)
closest = minimum(v -> distance²(centre, points[v]), 1:n)   # equal to r², up to rounding
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial>>[3]
index = VertexIndex(T)
v = argmin(v -> distance²(points[v], (0.5, 0.5, 0.5)), 1:n)
c = power_cell(T, index, v)

c.neighbours      # the points whose cells touch this one
c.faces[1]        # the corners of the face shared with c.neighbours[1]
cell_volume(c)
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial>>[4]
volumes = cell_volumes(T)
bounded = filter(isfinite, volumes)
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial>>[5]
function walk(distance, T, index, v)
    while true
        w = argmin(distance, vertex_neighbours(T, index, v))
        distance(w) < distance(v) || return v
        v = w
    end
end

x = (0.2, 0.7, 0.4)
found = walk(v -> distance²(x, points[v]), T, index, 1)
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial>>[6]
here = cells_around(T, index, v)[1]
there = neighbour(T, here, 1)
intersect(here.vertices, there.vertices)   # the three vertices of the shared face
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial>>[7]
count(c -> !is_far(T, c), cells(T)) == length(tets)
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial>>[8]
a, b = v, c.neighbours[1]
ring, closed = edge_ring(T, index, a, b)
polygon = [power_vertex(T, d) for d in ring]
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial>>[9]
lengths = Float64[]
foreach_triangle(T) do triangle, c, d
    (is_far(T, c) || is_far(T, d)) && return
    push!(lengths, sqrt(distance²(power_vertex(T, c), power_vertex(T, d))))
end
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial>>[10]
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
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial>>[11]
long = Tuple{Int,Int}[]
foreach_edge(T; select = (a, b) -> distance²(points[a], points[b]) > 0.2^2) do a, b, ring, closed
    push!(long, (a, b))
end
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial>>[12]
weights = 0.03 .* rand(rng, n) .^ 2
Tw = triangulate(points, weights)
index_w = VertexIndex(Tw)
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial>>[13]
power_volumes = cell_volumes(Tw)
power_slice = slice(Tw, 0.5)
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial>>[14]
hidden = findall(Tw.hidden[1:n])
all(v -> isempty(cells_around(Tw, index_w, v)), hidden)
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial>>[15]
start = findfirst(!, Tw.hidden)
found_w = walk(v -> distance²(x, points[v]) - weights[v], Tw, index_w, start)
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial>>[16]
N, L = 32, 1.0
box = LatticeBox(N, L)
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial>>[17]
waves = [(Tuple(rand(rng, -2:2, 3)), rand(rng)) for _ in 1:20]
wave_sum(x) = sum(cospi(2 * (sum(m .* x) + phase)) for (m, phase) in waves)
W = [wave_sum((i, j, k) ./ N) for i in 0:N-1, j in 0:N-1, k in 0:N-1]
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial>>[18]
s = sum(π * sqrt(sum(abs2, m)) for (m, _) in waves)

weak, strong = 0.0004, 0.004
P₁ = periodic_triangulation(box, weak .* W, weak * s)
P₂ = periodic_triangulation(box, strong .* W, strong * s)
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial>>[19]
index_p = VertexIndex(P₂)
periodic_volumes = cell_volumes(P₂)     # an N × N × N array
sum(periodic_volumes)                   # the volume of the box
count(P₂.hidden) / N^3                  # the fraction of hidden points
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial>>[20]
wrap(j) = mod.(j, N) .+ 1
power_distance(x, j) = distance²(x, j .* (L / N)) - strong * W[wrap(j)...]

start_p = Tuple(findfirst(!, P₂.hidden)) .- 1
y = (1.9, -0.3, 0.5)                    # outside the box
found_p = walk(j -> power_distance(y, j), P₂, index_p, start_p)
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial>>[21]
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
# ~/~ end

mkpath("docs/src/fig")
# ~/~ begin <<docs/src/tutorial.md#tutorial-figures>>[init]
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
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial-figures>>[1]
let fig = Figure(size = (1000, 520))
    for (i, (segments, title)) in enumerate(((voronoi_slice, "Voronoi tessellation"), (power_slice, "Power diagram")))
        ax = Axis(fig[1, i], aspect = DataAspect(), xlabel = "x₁", ylabel = "x₂", title = "$title, slice at x₃ = 0.5")
        linesegments!(ax, Point2f.(segments), color = :black, linewidth = 1.2)
        limits!(ax, 0, 1, 0, 1)
    end
    save("docs/src/fig/tutorial_weights.svg", fig)
end
# ~/~ end
# ~/~ begin <<docs/src/tutorial.md#tutorial-figures>>[2]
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
# ~/~ end
# ~/~ end
