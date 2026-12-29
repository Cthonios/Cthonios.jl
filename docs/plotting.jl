# Plotting helpers shared by the documentation examples

using CairoMakie
using Exodus

const SEQUENTIAL = cgrad(["#cce3fd", "#84b9f3", "#338ced", "#1b64be", "#0e3d7e"])
const SERIES = ("#257de0", "#f47230")
const INK = "#666666"

# corners of the triangles drawn for each element type, following the Exodus node order
const TRIANGLES = Dict(
    "TRI3"  => [(1, 2, 3)],
    "TRI6"  => [(1, 4, 6), (4, 2, 5), (6, 5, 3), (4, 5, 6)],
    "QUAD4" => [(1, 2, 3), (1, 3, 4)],
    "QUAD9" => [(1, 5, 9), (1, 9, 8), (5, 2, 6), (5, 6, 9), (9, 6, 3), (9, 3, 7), (8, 9, 7), (8, 7, 4)]
)
const HEX8_FACES = ((1, 2, 6, 5), (2, 3, 7, 6), (3, 4, 8, 7), (1, 5, 8, 4), (1, 4, 3, 2), (5, 6, 7, 8))

function _triangle_table(type, conn)
    type = uppercase(type)
    type == "TRI" && (type = "TRI$(size(conn, 1))")
    type == "QUAD" && (type = "QUAD$(size(conn, 1))")
    return TRIANGLES[type]
end

# nodes and parent elements of the triangles to draw, elements numbered over all blocks
function _drawn_triangles(mesh)
    triangles, elements = NTuple{3, Int}[], Int[]
    offset = 0
    for name in mesh.element_block_names
        conn = mesh.element_conns[name]
        if size(mesh.nodal_coords, 1) == 3
            faces = [(conn[collect(f), e], e) for e in axes(conn, 2) for f in HEX8_FACES]
            count = Dict{Vector{Int}, Int}()
            foreach(((f, _),) -> (k = sort(f); count[k] = get(count, k, 0) + 1), faces)
            for (f, e) in faces
                count[sort(f)] == 1 || continue
                push!(triangles, (f[1], f[2], f[3]), (f[1], f[3], f[4]))
                push!(elements, offset + e, offset + e)
            end
        else
            for e in axes(conn, 2), t in _triangle_table(mesh.element_types[name], conn)
                push!(triangles, map(i -> conn[i, e], t))
                push!(elements, offset + e)
            end
        end
        offset += size(conn, 2)
    end
    return triangles, elements
end

"""
Displacement at every step of an Exodus file, one `dim × nodes` matrix per step.
"""
function read_displacements(file, dim)
    exo = ExodusDatabase(file, "r")
    try
        return map(eachindex(read_times(exo))) do n
            us = map(c -> read_values(exo, NodalVariable, n, 1, "displ_$c"), ("x", "y", "z")[1:dim])
            permutedims(reduce(hcat, us))
        end
    finally
        close(exo)
    end
end

"""
Mises stress averaged over the quadrature points of each element of block 1,
from the output of `OutputSettings(cauchy_stress = true)`.
"""
function read_mises_stress(file)
    exo = ExodusDatabase(file, "r")
    try
        nq = count(startswith("cauchy_stress_(XX)_"), read_names(exo, ElementVariable))
        return map(eachindex(read_times(exo))) do n
            sum(1:nq) do q
                σ(c) = read_values(exo, ElementVariable, n, 1, "cauchy_stress_($c)_$q")
                xx, yy, zz, xy, xz, yz = σ.(("XX", "YY", "ZZ", "XY", "XZ", "YZ"))
                @. sqrt(((xx - yy)^2 + (yy - zz)^2 + (zz - xx)^2) / 2 + 3 * (xy^2 + xz^2 + yz^2)) / nq
            end
        end
    finally
        close(exo)
    end
end

function _nodal_average(c, triangles, elements, n_nodes)
    sums, counts = zeros(n_nodes), zeros(Int, n_nodes)
    for (t, e) in zip(triangles, elements), n in t
        sums[n] += c[e]
        counts[n] += 1
    end
    return sums ./ max.(counts, 1)
end

"""
Write a GIF of the deformed mesh. `colors` holds, for each step, one value per
node or one per element, which is averaged to the nodes. Triangles with a value
above `hide_above` are not drawn. In 3D the y axis points up.
"""
function animate(
    filename, mesh, displacements, colors;
    label, colorrange = extrema(reduce(vcat, colors)),
    hide_above = Inf, size = (640, 560), framerate = 12, azimuth = -0.4π
)
    X = Matrix(mesh.nodal_coords)
    dim = Base.size(X, 1)
    P = dim == 2 ? Point2f : Point3f
    triangles, elements = _drawn_triangles(mesh)
    order = dim == 2 ? (1, 2) : (1, 3, 2)
    # every triangle has its own vertices, so it can be hidden on its own
    nodes = collect(Iterators.flatten(triangles))
    faces = permutedims(reshape(1:length(nodes), 3, :))
    points(U) = [P(map(d -> X[d, n] + U[d, n], order)) for n in nodes]
    function values(c)
        c = length(c) == Base.size(X, 2) ? c : _nodal_average(c, triangles, elements, Base.size(X, 2))
        v = Float32.(c[nodes])
        for t in eachcol(reshape(v, 3, :))
            any(>(hide_above), t) && fill!(t, NaN32)
        end
        return v
    end

    lo = [minimum(U -> minimum(X[d, :] .+ U[d, :]), displacements) for d in order]
    hi = [maximum(U -> maximum(X[d, :] .+ U[d, :]), displacements) for d in order]
    pad = 0.02 * maximum(hi .- lo)
    limits = Tuple(Iterators.flatten(zip(lo .- pad, hi .+ pad)))

    fig = Figure(; size, backgroundcolor = :white)
    ax = if dim == 2
        Axis(fig[1, 1]; aspect = DataAspect(), limits = (limits[1:2], limits[3:4]))
    else
        Axis3(fig[1, 1]; aspect = :data, limits, azimuth, elevation = 0.08π, viewmode = :fit, protrusions = 0)
    end
    hidedecorations!(ax)
    hidespines!(ax)

    step = Observable(1)
    mesh!(
        ax, @lift(points(displacements[$step])), faces;
        color = @lift(values(colors[$step])),
        colormap = SEQUENTIAL, colorrange, shading = NoShading
    )
    Colorbar(
        fig[1, 2]; colormap = SEQUENTIAL, limits = colorrange, label,
        labelcolor = INK, ticklabelcolor = INK, tickcolor = INK, height = Relative(0.7), width = 12
    )
    # hold the last frame for a moment before the loop restarts
    frames = [eachindex(displacements); fill(lastindex(displacements), framerate)]
    record(n -> step[] = n, fig, filename, frames; framerate, px_per_unit = 1)
    return nothing
end

"""
A line plot with recessive axes for load-displacement curves.
"""
function plot_curve(x, y; xlabel, ylabel, reference = nothing, reference_label = "")
    fig = Figure(; size = (640, 360), backgroundcolor = :white)
    ax = Axis(
        fig[1, 1]; xlabel, ylabel,
        xgridcolor = "#e7e7e7", ygridcolor = "#e7e7e7",
        xlabelcolor = INK, ylabelcolor = INK, xticklabelcolor = INK, yticklabelcolor = INK,
        topspinevisible = false, rightspinevisible = false,
        leftspinecolor = "#c2c2c2", bottomspinecolor = "#c2c2c2"
    )
    if reference !== nothing
        hlines!(ax, reference; color = SERIES[2], linewidth = 2, linestyle = :dash)
        text!(ax, maximum(x), reference; text = reference_label, align = (:right, :top), offset = (0, -4), color = INK)
    end
    lines!(ax, x, y; color = SERIES[1], linewidth = 2)
    return fig
end
