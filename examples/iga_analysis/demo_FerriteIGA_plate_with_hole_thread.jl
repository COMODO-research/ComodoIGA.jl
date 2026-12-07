println("Julia threads: ", Threads.nthreads())

using ComodoIGA
using ComodoIGA.Comodo
using ComodoIGA.GeometryBasics
using ComodoIGA.Ferrite
using ComodoIGA.FerriteIGA
using ComodoIGA.GLMakie
using ComodoIGA.TaskLocalValues
using ComodoIGA.OhMyThreads
Vec = FerriteIGA.Vec
GLMakie.closeall()
order = 2
nels = (500, 500)  

# Material: plane strain
function get_material(; E, ν)
    λ = E * ν / ((1 + ν) * (1 - 2ν))
    μ = E / (2 * (1 + ν))
    δ(i, j) = i == j ? 1.0 : 0.0
    g(i, j, k, l) =
        λ * δ(i, j) * δ(k, l) +
        μ * (δ(i, k) * δ(j, l) + δ(i, l) * δ(j, k))
    return SymmetricTensor{4,2}(g)
end 
# Local stiffness matrix
function integrate_element!(ke, C::SymmetricTensor{4,2}, cv)
    n = getnbasefunctions(cv)
    δɛ = [zero(SymmetricTensor{2,2,Float64}) for _ in 1:n]
    for qp in 1:getnquadpoints(cv)
        for i in 1:n
            δɛ[i] = symmetric(shape_gradient(cv, qp, i))
        end
        dΩ = getdetJdV(cv, qp)
        for i in 1:n, j in 1:n
            ke[i, j] += (δɛ[i] ⊡ C ⊡ δɛ[j]) * dΩ
        end
    end
    return ke
end
# Local traction force
function integrate_traction_force!(fe, traction::Vec{2}, fv)
    for qp in 1:getnquadpoints(fv)
        dA = getdetJdV(fv, qp)
        for i in 1:getnbasefunctions(fv)
            δu = shape_value(fv, qp, i)
            fe[i] += (traction ⋅ δu) * dA
        end
    end
    return fe
end 

struct ScratchData{CC, CV, FV, T, A}
    cell_cache::CC
    cellvalues::CV
    facetvalues::FV
    Ke::Matrix{T}
    fe::Vector{T}
    assembler::A
end

function ScratchData(dh::DofHandler, K, f::Vector, cellvalues::BezierCellValues, facetvalues::BezierFacetValues)
    n = getnbasefunctions(cellvalues)
    cell_cache = zeros(Int, n)
    Ke = zeros(n, n)
    fe = zeros(n)
    asm = start_assemble(K, f; fillzero = false)
    return ScratchData(cell_cache, deepcopy(cellvalues), deepcopy(facetvalues), Ke, fe, asm)
end
 
# Global assembly for stiffness matrix and force vector
function assemble_problem(dh, grid, cv, fv, C, traction; colors, ntasks = Threads.nthreads())
    f = zeros(ndofs(dh))
    K = allocate_matrix(dh)
    start_assemble(K, f)
    scheduler = OhMyThreads.DynamicScheduler(; ntasks)

    # Group loaded facets by cell before launching parallel tasks.
    loaded_faces = [Int[] for _ in 1:getncells(grid)]
    for (cellid, faceid) in getfacetset(grid, "left")
        push!(loaded_faces[cellid], faceid)
    end

    for color in colors
        OhMyThreads.@tasks for cellidx in color
            @set scheduler = scheduler
            # Obtain a task local scratch and unpack it
            @local scratch = ScratchData(dh, K, f, cv, fv)
            (; cell_cache, cellvalues, facetvalues, Ke, fe, assembler) = scratch
 
            celldofs!(cell_cache, dh, cellidx)
            reinit!(cellvalues, getcoordinates(grid, cellidx))
            fill!(Ke, 0)
            fill!(fe, 0)
            # Compute the local contribution of the cell
            integrate_element!(Ke, C, cellvalues)
            # Integrate loaded facets in the same colored cell task.
            for faceid in loaded_faces[cellidx]
                reinit!(facetvalues, getcoordinates(grid, cellidx), faceid)
                integrate_traction_force!(fe, traction, facetvalues)
            end
            # Assemble local contribution
            assemble!(assembler, cell_cache, Ke, fe)
        end
    end
    return K, f
end 

function main(; nels = nels, order = order, ntasks = Threads.nthreads(), report = true)
    total_start = time_ns()
    setup_start = time_ns()
    nurbsmesh = generate_nurbs_patch(:plate_with_hole, nels, order)
    grid = BezierGrid(nurbsmesh)
    colors = Ferrite.create_coloring(grid; alg = ColoringAlgorithm.WorkStream)
    addfacetset!(grid, "left", x -> x[1] ≈ -4.0)
    addfacetset!(grid, "bot", x -> x[2] ≈ 0.0)
    addfacetset!(grid, "right", x -> x[1] ≈ 0.0)

    ip_geo = IGAInterpolation{RefQuadrilateral,order}()
    ip_u = ip_geo^2
    qr_cell = QuadratureRule{RefQuadrilateral}(4)
    qr_face = FacetQuadratureRule{RefQuadrilateral}(3)
    cv = BezierCellValues(qr_cell, ip_u)
    fv = BezierFacetValues(qr_face, ip_u)

    dh = DofHandler(grid)
    add!(dh, :u, ip_u)
    close!(dh)

    ch = ConstraintHandler(dh)
    add!(ch, Dirichlet(:u, getfacetset(grid, "bot"), (x, t) -> 0.0, 2))
    add!(ch, Dirichlet(:u, getfacetset(grid, "right"), (x, t) -> 0.0, 1))
    close!(ch)
    FerriteIGA.update!(ch, 0.0)

    stiffmat = get_material(E = 100.0, ν = 0.3)
    traction = Vec((-10.0, 0.0))
    setup_seconds = (time_ns() - setup_start) / 1e9
    assembly_seconds = @elapsed K, f = assemble_problem(
        dh, grid, cv, fv, stiffmat, traction; colors = colors, ntasks = ntasks)
    constraints_seconds = @elapsed apply!(K, f, ch)
    solve_seconds = @elapsed U = K \ f
    total_seconds = (time_ns() - total_start) / 1e9

    if report
        println("\n┌─ Threaded IGA timing ─────────────────────────")
        println("│ Mesh: ", nels, "  |  degree: ", order, "  |  tasks: ", ntasks)
        println("│ Cells: ", getncells(grid), "  |  DOFs: ", ndofs(dh),
                "  |  colors: ", length(colors))
        for (label, seconds) in (
            ("Setup + coloring", setup_seconds),
            ("Parallel assembly", assembly_seconds),
            ("Apply constraints", constraints_seconds),
            ("Linear solve", solve_seconds),
            ("TOTAL (excluding warm-up)", total_seconds),
        )
            println("│ ", rpad(label, 27), lpad(string(round(seconds; digits = 6)), 12), " s")
        end
        println("└──────────────────────────────────────────────")
    end

    return U, grid, dh, ip_u
end

println("\nWarm-up: 4 × 4 mesh (compiling setup, colored assembly and solve)…")
warmup_seconds = @elapsed main(; nels = (4, 4), report = false)
println("Warm-up complete: ", round(warmup_seconds; digits = 3), " s (excluded from main timings)")
println("\nRunning full mesh: ", nels, "…")
U, grid, dh, ip_u = main() 

E, Ve, F, Fb, Vc = IGAToComodo(grid) 


# Displacement coefficients associated with control points
u_control = reshape(U, 2, :)

ux = u_control[1, :]
uy = u_control[2, :]

disp_control = [Point{2,Float64}(ux[j], uy[j]) for j in eachindex(ux)]

# Physical displacement at Ve
disp_points = displacement_at_vertices(grid, dh, U, ip_u, E, Ve)

# Step 0 is undeformed, followed by 20 loading increments
numSteps = 20
scale = 1.0
load_factors = range(0.0, 1.0; length = numSteps + 1)

UT = [α .* disp_points for α in load_factors]
UT_mag = [[sqrt(p[1]^2 + p[2]^2) for p in displacement] for displacement in UT]

ut_mag_max = maximum.(UT_mag)

# Deformed element vertices
VT = [Ve .+ scale .* displacement for displacement in UT]

# Deformed control points
VcT = [Vc .+ (scale * α) .* disp_control for α in load_factors]

# Plot limits
xmin = minimum(p[1] for vertices in VT for p in vertices)
xmax = maximum(p[1] for vertices in VT for p in vertices)
ymin = minimum(p[2] for vertices in VT for p in vertices)
ymax = maximum(p[2] for vertices in VT for p in vertices)

padding = 0.05 * max(xmax - xmin, ymax - ymin)
# color_max = max(maximum(ut_mag_max), eps(Float64))
color_max = 0.5
# Visualization setup
fig_disp = Figure(size = (900, 700))
stepStart = 0

ax3 = Axis(fig_disp[1, 1], aspect = DataAspect(), xlabel = "X", ylabel = "Y", title = "Step: $stepStart")

xlims!(ax3, xmin - padding, xmax + padding)
ylims!(ax3, ymin - padding, ymax + padding)

hp = meshplot!(ax3, F, VT[stepStart + 1]; 
strokecolor = :black, strokewidth = 2,
 shading = false, color = UT_mag[stepStart + 1], 
 transparency = false, colormap = :turbo, colorrange = (0.0, color_max))

Colorbar(fig_disp[1, 2], hp.plots[1], label = "Displacement magnitude")

hSlider = Slider(fig_disp[2, 1], range = 0:numSteps, startvalue = stepStart, linewidth = 30)

on(hSlider.value) do stepIndex
    stateIndex = stepIndex + 1
    hp[1] = GeometryBasics.Mesh(VT[stateIndex], F)
    hp.color = UT_mag[stateIndex]
    ax3.title = "Step: $stepIndex"
end

slidercontrol(hSlider, ax3)
display(GLMakie.Screen(), fig_disp) 