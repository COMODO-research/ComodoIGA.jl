using ComodoIGA
using ComodoIGA.Comodo
using ComodoIGA.GeometryBasics
using ComodoIGA.Ferrite
using ComodoIGA.FerriteGismo          
using ComodoIGA.GLMakie

GLMakie.closeall()

geometry = createBSplineSquare(1.0)
degreeElevate!(geometry, 1)   # quadratic basis
uniformRefine!(geometry, 3)
grid = IGAGrid{2}(geometry)
ip = IGAInterpolation{RefQuadrilateral}(TinyGismo.basis(geometry))
qr = QuadratureRule{RefQuadrilateral}(3)
fqr = FacetQuadratureRule{RefQuadrilateral}(3)
cellvalues = CellValues(qr, ip^2, ip^2)
facetvalues = FacetValues(fqr, ip^2, ip^2)
dh = IGADofHandler(grid)
add!(dh, :u, ip^2)
close!(dh) 

ch = ConstraintHandler(dh)
fixEdge!(dh, ch, :left, :u)
close!(ch)

Emod = 200.0e3  # Young's modulus
ν    = 0.3      # Poisson's ratio
Gmod = Emod / (2 * (1 + ν))    # shear modulus
Kmod = Emod / (3 * (1 - 2ν))   # bulk modulus
C = gradient(ϵ -> 2 * Gmod * dev(ϵ) + 3 * Kmod * vol(ϵ), zero(SymmetricTensor{2, 2}))

function assemble_cell!(ke, cellvalues, C)
    for q_point in 1:getnquadpoints(cellvalues)
        dΩ = getdetJdV(cellvalues, q_point)
        for i in 1:getnbasefunctions(cellvalues)
            ∇Nᵢ = shape_gradient(cellvalues, q_point, i)
            for j in 1:getnbasefunctions(cellvalues)
                ∇ˢʸᵐNⱼ = shape_symmetric_gradient(cellvalues, q_point, j)
                ke[i, j] += (∇Nᵢ ⊡ C ⊡ ∇ˢʸᵐNⱼ) * dΩ
            end
        end
    end
    return ke
end
function assemble_global!(K, dh, cellvalues, C)
    n_basefuncs = getnbasefunctions(cellvalues)
    ke = zeros(n_basefuncs, n_basefuncs)
    assembler = start_assemble(K)
    for cell in CellIterator(dh)
        reinit!(cellvalues, cell)
        fill!(ke, 0.0)
        assemble_cell!(ke, cellvalues, C)
        assemble!(assembler, celldofs(cell), ke)
    end
    return K
end
K = allocate_matrix(dh)
assemble_global!(K, dh, cellvalues, C)

traction = Ferrite.Vec{2}((0.0, -1.0e3))   # constant downward traction
function assemble_external_forces!(f_ext, dh, facetset, facetvalues, traction)
    fe_ext = zeros(getnbasefunctions(facetvalues))
    for facet in FacetIterator(dh, facetset)
        reinit!(facetvalues, facet)
        fill!(fe_ext, 0.0)
        for q_point in 1:getnquadpoints(facetvalues)
            dΓ = getdetJdV(facetvalues, q_point)
            for i in 1:getnbasefunctions(facetvalues)
                Nᵢ = shape_value(facetvalues, q_point, i)
                fe_ext[i] += (traction ⋅ Nᵢ) * dΓ
            end
        end
        assemble!(f_ext, celldofs(facet), fe_ext)
    end
    return f_ext
end
f = zeros(ndofs(dh))
assemble_external_forces!(f, dh, getfacetset(grid, "right"), facetvalues, traction)

apply!(K, f, ch)
U  = K \ f 

E, Ve, F, Fb, Vc = IGAToComodo(grid)
# Displacement coefficients associated with control points
u_control = reshape(U, 2, :)

ux = u_control[1, :]
uy = u_control[2, :]

disp_control = [Point{2,Float64}(ux[j], uy[j]) for j in eachindex(ux)]

# Physical displacement at Ve
disp_points = displacement_at_vertices(grid, dh, U, ip^2, E, Ve)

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
#color_max = max(maximum(ut_mag_max), eps(Float64))
color_max = 0.038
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

dir_saved = joinpath(ComodoIGA_dir(), "assets", "vtu", "linear_elastic_ferritegismo.vtu")
mkpath(dirname(dir_saved)) 
VTKBezierFile(dir_saved, dh) do vtk
    write_solution(vtk, dh, U)
end 
nothing