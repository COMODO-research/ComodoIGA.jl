using ComodoIGA
using Test
using ComodoIGA.Ferrite, ComodoIGA.FerriteIGA, ComodoIGA.FerriteGismo

@testset "Corner identities without rounding" begin
    for p in 1:4
        g = BezierGrid(generate_nurbs_patch(:rectangle, (5, 4), p; size=(1e-12, 1e-12)))
        E, V, F, Fb, Vc = IGAToComodo(g)
        @test length(E) == 20
        @test length(V) == 30
        @test length(Fb) == 18
        for c in eachindex(E), a in 1:4
            xb = first(get_bezier_coordinates(g, c))
            @test V[E[c][a]] ≈ xb[a]
        end
    end
    for (shape, dims, expected_vertices, expected_boundary) in (
        (:plate_with_hole, (6, 4), 35, 20),
        (:cube, (4, 3, 2), 60, 52),
    )
        g = BezierGrid(generate_nurbs_patch(shape, dims, 2))
        E, V, F, Fb, Vc = IGAToComodo(g)
        @test length(E) == prod(dims)
        @test length(V) == expected_vertices
        @test length(Fb) == expected_boundary
    end
    for dims in ((4,3), (4,3,2))
        R = length(dims)
        geometry = R == 2 ? linear_rectangle(0,0,1e-12,1e-12) : createBSplineCube(1.0)
        set_order_and_elements!(geometry, 2, dims)
        g = IGAGrid{R,R}(geometry)
        E,V,F,Fb,Vc = IGAToComodo(g)
        @test length(E) == prod(dims)
        @test length(V) == prod(dims .+ 1)
        @test length(Fb) == (R == 2 ? 2sum(dims) : 2*(dims[1]*dims[2]+dims[1]*dims[3]+dims[2]*dims[3]))
    end
end
