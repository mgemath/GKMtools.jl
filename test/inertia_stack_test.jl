using Test, Oscar, GKMtools

@testset "Inertia stack construction" begin
    smooth = gkm_graph_of_orbifold_toric(StackyFan([1; -1;;], [[1], [2]]); big_torus=false)
    IX = inertia_stack(smooth)
    @test length(IX) == 1
    @test GKMtools.num_edges(untwisted_sector(IX)) == 1

    curve = gkm_graph_of_orbifold_toric(StackyFan([2; -3;;], [[1], [2]]); big_torus=false)
    IX = inertia_stack(curve)
    @test sector_count(IX) == 3
    @test GKMtools.num_edges(untwisted_sector(IX)) == 1
    @test sort([only(GKMtools.vertices_structure(S)).age for S in twisted_sectors(IX)]) ==
          QQ.([1//3, 1//2, 2//3])
    @test all(size(only(S.vertex_isotropy).tangent_rep, 2) == 0 for S in twisted_sectors(IX))

    plane = gkm_graph_of_orbifold_toric(
        StackyFan([2 0; 0 3; -1 -1], [[1, 2], [2, 3], [3, 1]]); big_torus=false,
    )
    IX = inertia_stack(plane)
    @test sector_count(IX) == 5
    @test sort(GKMtools.num_edges.(twisted_sectors(IX))) == [0, 0, 1, 1, 1]
    for S in IX, v in GKMtools.vertices(S)
        @test size(S.vertex_isotropy[v].tangent_rep, 2) == length(GKMtools.flags(S, v))
    end

    gerbe = gkm_graph_of_orbifold_toric(
        StackyFan([1; -1;;], [[1], [2]]; generic_stabilizer=[3]); big_torus=false,
    )
    IX = inertia_stack(gerbe)
    @test sector_count(IX) == 2
    @test all(GKMtools.num_edges(S) == 1 for S in IX)
    @test all(iszero(iv.age) for S in IX for iv in GKMtools.vertices_structure(S))

    affine = gkm_graph_of_orbifold_toric(StackyFan([2 0; 0 1], [[1, 2]]); big_torus=false)
    IX = inertia_stack(affine)
    untwisted = untwisted_sector(IX)
    twisted = only(twisted_sectors(IX))
    @test length(GKMtools.flags(untwisted, 1)) == 2
    @test length(GKMtools.flags(twisted, 1)) == 1
    @test GKMtools.weight(twisted, 1, 1) == GKMtools.weight(affine, 1, 2)
    @test size(only(twisted.vertex_isotropy).tangent_rep) == (1, 1)
    @test iszero(only(twisted.vertex_isotropy).tangent_rep[1, 1])
end
