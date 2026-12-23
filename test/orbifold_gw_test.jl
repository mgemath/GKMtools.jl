using Test, Oscar, GKMtools

@testset "Genus-zero constant orbifold GW invariants" begin
    fan = StackyFan([3; -1;;], [[1], [2]])
    X = gkm_graph_of_orbifold_toric(fan; big_torus=false)
    beta = zero(GKM_second_homology(X).H2)
    v = only(filter(v -> X.vertex_isotropy[v].isotropy_group == [3], 1:2))
    t = only(gens_coeffRing(X))
    w = weight(X, v, 1)[1] * t / 3
    a = OrbifoldGWInsertion(X, Dict((v, (1,)) => 1))
    b = OrbifoldGWInsertion(X, Dict((v, (2,)) => 1))
    u = OrbifoldGWInsertion(X, Dict((v, (0,)) => 1))
    u_psi = OrbifoldGWInsertion(X, Dict((v, (0,)) => 1); psi=1)

    @test orbifold_gromov_witten(X, beta, [a, a, a]) == QQ(1) / 3
    @test gromov_witten(X, beta, [b, b, b]) == w / 3
    @test gromov_witten(X, beta, [a, b, u]) == QQ(1) / 3
    @test gromov_witten(X, beta, [a, a, b]) == 0
    @test gromov_witten(X, beta, [u, u, u]) * w == QQ(1) / 3
    @test gromov_witten(X, beta, [a, a, a, u_psi]) == QQ(1) / 3
    @test gromov_witten(X, beta, [a, a, a, u]) == 0
    @test_throws ArgumentError gromov_witten(X, beta, [b, b, b, u])
    edge = only(GKMtools.edges(X))
    smooth = 3 - v
    other = OrbifoldGWInsertion(X, Dict((smooth, ()) => 1))
    smooth_weight = weight(X, smooth, 1)[1] * t
    @test gromov_witten(X, curve_class(X, edge), [a, other]) * smooth_weight == 1
    @test_throws ArgumentError gromov_witten(X, curve_class(X, edge), [a, a, a])
end

@testset "Degree-one maps to a two-point orbifold curve" begin
    X = gkm_graph_of_orbifold_toric(StackyFan([2; -3;;], [[1], [2]]); big_torus=false)
    beta = curve_class(X, only(GKMtools.edges(X)))
    a = OrbifoldGWInsertion(X, Dict((1, (1,)) => 2))
    b = OrbifoldGWInsertion(X, Dict((2, (1,)) => 3))
    untwisted = OrbifoldGWInsertion(X, Dict((2, (0,)) => 1))
    @test gromov_witten(X, beta, [a, b]) == 6
    @test gromov_witten(X, beta, [b, a]) == 6
    @test iszero(gromov_witten(X, beta, [a, untwisted]))
    @test_throws ArgumentError gromov_witten(X, 2beta, [a, b])
end
