@testset "Orbifold coarse curve classes" begin
  # Root orders 2 and 3 along two coordinate lines of the coarse projective plane.
  for big_torus in (true, false), generic_stabilizer in (Int[], [5])
    fan = StackyFan([2 0; 0 3; -1 -1], [[1, 2], [2, 3], [3, 1]]; generic_stabilizer)
    X = gkm_graph_of_orbifold_toric(fan; big_torus)
    H2 = GKM_second_homology(X)
    @test H2 isa OrbifoldGKM_H2
    @test H2 === GKM_second_homology(X)
    @test rank(H2.H2) == 1
    e = first(GKMtools.edges(X))
    beta = curve_class(X, e)
    @test abs(beta[1]) == 1
    @test all(f -> curve_class(X, f) == beta, GKMtools.edges(X))
    @test curve_class(H2, reverse(e)) == beta
    @test is_effective(X, beta)
    @test !is_effective(X, -beta)
    @test chern_number(X, beta) == QQ(11) / 6
    @test chern_number(H2, 2beta) == QQ(11) / 3
  end

  X = gkm_graph_of_orbifold_toric(StackyFan([2 0; 0 3], [[1, 2]]))
  H2 = GKM_second_homology(X)
  @test rank(H2.H2) == 0
  @test is_effective(X, zero(H2.H2))
  @test iszero(chern_number(X, zero(H2.H2)))
end
