using Test, Oscar, GKMtools

@testset "Equivariant Chen–Ruan ring" begin
  X = gkm_graph_of_orbifold_toric(StackyFan([3; -1;;], [[1], [2]]); big_torus=false)
  H = chen_ruan_cohomology(X)
  @test length(H) == 3
  a = sector_unit(H, only(filter(k -> sector_age(H, k) == QQ(1, 3), 1:length(H))))
  b = sector_unit(H, only(filter(k -> sector_age(H, k) == QQ(2, 3), 1:length(H))))
  identity_sector = only(filter(k -> iszero(sector_age(H, k)), 1:length(H)))
  @test one(H) == sector_unit(H, identity_sector)
  @test a * one(H) == a
  @test a^2 == b
  @test a^0 == one(H)
  @test (a * b) * b == a * (b * b)
  @test chen_ruan_degree(a) == QQ(2, 3)
  @test chen_ruan_degree(a * b) == 2
  @test chen_ruan_degree(a + b) === nothing
  @test integrate_chen_ruan(a * b) == QQ(1, 3)
  @test iszero(a - a)
  @test_throws ArgumentError chen_ruan_class(H, identity_sector, [1, 0])

  S = H.inertia[identity_sector]
  c = polynomial_class(S, [1, 1])
  @test chen_ruan_class(H, identity_sector, c) == one(H)

  G = gkm_graph_of_orbifold_toric(
    StackyFan([1; -1;;], [[1], [2]]; generic_stabilizer=[3]); big_torus=false,
  )
  K = chen_ruan_cohomology(G)
  k = only(filter(1:length(K)) do i
    only(unique(iv.sector_element for iv in GKMtools.vertices_structure(K.inertia[i]))) == [1]
  end)
  u = sector_unit(K, k)
  @test u^3 == one(K)
  @test chen_ruan_degree(u) == 0
end

@testset "Ordinary Chen–Ruan quotient" begin
  X = gkm_graph_of_orbifold_toric(StackyFan([3; -1;;], [[1], [2]]); big_torus=false)
  H = chen_ruan_cohomology(X)
  a = sector_unit(H, only(filter(k -> sector_age(H, k) == QQ(1, 3), 1:length(H))))
  b = sector_unit(H, only(filter(k -> sector_age(H, k) == QQ(2, 3), 1:length(H))))
  t = only(gens(equivariant_coefficient_ring(H)))
  A = ordinary_chen_ruan_class(a)
  B = ordinary_chen_ruan_class(b)
  @test iszero(ordinary_chen_ruan_class(t * one(H)))
  @test A^2 == B
  @test A^3 == ordinary_chen_ruan_class(a * b)
  @test !iszero(A^3)
  @test iszero(A^4)
  @test chen_ruan_degree(A^3) == 2
end

@testset "Products of positive-dimensional twisted sectors" begin
  X = gkm_graph_of_orbifold_toric(
    StackyFan([2 0; 0 3; -1 -1], [[1, 2], [2, 3], [3, 1]]); big_torus=false,
  )
  H = chen_ruan_cohomology(X)
  k = only(filter(i -> sector_age(H, i) == QQ(1, 2), 1:length(H)))
  a = sector_unit(H, k)
  @test chen_ruan_degree(a^2) == 2
  @test integrate_chen_ruan(a^4) == QQ(1, 4)
  R = ordinary_chen_ruan_cohomology(H)
  A = R(a)
  @test parent(A) === R
  @test !iszero(A^4)
  @test iszero(A^5)
end
