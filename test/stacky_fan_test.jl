using Test
using Oscar
using GKMtools

@testset "stacky cones and fans" begin
  cone = StackyCone([2 0; 0 3])
  @test dim(cone) == 2
  @test n_rays(cone) == 2
  @test is_orbifold(cone)
  @test cone.primitive_rays_matrix == matrix(ZZ, [1 0; 0 1])
  @test_throws ArgumentError StackyCone([1 0; 2 0])
  @test_throws ArgumentError StackyCone([0 0])
  @test_throws ArgumentError StackyCone([1 0; 0 1]; ambient_rank=3)

  fan = StackyFan([2 0; 0 3; -1 -1], [[1, 2], [2, 3], [3, 1]])
  @test dim(fan) == 2
  @test n_rays(fan) == 3
  @test is_orbifold(fan)
  @test length(maximal_cones(fan)) == 3
  @test maximal_cones(fan)[2].ray_indices == [2, 3]
  @test sum(GKMtools.incidence_matrix(fan), dims=2) == fill(2, 3, 1)
  graph = gkm_graph_of_orbifold_toric(fan)
  @test nv(graph.core.g) == 3
  @test ne(graph.core.g) == 3

  ineffective = StackyFan([1 0; 0 1; -1 -1], [[1, 2], [2, 3], [3, 1]]; generic_stabilizer=[2])
  @test ineffective.generic_stabilizer == [2]
  ineffective_graph = gkm_graph_of_orbifold_toric(ineffective)
  @test all(I -> I.isotropy_group == [2], ineffective_graph.vertex_isotropy)
  @test all(I -> I.isotropy_group == [2], Iterators.flatten(ineffective_graph.flag_isotropy))

  fan_wps = stacky_weighted_projective_space_fan([1, 2, 3, 4])
  graph_wps = gkm_graph_of_orbifold_toric(fan_wps)
  @test nv(graph_wps.core.g) == 4

  weighted_line = weighted_projective_space(GKMGraph, [2, 3])
  @test nv(weighted_line.core.g) == 2
  @test ne(weighted_line.core.g) == 1
  @test [I.isotropy_group for I in weighted_line.vertex_isotropy] == [[3], [2]]
  @test sector_count(inertia_stack(weighted_line)) == 3

  @test_throws ArgumentError StackyFan([1 0; 0 1], [[1]])
  @test_throws ArgumentError StackyFan([1 0; 2 0], [[1, 2]])
end

@testset "Toric GKM graph types" begin
  @test ToricGKMGraph <: AbstractToricGKMGraph
  @test OrbifoldGKMGraph <: AbstractOrbifoldGKMGraph

  effective = stacky_weighted_projective_space_fan([1, 2])
  ineffective = stacky_weighted_projective_space_fan([2, 4])
  @test gkm_graph_of_orbifold_toric(effective) isa OrbifoldGKMGraph
  @test gkm_graph_of_orbifold_toric(ineffective) isa ToricGKMGraph
  effective_type = typeof(gkm_graph_of_orbifold_toric(effective))
  ineffective_type = typeof(gkm_graph_of_orbifold_toric(ineffective))
  @test fieldnames(effective_type) == fieldnames(ineffective_type)
  @test fieldtypes(effective_type) == fieldtypes(ineffective_type)
  @test baseof(line_bundle_O(effective, 1)) isa OrbifoldGKMGraph
  @test baseof(line_bundle_O(ineffective, 1)) isa ToricGKMGraph

  fan = StackyFan([1; -1;;], [[1], [2]]; generic_stabilizer=[2])
  @test gkm_graph_of_orbifold_toric(fan) isa ToricGKMGraph
  @test gkm_graph_of_orbifold_toric(projective_space(NormalToricVariety, 1)) isa OrbifoldGKMGraph
end

@testset "Weighted projective line with generic stabilizer" begin
  G = weighted_projective_space(GKMGraph, [2, 4])
  @test G isa ToricGKMGraph
  @test [I.isotropy_group for I in G.vertex_isotropy] == [[4], [2]]
  @test [Int(I.tangent_rep[1, 1]) for I in G.vertex_isotropy] == [2, 0]
  @test [only(flags).isotropy_group for flags in G.flag_isotropy] == [[2], [2]]
  @test [Int(only(flags).embedding[1, 1]) for flags in G.flag_isotropy] == [2, 1]
  @test sector_count(inertia_stack(G)) == 3

  E = line_bundle_O(stacky_weighted_projective_space_fan([2, 4]), 1)
  @test GKMtools.age(E, 1, [2]) == 1//2
  @test GKMtools.age(E, 2, [1]) == 1//2
end
