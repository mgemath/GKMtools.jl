using Test, Oscar, GKMtools

@testset "Drawing chambers" begin
  G = gkm_2d([1 0; 0 1; -1 0; 1 -1])
  S = drawing_space(G)
  @test dim(S) == 2
  @test nrows(edge_collapse_functionals(S)) == 3

  representatives = collect(admissible_drawing_representatives(S))
  @test all(is_admissible_drawing, representatives)
  function signature(D)
    P = drawing_positions(D, Float64)
    return Tuple(sum((P[j, dst(e)] - P[j, src(e)]) * BigFloat(weight(G, e)[j])
                     for j in 1:rank_torus(G)) > 0 for e in edges(G))
  end
  signatures = Set(signature(D) for D in representatives)
  @test length(signatures) == length(representatives) == 6
  @test all(s -> map(!, s) in signatures, signatures)
  half = collect(admissible_drawing_representatives(S; identify_opposites=true))
  @test length(half) == 3
  half_signatures = Set(signature.(half))
  @test all(s -> map(!, s) ∉ half_signatures, half_signatures)
  @test has_admissible_drawing(S)[1]
  found, positive = has_positive_drawing(S)
  @test found && all(signature(positive))

  convex = collect(convex_drawing_representatives(S))
  @test 0 < length(convex) < length(representatives)
  @test all(representatives) do D
    positions = drawing_positions(D)
    eltype(positions) == QQFieldElem &&
      is_convex_drawing(GKMDrawing(G, positions)) == is_convex_drawing(D)
  end
  explicit = GKMDrawing(G, [[0, 0], [1, 0], [1, -2], [2, -2]])
  @test is_admissible_drawing(explicit) && !is_convex_drawing(explicit)
  @test_throws ArgumentError GKMDrawing(G, [[0, 0], [1, 1], [1, -2], [2, -2]])
  @test !is_admissible_drawing(GKMDrawing(S, [0, 0]))

  square_weights = [1 0; 0 1; -1 0; 0 -1]
  square_cover = gkm_2d(vcat(square_weights, square_weights))
  square_positions = [[0, 0], [1, 0], [1, 1], [0, 1]]
  overlap = GKMDrawing(square_cover, vcat(square_positions, square_positions))
  @test is_admissible_drawing(overlap) && !is_convex_drawing(overlap)
  @test projection_diagnostics(overlap, GKMDrawingProjection([1 0; 0 1])).intrinsic_vertex_coincidences == 4

  simplex = projective_space(GKMGraph, 2)
  P = drawing_positions(positive_drawing_representative(simplex))
  @test (1 - QQ(1, 2^19))^2 < sum(sum(abs2, P[:, dst(e)] - P[:, src(e)]) for e in edges(simplex)) <= 1

  point = GKMtools._gkm_graph_from_weighted_edges(1, 2, Tuple[])
  @test dim(drawing_space(point)) == 0
  @test is_convex_drawing(only(admissible_drawing_representatives(point)))
end

@testset "Drawing ray normalization" begin
  @test GKMtools._drawing_ray_scale(QQ(2)) == QQ(741455, 2^20)
  for squared_norm in (QQ(2)^(-601), QQ(3, 10), QQ(15, 2), QQ(2)^601)
    factor = GKMtools._drawing_ray_scale(squared_norm)
    @test factor > 0
    @test (1 - QQ(1, 2^19))^2 < squared_norm * factor^2 <= 1
  end
end

@testset "Drawing chamber iteration" begin
  G = gkm_2d([1 0; 0 1; -1 0; 1 -1])
  iterator = admissible_drawing_representatives(G)
  expected = drawing_positions.(collect(iterator))
  @test !Base.isdone(iterator)
  first_drawing, state = iterate(iterator)
  @test drawing_positions(first_drawing) == expected[1]
  @test !Base.isdone(iterator, state)
  short = Iterators.filter(isodd, 1:1)
  @test drawing_positions(only(zip(Iterators.rest(iterator, state), short))[1]) == expected[2]
  @test drawing_positions.(collect(Iterators.rest(iterator, state))) == expected[3:end]
  @test Base.isdone(iterator, state)
  @test iterate(iterator, state) === nothing
  @test drawing_positions.(collect(iterator)) == expected

  point = GKMtools._gkm_graph_from_weighted_edges(1, 2, Tuple[])
  singleton = admissible_drawing_representatives(point)
  @test !Base.isdone(singleton)
  _, single_state = iterate(singleton)
  @test Base.isdone(singleton, single_state)
end

@testset "Non-compact graphs are rejected" begin
  G = gkm_graph_of_toric(affine_space(NormalToricVariety, 1))
  for input in (G, core(G))
    @test_throws ArgumentError drawing_space(input)
    @test_throws ArgumentError GKMDrawing(input, zeros(Int, rank_torus(input), 1))
    @test_throws ArgumentError admissible_drawing_representatives(input)
    @test_throws ArgumentError convex_drawing_representatives(input)
    @test_throws ArgumentError positive_drawing_representative(input)
  end
end

@testset "Forced edge collapse" begin
  matchings = (1:7, [7, 4, 5, 3, 6, 1, 2], [2, 7, 6, 5, 3, 4, 1])
  axial_values = ([1, 0], [0, 1], [-1, -1])
  g = Graph{Undirected}(14)
  M = free_module(ZZ, 2)
  vertex_flags = [FlagWeight{ZZRingElem}[] for _ in 1:14]
  edge_flags = Dict{Edge,Tuple{Int,Int}}()
  for (matching, value) in zip(matchings, axial_values), i in 1:7
    j = 7 + matching[i]
    add_edge!(g, i, j)
    push!(vertex_flags[i], FlagWeight(M(value)))
    push!(vertex_flags[j], FlagWeight(-M(value)))
    edge_flags[Edge(i, j)] = (length(vertex_flags[i]), length(vertex_flags[j]))
  end
  data = GKMCombinatorialData(g, M, Vertex.(string.(1:14)), vertex_flags, edge_flags)
  space = drawing_space(data)
  forms = edge_collapse_functionals(space)
  @test dim(space) > 0 && any(i -> all(j -> iszero(forms[i, j]), 1:ncols(forms)), 1:nrows(forms))
  @test has_admissible_drawing(space) == (false, nothing)
  @test Base.isdone(admissible_drawing_representatives(space))
end

@testset "Drawing projection and export" begin
  G = projective_space(GKMGraph, 3)
  D = positive_drawing_representative(G)
  views = drawing_projections(D, 3; seed=19)
  @test length(views) == 3
  @test getproperty.(views, :matrix) == getproperty.(drawing_projections(D, 3; seed=19), :matrix)
  @test all(P -> size(project_drawing(D, P)) == (2, 4), views)
  @test tikz_drawing(positive_drawing_representative(core(G)), views[1]; magnitude_labels=true) ==
        tikz_drawing(D, views[1]; magnitude_labels=true)
  collapsed = GKMDrawingProjection(zeros(2, 4))
  @test projection_diagnostics(D, collapsed).new_vertex_collisions == 6
  @test count(raw"\node[above right]", tikz_drawing(D, collapsed)) == 1
  @test all(P -> projection_diagnostics(D, P).collapsed_edges == 0, views)
  tikz = tikz_drawing(D, views; vertex_labels=false, magnitude_labels=true)
  @test all(s -> occursin("% Generated by GKMtools", s) && count("{4}", s) == 6, tikz)
  @test tikz[1] == tikz_drawing(D, views[1]; vertex_labels=false, magnitude_labels=true)

  svg = svg_drawing(D, views; vertex_labels=false, magnitude_labels=true)
  @test length(svg) == length(tikz)
  @test svg == svg_drawing(D, 3; seed=19, vertex_labels=false, magnitude_labels=true)
  @test svg[1] == svg_drawing(D, views[1].matrix; vertex_labels=false, magnitude_labels=true)
  @test all(s -> startswith(s, "<svg ") && occursin("Generated by GKMtools", s), svg)
  @test all(s -> count("<line ", s) == 6 && count("<circle ", s) == 4, svg)
  @test all(s -> count("<text ", s) == count(">4</text>", s) == 6, svg)
  @test count("<text ", svg_drawing(D, views[1])) == 4
  for (tikz_picture, svg_picture) in zip(tikz, svg)
    tikz_points = [(parse(Float64, m[1]), -parse(Float64, m[2]))
                   for m in eachmatch(r"\\coordinate \(v\d+\) at \(([^,]+),([^\)]+)\)", tikz_picture)]
    svg_points = [(parse(Float64, m[1]), parse(Float64, m[2]))
                  for m in eachmatch(r"<circle cx=\"([^\"]+)\" cy=\"([^\"]+)\"", svg_picture)]
    @test length(tikz_points) == 4 && svg_points == tikz_points
  end

  mktempdir() do directory
    path = joinpath(directory, "views.html")
    @test drawing_projection_gallery(path, D, views; magnitude_labels=true) == path
    html = read(path, String)
    @test count("<article>", html) == length(views)
    @test occursin("GKMDrawingProjection([" * repr(views[1].matrix[1, 1]), html)
    @test occursin("Proper edge crossings", html)
  end
end
