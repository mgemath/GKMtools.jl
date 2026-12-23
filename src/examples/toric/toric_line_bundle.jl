function _rationalize_orbifold_graph(
  G::AbstractToricGKMGraph{R,V,OrbifoldToricFlagWeight{R}},
) where {R,V}
  R === QQFieldElem && return G

  M = free_module(QQ, rank(lattice(G)))
  basis = gens(M)
  lift_weight(w) = sum(
    i -> QQ(w[i]) * basis[i],
    eachindex(basis);
    init = zero(M),
  )
  rational_flags = [
    [
      OrbifoldToricFlagWeight{QQFieldElem}(
        lift_weight(flag.weight),
        order_of_generic_stabilizer(flag),
      )
      for flag in flags(G, v)
    ]
    for v in vertices(G)
  ]
  data = GKMCombinatorialData{
    QQFieldElem,
    V,
    OrbifoldToricFlagWeight{QQFieldElem},
  }(
    graph(G),
    M,
    copy(vertices_structure(G)),
    rational_flags,
    copy(core(G).edge_flags),
  )
  con = build_gkm_connection(data; connection_type = connection_type(G))
  graph_type = G isa OrbifoldGKMGraph ? OrbifoldGKMGraph : ToricGKMGraph
  return graph_type(data, copy(G.vertex_isotropy), copy(G.flag_isotropy), con)
end

function _wps_line_bundle_fiber_representations(
  G::AbstractToricGKMGraph,
  X::WeightedProjectiveSpace,
  k::Integer,
)
  reps = Vector{ZZMatrix}(undef, num_vertices(G))
  normalize_curve = dim(X) == 1 && gcd(X.w...) == 1
  for v in 1:num_vertices(G)
    isotropy = G.vertex_isotropy[v].isotropy_group
    reps[v] = zero_matrix(ZZ, length(isotropy), 1)
    for a in 1:length(isotropy)
      order = isotropy[a]
      character = ZZ(k)
      if normalize_curve && order > 1
        # The toric curve graph uses the generator acting with weight one
        # on the chart coordinate. The Cox action has the other ray's weight.
        other_weight = only(filter(!=(order), X.w))
        character *= invmod(ZZ(other_weight), ZZ(order))
      end
      reps[v][a, 1] = mod(character, order)
    end
  end
  return reps
end

function weighted_projective_line_bundle(
  X::WeightedProjectiveSpace,
  k::Integer;
  big_torus::Bool = false,
)
  G = _rationalize_orbifold_graph(
    gkm_graph_of_orbifold_toric(X; big_torus = big_torus),
  )
  M = lattice(G)
  basis = gens(M)
  GMtoM = hom(M, M, basis)

  # Use (k / w₁)D₁ as a rational divisor to compute the local characters.
  coefficient = QQ(k) / X.w[1]
  weights = map(maximal_cones(X)) do C
    coordinates = zeros(QQ, dim(X))
    ray_index = findfirst(==(1), C.ray_indices)
    if !isnothing(ray_index)
      inverse_rays = inv(change_base_ring(QQ, C.rays_matrix))
      coordinates = [coefficient * inverse_rays[j, ray_index] for j in eachindex(coordinates)]
    end
    if big_torus
      # Pull back along the ray map and normalize the weight at [1:0:…:0].
      coordinates = [sum(X.rays_matrix[i, j] * coordinates[j] for j in eachindex(coordinates); init=zero(QQ)) for i in eachindex(basis)]
      coordinates[1] -= coefficient
    end
    return sum(i -> coordinates[i] * basis[i], eachindex(basis); init=zero(M))
  end
  fiber_reps = _wps_line_bundle_fiber_representations(G, X, k)
  return orbifold_line_bundle(G, M, GMtoM, weights; fiber_reps = fiber_reps)
end

function _line_bundle_O(
  G::GKMGraph,
  k::Integer,
)
  M = lattice(core(G))
  GMtoM = hom(M, M, gens(M))
  weights = Vector{eltype(gens(M))}(undef, num_vertices(G))
  weights[1] = gens(M)[1]

  for v in 2:num_vertices(G)
    weights[v] = weights[1] - k * weight(G, Edge(1, v))
  end

  return line_bundle(G, M, GMtoM, weights)
end

@doc raw"""
    line_bundle_O(n::Integer, k::Integer; big_torus=false)

Return the smooth GKM line bundle $\mathcal{O}(k)$ on the projective `n`-space.
The parameter `big_torus=false`, the default option, means that the line bundle is constructed with the same torus action on the projective space. 
If `big_torus=false`, the default option, the torus acting is the sum of the torus on the projective space and a torus of dimension equal to the rank, acting on fibers.
```jldoctest
julia> E = line_bundle_O(3, 2, big_torus = true)
GKM vector bundle of rank 1 over 4 vertices with weights:
1: (0, 0, 0, 0, 1)
2: (2, -2, 0, 0, 1)
3: (2, 0, -2, 0, 1)
4: (2, 0, 0, -2, 1)

julia> E = line_bundle_O(3, 2)
GKM vector bundle of rank 1 over 4 vertices with weights:
1: (1, 0, 0, 0)
2: (3, -2, 0, 0)
3: (3, 0, -2, 0)
4: (3, 0, 0, -2)
```
"""
function line_bundle_O(
  n::Integer,
  k::Integer;
  big_torus::Bool=false,
)
  @req n >= 1 "The dimension must be positive"

  if big_torus
    return vector_bundle_O(n, [k]; big_torus = true)
  end

  return _line_bundle_O(
    projective_space(GKMGraph, Int(n)),
    k,
  )
end

@doc raw"""
    line_bundle_O(n::Integer; big_torus=false)

Return the smooth GKM line bundle $\mathcal{O}(1)$ on the projective `n`-space.
"""
function line_bundle_O(
  n::Integer,
  big_torus::Bool=false,
)
  @req n >= 1 "The dimension must be positive"
  @req !big_torus "line_bundle_O(n, k) currently uses the coordinate torus; use big_torus=false"

  return _line_bundle_O(
    projective_space(GKMGraph, Int(n)),
    1,
  )
end

@doc raw"""
    line_bundle_O(X::WeightedProjectiveSpace, k::Integer; big_torus=false)

Return the orbifold GKM line bundle $\mathcal{O}(k)$. The default uses
the fan torus. Set `big_torus=true` to use the Cox torus.
"""
function line_bundle_O(
  X::WeightedProjectiveSpace,
  k::Integer;
  big_torus::Bool = false,
)
  return weighted_projective_line_bundle(X, k; big_torus = big_torus)
end

@doc raw"""
    line_bundle_O(X::WeightedProjectiveSpace, divisor::AbstractVector{<:Integer}; big_torus=false)

Return the line bundle associated to a torus-invariant Cox divisor
`sum(divisor[i] * D_i)`.

For a weighted projective space `P(w_1,...,w_n)`, the divisor `D_i`
corresponds to `O(w_i)`, so this is `O(sum(divisor .* X.w))`.
"""
function line_bundle_O(
  X::WeightedProjectiveSpace,
  divisor::AbstractVector{<:Integer};
  big_torus::Bool = false,
)
  @req length(divisor) == length(X.w) """
  Divisor vector must have one coefficient for each Cox ray
  """

  k = sum(i -> Int(divisor[i]) * X.w[i], eachindex(divisor); init = 0)
  return weighted_projective_line_bundle(X, k; big_torus = big_torus)
end
