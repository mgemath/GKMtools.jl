function _bundle_weight_class(
  E::AbstractGKMVectorBundle,
  v::Int,
  i::Int,
  t::Vector{T},
) where {T}
  G = baseof(E)

  @req rank(E.M) == rank_torus(G) """
  Chern classes are currently supported when bundle and base have the same torus rank
  """

  res = zero(t[1])
  w = fiber_weight(E, v, i)

  for j in 1:rank_torus(G)
    res += w[j] * t[j]
  end

  return res
end

function _elementary_symmetric_class(values, k::Int)
  @req k >= 0 """
  Chern class is only defined for non-negative index
  """

  k == 0 && return one(first(values))
  k > length(values) && return zero(first(values))

  res = zero(first(values))

  for combination in Combinatorics.combinations(
    eachindex(values),
    k,
  )
    res += prod(
      (values[i] for i in combination);
      init=one(first(values)),
    )
  end

  return res
end

@doc raw"""
    chern_class(E::AbstractGKMVectorBundle, k::Integer)
    chern_class(G::AbstractGKMGraph, k::Integer)

Return the `k`-th equivariant Chern class of a smooth or orbifold GKM vector
bundle `E`. For a graph `G`, return the Chern class of its tangent bundle.

The result is a localized [`GKMClass`](@ref), whose restriction at each vertex
is the `k`-th elementary symmetric polynomial in the fiber weights. The zeroth
Chern class is the unit, and classes above the bundle rank are zero.

Throw an error when `k` is negative or the torus ranks of the bundle and its
base differ.

# Examples
In the first example, we calculate the Chern classes of $\mathbb{P}^2$ and its Chern numbers $c_1^2$ and $c_2$.
```jldoctest chern_class_P2
julia> G = projective_space(GKMGraph, 2);

julia> chern_class(G, 0)
GKM class with restrictions: 
[1, 1, 1]

julia> chern_class(G, 1)
GKM class with restrictions:
[-2*t1 + t2 + t3, t1 - 2*t2 + t3, t1 + t2 - 2*t3]

julia> chern_class(G, 2)
GKM class with restrictions:
[t1^2 - t1*t2 - t1*t3 + t2*t3, -t1*t2 + t1*t3 + t2^2 - t2*t3, t1*t2 - t1*t3 - t2*t3 + t3^2]

julia> chern_class(G, 3)
GKM class with restrictions:
[0, 0, 0]

julia> integrate(chern_class(G, 1)*chern_class(G, 1))
9

julia> integrate(chern_class(G, 2))
3
``` 
In the second example, we calculate the Chern number $c_1c_2$ for the twisted flag variety (see [`gkm_3d_twisted_flag`](@ref GKMtools.gkm_3d_twisted_flag)).
This number coincides with the sum of the Chern numbers of the edges by [GS14; Proposition 4.6](@cite).
```jldoctest chern_class_twisted_flag
julia> G = gkm_3d_twisted_flag();

julia> integrate(chern_class(G, 1) * chern_class(G, 2))
24

julia> sum([chern_number(e, G) for e in edges(G)])
24
```


Let us compute the chern classes of the equivariant vector bundle
$\mathcal{O}(-2)\oplus\mathcal{O}(3)\rightarrow\mathbb{P}^2$ where each summand has its own
equivariant parameter.

```jldoctest vec_bdle_chern_test
julia> O1 = vector_bundle_O(2, [1]);

julia> V = O1^(-2)+O1^(3);

julia> c1 = chern_class(V, 1)
GKM class with restrictions:
[t1, 2*t1 - t2, 2*t1 - t3]

julia> c2 = chern_class(V, 2)
GKM class with restrictions:
[-6*t1^2, -24*t1^2 + 24*t1*t2 - 6*t2^2, -24*t1^2 + 24*t1*t3 - 6*t3^2]

julia> integrate(c2)
-6
```
"""
function Oscar.chern_class(
  E::AbstractGKMVectorBundle,
  k::Integer,
)
  @req k >= 0 """
  Chern class is only defined for non-negative index
  """

  G = baseof(E)
  basis = gens_cohomRing(G)

  k == 0 && return one(first(basis))
  k > rank(E) && return zero(first(basis))

  parameters = gens_coeffRing(G)
  result = zero(first(basis))

  for v in 1:num_vertices(G)
    local_weights = [
      _bundle_weight_class(E, v, i, parameters)
      for i in 1:rank(E)
    ]

    result +=
      _elementary_symmetric_class(
        local_weights,
        Int(k),
      ) * basis[v]
  end

  return result
end

@doc raw"""
    first_chern_class(E::AbstractGKMVectorBundle)
    first_chern_class(G::AbstractGKMGraph)

Return the first equivariant Chern class of `E`, or of the tangent bundle of
`G`. This is equivalent to `chern_class(E, 1)` or `chern_class(G, 1)`.


# Examples
```jldoctest first_chern_class
julia> P2 = projective_space(GKMGraph, 2);

julia> first_chern_class(P2)
GKM class with restrictions:
[-2*t1 + t2 + t3, t1 - 2*t2 + t3, t1 + t2 - 2*t3]

julia> H3 = gkm_graph_of_toric(hirzebruch_surface(NormalToricVariety, 3))
GKM graph with 4 nodes, valency 2 and axial function:
2 -> 1 => (-1, 0, 1, 0)
3 -> 2 => (-3, -1, 0, 1)
4 -> 1 => (0, -1, -3, 1)
4 -> 3 => (1, 0, -1, 0)
Algorithmic connection for GKM graph with 4 nodes and valency 2

julia> first_chern_class(H3)
GKM class with restrictions: 
[t1 + t2 + 2*t3 - t4, 2*t1 + t2 + t3 - t4, -4*t1 - t2 + t3 + t4, t1 - t2 - 4*t3 + t4]
```
"""
first_chern_class(
  E::AbstractGKMVectorBundle,
) = chern_class(E, 1)

"""
    chern_classes(E::AbstractGKMVectorBundle)
    chern_classes(G::AbstractGKMGraph)

Return all equivariant Chern classes from degree zero through the rank. For a
graph, compute the classes of its tangent bundle. The first element is the
unit class.

# Examples
```jldoctest
julia> X = hirzebruch_surface(NormalToricVariety, 2);

julia> E = [toric_line_bundle(X, [1, 0]), toric_line_bundle(X, [0, 1])];

julia> V = gkm_vector_bundle_of_toric(E);

julia> (c0, c1, c2) = chern_classes(V);

julia> c0
GKM class with restrictions: 
[1, 1, 1, 1]

julia> c1
GKM class with restrictions: 
[t3 + t4 + t5 - t6, t1 + t3 + t4 - t6, -t1 - t2 + t3 + t4, -t2 + t3 + t4 - t5]

julia> c2
GKM class with restrictions: 
[t3*t4 + 2*t3*t5 - t3*t6 - t4*t5 - 2*t5^2 + t5*t6, -2*t1^2 + 2*t1*t3 - t1*t4 + t1*t6 + t3*t4 - t3*t6, t1*t2 - t1*t4 - t2*t3 + t3*t4, -t2*t3 + t2*t5 + t3*t4 - t4*t5]
```
"""
function Oscar.chern_classes(
  E::AbstractGKMVectorBundle,
)
  return [
    chern_class(E, k)
    for k in 0:rank(E)
  ]
end

@doc raw"""
    total_chern_class(E::AbstractGKMVectorBundle)
    total_chern_class(G::AbstractGKMGraph)

Return the total equivariant Chern class, defined as the sum of all Chern
classes of `E`. For a graph, compute the total Chern class of its tangent
bundle.

# Examples
```jldoctest
julia> X = hirzebruch_surface(NormalToricVariety, 2);

julia> E = [toric_line_bundle(X, [1, 0]), toric_line_bundle(X, [0, 1])];

julia> V = gkm_vector_bundle_of_toric(E);

julia> total_chern_class(V)
GKM class with restrictions: 
[t3*t4 + 2*t3*t5 - t3*t6 + t3 - t4*t5 + t4 - 2*t5^2 + t5*t6 + t5 - t6 + 1, -2*t1^2 + 2*t1*t3 - t1*t4 + t1*t6 + t1 + t3*t4 - t3*t6 + t3 + t4 - t6 + 1, t1*t2 - t1*t4 - t1 - t2*t3 - t2 + t3*t4 + t3 + t4 + 1, -t2*t3 + t2*t5 - t2 + t3*t4 + t3 - t4*t5 + t4 - t5 + 1]
```
"""
function total_chern_class(
  E::AbstractGKMVectorBundle,
)
  unit = first(gens_cohomRing(baseof(E)))

  return sum(
    chern_classes(E);
    init=zero(unit),
  )
end

function Oscar.chern_class(
  G::AbstractGKMGraph,
  k::Integer,
)
  return chern_class(tangent_bundle(G; big_torus=false), k)
end

Oscar.chern_classes(
  G::AbstractGKMGraph,
) = chern_classes(tangent_bundle(G; big_torus=false))

total_chern_class(
  G::AbstractGKMGraph,
) = total_chern_class(tangent_bundle(G; big_torus=false))

first_chern_class(
  G::AbstractGKMGraph,
) = chern_class(G, 1)

@doc raw"""
    chern_character(E::AbstractGKMVectorBundle, k::Integer)

Return the degree-`k` component of the equivariant Chern character. At each
vertex, the restriction is the sum of the `k`-th powers of the fiber weights
divided by `k!`. The degree-zero component is the rank.
"""
function Oscar.chern_character(
  E::AbstractGKMVectorBundle,
  k::Integer,
)
  @req k >= 0 "Chern character is only defined for non-negative degree"

  G = baseof(E)
  k == 0 && return localized_class(G, fill(rank(E), num_vertices(G)))

  parameters = gens_coeffRing(G)
  initial = zero(get_cohomology(G).localized_coefficient_ring)
  scale = inv(QQ(factorial(ZZ(k))))
  values = [
    scale * sum(
      (_bundle_weight_class(E, v, i, parameters)^k for i in 1:rank(E));
      init=initial,
    )
    for v in 1:num_vertices(G)
  ]
  return localized_class(G, values)
end

@doc raw"""
    todd_class(E::AbstractGKMVectorBundle, k::Integer)
    todd_class(G::AbstractGKMGraph, k::Integer)

Return the degree-`k` equivariant Todd class of `E` or of the tangent bundle
of `G`. At each vertex, the Todd series is the product of
``x/(1-\exp(-x))`` over the fiber weights ``x``.

# Examples
In the first example, we calculate the Chern classes of $\mathbb{P}^2$ and its Chern numbers $c_1^2$ and $c_2$.
```jldoctest chern_class_P2
julia> E = vector_bundle_O(2, [1]); # O(1) over P²

julia> chern_class(E, 1)
GKM class with restrictions: 
[t1, 2*t1 - t2, 2*t1 - t3]

julia> todd_class(E, 1) # half the first Chern class
GKM class with restrictions: 
[1//2*t1, t1 - 1//2*t2, t1 - 1//2*t3]

julia> G = grassmannian(GKMGraph, 2, 4)
``` 
"""
function Oscar.todd_class(
  E::AbstractGKMVectorBundle,
  k::Integer,
)
  @req k >= 0 "Todd class is only defined for non-negative degree"

  G = baseof(E)
  k == 0 && return localized_class(G, fill(1, num_vertices(G)))

  parameters = gens_coeffRing(G)
  K = get_cohomology(G).localized_coefficient_ring
  series = [(-1)^d * bernoulli(d) / factorial(ZZ(d)) for d in 0:Int(k)]
  values = fill(zero(K), num_vertices(G))

  for v in 1:num_vertices(G)
    coefficients = fill(zero(K), k + 1)
    coefficients[1] = one(K)

    for i in 1:rank(E)
      weight = _bundle_weight_class(E, v, i, parameters)
      factor = [series[d + 1] * weight^d for d in 1:k]

      # Descend in degree so every contribution uses the previous product.
      for d in k:-1:1
        for j in 1:d
          coefficients[d + 1] += coefficients[d - j + 1] * factor[j]
        end
      end
    end

    values[v] = coefficients[end]
  end

  return localized_class(G, values)
end

Oscar.todd_class(G::AbstractGKMGraph, k::Integer) =
  todd_class(tangent_bundle(G; big_torus=false), k)

@doc raw"""
    todd_classes(E::AbstractGKMVectorBundle)
    todd_classes(G::AbstractGKMGraph)

Return all equivariant Todd classes from degree zero through the rank. For a
graph, compute the classes of its tangent bundle. The first element is the
unit class.

# Examples
```jldoctest
julia> X = hirzebruch_surface(NormalToricVariety, 2);

julia> E = [toric_line_bundle(X, [1, 0]), toric_line_bundle(X, [0, 1])];

julia> V = gkm_vector_bundle_of_toric(E);

julia> (t0, t1, t2) = todd_classes(V);

julia> t0
GKM class with restrictions: 
[1, 1, 1, 1]

julia> t1
GKM class with restrictions: 
[1//2*t3 + 1//2*t4 + 1//2*t5 - 1//2*t6, 1//2*t1 + 1//2*t3 + 1//2*t4 - 1//2*t6, -1//2*t1 - 1//2*t2 + 1//2*t3 + 1//2*t4, -1//2*t2 + 1//2*t3 + 1//2*t4 - 1//2*t5]

julia> t2
GKM class with restrictions: 
[1//12*t3^2 + 1//4*t3*t4 + 1//3*t3*t5 - 1//4*t3*t6 + 1//12*t4^2 + 1//12*t4*t5 - 1//6*t4*t6 - 1//12*t5^2 - 1//12*t5*t6 + 1//12*t6^2, -1//12*t1^2 + 1//3*t1*t3 + 1//12*t1*t4 - 1//12*t1*t6 + 1//12*t3^2 + 1//4*t3*t4 - 1//4*t3*t6 + 1//12*t4^2 - 1//6*t4*t6 + 1//12*t6^2, 1//12*t1^2 + 1//4*t1*t2 - 1//6*t1*t3 - 1//4*t1*t4 + 1//12*t2^2 - 1//4*t2*t3 - 1//6*t2*t4 + 1//12*t3^2 + 1//4*t3*t4 + 1//12*t4^2, 1//12*t2^2 - 1//4*t2*t3 - 1//6*t2*t4 + 1//4*t2*t5 + 1//12*t3^2 + 1//4*t3*t4 - 1//6*t3*t5 + 1//12*t4^2 - 1//4*t4*t5 + 1//12*t5^2]
```
"""
function todd_classes(
  E::AbstractGKMVectorBundle,
)
  return [
    todd_class(E, k)
    for k in 0:rank(E)
  ]
end

@doc raw"""
    chi(E::AbstractGKMVectorBundle)
    chi(G::AbstractGKMGraph)

Return the Euler characteristic of `E`, or of the tangent bundle of `G`.
For smooth bases, use Hirzebruch–Riemann–Roch. For zero-dimensional orbifold
bases, count the invariant fiber dimensions. For effective orbifold curves,
use the degree of the bundle, the Euler characteristic of the coarse
structure sheaf, and the fractional fiber weights at the stacky points.
Orbifold bases with nontrivial stabilizers outside this case are unsupported.

# Examples
```jldoctest
julia> E = vector_bundle_O(2, [1]);

julia> chi(E)
3
```
"""
Oscar.chi(E::AbstractGKMVectorBundle) = _smooth_riemann_roch(E)

function _smooth_riemann_roch(E::AbstractGKMVectorBundle)
  G = baseof(E)
  T = tangent_bundle(G; big_torus=false)
  n = valency(G)
  return integrate(sum(
    chern_character(E, k) * todd_class(T, n - k)
    for k in 0:n
  ))
end

Oscar.chi(G::AbstractGKMGraph) = chi(tangent_bundle(G; big_torus=false))

function Oscar.chi(G::IsotropyGKMGraph)
  valency(G) == 0 && return 0
  _has_trivial_vertex_stabilizers(G) && return chi(tangent_bundle(G; big_torus=false))
  @req valency(G) == 1 "Orbifold Euler characteristic requires an effective orbifold curve"

  # Each edge is a coarse rational curve. Vector fields must vanish at its
  # stacky points, each of which imposes one condition.
  stacky_points = count(v -> !isnothing(_curve_stabilizer(G, v)), 1:num_vertices(G))
  return 3 * length(edges(G)) - stacky_points
end

function Oscar.chi(E::OrbifoldGKMVectorBundle)
  G = baseof(E)
  if valency(G) == 0
    # Cohomology on a zero-dimensional stack is the invariant part of each fiber.
    return sum(1:num_vertices(G); init=0) do v
      orders = G.vertex_isotropy[v].isotropy_group
      rep = fiber_representation(E, v)
      count(j -> all(i -> iszero(mod(rep[i, j], orders[i])), eachindex(orders)), 1:rank(E))
    end
  end
  _has_trivial_vertex_stabilizers(G) && return _smooth_riemann_roch(E)
  @req valency(G) == 1 "Orbifold Euler characteristic requires an effective orbifold curve"

  correction = sum(v -> age(E, v), 1:num_vertices(G); init=QQ(0))
  # The graph uses coarse tangent weights for integration. Each edge
  # contributes one to the coarse structure sheaf Euler characteristic.
  degree = integrate(chern_class(E, 1))
  return degree + rank(E) * length(edges(G)) - correction
end

_has_trivial_vertex_stabilizers(G::IsotropyGKMGraph) =
  all(I -> all(isone, I.isotropy_group), G.vertex_isotropy)

function _curve_stabilizer(G::IsotropyGKMGraph, v::Int)
  isotropy = G.vertex_isotropy[v]
  rows = findall(!isone, isotropy.isotropy_group)
  isempty(rows) && return nothing
  @req valency(G) == 1 && length(rows) == 1 "Age correction requires an effective orbifold curve"

  row = only(rows)
  order = ZZ(isotropy.isotropy_group[row])
  tangent_character = isotropy.tangent_rep[row, 1]
  @req isone(gcd(tangent_character, order)) "Age correction requires a faithful tangent character"
  return (; row, order, generator=invmod(tangent_character, order))
end

"""
    age(E::OrbifoldGKMVectorBundle, v::Int)
    age(E::OrbifoldGKMVectorBundle, label::String)

Return the sum of the fractional fiber weights at vertex `v` of an effective
orbifold curve, using the stabilizer generator that acts with weight one on
the tangent line.
"""
function age(E::OrbifoldGKMVectorBundle, v::Int)
  @req v>=1 && v<=num_vertices(baseof(E)) "Vertex index out of bounds"
  stabilizer = _curve_stabilizer(baseof(E), v)
  isnothing(stabilizer) && return QQ(0)

  (; row, order, generator) = stabilizer
  rep = fiber_representation(E, v)
  residue = sum(j -> mod(generator * rep[row, j], order), 1:rank(E); init=ZZ(0))
  return QQ(residue) / order
end

"""
    age(E::OrbifoldGKMVectorBundle, v::Int, element::AbstractVector{<:Integer})

Return the age of the action of a local stabilizer element on the fiber at
vertex `v`. The entries of `element` are powers of the cyclic generators
used by `fiber_representation(E, v)`.
"""
function age(E::OrbifoldGKMVectorBundle, v::Int, element::AbstractVector{<:Integer})
  G = baseof(E)
  @req 1 <= v <= num_vertices(G) "Vertex index out of bounds"
  orders = G.vertex_isotropy[v].isotropy_group
  @req length(element) == length(orders) "Expected one exponent per cyclic stabilizer factor"

  rep = fiber_representation(E, v)
  result = QQ(0)
  for j in 1:rank(E)
    exponent = sum(
      QQ(element[i]) * rep[i, j] / order for (i, order) in enumerate(orders);
      init=QQ(0),
    )
    result += exponent - floor(exponent)
  end
  return result
end

function age(E::OrbifoldGKMVectorBundle, label::String)
  G = baseof(E)
  v = findfirst(v -> GKMtools.label(G, v) == label, 1:num_vertices(G))
  @req !isnothing(v) "No vertex with the given label"
  return age(E, v)
end