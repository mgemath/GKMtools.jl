@doc raw"""
    is_admissible_drawing(D::GKMDrawing) -> Bool

Return whether `D` is admissible in the sense of [BGHDrawings](@cite), that is, whether every edge has two distinct endpoint positions.
"""
function is_admissible_drawing(D::GKMDrawing)
  positions = D.coordinates
  return all(e -> any(j -> positions[j, src(e)] != positions[j, dst(e)], axes(positions, 1)), edges(graph(D.graph)))
end

@doc raw"""
    is_convex_drawing(D::GKMDrawing) -> Bool

Return whether `D` is convex in the sense of [BGHDrawings](@cite),
that is, whether `D` is admissible and every displacement from a vertex to a
distinct vertex is a nonnegative linear combination of the outgoing edge
displacements, with at least one coefficient strictly positive.
The test uses the stored vertex coordinates of `D`.
"""
function is_convex_drawing(D::GKMDrawing)
  _require_compact_drawing(_drawing_core(D.graph))
  return _is_convex_drawing(D)
end

function _is_convex_drawing(D::GKMDrawing)
  is_admissible_drawing(D) || return false
  G, positions = D.graph, D.coordinates
  g = graph(G)
  nv(g) <= 1 && return true
  for v in vertices(G)
    neighbors = all_neighbors(g, v)
    isempty(neighbors) && return false
    length(neighbors) == nv(g) - 1 && continue
    directions = Vector{QQFieldElem}[]
    for w in neighbors
      weight_vector = _drawing_weight(G, Edge(v, w))
      k = findfirst(!iszero, weight_vector)
      orientation = sign(positions[k, w] - positions[k, v]) * sign(weight_vector[k])
      push!(directions, orientation .* weight_vector)
    end
    cone = positive_hull(matrix(QQ, directions))
    equations = [vec(Oscar.normal_vector(h)) for h in Oscar.linear_span(cone)]
    inequalities = [vec(Oscar.normal_vector(h)) for h in facets(cone)]
    includes_zero = !is_pointed(cone)
    for u in vertices(G)
      (u == v || has_edge(g, v, u)) && continue
      displacement = positions[:, u] - positions[:, v]
      if all(iszero, displacement)
        includes_zero || return false
      else
        all(a -> iszero(_drawing_dot(a, displacement)), equations) || return false
        all(a -> _drawing_dot(a, displacement) <= 0, inequalities) || return false
      end
    end
  end
  return true
end

struct _DrawingChambers{S<:GKMDrawingSpace}
  space::S
  identify_opposites::Bool
end

mutable struct _DrawingChamberState
  queue::Vector{BitVector}
  seen::Set{BitVector}
  head::Int
end

Base.IteratorSize(::Type{<:_DrawingChambers}) = Base.SizeUnknown()
Base.IteratorEltype(::Type{<:_DrawingChambers}) = Base.EltypeUnknown()
Base.isdone(iterator::_DrawingChambers) = any(iszero, iterator.space.edge_walls)
Base.isdone(::_DrawingChambers, ::Nothing) = true
Base.isdone(::_DrawingChambers, state::_DrawingChamberState) = state.head > length(state.queue)

function _drawing_chamber_cone(space, signature)
  inequalities = zero_matrix(QQ, length(signature), dim(space))
  for i in eachindex(signature), j in 1:dim(space)
    # Oscar takes inequalities of the form A * x <= 0.
    inequalities[i, j] = signature[i] ? -space.normals[i][j] : space.normals[i][j]
  end
  return cone_from_inequalities(inequalities)
end

function _drawing_ray_scale(squared_norm::QQFieldElem)
  numerator_norm = BigInt(numerator(squared_norm))
  denominator_norm = BigInt(denominator(squared_norm))
  exponent = fld(ndigits(numerator_norm; base=2) - ndigits(denominator_norm; base=2), 2)

  # Put the squared norm in [1, 4) using a power-of-two scale on the ray.
  if exponent >= 0
    denominator_norm <<= 2 * exponent
  else
    numerator_norm <<= -2 * exponent
  end
  if numerator_norm < denominator_norm
    numerator_norm <<= 2
    exponent -= 1
  end

  # Round the reciprocal norm down on a fixed grid, then include the ray scale.
  fraction_bits = 20
  mantissa = isqrt(div(denominator_norm << (2 * fraction_bits), numerator_norm))
  shift = fraction_bits + exponent
  return shift >= 0 ? QQ(mantissa, BigInt(1) << shift) : QQ(mantissa << -shift)
end

function _drawing_chamber_representative(space, cone)
  scalars = fill(QQ(0), nrows(space.basis))
  for ray in rays(cone)
    coefficients = vec(Matrix(space.basis * matrix(QQ, dim(space), 1, collect(ray))))
    squared_norm = sum((coefficients[i]^2 * space.squared_weight_norms[i]
                        for i in eachindex(coefficients)); init=QQ(0))
    scalars .+= _drawing_ray_scale(squared_norm) .* coefficients
  end
  return GKMDrawing(space.graph, _tree_positions(space, scalars), Val(:checked))
end

function _drawing_signature(iterator, signature)
  return iterator.identify_opposites && !signature[1] ? .!signature : signature
end

function Base.iterate(iterator::_DrawingChambers)
  space = iterator.space
  Base.isdone(iterator) && return nothing
  isempty(space.normals) && return GKMDrawing(space, QQFieldElem[]), nothing
  initial = BitVector(_initial_sign_vector(space.normals, dim(space)) .> 0)
  signature = _drawing_signature(iterator, initial)
  state = _DrawingChamberState([signature], Set([signature]), 1)
  return iterate(iterator, state)
end

Base.iterate(::_DrawingChambers, ::Nothing) = nothing

function Base.iterate(iterator::_DrawingChambers, state::_DrawingChamberState)
  Base.isdone(iterator, state) && return nothing
  space = iterator.space
  signature = state.queue[state.head]
  cone = _drawing_chamber_cone(space, signature)
  representative = _drawing_chamber_representative(space, cone)
  walls = [space.wall_indices[_canonical_normal(vec(Oscar.normal_vector(facet)))] for facet in facets(cone)]
  for wall in sort!(walls)
    neighbor = copy(signature)
    neighbor[wall] = !neighbor[wall]
    neighbor = _drawing_signature(iterator, neighbor)
    if !(neighbor in state.seen)
      push!(state.seen, neighbor)
      push!(state.queue, neighbor)
    end
  end
  state.head += 1
  return representative, state
end

@doc raw"""
    admissible_drawing_representatives(G_or_space; identify_opposites=false)

Lazily enumerate one admissible drawing per chamber of the edge-collapse
arrangement. Starting from the moment curve, visit adjacent chambers in
breadth-first order. With `identify_opposites=true`, visit one of each pair of
opposite chambers. A representative sums the rays of the chamber closure,
each scaled by a positive rational approximation to the reciprocal of the
Euclidean norm of its combined edge displacements. Each traversal has its
own state, which advances in place when passed to `iterate`.

```jldoctest
julia> G = projective_space(GKMGraph, 1);

julia> A, B = collect(admissible_drawing_representatives(G));

julia> drawing_positions(A) == -drawing_positions(B)
true

julia> length(collect(admissible_drawing_representatives(G; identify_opposites=true)))
1
```
"""
function admissible_drawing_representatives(space::GKMDrawingSpace; identify_opposites::Bool=false)
  return _DrawingChambers(space, identify_opposites)
end

admissible_drawing_representatives(G::_DrawableGKMGraph; kwargs...) =
  admissible_drawing_representatives(drawing_space(G); kwargs...)

@doc raw"""
    convex_drawing_representatives(G_or_space; identify_opposites=false)

Lazily filter [`admissible_drawing_representatives`](@ref) with [`is_convex_drawing`](@ref).

```jldoctest
julia> G = gkm_2d([1 0; 0 1; -1 0; 1 -1]);

julia> length(collect(convex_drawing_representatives(G))),
       length(collect(convex_drawing_representatives(G; identify_opposites=true)))
(4, 2)
```
"""
function convex_drawing_representatives(space::GKMDrawingSpace; kwargs...)
  _require_compact_drawing(_drawing_core(space.graph))
  return _convex_drawing_representatives(space; kwargs...)
end

convex_drawing_representatives(G::_DrawableGKMGraph; kwargs...) =
  _convex_drawing_representatives(drawing_space(G); kwargs...)

_convex_drawing_representatives(space; kwargs...) =
  Iterators.filter(_is_convex_drawing, admissible_drawing_representatives(space; kwargs...))

function _drawing_witness(iterator)
  initial = iterate(iterator)
  isnothing(initial) && return false, nothing
  return true, initial[1]
end

@doc raw"""
    has_admissible_drawing(G_or_space; identify_opposites=false)

Return `(true, drawing)` for the first admissible representative, or
`(false, nothing)` when no admissible drawing exists.

The twisted 8-gon admits an admissible drawing.

```jldoctest
julia> G = gkm_2d([1 0; 0 1; -1 0; 0 -1; 1 0; 0 1; -1 0; 0 -1]);

julia> found, D = has_admissible_drawing(G);

julia> found, is_admissible_drawing(D)
(true, true)
```

In the double tetrahedron of [BGHDrawings](@cite), vertices 1 and 2 coincide,
as do vertices 3–5 with vertices 6–8, respectively. All four pairs are
nonadjacent, so the drawing is admissible.

```jldoctest
julia> basis_vectors = ([1, 0, 0], [0, 1, 0], [0, 0, 1]);

julia> spokes = [(v, offset + i, basis_vectors[i]) for (v, offset) in ((1, 2), (2, 5)) for i in 1:3];

julia> bridges = [(i + 2, j + 5, basis_vectors[j] - basis_vectors[i]) for i in 1:3 for j in 1:3 if i != j];

julia> G = GKMtools._gkm_data_from_weighted_edges(8, 3, vcat(spokes, bridges));

julia> found, D = has_admissible_drawing(G);

julia> positions = drawing_positions(D);

julia> found, positions[:, 1] == positions[:, 2], positions[:, 3:5] == positions[:, 6:8]
(true, true, true)
```

The flag graph with three independent axial directions in [BGHDrawings](@cite)
has only constant drawings. Each edge runs between one of vertices 1–3 and
one of vertices 4–6. We supply a lift of its unsigned axial function directly
as `GKMCombinatorialData`.

```jldoctest
julia> basis_vectors = ([1, 0, 0], [0, 1, 0], [0, 0, 1]);

julia> labeled_edges = [(i, j + 3, basis_vectors[mod1(i + j - 1, 3)]) for i in 1:3 for j in 1:3];

julia> G = GKMtools._gkm_data_from_weighted_edges(6, 3, labeled_edges);

julia> dim(drawing_space(G)), has_admissible_drawing(G)
(0, (false, nothing))
```
"""
has_admissible_drawing(G_or_space; kwargs...) =
  _drawing_witness(admissible_drawing_representatives(G_or_space; kwargs...))

@doc raw"""
    has_convex_drawing(G_or_space; identify_opposites=false)

Return `(true, drawing)` for the first convex representative, or
`(false, nothing)` when no convex drawing exists.

The twisted 8-gon has admissible drawings but no convex drawing.

```jldoctest
julia> G = gkm_2d([1 0; 0 1; -1 0; 0 -1; 1 0; 0 1; -1 0; 0 -1]);

julia> has_convex_drawing(G; identify_opposites=true)
(false, nothing)
```
"""
has_convex_drawing(G_or_space; kwargs...) =
  _drawing_witness(convex_drawing_representatives(G_or_space; kwargs...))

@doc raw"""
    positive_drawing_representative(G_or_space)

Return a drawing in which every edge displacement is a strictly positive
multiple of its signed axial function value, or `nothing` if that chamber is empty.

```jldoctest
julia> D = positive_drawing_representative(projective_space(GKMGraph, 1));

julia> Tuple(round.(drawing_positions(D, Float64)[:, 2]; digits=6))
(-0.707107, 0.707107)
```
"""
function positive_drawing_representative(space::GKMDrawingSpace)
  any(iszero, space.edge_walls) && return nothing
  isempty(space.normals) && return GKMDrawing(space, QQFieldElem[])
  signs = zeros(Int8, length(space.normals))
  for signed_wall in space.edge_walls
    wall = abs(signed_wall)
    required = sign(signed_wall)
    signs[wall] == -required && return nothing
    signs[wall] = required
  end
  cone = _drawing_chamber_cone(space, signs .> 0)
  dim(cone) == dim(space) || return nothing
  return _drawing_chamber_representative(space, cone)
end

positive_drawing_representative(G::_DrawableGKMGraph) = positive_drawing_representative(drawing_space(G))

@doc raw"""
    has_positive_drawing(G_or_space)

Return `(true, drawing)` if the positive edge chamber exists, or
`(false, nothing)` otherwise.

In this example every vertex has three outgoing axial function values that
sum to zero. A generic linear functional on a positive drawing would need a
minimum at some vertex, where it would be positive on all three values.

```jldoctest
julia> axial_values = ([1, 0], [0, 1], [-1, -1]);

julia> labeled_edges = [(i, j + 3, axial_values[mod1(i + j - 1, 3)]) for i in 1:3 for j in 1:3];

julia> G = GKMtools._gkm_data_from_weighted_edges(6, 2, labeled_edges);

julia> has_admissible_drawing(G)[1], has_positive_drawing(G)
(true, (false, nothing))
```
"""
function has_positive_drawing(G_or_space)
  representative = positive_drawing_representative(G_or_space)
  return !isnothing(representative), representative
end
