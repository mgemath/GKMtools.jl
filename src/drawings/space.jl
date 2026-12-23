const _DrawableGKMGraph = Union{AbstractGKMGraph,GKMCombinatorialData}

_drawing_core(G::AbstractGKMGraph) = core(G)
_drawing_core(data::GKMCombinatorialData) = data

function _require_compact_drawing(data::GKMCombinatorialData)
  _homology_is_compact(data) ||
    throw(ArgumentError("drawing features require a compact GKM graph with no standalone flags"))
  return nothing
end

@doc raw"""
    GKMDrawingSpace(G)

Compute the space of drawings of a nonempty connected compact signed GKM graph modulo translation.
`G` can also be its `GKMCombinatorialData`.
The columns of `space.basis` give a rational basis in edge coordinates, in the
order `edges(G)`. An edge coordinate is the scalar multiplying the corresponding
axial function value.
Use `dim(space)` for the dimension and [`GKMDrawing(space, parameters)`](@ref GKMDrawing)
to turn coordinates in the basis into a drawing with vertex 1 at the origin.

```jldoctest
julia> space = GKMDrawingSpace(projective_space(GKMGraph, 1));

julia> D = GKMDrawing(space, [2]);

julia> Tuple(Tuple(v) for v in eachcol(drawing_positions(D)))
((0, 0), (-2, 2))
```
"""
struct GKMDrawingSpace{G<:_DrawableGKMGraph}
  graph::G
  basis::QQMatrix
  weights::Vector{Vector{QQFieldElem}}
  squared_weight_norms::Vector{QQFieldElem}
  tree::Vector{Tuple{Int,Int,Int}}
  normals::Vector{Vector{QQFieldElem}}
  wall_indices::Dict{Vector{QQFieldElem},Int}
  edge_walls::Vector{Int}
end

dim(space::GKMDrawingSpace) = ncols(space.basis)

@doc raw"""
    drawing_space(G)

Return the [`GKMDrawingSpace`](@ref) of `G`. Use [`edge_collapse_functionals`](@ref)
and [`admissible_drawing_representatives`](@ref) to study its chambers.

```jldoctest
julia> G = projective_space(GKMGraph, 2);

julia> dim(drawing_space(G))
1
```
"""
drawing_space(G::_DrawableGKMGraph) = GKMDrawingSpace(G)

Base.show(io::IO, space::GKMDrawingSpace) = print(io, "GKM drawing space of dimension ", dim(space))

function GKMDrawingSpace(G::_DrawableGKMGraph)
  n = nv(graph(G))
  n > 0 && is_connected(graph(G)) || throw(ArgumentError("the drawing space requires a nonempty connected graph"))
  data = _drawing_core(G)
  _require_compact_drawing(data)
  edge_list, edge_indices = _edge_list_and_indices(data)
  r = rank_torus(G)
  weights = [_drawing_weight(G, e) for e in edge_list]
  cycles = _fundamental_cycles(data, edge_list, edge_indices)
  zero_edges = findall(w -> all(iszero, w), weights)
  relations = zero_matrix(QQ, r * length(cycles) + length(zero_edges), length(edge_list))
  for (i, cycle) in enumerate(cycles), e in cycle
    k = edge_indices[e]
    orientation = e == edge_list[k] ? 1 : -1
    for j in 1:r
      relations[(i - 1) * r + j, k] += orientation * weights[k][j]
    end
  end
  # A zero axial function value fixes the displacement at zero and adds no free scalar.
  for (i, k) in enumerate(zero_edges)
    relations[r * length(cycles) + i, k] = 1
  end
  _, basis = nullspace(relations)

  normals = Vector{QQFieldElem}[]
  wall_indices = Dict{Vector{QQFieldElem},Int}()
  edge_walls = zeros(Int, length(edge_list))
  for i in eachindex(edge_list)
    form = [basis[i, j] for j in 1:ncols(basis)]
    first_nonzero = findfirst(!iszero, form)
    isnothing(first_nonzero) && continue
    canonical = _canonical_normal(form)
    wall = get!(wall_indices, canonical) do
      push!(normals, canonical)
      return length(normals)
    end
    edge_walls[i] = form[first_nonzero] > 0 ? wall : -wall
  end
  squared_weight_norms = [_drawing_dot(w, w) for w in weights]
  return GKMDrawingSpace(G, basis, weights, squared_weight_norms,
                         _drawing_tree(G, edge_list, edge_indices), normals, wall_indices, edge_walls)
end

function _drawing_weight(G, e)
  w = weight(G, e)
  return QQFieldElem[QQ(w[j]) for j in 1:rank_torus(G)]
end
_drawing_dot(a, b) = sum((a[i] * b[i] for i in eachindex(a, b)); init=QQ(0))

function _drawing_tree(G, edge_list, edge_indices)
  tree = Tuple{Int,Int,Int}[]
  visited = falses(nv(graph(G)))
  visited[1] = true
  queue = [1]
  head = 1
  while head <= length(queue)
    u = queue[head]
    head += 1
    for v in all_neighbors(graph(G), u)
      visited[v] && continue
      visited[v] = true
      push!(queue, v)
      e = Edge(u, v)
      k = edge_indices[e]
      push!(tree, (u, v, e == edge_list[k] ? k : -k))
    end
  end
  return tree
end

@doc raw"""
    edge_collapse_functionals(space::GKMDrawingSpace)

Return the distinct edge-collapse forms as rows in the coordinates of
`space.basis`. Proportional forms give a single row. A zero row means that
some edge collapses in every drawing.

For the graph of ``\mathbb{CP}^2``, all three edges define the same collapse wall.

```jldoctest
julia> space = drawing_space(projective_space(GKMGraph, 2));

julia> forms = edge_collapse_functionals(space);

julia> size(forms), forms[1, 1]
((1, 1), 1)
```
"""
function edge_collapse_functionals(space::GKMDrawingSpace)
  rows = length(space.normals) + any(iszero, space.edge_walls)
  forms = zero_matrix(QQ, rows, dim(space))
  for i in eachindex(space.normals), j in 1:dim(space)
    forms[i, j] = space.normals[i][j]
  end
  return forms
end

@doc raw"""
    GKMDrawing(G, positions)
    GKMDrawing(space::GKMDrawingSpace, parameters)

Construct a drawing in the dual Lie algebra of the torus, denoted ``\mathfrak{t}^*``.
Give `positions` as a matrix with one column per vertex, or as a vector of
coordinate lists in vertex order.
`G` can be a compact GKM graph or its `GKMCombinatorialData`.
Every edge displacement must be a scalar multiple of the corresponding signed
axial function value. The check is exact, and floating point inputs are read
as their exact binary rationals. Coordinates are stored over the rationals.
"""
struct GKMDrawing{G<:_DrawableGKMGraph}
  graph::G
  coordinates::Matrix{QQFieldElem}

  GKMDrawing(G::_DrawableGKMGraph, coordinates::Matrix{QQFieldElem}, ::Val{:checked}) =
    new{typeof(G)}(G, coordinates)
end

function Base.show(io::IO, D::GKMDrawing)
  print(io, "GKM drawing with ", nv(graph(D.graph)), " vertices in character dimension ", rank_torus(D.graph))
end

_drawing_rational(x) = QQ(x)::QQFieldElem
function _drawing_rational(x::AbstractFloat)
  isfinite(x) || throw(ArgumentError("drawing coordinates must be finite"))
  return QQ(Rational{BigInt}(x))
end

function GKMDrawing(G::_DrawableGKMGraph, positions)
  _require_compact_drawing(_drawing_core(G))
  coordinates = _explicit_drawing_matrix(G, positions)
  for e in edges(graph(G))
    w = _drawing_weight(G, e)
    delta = coordinates[:, dst(e)] - coordinates[:, src(e)]
    k = findfirst(!iszero, w)
    parallel = isnothing(k) ? all(iszero, delta) : all(j -> delta[j] * w[k] == delta[k] * w[j], eachindex(w))
    parallel || throw(ArgumentError("the displacement on edge $(src(e))–$(dst(e)) must be a scalar multiple of its axial function value"))
  end
  return GKMDrawing(G, coordinates, Val(:checked))
end

function _explicit_drawing_matrix(G, positions::AbstractVector)
  length(positions) == nv(graph(G)) || throw(ArgumentError("provide one position per vertex"))
  r = rank_torus(G)
  all(p -> length(p) == r, positions) || throw(ArgumentError("each position must have $r coordinates"))
  return QQFieldElem[_drawing_rational(positions[v][j]) for j in 1:r, v in eachindex(positions)]
end

function _explicit_drawing_matrix(G, positions::Union{AbstractMatrix,AbstractAlgebra.MatElem})
  size(positions) == (rank_torus(G), nv(graph(G))) ||
    throw(ArgumentError("positions must have one row per character coordinate and one column per vertex"))
  return map(_drawing_rational, Matrix(positions))
end

function GKMDrawing(space::GKMDrawingSpace, parameters::AbstractVector)
  length(parameters) == dim(space) || throw(ArgumentError("provide one parameter per basis vector"))
  values = map(_drawing_rational, parameters)
  scalars = [sum((space.basis[i, j] * values[j] for j in 1:dim(space)); init=QQ(0))
             for i in 1:nrows(space.basis)]
  return GKMDrawing(space.graph, _tree_positions(space, scalars), Val(:checked))
end

function _tree_positions(space, scalars::AbstractVector{QQFieldElem})
  r = rank_torus(space.graph)
  positions = fill(QQ(0), r, nv(graph(space.graph)))
  for (u, v, signed_index) in space.tree
    k = abs(signed_index)
    coefficient = sign(signed_index) * scalars[k]
    for j in 1:r
      positions[j, v] = positions[j, u] + coefficient * space.weights[k][j]
    end
  end
  return positions
end

_drawing_evaluate(::Type{T}, x::QQFieldElem) where {T<:AbstractFloat} = T(BigFloat(x))

@doc raw"""
    drawing_positions(D)
    drawing_positions(D, T::Type{<:AbstractFloat})

Return the rational coordinates of the vertices as columns. Supply a
floating point type to obtain numerical coordinates.
"""
drawing_positions(D::GKMDrawing) = copy(D.coordinates)

function drawing_positions(D::GKMDrawing, ::Type{T}) where {T<:AbstractFloat}
  return map(x -> _drawing_evaluate(T, x), D.coordinates)
end
