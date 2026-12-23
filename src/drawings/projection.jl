import LinearAlgebra
import Random

@doc raw"""
    GKMDrawingProjection(matrix)

Represent a linear map to the plane with a finite floating point matrix
having two rows and one column per character coordinate. Keep `P.matrix`
to reproduce a view.

```jldoctest
julia> P = GKMDrawingProjection([0 1; -1 0]);

julia> Tuple(Tuple(row) for row in eachrow(P.matrix))
((0.0, 1.0), (-1.0, 0.0))
```
"""
struct GKMDrawingProjection
  matrix::Matrix{Float64}

  function GKMDrawingProjection(matrix::Union{AbstractMatrix,AbstractAlgebra.MatElem})
    size(matrix, 1) == 2 || throw(ArgumentError("a projection matrix must have two rows"))
    values = map(Matrix(matrix)) do x
      x isa QQFieldElem ? _drawing_evaluate(Float64, x) : Float64(x)
    end
    all(isfinite, values) || throw(ArgumentError("projection coefficients must be finite"))
    return new(values)
  end
end

@doc raw"""
    project_drawing(D, P::GKMDrawingProjection)

Return the two-row matrix `BigFloat.(P.matrix) * drawing_positions(D, BigFloat)`,
with one column per vertex. The [`tikz_drawing`](@ref) and [`svg_drawing`](@ref)
exporters automatically center and scale each picture.

```jldoctest
julia> G = projective_space(GKMGraph, 1);

julia> D = GKMDrawing(G, [3 2; 4 5]);

julia> P = GKMDrawingProjection([0 2; -1 0]);

julia> Tuple(Tuple(v) for v in eachcol(Int.(project_drawing(D, P))))
((8, -3), (10, -2))
```
"""
function project_drawing(D::GKMDrawing, P::GKMDrawingProjection)
  return _project_positions(drawing_positions(D, BigFloat), P)
end

function _project_positions(positions, P)
  size(P.matrix, 2) == size(positions, 1) ||
    throw(ArgumentError("the projection needs one column per character coordinate"))
  return BigFloat.(P.matrix) * positions
end

function _relative_drawing_positions(D::GKMDrawing)
  positions = D.coordinates
  size(positions, 2) == 0 && return Matrix{BigFloat}(undef, size(positions))
  # Center exact coordinates before evaluating them, also for large translations.
  return map(x -> _drawing_evaluate(BigFloat, x), positions .- positions[:, 1])
end

function _unit_drawing_points(positions)
  extent = maximum(abs, positions; init=zero(eltype(positions)))
  return Float64.(iszero(extent) ? positions : positions ./ extent)
end

@doc raw"""
    drawing_projections(D, count=1; seed=nothing)

Generate candidate views of a drawing, in the original character coordinates.
For one view of a drawing of affine dimension at most two, use a deterministic
projection preserving its span. Otherwise sample `count` orthogonal planar
views of the affine span. An integer `seed` makes sampling repeatable.

```jldoctest
julia> D = positive_drawing_representative(projective_space(GKMGraph, 3));

julia> views = drawing_projections(D, 2; seed=42);

julia> length(views), size(views[1].matrix), views[1].matrix != views[2].matrix
(2, (2, 4), true)

julia> repeat_views = drawing_projections(D, 2; seed=42);

julia> [P.matrix for P in views] == [P.matrix for P in repeat_views]
true
```
"""
function drawing_projections(D::GKMDrawing, count::Integer=1; seed::Union{Nothing,Integer}=nothing)
  return _drawing_projections(_relative_drawing_positions(D), count, seed)
end

function _drawing_projections(positions, count, seed)
  count > 0 || throw(ArgumentError("the number of projections must be positive"))
  r = size(positions, 1)
  points = _unit_drawing_points(positions)
  all(iszero, points) && return [GKMDrawingProjection(zeros(2, r)) for _ in 1:count]
  factorization = LinearAlgebra.svd(points)
  tolerance = maximum(size(points)) * eps(Float64) * first(factorization.S)
  affine_dim = Base.count(>(tolerance), factorization.S)
  basis = factorization.U[:, 1:affine_dim]
  for axis in eachcol(basis)
    pivot = argmax(abs.(axis))
    axis[pivot] < 0 && (axis .*= -1)
  end
  if affine_dim <= 2 && count == 1
    projection = zeros(2, r)
    projection[1:affine_dim, :] = transpose(basis)
    return [GKMDrawingProjection(projection)]
  end
  rng = isnothing(seed) ? Random.default_rng() : Random.MersenneTwister(seed)
  return [_sample_projection(basis, rng) for _ in 1:count]
end

function _sample_projection(basis, rng)
  dimension = size(basis, 2)
  if dimension == 1
    sine, cosine = sincos(2π * Random.rand(rng))
    return GKMDrawingProjection([cosine, sine] * transpose(basis[:, 1]))
  end
  x = LinearAlgebra.normalize(Random.randn(rng, dimension))
  while true
    y = Random.randn(rng, dimension)
    y -= LinearAlgebra.dot(x, y) * x
    LinearAlgebra.norm(y) > eps(Float64) || continue
    return GKMDrawingProjection(transpose(basis * hcat(x, LinearAlgebra.normalize(y))))
  end
end

function _projection_candidates(positions, projections::Union{Nothing,Integer}, seed)
  return _drawing_projections(positions, isnothing(projections) ? 1 : projections, seed)
end

function _projection_candidates(positions, projections::Union{AbstractVector,Tuple}, seed)
  isempty(projections) && throw(ArgumentError("provide at least one projection"))
  return [_as_projection(p) for p in projections]
end

_projection_candidates(positions, projection, seed) = [_as_projection(projection)]
_as_projection(P::GKMDrawingProjection) = P
_as_projection(matrix) = GKMDrawingProjection(matrix)

@doc raw"""
    projection_diagnostics(D, P; tolerance=1e-9)

Return a named tuple of diagnostics for the projection of `D` by `P`.
The function measures vertex positions relative to the first vertex and
normalizes the original and projected drawings independently. It divides each
set of offsets by its largest absolute coordinate, using a divisor of 1 when
all offsets are zero. In the following, distances are Euclidean in those normalized
coordinates.

- `collapsed_edges` counts edges whose projected endpoints are at distance at
  most `tolerance`.
- `new_vertex_collisions` counts unordered vertex pairs whose distance is
  greater than `tolerance` before projection and at most `tolerance` after it.
- `intrinsic_vertex_coincidences` counts unordered vertex pairs whose distance
  before projection is at most `tolerance`.
- `crossings` counts pairs of edges with four distinct vertices whose
  projected segments cross like an X, at a point strictly inside both
  segments. The endpoints of each segment must lie on opposite sides of
  the line through the other segment. The test treats an endpoint as
  lying on that line when the triangle it forms with the other segment
  has area at most `tolerance / 2` in normalized coordinates.
- `minimum_vertex_separation` is the smallest projected distance among
  vertex pairs whose distance before projection exceeds `tolerance`, or
  `nothing` if there is no such pair.

```jldoctest
julia> D = positive_drawing_representative(projective_space(GKMGraph, 1));

julia> stats = projection_diagnostics(D, [1 1; 0 0]);

julia> stats.collapsed_edges, stats.new_vertex_collisions, stats.intrinsic_vertex_coincidences
(1, 1, 0)
```
"""
function projection_diagnostics(D::GKMDrawing, P; tolerance::Real=1e-9)
  isfinite(tolerance) && 0 <= tolerance < 1 || throw(ArgumentError("tolerance must be in [0, 1)"))
  positions = _relative_drawing_positions(D)
  points = _unit_drawing_points(_project_positions(positions, _as_projection(P)))
  return _projection_diagnostics(_unit_drawing_points(positions), points, collect(edges(graph(D.graph))), tolerance)
end

_point_distance(points, u, v) = sqrt(sum((abs2(points[i, u] - points[i, v]) for i in axes(points, 1)); init=0.0))

function _projection_diagnostics(original, points, edge_list, tolerance)
  collapsed_edges = count(e -> _point_distance(points, src(e), dst(e)) <= tolerance, edge_list)
  intrinsic_vertex_coincidences = 0
  new_vertex_collisions = 0
  separation = Inf
  for u in axes(points, 2), v in 1:(u - 1)
    if _point_distance(original, u, v) <= tolerance
      intrinsic_vertex_coincidences += 1
    else
      distance = _point_distance(points, u, v)
      new_vertex_collisions += distance <= tolerance
      separation = min(separation, distance)
    end
  end
  crossings = 0
  for (i, e) in enumerate(edge_list), j in 1:(i - 1)
    crossings += _proper_crossing(points, e, edge_list[j], tolerance)
  end
  minimum_vertex_separation = isfinite(separation) ? separation : nothing
  return (; collapsed_edges, new_vertex_collisions, intrinsic_vertex_coincidences,
          crossings, minimum_vertex_separation)
end

function _proper_crossing(points, e, f, tolerance)
  u, v, a, b = src(e), dst(e), src(f), dst(f)
  (u == a || u == b || v == a || v == b) && return false
  orientation(p, q, w) = (points[1, q] - points[1, p]) * (points[2, w] - points[2, p]) -
                         (points[2, q] - points[2, p]) * (points[1, w] - points[1, p])
  opposite_signs(x, y) = (x > tolerance && y < -tolerance) || (y > tolerance && x < -tolerance)
  return opposite_signs(orientation(u, v, a), orientation(u, v, b)) &&
         opposite_signs(orientation(a, b, u), orientation(a, b, v))
end
