export OrdinaryChenRuanCohomology, OrdinaryChenRuanClass
export ordinary_chen_ruan_cohomology, ordinary_chen_ruan_class

"""The quotient of an equivariant Chen–Ruan ring by the equivariant parameters."""
struct OrdinaryChenRuanCohomology{H<:ChenRuanCohomology}
  equivariant::H
end

"""
    ordinary_chen_ruan_cohomology(H::ChenRuanCohomology)
    ordinary_chen_ruan_cohomology(G::IsotropyGKMGraph)

Construct the ordinary rational Chen–Ruan ring for equivariantly formal
inertia sectors. Apply the resulting ring to an equivariant class to take its
image in the quotient.
"""
ordinary_chen_ruan_cohomology(H::ChenRuanCohomology) = OrdinaryChenRuanCohomology(H)
ordinary_chen_ruan_cohomology(G::IsotropyGKMGraph) =
  ordinary_chen_ruan_cohomology(chen_ruan_cohomology(G))

"""A class in the quotient by the positive-degree equivariant parameters."""
struct OrdinaryChenRuanClass{C<:ChenRuanClass}
  representative::C

  OrdinaryChenRuanClass(c::C, ::Val{:reduced}) where {C<:ChenRuanClass} = new{C}(c)
end

function _chen_ruan_monomials(S, d)
  t = gens(S)
  d == 0 && return [one(S)]
  return [prod(t[i] for i in inds)
          for inds in Combinatorics.with_replacement_combinations(eachindex(t), d)]
end

# Build the homogeneous spline space using the remainder modulo each axial weight.
function _chen_ruan_spline_basis(S, sector, monomials)
  n = length(monomials)
  coords = zero_matrix(QQ, num_edges(sector) * n, num_vertices(sector) * n)
  t = collect(gens(S))
  for (k, e) in enumerate(edges(sector))
    alpha = _weight_class(sector, e, t)
    for (j, m) in enumerate(monomials)
      remainder = iszero(alpha) ? m : last(divrem(m, alpha))
      for (i, term) in enumerate(monomials)
        row = (k - 1) * n + i
        coefficient = coeff(remainder, term)
        coords[row, (src(e) - 1) * n + j] = coefficient
        coords[row, (dst(e) - 1) * n + j] = -coefficient
      end
    end
  end
  return nullspace(coords)
end

function _chen_ruan_reduce_degree!(output, values, S, sector, d)
  low = _chen_ruan_monomials(S, d - 1)
  high = _chen_ruan_monomials(S, d)
  n, t = num_vertices(sector), gens(S)
  nlow, nhigh = length(low), length(high)
  dimension, basis = _chen_ruan_spline_basis(S, sector, low)
  ideal = zero_matrix(QQ, length(t) * dimension, n * nhigh)
  indices = Dict(m => i for (i, m) in enumerate(high))
  for (k, variable) in enumerate(t), (j, m) in enumerate(low)
    index = indices[variable * m]
    for b in 1:dimension, v in 1:n
      ideal[(k - 1) * dimension + b, (v - 1) * nhigh + index] =
        basis[(v - 1) * nlow + j, b]
    end
  end
  rank_ideal, reduced = rref(ideal)
  coordinates = QQFieldElem[coeff(value, m) for value in values for m in high]
  for row in 1:rank_ideal
    pivot = findfirst(j -> !iszero(reduced[row, j]), eachindex(coordinates))
    scale = coordinates[pivot]
    for j in pivot:length(coordinates)
      coordinates[j] -= scale * reduced[row, j]
    end
  end
  for v in 1:n, (j, monomial) in enumerate(high)
    output[v] += coordinates[(v - 1) * nhigh + j] * monomial
  end
  return nothing
end

"""
    ordinary_chen_ruan_class(c::ChenRuanClass)

Take the image of `c` in the quotient by the positive-degree equivariant
parameters. Reduction is performed in the spline module. Evaluation of the
fixed-point restrictions at zero would lose ordinary positive-degree classes.
"""
function ordinary_chen_ruan_class(c::ChenRuanClass)
  H = parent(c)
  S = H.coefficients
  result = zero(H)
  for (k, values) in enumerate(c.values)
    result.values[k] = [S(constant_coefficient(v)) for v in values]
    degrees = Set(Int(total_degree(m)) for p in values for m in monomials(p) if !isone(m))
    for d in degrees
      _chen_ruan_reduce_degree!(result.values[k], values, S, H.inertia[k], d)
    end
  end
  return OrdinaryChenRuanClass(result, Val(:reduced))
end

function (H::OrdinaryChenRuanCohomology)(c::ChenRuanClass)
  @req parent(c) === H.equivariant "The class must belong to the underlying equivariant ring"
  return ordinary_chen_ruan_class(c)
end

Base.parent(c::OrdinaryChenRuanClass) = ordinary_chen_ruan_cohomology(parent(c.representative))
Base.zero(H::OrdinaryChenRuanCohomology) = OrdinaryChenRuanClass(zero(H.equivariant), Val(:reduced))
Base.one(H::OrdinaryChenRuanCohomology) = OrdinaryChenRuanClass(one(H.equivariant), Val(:reduced))
Base.zero(c::OrdinaryChenRuanClass) = zero(parent(c))
Base.one(c::OrdinaryChenRuanClass) = one(parent(c))
Base.iszero(c::OrdinaryChenRuanClass) = iszero(c.representative)
Base.isone(c::OrdinaryChenRuanClass) = isone(c.representative)
Base.:(==)(a::OrdinaryChenRuanClass, b::OrdinaryChenRuanClass) =
  a.representative == b.representative
Base.:+(a::OrdinaryChenRuanClass, b::OrdinaryChenRuanClass) =
  OrdinaryChenRuanClass(a.representative + b.representative, Val(:reduced))
Base.:-(a::OrdinaryChenRuanClass) = OrdinaryChenRuanClass(-a.representative, Val(:reduced))
Base.:-(a::OrdinaryChenRuanClass, b::OrdinaryChenRuanClass) = a + (-b)
Base.:*(a::OrdinaryChenRuanClass, b::OrdinaryChenRuanClass) =
  ordinary_chen_ruan_class(a.representative * b.representative)

function Base.:*(f::Union{Number,ZZRingElem,QQFieldElem}, c::OrdinaryChenRuanClass)
  return OrdinaryChenRuanClass(QQ(f) * c.representative, Val(:reduced))
end

Base.:*(c::OrdinaryChenRuanClass, f::Union{Number,ZZRingElem,QQFieldElem}) = f * c

function Base.:^(c::OrdinaryChenRuanClass, n::Integer)
  @req n >= 0 "The exponent must be nonnegative"
  iszero(n) && return one(c)
  isone(n) && return c
  return Base.power_by_squaring(c, n)
end

chen_ruan_degree(c::OrdinaryChenRuanClass) = chen_ruan_degree(c.representative)

Base.show(io::IO, c::OrdinaryChenRuanClass) =
  print(io, "Ordinary Chen–Ruan class represented by ", c.representative.values)
