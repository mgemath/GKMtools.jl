export ChenRuanCohomology, ChenRuanClass, chen_ruan_cohomology
export chen_ruan_class, sector_unit, sector_age, chen_ruan_degree, integrate_chen_ruan

"""
The rational equivariant Chen–Ruan ring of an orbifold GKM graph. The
underlying module is the sum of the polynomial GKM rings of its inertia
sectors, with each sector shifted by twice its age.
"""
struct ChenRuanCohomology{I<:InertiaStack}
  inertia::I
  coefficients::QQMPolyRing
  ages::Vector{QQFieldElem}
  slots::Vector{Dict{Tuple{Vararg{Int}},Tuple{Int,Int}}}
  weights::Vector{Vector{QQMPolyRingElem}}
  character_ages::Vector{Dict{Tuple{Vararg{Int}},Vector{QQFieldElem}}}
end

"""
    chen_ruan_cohomology(G::IsotropyGKMGraph)
    chen_ruan_cohomology(IX::InertiaStack)

Construct the rational equivariant Chen–Ruan ring using polynomial
restrictions. For a geometric target, the sector graphs must give the
rational GKM presentations of the inertia sectors.
"""
chen_ruan_cohomology(G::IsotropyGKMGraph) = chen_ruan_cohomology(inertia_stack(G))

function chen_ruan_cohomology(IX::InertiaStack)
  G = IX.base
  S = equivariant_coefficient_ring(G)
  t = collect(gens(S))
  slots = [Dict{Tuple{Vararg{Int}},Tuple{Int,Int}}() for _ in vertices(G)]
  character_ages = [Dict{Tuple{Vararg{Int}},Vector{QQFieldElem}}() for _ in vertices(G)]
  ages = QQFieldElem[]
  for (k, sector) in enumerate(IX)
    labels = vertices_structure(sector)
    age = first(labels).age
    @req all(iv.age == age for iv in labels) "Age must be constant on each inertia sector"
    push!(ages, age)
    for (j, iv) in enumerate(labels)
      v, g = iv.vertex_index, iv.sector_element
      slots[v][Tuple(g)] = (k, j)
      character_ages[v][Tuple(g)] = [
        _inertia_character_age(G.vertex_isotropy[v], g, i) for i in eachindex(flags(G, v))
      ]
    end
  end
  weights = [
    QQMPolyRingElem[_flag_weight_class(G, v, i, t) * inv(QQ(_orbifold_tangent_order(f)))
                   for (i, f) in enumerate(flags(G, v))]
    for v in vertices(G)
  ]
  return ChenRuanCohomology(IX, S, ages, slots, weights, character_ages)
end

equivariant_coefficient_ring(H::ChenRuanCohomology) = H.coefficients
Base.length(H::ChenRuanCohomology) = length(H.inertia)
sector_age(H::ChenRuanCohomology, k::Integer) = H.ages[k]

"""A Chen–Ruan class represented by polynomial restrictions on each inertia sector."""
struct ChenRuanClass{H<:ChenRuanCohomology}
  ring::H
  values::Vector{Vector{QQMPolyRingElem}}
end

Base.parent(c::ChenRuanClass) = c.ring
Oscar.restrictions(c::ChenRuanClass) = copy.(c.values)
Base.getindex(c::ChenRuanClass, k::Integer) = copy(c.values[k])

Base.zero(H::ChenRuanCohomology) = ChenRuanClass(
  H, [fill(zero(H.coefficients), num_vertices(S)) for S in H.inertia],
)

function Base.one(H::ChenRuanCohomology)
  result = zero(H)
  for v in vertices(H.inertia.base)
    identity_element = Tuple(zeros(Int, length(H.inertia.base.vertex_isotropy[v].isotropy_group)))
    k, j = H.slots[v][identity_element]
    result.values[k][j] = one(H.coefficients)
  end
  return result
end

Base.zero(c::ChenRuanClass) = zero(parent(c))
Base.one(c::ChenRuanClass) = one(parent(c))
Base.iszero(c::ChenRuanClass) = all(v -> all(iszero, v), c.values)
Base.isone(c::ChenRuanClass) = c == one(c)
Base.:(==)(a::ChenRuanClass, b::ChenRuanClass) = parent(a) === parent(b) && a.values == b.values

"""
    chen_ruan_class(H, k, values)

Construct a class supported on sector `k` from its polynomial fixed-point
restrictions in that sector's vertex order. The restrictions must satisfy the
sector's GKM relations. A polynomial GKM class on the sector is also accepted.
"""
function chen_ruan_class(H::ChenRuanCohomology, k::Integer, values::AbstractVector)
  sector = H.inertia[k]
  length(values) == num_vertices(sector) || throw(DimensionMismatch(
    "expected $(num_vertices(sector)) vertex restrictions, got $(length(values))",
  ))
  S = H.coefficients
  polynomial_values = QQMPolyRingElem[S(value) for value in values]
  t = collect(gens(S))
  for e in edges(sector)
    difference = polynomial_values[src(e)] - polynomial_values[dst(e)]
    weight = _weight_class(sector, e, t)
    @req (iszero(difference) || (!iszero(weight) && first(divides(difference, weight)))) "Restrictions must satisfy the sector's GKM relations"
  end
  result = zero(H)
  result.values[k] = polynomial_values
  return result
end

function chen_ruan_class(H::ChenRuanCohomology, k::Integer, c::GKMClass)
  @req graph(c) === H.inertia[k] "The class must belong to the chosen inertia sector"
  S = equivariant_coefficient_ring(graph(c))
  polynomials = [parent(value) === S ? value : _fraction_to_polynomial(S, value) for value in c.restrictions]
  t = collect(gens(H.coefficients))
  values = [isempty(t) ? H.coefficients(constant_coefficient(value)) : evaluate(value, t)
            for value in polynomials]
  return chen_ruan_class(H, k, values)
end

"""
    sector_unit(H, k)

Return the class equal to one on sector `k` and zero on the other sectors.
"""
sector_unit(H::ChenRuanCohomology, k::Integer) =
  chen_ruan_class(H, k, fill(one(H.coefficients), num_vertices(H.inertia[k])))

function Base.:+(a::ChenRuanClass, b::ChenRuanClass)
  @req parent(a) === parent(b) "Classes must belong to the same Chen–Ruan ring"
  return ChenRuanClass(parent(a), a.values + b.values)
end

Base.:-(a::ChenRuanClass) = ChenRuanClass(parent(a), map(v -> -v, a.values))
Base.:-(a::ChenRuanClass, b::ChenRuanClass) = a + (-b)

function Base.:*(f::Union{Number,ZZRingElem,QQFieldElem,QQMPolyRingElem}, c::ChenRuanClass)
  scalar = parent(c).coefficients(f)
  return ChenRuanClass(parent(c), [scalar .* values for values in c.values])
end

Base.:*(c::ChenRuanClass, f::Union{Number,ZZRingElem,QQFieldElem,QQMPolyRingElem}) = f * c

function Base.:*(a::ChenRuanClass, b::ChenRuanClass)
  H = parent(a)
  @req H === parent(b) "Classes must belong to the same Chen–Ruan ring"
  result = zero(H)
  for v in vertices(H.inertia.base)
    orders = H.inertia.base.vertex_isotropy[v].isotropy_group
    slots, ages, weights = H.slots[v], H.character_ages[v], H.weights[v]
    for (g, (kg, jg)) in slots
      av = a.values[kg][jg]
      iszero(av) && continue
      for (h, (kh, jh)) in slots
        bv = b.values[kh][jh]
        iszero(bv) && continue
        m = ntuple(i -> Int(mod(ZZ(g[i]) + h[i], orders[i])), length(orders))
        k, j = slots[m]
        contribution = av * bv
        # Goldin–Holm–Knutson, arXiv:math/0502429, (2.1). The logweight carry
        # includes both the obstruction Euler class and
        # the pushforward from the simultaneous fixed locus to the gh sector.
        for i in eachindex(weights)
          if ages[g][i] + ages[h][i] >= 1
            contribution *= weights[i]
          end
        end
        result.values[k][j] += contribution
      end
    end
  end
  return result
end

function Base.:^(c::ChenRuanClass, n::Integer)
  @req n >= 0 "The exponent must be nonnegative"
  iszero(n) && return one(c)
  isone(n) && return c
  return Base.power_by_squaring(c, n)
end

"""
    chen_ruan_degree(c)

Return the cohomological degree of a nonzero homogeneous class, including the
twice-age shift. Return `nothing` for zero or an inhomogeneous class.
"""
function chen_ruan_degree(c::ChenRuanClass)
  degree = nothing
  for (k, values) in enumerate(c.values), value in values, monomial in monomials(value)
    d = 2 * (total_degree(monomial) + sector_age(parent(c), k))
    isnothing(degree) || degree == d || return nothing
    degree = d
  end
  return degree
end

"""
    integrate_chen_ruan(c)

Integrate the untwisted component by equivariant localization, including the
reciprocal fixed-point stabilizer orders. Applying this to a product computes
the Chen–Ruan pairing.
"""
function integrate_chen_ruan(c::ChenRuanClass)
  H = parent(c)
  G = H.inertia.base
  K = get_cohomology(G).localized_coefficient_ring
  result = zero(K)
  for v in vertices(G)
    orders = G.vertex_isotropy[v].isotropy_group
    k, j = H.slots[v][Tuple(zeros(Int, length(orders)))]
    denominator = prod(ZZ.(orders); init=ZZ(1)) * prod(H.weights[v]; init=one(H.coefficients))
    result += K(c.values[k][j]) / K(denominator)
  end
  return result
end

Base.show(io::IO, H::ChenRuanCohomology) =
  print(io, "Equivariant Chen–Ruan cohomology with ", length(H), " sectors")

Base.show(io::IO, c::ChenRuanClass) = print(io, "Chen–Ruan class with restrictions ", c.values)
