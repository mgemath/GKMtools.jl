# Constant-map terms of Liu–Sheshmani, arXiv:1807.05697, §6.7–6.8.
export OrbifoldGWInsertion, orbifold_gromov_witten

"""
    OrbifoldGWInsertion(G, restrictions; psi=0)

Specify an equivariant class on the inertia stack by its fixed-point restrictions.
Each key is `(vertex, monodromy)`, where `monodromy` lists residues in the cyclic
factors of the vertex isotropy group. Omitted restrictions vanish. The
nonnegative exponent `psi` refers to the cotangent class of the coarse curve.
"""
struct OrbifoldGWInsertion{G,R}
    graph::G
    restrictions::Dict{Tuple{Int,Tuple{Vararg{Int}}},R}
    psi::Int

    function OrbifoldGWInsertion(G::IsotropyGKMGraph, restrictions::AbstractDict;
                                 psi::Integer=0)
        @req psi >= 0 "The psi exponent must be nonnegative"
        field = get_cohomology(G).localized_coefficient_ring
        values = Dict{Tuple{Int,Tuple{Vararg{Int}}},typeof(zero(field))}()
        for ((v, monodromy), value) in restrictions
            @req 1 <= v <= num_vertices(G) "Invalid fixed vertex"
            orders = G.vertex_isotropy[v].isotropy_group
            @req length(monodromy) == length(orders) "Wrong number of monodromy residues"
            @req all(0 <= m < d for (m, d) in zip(monodromy, orders)) "Invalid monodromy residue"
            values[(v, Tuple(monodromy))] = field(value)
        end
        return new{typeof(G),typeof(zero(field))}(G, values, Int(psi))
    end
end

"""
    OrbifoldGWInsertion(G, c::GKMClass; psi=0)

Use the class `c` in the untwisted sector.
"""
function OrbifoldGWInsertion(G::IsotropyGKMGraph, c::GKMClass; psi::Integer=0)
    @req graph(c) === G "The class must belong to the target graph"
    return OrbifoldGWInsertion(G, Dict(
        (v, Tuple(zeros(Int, length(G.vertex_isotropy[v].isotropy_group)))) => c.restrictions[v]
        for v in vertices(G)
    ); psi)
end

function _orbifold_gw_character_age(isotropy, monodromy, direction)
    exponent = sum(
        QQ(monodromy[i]) * isotropy.tangent_rep[i, direction] / order
        for (i, order) in enumerate(isotropy.isotropy_group);
        init=QQ(0),
    )
    return exponent - floor(exponent)
end

function _orbifold_constant_vertex(G, v, monodromies, remaining_degree, psi_integral, t, field)
    isotropy = G.vertex_isotropy[v]
    orders = isotropy.isotropy_group
    all(iszero(mod(sum(m[i] for m in monodromies), order))
        for (i, order) in enumerate(orders)) || return zero(field)

    @req size(isotropy.tangent_rep) == (length(orders), length(flags(G, v))) "Invalid tangent representation"
    result = field(psi_integral / prod(ZZ.(orders); init=ZZ(1)))
    obstruction_rank = 0
    for (i, flag) in enumerate(flags(G, v))
        age = sum(_orbifold_gw_character_age(isotropy, m, i) for m in monodromies)
        tangent_weight = _flag_weight_class(G, v, i, t) / _orbifold_tangent_order(flag)
        if iszero(age)
            result /= tangent_weight
        else
            # Orbifold Riemann–Roch for a nontrivial character of a genus-zero source.
            rank = Int(age) - 1
            obstruction_rank += rank
            result *= tangent_weight^rank
        end
    end

    remaining_degree > obstruction_rank && return zero(field)
    @req remaining_degree == 0 "This invariant requires positive-degree orbifold Hodge classes"
    return result
end

"""
    orbifold_gromov_witten(G, beta, insertions; g=0)

Compute an equivariant orbifold Gromov–Witten invariant in the localized
coefficient field of `G`. Supports stable genus-zero constant maps, including
all three-point invariants and descendants whose contributions require only
degree-zero terms of the obstruction Euler classes. Also supports genus-zero
degree-one maps to a compact orbifold curve with trivial generic stabilizer,
with two primary insertions supported at distinct endpoints.
The class `beta` belongs to
the coarse curve lattice. Each insertion specifies a class on the inertia stack.
"""
function orbifold_gromov_witten(
    G::IsotropyGKMGraph, beta::CurveClass,
    insertions::AbstractVector{<:OrbifoldGWInsertion}; g::Integer=0,
)
    @req g == 0 "Orbifold localization currently supports genus zero"
    @req parent(beta) === GKM_second_homology(G).H2 "The curve class must belong to the target graph"
    @req all(insertion.graph === G for insertion in insertions) "Insertions must belong to the target graph"
    iszero(beta) || return _orbifold_degree_one_curve(G, beta, insertions)
    @req length(insertions) >= 3 "Genus-zero constant maps require at least three markings"

    field = get_cohomology(G).localized_coefficient_ring
    degree = length(insertions) - 3
    psi_degree = sum(insertion.psi for insertion in insertions)
    psi_degree > degree && return zero(field)
    remaining_degree = degree - psi_degree
    psi_integral = QQ(factorial(big(psi_degree))) /
        prod(factorial(big(insertion.psi)) for insertion in insertions)
    t = collect(gens(get_cohomology(G).coefficient_ring))
    result = zero(field)
    for v in vertices(G)
        restrictions = [
            [(m, value) for ((vertex, m), value) in insertion.restrictions
             if vertex == v && !iszero(value)]
            for insertion in insertions
        ]
        for terms in Iterators.product(restrictions...)
            monodromies = map(first, terms)
            factor = _orbifold_constant_vertex(G, v, monodromies, remaining_degree,
                                               psi_integral, t, field)
            result += factor * prod(last, terms)
        end
    end
    return result
end

gromov_witten(G::IsotropyGKMGraph, beta::CurveClass,
              insertions::AbstractVector{<:OrbifoldGWInsertion}; kwargs...) =
    orbifold_gromov_witten(G, beta, insertions; kwargs...)
