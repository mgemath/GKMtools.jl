# Liu–Sheshmani, Lemma 6.6 and Theorem 6.9, for a single degree-one edge
# with a marking at each endpoint.
function _orbifold_degree_one_curve(G, beta, insertions)
    @req length(insertions) == 2 "Degree-one orbifold curve invariants require two insertions"
    @req num_edges(G) == 1 && num_vertices(G) == 2 && is_compact(G) "Positive-degree localization requires a single compact orbifold curve"
    e = only(edges(G))
    @req beta == curve_class(G, e) "Positive-degree localization currently supports degree one"
    @req all(length(flags(G, v)) == 1 for v in vertices(G)) "The target must be an orbifold curve"
    @req all(iszero(insertion.psi) for insertion in insertions) "Degree-one orbifold curve invariants require primary insertions"

    field = get_cohomology(G).localized_coefficient_ring
    support = [unique([v for ((v, _), value) in insertion.restrictions if !iszero(value)])
               for insertion in insertions]
    any(isempty, support) && return zero(field)
    @req all(length(s) == 1 for s in support) && only(support[1]) != only(support[2]) "The insertions must be supported at distinct endpoints"

    t = gens_coeffRing(G)
    result = one(field)
    for (insertion, s) in zip(insertions, support)
        v = only(s)
        isotropy = G.vertex_isotropy[v]
        @req length(isotropy.isotropy_group) <= 1 && isempty(only(G.flag_isotropy[v]).isotropy_group) "The target curve must have trivial generic stabilizer and cyclic endpoint stabilizers"
        if isempty(isotropy.isotropy_group)
            # The smooth endpoint contributes the single moving tangent weight.
            result *= get(insertion.restrictions, (v, ()), zero(field))
            result /= _flag_weight_class(G, v, 1, t)
        else
            order = only(isotropy.isotropy_group)
            character = mod(isotropy.tangent_rep[1, 1], order)
            @req gcd(character, order) == 1 "The tangent character must be faithful"
            monodromy = Int(invmod(character, ZZ(order)))
            result *= get(insertion.restrictions, (v, (monodromy,)), zero(field))
        end
    end

    # The degree-one map is an isomorphism, so the edge automorphism
    # factor and both marked-end terms are one.
    return result
end
