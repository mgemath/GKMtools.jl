@doc raw"""
    stacky_weighted_projective_space_fan(x::Vector{Int})

Takes a vector of positive integer weights `x` and returns a
`WeightedProjectiveSpace` with one ray per row and an incidence matrix
whose rows list the cones in decreasing dimension.
"""
function stacky_weighted_projective_space_fan(x::Vector{Int})
    any(w -> w <= 0, x) && error("Weights must be positive integers.")
    isempty(x) && throw(ArgumentError("the weight vector must be non-empty"))

    n_plus_1 = length(x)
    n = n_plus_1 - 1

    # A simplicial fan for weighted projective space is obtained by taking the
    # standard basis rays in the first n coordinates and one extra ray given by
    # the negative of the remaining weights.
    ray_mat = zero_matrix(ZZ, n_plus_1, n)
    for i in 1:n
        ray_mat[i, i] = 1
    end

    last_ray = -Int.(x[2:end])
    divisor = isempty(last_ray) ? 1 : gcd(abs.(last_ray)...)
    for j in 1:n
        ray_mat[n_plus_1, j] = div(last_ray[j], divisor)
    end

    # For a weighted line, use the rays in the free quotient of the
    # coordinate lattice. The torsion is recorded in the graph isotropy.
    if n == 1
        common = gcd(x[1], x[2])
        ray_mat[1, 1] = div(x[2], common)
        ray_mat[2, 1] = -div(x[1], common)
    end

    # Incidence matrix: every maximal cone omits one ray, so it is indexed by
    # the subsets of rays of size k.
    num_cones = 2^n_plus_1 - 1
    inc_mat = zero!(BitArray(undef, (num_cones, n_plus_1)))
    row_idx = 1
    for k in n:-1:0
        combs = Combinatorics.combinations(1:n_plus_1, k)
        for comb in combs
            for col in comb
                inc_mat[row_idx, col] = true
            end
            row_idx += 1
        end
    end

    return WeightedProjectiveSpace(ray_mat, inc_mat, x)
end

function affine_space_stacky_cone(n::Int)
  n >= 0 || throw(ArgumentError("The dimension must be nonnegative."))

  return StackyCone(
    identity_matrix(ZZ, n),  # stacky rays e₁, …, eₙ
    identity_matrix(ZZ, n),  # primitive rays e₁, …, eₙ
    n,                       # rank of the ambient lattice
    collect(1:n)             # global ray indices
  )
end

function Oscar.weighted_projective_space(::Type{GKMGraph}, x::Vector{Int})
  gkm_graph_of_orbifold_toric(stacky_weighted_projective_space_fan(x))
end
