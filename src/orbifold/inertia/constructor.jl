###############################################################################
# Inertia Stack of an Orbifold GKM Graph
#
# The inertia stack IXof an orbifold GKM graph X has:
#
#   Vertices : pairs (v, g) where v is a vertex of X and g is an element
#              of the isotropy group G_v at v.  The identity element g = 0
#              gives the untwisted sector; all other g give twisted sectors.
#
#   Edges    : (v, g) -- (w, h)  iff
#                (a) there is an edge v--w in X, AND
#                (b) there is an element f in the flag isotropy group whose
#                    images under H_flag -> G_v and H_flag -> G_w are g and h.
#              In other words, the sector element must extend over the
#              one-dimensional stratum represented by the flag.
#
#   Isotropy at (v, g) : the full G_v (abelian, so centralizer = G_v).
#
#   Flag isotropy at (v,g)->(w,h) : the flag isotropy at the original flag v->w.
#
#   Flags    : tangent directions fixed by g, with their original weights.
###############################################################################

###############################################################################
# 1.  Helpers for finite abelian group arithmetic
###############################################################################

"""
    abelian_group_elements(structure::Vector{Int}) -> Vector{Vector{Int}}

Enumerate all elements of Z/n1 × Z/n2 × ... × Z/nk.
Returns a vector of tuples represented as `Vector{Int}`.
The identity is the zero vector.
"""
function abelian_group_elements(structure::Vector{Int})::Vector{Vector{Int}}
  isempty(structure) && return [Int[]]          # trivial group: one element
  result = [Int[]]
  for n in structure
    result = [vcat(prefix, [i]) for prefix in result for i in 0:(n - 1)]
  end
  return result
end

"""
    apply_embedding(embedding::ZZMatrix, h::Vector{Int},
                    src_structure::Vector{Int},
                    tgt_structure::Vector{Int}) -> Vector{Int}

Apply the homomorphism encoded by `embedding` to a flag isotropy element.
Here `embedding` is the map H_flag -> G_vertex: rows index the target
vertex isotropy factors and columns index the source flag isotropy factors.
"""
function apply_embedding(
  embedding::ZZMatrix,
  h::Vector{Int},
  src_structure::Vector{Int},
  tgt_structure::Vector{Int},
)::Vector{Int}
  k = length(tgt_structure)
  m = length(src_structure)
  m == 0 && return zeros(Int, k)

  @assert size(embedding, 1) == k && size(embedding, 2) == m """
     Embedding matrix size $(size(embedding)) is incompatible with
     source rank $m -> target rank $k.
 """

  result = zeros(Int, k)
  for i in 1:k
    val = 0
    for j in 1:m
      val += Int(embedding[i, j]) * h[j]
    end
    result[i] = mod(val, tgt_structure[i])
  end
  return result
end

function _inertia_character_age(I::OrbifoldVertexIsotropy, g::Vector{Int}, j::Int)
  exponent = sum(
    QQ(g[i]) * I.tangent_rep[i, j] / order
    for (i, order) in enumerate(I.isotropy_group);
    init=QQ(0),
  )
  return exponent - floor(exponent)
end

function sector_age(I::OrbifoldVertexIsotropy, g::Vector{Int})
  return sum(j -> _inertia_character_age(I, g, j), axes(I.tangent_rep, 2); init=QQ(0))
end

###############################################################################
# 2.  Constructing the inertia stack vertex / edge data
###############################################################################

"""
    InertiaStackVertex{V}

A vertex of the inertia stack: original vertex label plus a group element.
"""
struct InertiaStackVertex{V} <: AbstractVertex
  label::String
  original_vertex::V            # label in the original GKM graph
  vertex_index::Int             # index in the original graph (1-based)
  sector_element::Vector{Int}   # element of G_v (0 = untwisted sector)
  age::QQFieldElem
end

function InertiaStackVertex(
  original_vertex::V,
  vertex_index::Int,
  sector_element::Vector{Int},
  age::QQFieldElem = QQ(0),
) where {V}
  label = "($(_vertex_label(original_vertex)), $(sector_element))"
  return InertiaStackVertex{V}(label, original_vertex, vertex_index, sector_element, age)
end

_vertex_label(v::AbstractVertex) = get_string(v)
_vertex_label(v) = string(v)

Base.show(io::IO, iv::InertiaStackVertex) =
  print(io, iv.label)

function _edge_flag_indices(core::GKMCombinatorialData, v::Int, w::Int)
  e = Edge(v, w)
  if haskey(core.edge_flags, e)
    return core.edge_flags[e]
  end

  reverse_e = Edge(w, v)
  if haskey(core.edge_flags, reverse_e)
    reverse_src, reverse_dst = core.edge_flags[reverse_e]
    return reverse_dst, reverse_src
  end

  error("Edge $v-$w not found in edge_flags")
end

"""
    InertiaStack{R,V,F,X}

The inertia stack of an orbifold GKM graph.

It stores the original orbifold graph in `base` and its connected sectors as
a disjoint union of orbifold GKM graphs in `components`.
"""
struct InertiaStack{
  R,
  V,
  F,
  X<:IsotropyGKMGraph{R,V,F},
}
  base::X
  components::Vector{OrbifoldGKMGraph{R,InertiaStackVertex{V},F}}
end

function Base.show(io::IO, IX::InertiaStack)
  print(io, "InertiaStack with $(length(IX)) orbifold GKM graph components")
end

function Base.show(io::IO, ::MIME"text/plain", IX::InertiaStack)
  print(
    io,
    "Inertia stack: disjoint union of $(length(IX)) orbifold GKM graphs ($(sector_count(IX)) twisted)",
  )
  for (i, component) in enumerate(IX.components)
    kind = all(iv -> all(iszero, iv.sector_element), vertices_structure(component)) ?
           "untwisted" : "twisted"
    print(
      io,
      "\n  [$i] $kind sector with $(num_vertices(component)) vertices and $(num_edges(component)) edges",
    )
  end
end

Base.length(IX::InertiaStack) = length(IX.components)
Base.getindex(IX::InertiaStack, i::Int) = IX.components[i]
Base.iterate(IX::InertiaStack, state...) = iterate(IX.components, state...)
num_vertices(IX::InertiaStack) = sum(num_vertices, IX.components; init = 0)
num_edges(IX::InertiaStack) = sum(num_edges, IX.components; init = 0)

function _inertia_component(
  core::GKMCombinatorialData{R,InertiaStackVertex{V},F},
  vertex_isotropy::Vector{OrbifoldVertexIsotropy},
  flag_isotropy::Vector{Vector{OrbifoldFlagIsotropy}},
  component_vertices::Vector{Int},
) where {R,V,F}
  old_to_new = Dict(old => new for (new, old) in enumerate(component_vertices))
  component_graph = Graph{Undirected}(length(component_vertices))
  component_edge_flags = Dict{Edge,Tuple{Int,Int}}()

  for v in component_vertices, w in all_neighbors(core.g, v)
    v < w || continue
    new_edge = Edge(old_to_new[v], old_to_new[w])
    add_edge!(component_graph, src(new_edge), dst(new_edge))
    component_edge_flags[new_edge] = _edge_flag_indices(core, v, w)
  end

  component_core = GKMCombinatorialData{R,InertiaStackVertex{V},F}(
    component_graph,
    core.M,
    core.labels[component_vertices],
    core.flags[component_vertices],
    component_edge_flags,
  )
  return OrbifoldGKMGraph(
    component_core,
    vertex_isotropy[component_vertices],
    flag_isotropy[component_vertices],
    build_gkm_connection(component_core),
  )
end

"""
    inertia_stack(X::OrbifoldGKMGraph) -> InertiaStack

Construct the inertia stack IX of the orbifold GKM graph X.

The returned `InertiaStack` is the disjoint union of its connected sectors.
Each component is an `OrbifoldGKMGraph` whose vertices are pairs `(v, g)`.
"""
function inertia_stack(X::IsotropyGKMGraph{R,V,F}) where {R,V,F}
  core = X.core
  inertia_vertices = InertiaStackVertex{V}[]
  vertex_to_inertia = Dict{Tuple{Int,Vector{Int}},Int}()
  inertia_flags = Vector{F}[]
  inertia_vertex_isotropy = OrbifoldVertexIsotropy[]
  inertia_flag_isotropy = Vector{OrbifoldFlagIsotropy}[]
  flag_indices = Dict{Int,Int}[]

  for v in vertices(core)
    isotropy = X.vertex_isotropy[v]
    @req size(isotropy.tangent_rep, 2) == length(flags(core, v)) "Tangent representation must have one column per flag"
    for g in abelian_group_elements(isotropy.isotropy_group)
      push!(inertia_vertices, InertiaStackVertex(core.labels[v], v, g, sector_age(isotropy, g)))
      vertex_to_inertia[(v, g)] = length(inertia_vertices)

      # The centralizer is the whole vertex group. Its representation on the
      # sector is the restriction to the tangent directions fixed by g.
      fixed = findall(j -> iszero(_inertia_character_age(isotropy, g, j)), eachindex(flags(core, v)))
      push!(flag_indices, Dict(j => k for (k, j) in enumerate(fixed)))
      push!(inertia_flags, flags(core, v)[fixed])
      push!(inertia_flag_isotropy, X.flag_isotropy[v][fixed])
      push!(inertia_vertex_isotropy, OrbifoldVertexIsotropy(
        isotropy.isotropy_group, isotropy.tangent_rep[:, fixed],
      ))
    end
  end

  g_inertia = Graph{Undirected}(length(inertia_vertices))
  inertia_edge_flags = Dict{Edge,Tuple{Int,Int}}()
  for e in edges(core.g)
    v, w = src(e), dst(e)
    source_flag, target_flag = _edge_flag_indices(core, v, w)
    source_isotropy = X.flag_isotropy[v][source_flag]
    target_isotropy = X.flag_isotropy[w][target_flag]
    edge_group = source_isotropy.isotropy_group
    @req edge_group == target_isotropy.isotropy_group "The two edge embeddings must use the same stabilizer factors"
    for f in abelian_group_elements(edge_group)
      g = apply_embedding(source_isotropy.embedding, f, edge_group, X.vertex_isotropy[v].isotropy_group)
      h = apply_embedding(target_isotropy.embedding, f, edge_group, X.vertex_isotropy[w].isotropy_group)
      i, j = vertex_to_inertia[(v, g)], vertex_to_inertia[(w, h)]
      @req haskey(flag_indices[i], source_flag) && haskey(flag_indices[j], target_flag) "An edge stabilizer must fix the tangent direction of the edge"
      add_edge!(g_inertia, i, j)
      inertia_edge_flags[Edge(i, j)] = (flag_indices[i][source_flag], flag_indices[j][target_flag])
    end
  end

  inertia_core = GKMCombinatorialData{R,InertiaStackVertex{V},F}(
    g_inertia, core.M, inertia_vertices, inertia_flags, inertia_edge_flags,
  )
  components = OrbifoldGKMGraph{R,InertiaStackVertex{V},F}[
    _inertia_component(
      inertia_core,
      inertia_vertex_isotropy,
      inertia_flag_isotropy,
      component_vertices,
    )
    for component_vertices in Oscar.connected_components(g_inertia)
  ]

  return InertiaStack{R,V,F,typeof(X)}(X, components)
end

###############################################################################
# 3.  Convenience: access the connected sectors
###############################################################################

"""
    twisted_sectors(IX::InertiaStack)

Return the connected orbifold GKM graph components with nonidentity sector
elements.
"""
function twisted_sectors(IX::InertiaStack)
  return filter(
    component -> any(iv -> any(!iszero, iv.sector_element), vertices_structure(component)),
    IX.components,
  )
end

"""
    untwisted_sector(IX::InertiaStack)

Return the connected orbifold GKM graph forming the untwisted sector.
"""
function untwisted_sector(IX::InertiaStack)
  sectors = filter(
    component -> all(iv -> all(iszero, iv.sector_element), vertices_structure(component)),
    IX.components,
  )
  length(sectors) == 1 ||
    error("Expected one untwisted sector, found $(length(sectors))")
  return only(sectors)
end

"""
    sector_count(IX::InertiaStack) -> Int

Number of connected twisted sectors.
"""
sector_count(IX::InertiaStack) = length(twisted_sectors(IX))
