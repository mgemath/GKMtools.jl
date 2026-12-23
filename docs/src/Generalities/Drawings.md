```@meta
DocTestSetup = :(using Oscar, GKMtools)
```

# Drawings

GKMtools currently implements the drawing-space and admissible components algorithm of [BGHDrawings](@cite) for compact signed GKM graphs with at most one edge between any pair of vertices.

A [`GKMDrawing`](@ref) assigns to each vertex a position in the dual Lie algebra ``\mathfrak{t}^*`` of the torus. Each edge displacement is a scalar multiple of the corresponding signed axial function value. A drawing is [admissible](@ref is_admissible_drawing) if every edge has distinct endpoints. A [positive drawing](@ref positive_drawing_representative) has a strictly positive scalar on every edge, which is the paper's compatibility condition for a fixed signed structure.

Compute [`drawing_space(G)`](@ref drawing_space) once when searching a graph several times. It records a basis for the space of all drawings up to translation as described in the paper. The function [`edge_collapse_functionals`](@ref) gives the distinct walls in these basis coordinates, corresponding to the locus on which some edges are collapsed by a drawing. A zero row indicates a forced collapse. Use [`admissible_drawing_representatives`](@ref) to traverse the connected components of the space of admissible drawings of a connected GKM graph. Set `identify_opposites=true` to visit only one of each pair of opposite components. Representatives can also be used to [test convexity](@ref drawing-convexity).

The drawing methods also accept `GKMCombinatorialData` directly. This lets you study the space of drawings of a graph before constructing its curve-class data, which might error for GKM graphs that are not Hamiltonian realizable.

## [Convexity](@id drawing-convexity)

Convexity of a drawing $\varphi$ requires each vertex $v$ to lie in the cone $C_w^\varphi$ determined by the incident displacements at each other vertex $w$, see [BGHDrawings](@cite) for details. The cone includes zero only when its closure contains a line.
In the following example, we check convexity of two distinct drawings `A, B` of the same GKM graph `G`.

```jldoctest drawing_two_drawings
julia> G = gkm_2d([1 0; 0 1; -1 0; 1 -1]);

julia> A = GKMDrawing(G, [[0, 0], [1, 0], [1, 1], [-1, 1]]); # vertex positions

julia> B = GKMDrawing(G, [[0, 0], [1, 0], [1, -2], [2, -2]]); # vertex positions

julia> (is_admissible_drawing(A), is_convex_drawing(A)), (is_admissible_drawing(B), is_convex_drawing(B))
((true, true), (true, false))

julia> found, witness = has_convex_drawing(G);

julia> found && is_convex_drawing(witness)
true
```

The two drawings of this example are the following, illustrated using the code below (see [projection and export](@ref drawing-projection-and-export)).

![Drawings A and B in the same planar axes. A is convex. In B, two edges cross.](../img/drawing-convexity.svg)

```jldoctest drawing_two_drawings
julia> P = GKMDrawingProjection([1 0; 0 1]); # use same coordinate system for both drawings

julia> svg_A, svg_B = svg_drawing(A, P), svg_drawing(B, P);
```

By [BGHDrawings](@cite), convexity is constant within each admissible chamber, so [`convex_drawing_representatives`](@ref) tests each representative returned by [`admissible_drawing_representatives`](@ref) and keeps only the convex ones. The functions [`has_admissible_drawing`](@ref), [`has_convex_drawing`](@ref), and [`has_positive_drawing`](@ref) return a Boolean and a witness, or `nothing` in place of a witness. To construct a representative for an admissible chamber, GKMtools scales each extremal ray by a positive rational approximation to the reciprocal of the Euclidean norm of its combined edge displacements and sums the resulting rays. The vertex coordinates are stored as exact rationals. Use [`drawing_positions(D, Float64)`](@ref drawing_positions) for numerical coordinates.

!!! todo
    We intend to add tests for _strong convexity_ and _Kähler convexity_ in the future, as defined in [BGHDrawings](@cite).

## [Projection and export](@id drawing-projection-and-export)

GKMtools also allows you to export a drawing in the TikZ or SVG format.
This requires a choice of projection from $\mathfrak{t}^*$ to $\mathbb{R}^2$.

When you omit the projection, [`tikz_drawing`](@ref) and [`svg_drawing`](@ref) choose planar axes independently for each drawing. The automatic choice uses a singular value decomposition of the vertex offsets from vertex 1 to estimate the affine span. For a single view of a drawing of dimension at most two, the axes come from that decomposition. Consequently, for different drawings `A,B` of the same GKM graph, `tikz_drawing(A)` and `tikz_drawing(B)` can use different axes even though `A` and `B` have coordinates in the same plane. For higher-dimensional drawings, the default samples a planar view. To reproduce the sampled projections, use the same integer `seed` with the same drawing and projection count (see example below).

If you wish to use a specific projection, give [`GKMDrawingProjection`](@ref) the corresponding two-row matrix in the character coordinates of the graph. If you wish to see many different projections and choose the one you like best, use [`drawing_projections`](@ref) to generate candidates. Saving the matrix preserves the selected view.

### [Shared axes and export scaling](@id drawing-shared-axes)

To compare drawings in the same planar axes, pass the same [`GKMDrawingProjection`](@ref) to each export. For instance, the [example above](@ref drawing-convexity) uses the identity matrix for both `A` and `B`. The exporters automatically center each picture and uniformly scale it to fit its largest coordinate span into four units. To get the projected vertex coordinates directly, use [`project_drawing`](@ref) with the same projection.

### Example workflow for exporting a drawing

The full flag variety in $\mathbb{C}^4$ has an effective torus of rank three. The constructor uses four diagonal coordinates, and the drawing lies in a three-dimensional subspace.
In the following example, we may open `views.html` to choose the preferred projection for the drawing `D`.

```julia
G = flag_variety(GKMGraph, [1, 1, 1, 1])
D = positive_drawing_representative(G)
views = drawing_projections(D, 8; seed=42)
drawing_projection_gallery("views.html", D, views; magnitude_labels=true)

# Open `views.html` to review the 8 projections.
# Export the first two views from the gallery.
for i in 1:2
    write("full-flag-view-$i.tex", tikz_drawing(D, views[i]; vertex_labels=false))
    write("full-flag-view-$i.svg", svg_drawing(D, views[i]; vertex_labels=false))
end
```

Here are the resulting SVG files for the first two projections.

| View 1 | View 2 |
| --- | --- |
| ![Full flag drawing in the first sampled projection](../img/full-flag-view-1.svg) | ![Full flag drawing in the second sampled projection](../img/full-flag-view-2.svg) |

!!! note
    Mathematically, both figures show the same drawing, which takes values in a 3-dimensional subspace of the four-dimensional space $\mathfrak{t}^*$.
    The difference in the two figures arises from the different choice of projection to $\mathbb{R}^2$.

The function [`drawing_projection_gallery`](@ref) creates a local HTML file showing the generated projections, as well as [`projection_diagnostics`](@ref) for each view, including proper crossings, collapsed edges, and vertex separation. The function [`tikz_drawing`](@ref) returns a `tikzpicture` for use in a LaTeX document with the `tikz` package. Similarly, [`svg_drawing`](@ref) returns standalone SVG markup. Each exporter takes one drawing as its first argument. The second argument selects the views of that drawing.

## API

### Construct and inspect a drawing

When you supply vertex positions, the exact positions are recorded in vertex order, with one column per vertex. A constant drawing satisfies the axial function constraints, and its edges all collapse. For example:

```jldoctest
julia> G = gkm_2d([1 0; 0 1; -1 0; 1 -1]);

julia> D = GKMDrawing(G, [3 4 4 2; 4 4 5 5]);

julia> Tuple(Tuple(v) for v in eachcol(drawing_positions(D)))
((3, 4), (4, 4), (4, 5), (2, 5))

julia> is_admissible_drawing(D), is_admissible_drawing(GKMDrawing(G, zeros(Int, 2, 4)))
(true, false)

julia> is_convex_drawing(D)
true
```

Here, we used the following functions:

```@docs
GKMDrawing
drawing_positions
is_admissible_drawing
is_convex_drawing
```

### Search the space of drawings

The graph from the [example above](@ref drawing-convexity) has a two-dimensional drawing space (up to translation) containing three distinct walls on which some edge is collapsed. Four of its six admissible chambers are convex. Identifying opposite chambers gives three representatives.

The following example first investigates the drawing space in Julia and then exports one SVG per admissible chamber using the identity projection for all six drawings. The vertex labels show how the same vertices move between chambers.

```jldoctest
julia> space = drawing_space(gkm_2d([1 0; 0 1; -1 0; 1 -1])); # create the space of drawings

julia> dim(space), nrows(edge_collapse_functionals(space)) # dimension of the drawing space, number of walls
(2, 3)

julia> representatives = collect(admissible_drawing_representatives(space)); # one representative per admissible component

julia> length(representatives),
       length(collect(convex_drawing_representatives(space))),
       length(collect(admissible_drawing_representatives(space; identify_opposites=true))),
       length(collect(convex_drawing_representatives(space; identify_opposites=true)))
(6, 4, 3, 2)

julia> for (i, representative) in enumerate(representatives) # check properties of each component
           println((chamber=i, admissible=is_admissible_drawing(representative),
                    convex=is_convex_drawing(representative)))
       end
(chamber = 1, admissible = true, convex = true)
(chamber = 2, admissible = true, convex = false)
(chamber = 3, admissible = true, convex = true)
(chamber = 4, admissible = true, convex = true)
(chamber = 5, admissible = true, convex = false)
(chamber = 6, admissible = true, convex = true)

julia> found, D = has_positive_drawing(space);

julia> found
true

julia> P = GKMDrawingProjection([1 0; 0 1]); # now export a representative of each admissible component

julia> output_dir = mktempdir();

julia> for (i, representative) in enumerate(representatives)
           svg = svg_drawing(representative, P; vertex_labels=true, magnitude_labels=false)
           write(joinpath(output_dir, "drawing-chamber-$i.svg"), svg)
       end

julia> readdir(output_dir)
6-element Vector{String}:
 "drawing-chamber-1.svg"
 "drawing-chamber-2.svg"
 "drawing-chamber-3.svg"
 "drawing-chamber-4.svg"
 "drawing-chamber-5.svg"
 "drawing-chamber-6.svg"
```

| Chamber 1 | Chamber 2 | Chamber 3 |
| --- | --- | --- |
| ![Admissible drawing in chamber 1](../img/drawing-chamber-1.svg) | ![Admissible drawing in chamber 2](../img/drawing-chamber-2.svg) | ![Admissible drawing in chamber 3](../img/drawing-chamber-3.svg) |

| Chamber 4 | Chamber 5 | Chamber 6 |
| --- | --- | --- |
| ![Admissible drawing in chamber 4](../img/drawing-chamber-4.svg) | ![Admissible drawing in chamber 5](../img/drawing-chamber-5.svg) | ![Admissible drawing in chamber 6](../img/drawing-chamber-6.svg) |

The following functions are useful to study the space of drawings.

```@docs
drawing_space
GKMDrawingSpace
edge_collapse_functionals
admissible_drawing_representatives
convex_drawing_representatives
has_admissible_drawing
has_convex_drawing
positive_drawing_representative
has_positive_drawing
```

### Project a drawing

The following table shows three projections of the same drawing of a GKM graph. The quarter turn preserves the crossing. The horizontal projection collapses the edge between vertices 2 and 3, and the label `2, 3` marks their shared position.

| Original drawing | Quarter turn | Horizontal projection |
| --- | --- | --- |
| ![Drawing in its original axes with one crossing](../img/drawing-projection-original.svg) | ![Drawing rotated by a quarter turn with one crossing](../img/drawing-projection-rotated.svg) | ![Drawing projected onto a horizontal line with vertices 2 and 3 at the middle point](../img/drawing-projection-flat.svg) |

This was created using the following code, which also performs some sanity checks.

```jldoctest
julia> G = gkm_2d([1 0; 0 1; -1 0; 1 -1]);

julia> D = GKMDrawing(G, [3 4 4 5; 4 4 2 2]);

julia> P = GKMDrawingProjection([0 1; -1 0]);

julia> Tuple(Tuple(v) for v in eachcol(Int.(project_drawing(D, P))))
((4, -3), (4, -4), (2, -4), (2, -5))

julia> projection_diagnostics(D, P).crossings
1

julia> Q = GKMDrawingProjection([1 0; 0 0]);

julia> flat = projection_diagnostics(D, Q);

julia> flat.collapsed_edges, flat.new_vertex_collisions
(1, 1)

julia> svg_original = svg_drawing(D, [1 0; 0 1]);

julia> svg_rotated = svg_drawing(D, P);

julia> svg_flat = svg_drawing(D, Q);

julia> occursin(">2, 3</text>", svg_flat)
true
```

```@docs
GKMDrawingProjection
drawing_projections
project_drawing
projection_diagnostics
drawing_projection_gallery
```

### Export one or more views

Both [`tikz_drawing`](@ref) and [`svg_drawing`](@ref) take a drawing as their first argument. Pass a single projection as the second argument to get one string, or omit it to let the exporter choose the view. For several views of the same drawing, pass a list of projections such as `[P, Q]`. The exporter returns a vector of strings in the order you supplied the projections. If you pass a positive integer `n` instead, the exporter chooses `n` views automatically and returns their strings as a vector. The example below uses `magnitude_labels=true` to label the three edges of the GKM graph of $\mathbb{CP}^2$ with their common first Chern number, 3.

```jldoctest
julia> D = positive_drawing_representative(projective_space(GKMGraph, 2));

julia> P = [1 0 0; 0 1 0]; Q = [0 1 0; 0 0 1];

julia> tikz = tikz_drawing(D, P; vertex_labels=false, magnitude_labels=true);

julia> svg = svg_drawing(D, [P, Q]; vertex_labels=true, magnitude_labels=true);

julia> count("{3}", tikz), length(svg)
(3, 2)

julia> Tuple(Tuple(count(">$label</text>", picture) for label in 1:3) for picture in svg)
((1, 1, 4), (1, 1, 4))

julia> (svg[1], svg[2]) == (svg_drawing(D, P; vertex_labels=true, magnitude_labels=true),
                          svg_drawing(D, Q; vertex_labels=true, magnitude_labels=true))
true

julia> automatic = svg_drawing(D, 2; seed=42);

julia> length(automatic), automatic[1] != automatic[2], automatic == svg_drawing(D, 2; seed=42)
(2, true, true)
```

The two `svg` strings give the following drawings.

| Projection `P` | Projection `Q` |
| --- | --- |
| ![View P with vertex labels and each edge labeled 3](../img/drawing-export-view-p.svg) | ![View Q with vertex labels and each edge labeled 3](../img/drawing-export-view-q.svg) |

The following two functions are used to export a drawing.

```@docs
tikz_drawing
svg_drawing
```
