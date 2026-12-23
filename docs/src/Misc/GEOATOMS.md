# GEOATOMS

[**GEOATOMS**](https://leonardofcavenaghi.github.io/atomicdecompositions/) is an open-source project ([MIT License](https://github.com/leonardofcavenaghi/atomicdecompositions/blob/main/LICENSE)) for exact genus-zero Gromov–Witten calculations, small quantum multiplication, and the study of Hodge atoms. Its Python software computes with flag varieties, smooth projective toric varieties, and supported complete intersections in these ambient spaces. The accompanying website collects geometric presentations, exact quantum multiplication matrices, Hodge data, and atomic invariants.

The project is led by **Ludmil Katzarkov** and **Maxim Kontsevich**. Its [contributors](https://leonardofcavenaghi.github.io/atomicdecompositions/about/) include Boris Alexeev, Milena Brockhof, Leonardo F. Cavenaghi, Giovane Galindo, Bogdan Georgiev, and Pedro Antonio Muniz Martins.

GEOATOMS and GKMtools.jl share torus localization as a computational foundation and have substantial overlap on flag and toric targets. GEOATOMS complements GKMtools.jl with a catalogue of computed examples and an integrated workflow from quantum multiplication to connection analysis and Hodge-atom invariants.

- **Website and catalogue:** [GEOATOMS](https://leonardofcavenaghi.github.io/atomicdecompositions/)
- **GitHub repository:** [leonardofcavenaghi/atomicdecompositions](https://github.com/leonardofcavenaghi/atomicdecompositions)
- **Installation and distributions:** [Installation guide](https://leonardofcavenaghi.github.io/atomicdecompositions/installation/)
- **Exact data:** [Downloadable datasets](https://leonardofcavenaghi.github.io/atomicdecompositions/catalog/datasets/)

## What GEOATOMS excels at

### 1. Exact localization for flag and toric complete intersections

GEOATOMS provides two localization engines, with Python APIs, command-line interfaces, and local browser interfaces:

- **`gwflags`: flag varieties.** A homogeneous ambient space is specified by a root system and a list of kept simple roots. Schubert classes supply insertions, and supported homogeneous bundles describe complete intersections. Semisimple products are also supported, allowing calculations on products of flag varieties.
- **`gwtoric`: toric varieties.** A smooth projective toric ambient space is specified by its fan. Constructors also cover projective spaces, products, split projective bundles, and supported blowups. Divisor classes describe insertions and defining line bundles.
- **Euler twists.** Both engines compute genus-zero invariants with Euler twists. The flag implementation uses supported bundles with nonnegative invariant-curve splitting degrees; the toric implementation uses nontrivial nef defining divisors. Interpreting a twisted calculation as the invariants of a complete intersection requires a smooth zero locus of the expected dimension and the hypotheses described in the mathematical guides.

The usual scalar-invariant workflow evaluates localization sums at two rational torus points using exact arithmetic and checks agreement. These evaluations eliminate the auxiliary torus parameters while retaining exact coefficients. The flag API also exposes a symbolic localization path through `gw_raw`.

### 2. Symbolic quantum operators and connection analysis

For a supported target ``X``, the principal matrix output is

```math
A(\mathbf y)
= \bigl[c_1(TX)\star(-)\bigr]_{\mathrm{amb}},
\qquad
G_{ii}=\operatorname{codim}(\phi_i)-\frac{\dim_{\mathbb C}X}{2},
```

where ``\mathbf y`` denotes the Novikov variables and ``(\phi_i)`` is the returned ordered basis. The Python methods return the matrix, the diagonal grading matrix, and the basis identifiers together. Novikov variables remain symbolic even though the localization coefficients are evaluated exactly at rational torus points.

The analysis tools compute characteristic-polynomial factors, unit cyclic determinants, and supported regularized-exponent data for the associated irregular quantum connection. For an ``N``-dimensional sector with unit vector ``e``, the unit cyclic determinant is

```math
\Delta_A(\mathbf a)
=\det\bigl[e,\ A(\mathbf a)e,\ \ldots,\ A(\mathbf a)^{N-1}e\bigr].
```

A nonzero value means that repeated multiplication by ``c_1`` generates the recorded sector from the unit. This is a cyclicity test; a cyclic operator can still have repeated eigenvalues.

For complete intersections, the returned matrix generally describes an ambient sector. Recovering a full atomic decomposition also requires identifying the full Hodge-invariant sector and the action on any remaining primitive cohomology. GEOATOMS records these hypotheses and distinguishes completed atomic decompositions from entries containing only Hodge and spectral data. See [Atomic invariants](https://leonardofcavenaghi.github.io/atomicdecompositions/catalog/atomic-invariants/).

### 3. A catalogue connecting computations and geometry

The [catalogue](https://leonardofcavenaghi.github.io/atomicdecompositions/catalog/) contains **364 geometric presentations**, as of December 2026, organized by dimension and construction. Entries cover projective spaces, Grassmannians and other flag varieties, toric constructions, and complete intersections. Depending on the entry, the available information includes:

- The geometric construction, defining bundle, and exact computational input.
- Quantum multiplication matrices with their ordered bases, gradings, and Novikov conventions.
- Hodge diamonds, spectral factors, and atomic Hodge invariants ``(\rho_\alpha,P_\alpha(t))`` where established.
- Downloadable exact datasets for comparison and further calculations.

The `1.1.0.dev1` software also provides staged execution, parallel calculations by curve class, and checkpointed flag workflows. Supported Hodge and connection-analysis tools are available through the Python modules and the combined application. The individual guides describe which operations each interface supports.

## Shared ground and complementary strengths

The following comparison refers to GKMtools.jl `v1.0.0` and the GEOATOMS `1.1.0.dev1` development distributions. The preserved stable GEOATOMS flag release is `v1.0.5`; see the [version comparison](https://leonardofcavenaghi.github.io/atomicdecompositions/software/launch-2026-11/) for distribution-specific features.

| Aspect | GEOATOMS | GKMtools.jl |
|---|---|---|
| **Language and algebra** | Python, SymPy, and mpmath; optional SageMath backend for flag computations | Julia and OSCAR |
| **Geometric input** | Root systems and kept roots for flags; fans for toric varieties; defining bundles for complete intersections | Abstract GKM graphs, including smooth, non-compact, and orbifold geometry, with constructors for many geometric families, all root systems, including ``F_4, E_6, E_7, E_8`` are supported. |
| **Gromov–Witten calculations** | Non-equivariant genus-zero primary invariants and supported convex Euler twists | Equivariant and non-equivariant invariants, descendants, positive genus, and convex or concave twists |
| **Quantum multiplication** | Symbolic Novikov matrices for multiplication by ``c_1(TX)`` on the returned ambient sector, with basis and grading | Quantum products and multiplication matrices; quantum Schubert computations via Mihalcea's algorithm |
| **Spectral and geometric analysis** | Unit cyclicity, connection exponents, supported Hodge calculations, and Hodge-atom data | Exact algebraic spectra and workflows for quantum-cohomology semisimplicity |
| **Reference calculations** | A catalogue of geometric presentations and downloadable exact datasets | Reproducible examples accompanying the GKMtools.jl articles |
| **Interfaces** | Python, command line, and local browser workspaces through `gwflags`, `gwtoric`, and `gwapp` | Julia REPL and scripts |

### Choose GKMtools.jl when your problem involves

- **General or non-projective GKM spaces:** abstract GKM graphs, non-algebraic Hamiltonian GKM manifolds, realizability tests, smooth Schubert varieties, non-compact bundle total spaces, Seidel spaces, or orbifold GKM graphs such as weighted projective spaces and weighted blowups.
- **Equivariant, higher-genus, or descendent invariants:** symbolic ``T``-equivariant Gromov–Witten invariants keeping ``t_1,\ldots,t_r``, ``\psi``-class integrals, positive-genus invariants, or concave bundle twists.
- **Large homogeneous spaces and exceptional Grassmannians:** ordinary small quantum Schubert products for ``G/P`` (including types ``F_4, E_6, E_7, E_8``) via Mihalcea's equivariant quantum Chevalley algorithm, or semisimplicity studies at scale inside Julia and OSCAR.

### Choose GEOATOMS when your problem involves

- **Complete intersections and symbolic Novikov operators:** Euler-twisted genus-zero localization for smooth complete intersections ``X = Z(F, E)`` in flag or toric ambient varieties, outputting symbolic multi-variable matrices ``A(\mathbf y) = [c_1(TX)\star(-)]_{\mathrm{amb}}`` and their grading ``G``.
- **Irregular connections and Hodge-atom invariants:** exact factorization of ``\chi_{A(\mathbf a)}(z)``, unit cyclic determinants ``\Delta_A(\mathbf a)``, regularized-exponent multisets ``F_{\mathbf a,\lambda}``, Hodge-diamond calculations, and the cyclicity criteria documented in Atomic invariants.
- **Immediate reference data or a browser workflow:** browsing or downloading exact matrices and invariants from the catalogue of 364 varieties, or running flag and toric calculations from a plain Python environment and local web interface with resumable flag checkpoints.

### Use both for independent checks

On their common targets, the separate Julia and Python implementations provide independent checks of invariants and quantum matrices. GKMtools.jl works with the GKM graph, while GEOATOMS constructs localization data from roots or fans. Agreement is particularly useful when checking bundle restrictions, degree conventions, and complete-intersection calculations.

Before comparing matrices, identify the same curve classes, cohomology basis, operator, and Novikov specialization. A change of basis conjugates a multiplication matrix, so two correct outputs need not agree entry by entry in their default bases.

## Conventions when moving between the packages

### Parabolic roots

GKMtools.jl specifies a parabolic by the simple roots of its **Levi factor**. The `gwflags` constructor takes the complementary list of **kept roots**, corresponding to crossed nodes of the Dynkin diagram.

| Space | GKMtools.jl root system | GKMtools.jl Levi roots | GEOATOMS constructor |
|---|---|---|---|
| ``C_3/P_2`` | `root_system(:C, 3)` | `[1, 3]` | `FlagVariety("C3", [2])` |
| ``\mathbb P^5=A_5/P_1`` | `root_system(:A, 5)` | `[2, 3, 4, 5]` | `FlagVariety("A5", [1])` |
| ``\operatorname{Gr}(2,5)=A_4/P_2`` | `root_system(:A, 4)` | `[1, 3, 4]` | `FlagVariety("A4", [2])` |

### Curves, bases, and spectra

- **Flag curve classes:** compact `beta` coordinates follow the supplied kept-root order. Zero-padded ambient-root coordinates are also accepted.
- **Toric curve classes:** full `beta` vectors are integral relations among the fan rays. Short coordinates use the reported integral curve basis. Effective classes can have negative entries in ray-relation coordinates.
- **Novikov labels:** the default flag convention preserves ambient node labels in type A and uses consecutive kept-root labels in other families. Use `novikov_convention="ambient"` when matching older catalogue labels, and retain the reported parameter map.
- **Matrix bases:** `gwflags` returns Schubert basis indices; `gwtoric` returns basis names. Both use input columns and output rows. Keep these identifiers and the grading with every matrix.
- **Connection signs:** GEOATOMS connection analysis uses the negated operator ``B=-A``. Its connection eigenvalue labels therefore have the opposite sign to those of ``A=c_1(TX)\star``.

Automatic degree enumeration is complete under the positivity hypotheses stated in the guides. When using a supplied curve list or a cutoff, retain that scope with the result. The [input/output guide](https://leonardofcavenaghi.github.io/atomicdecompositions/software/input-output/) explains these conventions in detail.

## Links and references

- [GEOATOMS website](https://leonardofcavenaghi.github.io/atomicdecompositions/) and [source repository](https://github.com/leonardofcavenaghi/atomicdecompositions).
- [Flag localization and complete-intersection formulas](https://leonardofcavenaghi.github.io/atomicdecompositions/methodology/).
- [Toric localization and complete-intersection formulas](https://leonardofcavenaghi.github.io/atomicdecompositions/toric/mathematics/).
- [Atomic invariants and the cyclicity criterion](https://leonardofcavenaghi.github.io/atomicdecompositions/catalog/atomic-invariants/).
- [Flag `1.1.0.dev1` guide](https://leonardofcavenaghi.github.io/atomicdecompositions/software/flags-1.1.0/), [toric guide](https://leonardofcavenaghi.github.io/atomicdecompositions/software/toric-1.1.0/), and [combined application](https://leonardofcavenaghi.github.io/atomicdecompositions/software/combined/).
- [Exact datasets](https://leonardofcavenaghi.github.io/atomicdecompositions/catalog/datasets/) and [validation and reproducibility](https://leonardofcavenaghi.github.io/atomicdecompositions/software/launch-plan/).
