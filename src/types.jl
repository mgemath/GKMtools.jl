# This file is part of GKMtools.jl, licensed under the MIT License (MIT).

## GKM graphs and related types
abstract type AbstractGKMGraph{R, V, F} end
abstract type AbstractStackyGKMGraph{R, V, F} <: AbstractGKMGraph{R, V, F} end
abstract type AbstractToricGKMGraph{R, V, F} <: AbstractStackyGKMGraph{R, V, F} end
abstract type AbstractOrbifoldGKMGraph{R, V, F} <: AbstractToricGKMGraph{R, V, F} end

# Vertex and flag types for GKM graphs
abstract type AbstractVertex end

abstract type AbstractFlagWeight{R} end
abstract type AbstractOrbifoldFlagWeight{R} <: AbstractFlagWeight{R} end

abstract type AbstractGKMConnection{R} end

# Vector bundles over GKM graphs
abstract type AbstractGKMVectorBundle{R,V,F} end

abstract type AbstractOrbifoldGKMVectorBundle{R,V,F} <: AbstractGKMVectorBundle{R,V,F} end

# Isotropy data for vertices and edge multiplicities for stacky GKM graphs
abstract type AbstractIsotropy{Gr, Rep} end
abstract type AbstractVertexIsotropy{Gr_type, Rep} <: AbstractIsotropy{Gr_type, Rep} end
abstract type AbstractFlagIsotropy{Gr_type, Rep, Embedding} <: AbstractIsotropy{Gr_type, Rep} end

# Examples of stacky fans and their associated GKM graphs
abstract type AbstractStackyFan end
abstract type AbstractStackyCone end

# Cohomology types
abstract type AbstractCohomology end
abstract type AbstractOrbifoldCohomology <: AbstractCohomology end

# Subgraph types
abstract type AbstractGKMSubgraph{R,V,F} end
abstract type AbstractOrbifoldGKMSubgraph{R,V,F} <: AbstractGKMSubgraph{R,V,F} end