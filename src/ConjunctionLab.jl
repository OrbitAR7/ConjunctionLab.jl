"""
    ConjunctionLab

Collision probability between two spherical objects under Gaussian position
uncertainty: the short-encounter (two-dimensional) methods of the literature,
a high-precision reference, and the maximum probability over covariance scale.

Units: every length (miss components, standard deviations, hard-body radius)
in one consistent unit of the caller's choice; probabilities are
dimensionless. The two-dimensional methods work in the encounter plane, the
plane through the primary object normal to the relative velocity at the time
of closest approach.
"""
module ConjunctionLab

using Distributions: Normal, cdf, ccdf, logpdf
using HCubature: hcubature, hquadrature
using LinearAlgebra: Symmetric, SymTridiagonal, eigen

export Encounter2D, encounter_from_covariance, isotropic_centered_pc,
       pc_reference, pc_strip, pc_foster, pc_chan, pc_alfano, pc_serra, serra_bounds, serra_terms,
       alfano_terms, scaled, max_pc, max_pc_small_object

include("encounter.jl")
include("normal.jl")
include("reference.jl")
include("methods.jl")
include("maxpc.jl")

end
