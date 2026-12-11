"""
    QuantumHamiltonianParticle

Extension of `QuantumHamiltonian` for systems of fermions, bosons, hardcore bosons and spins
in the occupation number representation.
Provides particle sectors ([`ParticleSector`](@ref)), sites and Hilbert spaces with occupation
basis ([`ParticleSite`](@ref), [`ParticleHilbertSpace`](@ref)), ladder operators
([`ParticleLadderUnit`](@ref), [`ParticleLadderProduct`](@ref), [`ParticleLadderSum`](@ref)),
and their bitwise representation ([`ParticleProjectorUnitOperator`](@ref),
[`ParticleProjectorSumOperator`](@ref)).
"""
module QuantumHamiltonianParticle

using QuantumHamiltonian

include("util.jl")

include("particle/particle_type.jl")
include("particle/particle_sector.jl")

include("hilbert/particle_site.jl")
include("hilbert/particle_hilbert.jl")
include("hilbert/particle_repconv.jl")

include("ladder/abstractparticleoperator.jl")

include("ladder/ladder_null.jl")
include("ladder/ladder_unit.jl")
include("ladder/ladder_product.jl")
include("ladder/ladder_sum.jl")
include("ladder/ladder_operation.jl")
include("ladder/ladder_promotion.jl")

include("ladder/ladder_parity.jl")
include("ladder/ladder_iterator.jl")
include("ladder/ladder_apply.jl")

include("ladder/ladder_simplify.jl")

# Projectors
include("projector/projector_unit.jl")
include("projector/projector_sum.jl")
include("projector/projector_convert.jl")
include("projector/projector_make.jl")
include("projector/projector_iterator.jl")
include("projector/projector_apply.jl")

include("projector/projector_simplify.jl")

include("symmetry/symmetry_apply_operator.jl")
include("symmetry/symmetry_apply_state.jl")
include("symmetry/orbital_permutation.jl")
include("symmetry/symmetry_apply_projector.jl")

include("toolkit/toolkit.jl")

include("io/prettyprint.jl")

include("deprecated.jl")


end # module
