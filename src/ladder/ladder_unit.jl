export ParticleLadderUnit
export LadderType, CREATION, ANNIHILATION

import LinearAlgebra

"""
    LadderType

Enumeration of the kinds of ladder operator: [`CREATION`](@ref) and [`ANNIHILATION`](@ref).
"""
@enum LadderType CREATION ANNIHILATION

"""
    CREATION

[`LadderType`](@ref) of a creation operator.
"""
CREATION

"""
    ANNIHILATION

[`LadderType`](@ref) of an annihilation operator.
"""
ANNIHILATION

"""
    ParticleLadderUnit{PS<:ParticleSector, PI, OI} <: AbstractParticleLadder{PS, Int}

A single creation or annihilation operator.

    ParticleLadderUnit(particle_sector, particle_index, orbital, ladder::LadderType)

Create the ladder operator which creates (`ladder == CREATION`) or annihilates (`ladder == ANNIHILATION`)
a particle of the species `particle_index` of `particle_sector` at `orbital`.
`particle_sector` is a [`ParticleSector`](@ref) or its type.
Integer `particle_index` and `orbital` (site index) are required to represent the operator in a
[`ParticleHilbertSpace`](@ref).

# Fields
- `particle_index`: which species
- `orbital`: which orbital
- `ladder`: [`CREATION`](@ref) or [`ANNIHILATION`](@ref)
"""
struct ParticleLadderUnit{PS<:ParticleSector, PI, OI}<:AbstractParticleLadder{PS, Int}
    particle_index::PI   # which particle
    orbital::OI          # which orbital
    ladder::LadderType   # creation or annihilation

    function ParticleLadderUnit(::Type{PS}, p::P, o::O, l::LadderType) where {PS<:ParticleSector, P, O}
        return new{PS, P, O}(p, o, l)
    end
    function ParticleLadderUnit(::PS, p::P, o::O, l::LadderType) where {PS<:ParticleSector, P, O}
        return new{PS, P, O}(p, o, l)
    end
end

function Base.:(==)(lhs::ParticleLadderUnit{PS, P, O}, rhs::ParticleLadderUnit{PS, P, O}) where {PS, P, O}
    return (lhs.particle_index == rhs.particle_index) && (lhs.orbital == rhs.orbital) && (lhs.ladder == rhs.ladder)
end


# normal ordering
function Base.isless(lhs::ParticleLadderUnit{PS, P, O}, rhs::ParticleLadderUnit{PS, P, O}) where {PS, P, O}
    (lhs.ladder != rhs.ladder) && return isless(lhs.ladder, rhs.ladder)
    if lhs.ladder == CREATION # both CREATION
        (lhs.particle_index != rhs.particle_index) && return isless(lhs.particle_index, rhs.particle_index)
        return isless(lhs.orbital, rhs.orbital)
    else # both ANNIHILATION
        (lhs.particle_index != rhs.particle_index) && return isless(rhs.particle_index, lhs.particle_index)
        return isless(rhs.orbital, lhs.orbital)
    end
end

function exchangesign(lhs::ParticleLadderUnit{PS, P, O}, rhs::ParticleLadderUnit{PS, P, O}) where {PS, P, O}
    lhs.particle_index != rhs.particle_index && return 1
    isfermion(getspecies(PS, lhs.particle_index)) && return -1
    return 1
end

function maxoccupancy(arg::ParticleLadderUnit{PS, P, O}) where {PS, P, O}
    return maxoccupancy(getspecies(PS, arg.particle_index))
end


Base.iszero(arg::ParticleLadderUnit) = false

function Base.adjoint(arg::ParticleLadderUnit{PS, P, O}) where {PS, P, O}
    new_ladder = arg.ladder == CREATION ? ANNIHILATION : CREATION
    return ParticleLadderUnit(PS, arg.particle_index, arg.orbital, new_ladder)
end

LinearAlgebra.ishermitian(arg::ParticleLadderUnit) = false
