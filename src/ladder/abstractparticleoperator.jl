export AbstractParticleOperator
export AbstractParticleLadder

"""
    AbstractParticleOperator{PS<:ParticleSector, S<:Number} <: AbstractOperator{S}

Abstract supertype of operators acting on particles of the particle sector `PS`, with scalar type `S`.
"""
abstract type AbstractParticleOperator{PS<:ParticleSector, S<:Number} <: AbstractOperator{S} end
"""
    AbstractParticleLadder{PS<:ParticleSector, S<:Number} <: AbstractParticleOperator{PS, S}

Abstract supertype of operators written in terms of creation and annihilation operators:
[`ParticleLadderNull`](@ref), [`ParticleLadderUnit`](@ref), [`ParticleLadderProduct`](@ref) and [`ParticleLadderSum`](@ref).
"""
abstract type AbstractParticleLadder{PS<:ParticleSector, S<:Number} <: AbstractParticleOperator{PS, S} end
