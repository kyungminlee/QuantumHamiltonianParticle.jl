abstract type AbstractParticle end

export Fermion, HardcoreBoson, Boson, Spin
export getspeciesname
export exchangesign
export isfermion, isboson, isspin
export maxoccupancy

import QuantumHamiltonian.bitwidth
import QuantumHamiltonian.bitoffset
import QuantumHamiltonian.compress
import QuantumHamiltonian.extract
import QuantumHamiltonian.get_bitmask


"""
    Fermion{Species}

Fermion species named `Species` (a `Symbol`). Maximum occupancy per orbital is 1, and the exchange sign is -1.

    Fermion(species::Union{Symbol, AbstractString})

Create a fermion of the given species name.
"""
struct Fermion{Species}<:AbstractParticle
    Fermion(species::Symbol) = new{species}()
    Fermion(species::AbstractString) = new{Symbol(species)}()
    Fermion{Species}() where {Species} = new{Species}()
end

"""
    HardcoreBoson{Species}

Hardcore boson species named `Species` (a `Symbol`). Maximum occupancy per orbital is 1, and the exchange sign is 1.

    HardcoreBoson(species::Union{Symbol, AbstractString})

Create a hardcore boson of the given species name.
"""
struct HardcoreBoson{Species}<:AbstractParticle
    HardcoreBoson(species::Symbol) = new{species}()
    HardcoreBoson(species::AbstractString) = new{Symbol(species)}()
    HardcoreBoson{Species}() where {Species} = new{Species}()
end

"""
    Boson{Species, Max}

Boson species named `Species` (a `Symbol`) with maximum occupancy `Max` per orbital. The exchange sign is 1.

    Boson(species::Union{Symbol, AbstractString}, max::Integer)

Create a boson of the given species name and maximum occupancy.
"""
struct Boson{Species, Max}<:AbstractParticle
    Boson(species::Symbol, max::Integer) = new{species, max}()
    Boson(species::AbstractString, max::Integer) = new{Symbol(species), max}()
    Boson{Species, Max}() where {Species, Max} = new{Species, Max}()
end

"""
    getspeciesname(particle)
    getspeciesname(particle_sector, index::Integer)

Return the name (a `Symbol`) of the particle species.
`particle` is a particle or a particle type;
with a [`ParticleSector`](@ref) (or its type), return the name of its `index`th species.
"""
@inline getspeciesname(::P) where {P<:AbstractParticle} = getspeciesname(P)
@inline getspeciesname(::Type{Fermion{S}}) where S = S
@inline getspeciesname(::Type{HardcoreBoson{S}}) where S = S
@inline getspeciesname(::Type{Boson{S, M}}) where {S, M} = S

"""
    Spin{Species, N}

Spin type. S⁺ is annihilation, and S⁻ is creation.
"""
struct Spin{Species, N}<:AbstractParticle
    Spin(species::Symbol, max::Integer) = new{species, max}()
    Spin(species::AbstractString, max::Integer) = new{Symbol(species), max}()
    Spin{Species, Max}() where {Species, Max} = new{Species, Max}()
end

@inline getspeciesname(::Type{Spin{S, N}}) where {S, N} = S


"""
    exchangesign(particle)
    exchangesign(particle_sector, iptl::Integer)
    exchangesign(particle_sector, iptl1::Integer, iptl2::Integer)
    exchangesign(lhs::ParticleLadderUnit, rhs::ParticleLadderUnit)

Return the sign acquired when two particles are exchanged: -1 for fermions, and 1 for bosons, hardcore bosons and spins.
`particle` is a particle or a particle type; with a [`ParticleSector`](@ref) (or its type),
`iptl` is the index of the species within the sector.
Two different species always commute, so the two-index form and the ladder operator form return 1
unless both arguments refer to the same species.
"""
exchangesign(::Type{<:Boson}) = 1
exchangesign(::Type{<:HardcoreBoson}) = 1
exchangesign(::Type{<:Fermion}) = -1
exchangesign(::Type{<:Spin}) = 1

"""
    isfermion(particle)
    isfermion(particle_sector, iptl::Integer)

Return `true` if the particle (or particle type, or the `iptl`th species of the particle sector) is a [`Fermion`](@ref).
"""
isfermion(::Type{<:AbstractParticle}) = false
isfermion(::Type{<:Fermion}) = true

"""
    isboson(particle)
    isboson(particle_sector, iptl::Integer)

Return `true` if the particle (or particle type, or the `iptl`th species of the particle sector)
is a [`Boson`](@ref) or a [`HardcoreBoson`](@ref).
"""
isboson(::Type{<:AbstractParticle}) = false
isboson(::Type{<:HardcoreBoson}) = true
isboson(::Type{<:Boson}) = true

"""
    isspin(particle)
    isspin(particle_sector, iptl::Integer)

Return `true` if the particle (or particle type, or the `iptl`th species of the particle sector) is a [`Spin`](@ref).
"""
isspin(::Type{<:AbstractParticle}) = false
isspin(::Type{<:Spin}) = true

"""
    maxoccupancy(particle)
    maxoccupancy(particle_sector, iptl::Integer)
    maxoccupancy(op::ParticleLadderUnit)

Return the maximum number of particles of the species that can occupy a single orbital:
1 for fermions and hardcore bosons, and the type parameter `Max` for [`Boson`](@ref) and [`Spin`](@ref).
`particle` is a particle or a particle type; with a [`ParticleSector`](@ref) (or its type),
`iptl` is the index of the species within the sector.
For a ladder operator, return the maximum occupancy of the species it acts on.
"""
maxoccupancy(::Type{<:Spin{S, M}}) where {S, M} = M
maxoccupancy(::Type{<:Boson{S, M}}) where {S, M} = M
maxoccupancy(::Type{<:HardcoreBoson}) = 1
maxoccupancy(::Type{<:Fermion}) = 1

bitwidth(::Type{P}) where {P<:AbstractParticle} = Int(ceil(log2(maxoccupancy(P)+1)))

for fname in [:exchangesign, :isfermion, :isboson, :isspin, :maxoccupancy, :bitwidth, :bitoffset]
    @eval begin
        ($fname)(::T, args...) where {T<:AbstractParticle} = ($fname)(T, args...)
    end
end
