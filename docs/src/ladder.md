# Ladder

```@meta
DocTestSetup = quote
    using QuantumHamiltonianParticle
    electron_up, electron_dn = Fermion("e↑"), Fermion("e↓")
    particle_sector = ParticleSector(electron_up, electron_dn)
    cup(i) = ParticleLadderUnit(particle_sector, 1, i, ANNIHILATION)
    cdn(i) = ParticleLadderUnit(particle_sector, 2, i, ANNIHILATION)
    cupdag(i) = ParticleLadderUnit(particle_sector, 1, i, CREATION)
    cdndag(i) = ParticleLadderUnit(particle_sector, 2, i, CREATION)
end
```

Set up
```
using QuantumHamiltonianParticle
electron_up, electron_dn = Fermion("e↑"), Fermion("e↓")
particle_sector = ParticleSector(electron_up, electron_dn)
cup(i) = ParticleLadderUnit(particle_sector, 1, i, ANNIHILATION)
cdn(i) = ParticleLadderUnit(particle_sector, 2, i, ANNIHILATION)
cupdag(i) = ParticleLadderUnit(particle_sector, 1, i, CREATION)
cdndag(i) = ParticleLadderUnit(particle_sector, 2, i, CREATION)
```

## Ladder Unit

```jldoctest
julia> cup(10)
ParticleLadderUnit{ParticleSector{Tuple{Fermion{Symbol("e↑")}, Fermion{Symbol("e↓")}}, (-1, -1), (1, 1), (1, 1), (0, 1, 2)}, Int64, Int64}(1, 10, ANNIHILATION)

julia> cup(10) == cup(10)
true

julia> cup(10) == cdn(10)
false

julia> exchangesign(cup(10), cup(3))
-1

julia> exchangesign(cup(10), cdn(3))
1

julia> maxoccupancy(cup(1))
1

julia> iszero(cup(1))
false

julia> adjoint(cup(10))
ParticleLadderUnit{ParticleSector{Tuple{Fermion{Symbol("e↑")}, Fermion{Symbol("e↓")}}, (-1, -1), (1, 1), (1, 1), (0, 1, 2)}, Int64, Int64}(1, 10, CREATION)

julia> using LinearAlgebra

julia> ishermitian(cup(10))
false

julia> prettyprintln(cup(1))
ψ(e↑,1)
```

## Ladder Product

```@meta
DocTestSetup = quote
    using QuantumHamiltonianParticle
    electron_up, electron_dn = Fermion("e↑"), Fermion("e↓")
    particle_sector = ParticleSector(electron_up, electron_dn)
    cup(i) = ParticleLadderUnit(particle_sector, 1, i, ANNIHILATION)
    cdn(i) = ParticleLadderUnit(particle_sector, 2, i, ANNIHILATION)
    cupdag(i) = ParticleLadderUnit(particle_sector, 1, i, CREATION)
    cdndag(i) = ParticleLadderUnit(particle_sector, 2, i, CREATION)
end
```

```jldoctest
julia> cupdag(3) * cup(1)
ParticleLadderProduct{ParticleSector{Tuple{Fermion{Symbol("e↑")}, Fermion{Symbol("e↓")}}, (-1, -1), (1, 1), (1, 1), (0, 1, 2)}, Int64, Int64}(ParticleLadderUnit{ParticleSector{Tuple{Fermion{Symbol("e↑")}, Fermion{Symbol("e↓")}}, (-1, -1), (1, 1), (1, 1), (0, 1, 2)}, Int64, Int64}[ParticleLadderUnit{ParticleSector{Tuple{Fermion{Symbol("e↑")}, Fermion{Symbol("e↓")}}, (-1, -1), (1, 1), (1, 1), (0, 1, 2)}, Int64, Int64}(1, 3, CREATION), ParticleLadderUnit{ParticleSector{Tuple{Fermion{Symbol("e↑")}, Fermion{Symbol("e↓")}}, (-1, -1), (1, 1), (1, 1), (0, 1, 2)}, Int64, Int64}(1, 1, ANNIHILATION)])

julia> adjoint(cupdag(3) * cup(1))
ParticleLadderProduct{ParticleSector{Tuple{Fermion{Symbol("e↑")}, Fermion{Symbol("e↓")}}, (-1, -1), (1, 1), (1, 1), (0, 1, 2)}, Int64, Int64}(ParticleLadderUnit{ParticleSector{Tuple{Fermion{Symbol("e↑")}, Fermion{Symbol("e↓")}}, (-1, -1), (1, 1), (1, 1), (0, 1, 2)}, Int64, Int64}[ParticleLadderUnit{ParticleSector{Tuple{Fermion{Symbol("e↑")}, Fermion{Symbol("e↓")}}, (-1, -1), (1, 1), (1, 1), (0, 1, 2)}, Int64, Int64}(1, 1, CREATION), ParticleLadderUnit{ParticleSector{Tuple{Fermion{Symbol("e↑")}, Fermion{Symbol("e↓")}}, (-1, -1), (1, 1), (1, 1), (0, 1, 2)}, Int64, Int64}(1, 3, ANNIHILATION)])

julia> using LinearAlgebra

julia> ishermitian(cupdag(3) * cup(1))
false

julia> ishermitian(cupdag(1) * cup(1))
true

julia> prettyprintln(cupdag(3)*cdn(1))
ψ†(e↑,3)⋅ψ(e↓,1)
```

## Normal Ordering and Simplification

[`normal_order`](@ref) rewrites every product exactly into normal order on the truncated local Hilbert space of each species,
and [`simplify`](@ref) additionally merges equal products and drops vanishing terms. For example,
```
c c† = 1 - c† c                                   (fermion, hardcore boson)
b b† = 1 + b† b - (M+1)/M! (b†)^M b^M             (boson with maximum occupancy M)
S⁻ S⁺ = 2 - ½ (S⁺)² (S⁻)²                         (spin 1)
```
For bitwise operators obtained with [`make_projector_operator`](@ref), `canonicalize` expands every
unit into fully specified projectors, so that two operators that agree on every bit pattern have a difference that
canonicalizes to `NullOperator()`. For species whose maximum occupancy is not of the form ``2^b - 1``
(e.g. a boson with maximum occupancy 2), operators that differ only on unphysical bit patterns are not detected as equal.
