using QuantumHamiltonian
using QuantumHamiltonianParticle
using Test
using LinearAlgebra


electronUp = Fermion{Symbol("e↑")}()
electronDn = Fermion{Symbol("e↓")}()
magnon = Boson{Symbol("m↓"), 2}()  # spin 1

particle_sector = ParticleSector(magnon, electronUp, electronDn)


c_up_dag(orbital::OrbitalType) where OrbitalType = ParticleLadderUnit(particle_sector, 2, orbital, CREATION)
c_up(orbital::OrbitalType) where OrbitalType = ParticleLadderUnit(particle_sector, 2, orbital, ANNIHILATION)
c_dn_dag(orbital::OrbitalType) where OrbitalType = ParticleLadderUnit(particle_sector, 3, orbital, CREATION)
c_dn(orbital::OrbitalType) where OrbitalType = ParticleLadderUnit(particle_sector, 3, orbital, ANNIHILATION)


tjs_site = ParticleSite([   # charge and spin
    ParticleState(particle_sector, "↑,em", [0, 0, 0], (0, 1 + 0)),
    ParticleState(particle_sector, "↑,e↑", [0, 1, 0], (1, 1 + 1)),
    ParticleState(particle_sector, "↑,e↓", [0, 0, 1], (1, 1 - 1)),

    ParticleState(particle_sector, "0,em", [1, 0, 0], (0, 0 + 0)),
    ParticleState(particle_sector, "0,e↑", [1, 1, 0], (1, 0 + 1)),
    ParticleState(particle_sector, "0,e↓", [1, 0, 1], (1, 0 - 1)),

    ParticleState(particle_sector, "↓,em", [2, 0, 0], (0, -1 + 0)),
    ParticleState(particle_sector, "↓,e↑", [2, 1, 0], (1, -1 + 1)),
    ParticleState(particle_sector, "↓,e↓", [2, 0, 1], (1, -1 - 1)),
])

spin_site = ParticleSite([
    ParticleState(particle_sector, "↑", [0, 0, 0], (0, 1)),
    ParticleState(particle_sector, "↓", [1, 0, 0], (0, -1)),
])

@show tjs_site

hs = ParticleHilbertSpace([tjs_site, spin_site, tjs_site, tjs_site, tjs_site])

nptls = speciescount(hs)
nsites = length(hs.sites)

for isite in 1:nsites, iptl in 1:nptls
    print("$iptl $isite ")
    print(bitstring(get_bitmask(hs, iptl, isite)))
    println()
end


bvec = UInt( 0b0000_1_1_00_1_1_00_0_0_00_1_1_10 )
#                   <--4-> <--3-> <--2-> <--1->

# Apply a ladder operator to a basis state, and print the resulting basis states and amplitudes.
function show_apply(op, bvec::Unsigned)
    println(bitstring(bvec))
    for (newbvec, ampl) in get_column_iterator(op, bvec)
        println(bitstring(newbvec), "  ", ampl)
    end
end

println("# Annihilation")
show_apply(c_up(3), bvec)

println("# Creation")
@show c_up_dag(4)
show_apply(c_up_dag(4), bvec)

println("# Density")
n3u = ParticleLadderProduct([c_up_dag(3), c_up(3)])
show_apply(n3u, bvec)

println("# Hopping 4->5")
hop = ParticleLadderProduct([c_up_dag(5), c_up(4)])
show_apply(hop, bvec)

println("# Hopping 4->2")
hop = ParticleLadderProduct([c_up_dag(2), c_up(4)])
show_apply(hop, bvec)
