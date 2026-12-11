using QuantumHamiltonian
using QuantumHamiltonianParticle
using Test
using LinearAlgebra

fermion = Fermion{:f}()
particle_sector = ParticleSector(fermion)

c_dag(i) = ParticleLadderUnit(particle_sector, 1, i, CREATION)
c(i) = ParticleLadderUnit(particle_sector, 1, i, ANNIHILATION)

site = ParticleSite([
    ParticleState(particle_sector, "_", [0], (0,)),
    ParticleState(particle_sector, "f", [1], (1,)),
])

nsites = 12
hs = ParticleHilbertSpace([site for i in 1:nsites])
hsr = represent(hs)

hop = c_dag(3) * c(1) + c_dag(1) * c(3)
hop2 = make_projector_operator(hop)

hopping = sum(
    let j = mod(i, nsites) + 1
        c_dag(i)*c(j) + c_dag(j)*c(i)
    end
        for i in 1:nsites
)
hopping2 = make_projector_operator(hopping)

@testset "hopping comparison" begin
    for bcol in UInt(0):UInt(1<<8-1)
        a = Dict( get_column_iterator(hopping, bcol) )
        b = Dict( get_column_iterator(hopping2, bcol) )
        @test a == b
    end
end
