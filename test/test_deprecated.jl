using Test
using QuantumHamiltonianParticle

@testset "deprecated aliases" begin
    p = ParticleSector(Fermion("f↑"), Fermion("f↓"))
    @test (@test_deprecated speciescount(p)) == 2
    @test (@test_deprecated speciescount(typeof(p))) == 2
end
