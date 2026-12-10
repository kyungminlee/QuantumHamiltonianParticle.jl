using Test
using LinearAlgebra
using QuantumHamiltonianParticle
using QuantumHamiltonian
using GroupTools

@testset "orbital permutation" begin
    ps = ParticleSector(Fermion(:up), Fermion(:dn), Spin(:S, 1), Boson(:b, 2))

    @testset "species lookup" begin
        @test getspeciesname(Spin(:S, 1)) == :S
        @test getspeciesname(Spin{:S, 1}) == :S
        @test findspeciesindex(ps, :up) == 1
        @test findspeciesindex(ps, :dn) == 2
        @test findspeciesindex(ps, :S) == 3
        @test findspeciesindex(ps, :b) == 4
        @test findspeciesindex(ps, :nothere) == -1
    end

    @testset "constructor" begin
        g = orbitalpermutation(ps, :up => (:dn, Phase(0//1)), :dn => (:up, Phase(1//2)))
        @test g.operation.map == [2, 1, 3, 4]
        @test g.operation.phase == [Phase(0//1), Phase(1//2), Phase(0//1), Phase(0//1)]
        @test_throws ArgumentError orbitalpermutation(ps, :up => (:x, Phase(0//1)))
        @test_throws ArgumentError orbitalpermutation(ps, :x => (:up, Phase(0//1)))
        @test_throws ArgumentError orbitalpermutation(ps, :up => (:dn, Phase(0//1)))  # not a permutation
        @test_throws ArgumentError orbitalpermutation(ps, :up => (:S, Phase(0//1)), :S => (:up, Phase(0//1)))
        @test_throws ArgumentError orbitalpermutation(ps, :S => (:b, Phase(0//1)), :b => (:S, Phase(0//1)))
    end

    # smaller sector for matrices
    ps = ParticleSector(Fermion(:up), Fermion(:dn), Spin(:S, 1))
    site = ParticleSite([ParticleState(ps, "$u$d$s", [u, d, s]) for u in 0:1 for d in 0:1 for s in 0:1])
    hs = ParticleHilbertSpace([site, site, site])
    hsr = represent(hs)
    basis = get_basis_list(hsr)
    index = Dict(b => i for (i, b) in enumerate(basis))
    D = dimension(hsr)
    function unitary(g)
        U = zeros(ComplexF64, D, D)
        for (i, b) in enumerate(basis)
            (b2, a) = symmetry_apply(hs, g, b)
            U[index[b2], i] = a
        end
        return U
    end
    mat(op) = Matrix(represent(hsr, make_projector_operator(op)))
    c(p, i) = ParticleLadderUnit(ps, p, i, ANNIHILATION)
    cdag(p, i) = ParticleLadderUnit(ps, p, i, CREATION)

    @testset "ladder operator" begin
        g = orbitalpermutation(ps, :up => (:dn, Phase(0//1)), :dn => (:up, Phase(0//1)))
        @test symmetry_apply(g, c(1, 2)) == ParticleLadderSum(c(2, 2))
        @test symmetry_apply(g, cdag(2, 3)) == ParticleLadderSum(cdag(1, 3))
        @test symmetry_apply(g, c(3, 1)) == ParticleLadderSum(c(3, 1))
        @test symmetry_apply(g, cdag(1, 2) * c(2, 3)) == ParticleLadderSum(cdag(2, 2) * c(1, 3))
        @test symmetry_apply(hs, g, cdag(1, 2) * c(2, 3)) == ParticleLadderSum(cdag(2, 2) * c(1, 3))
        hop = cdag(1, 1) * c(1, 2) + cdag(2, 1) * c(2, 2)
        @test isinvariant(g, hop)
        @test !isinvariant(g, cdag(1, 1) * c(1, 2))
        @test !isinvariant(g, ParticleLadderSum(c(1, 1)))
    end

    @testset "state and operator actions agree" begin
        for (pu, pd) in ((0//1, 0//1), (1//2, 0//1), (1//4, 1//3))
            g = orbitalpermutation(ps, :up => (:dn, Phase(pu)), :dn => (:up, Phase(pd)))
            U = unitary(g)
            @test U * U' ≈ I
            ops = Any[c(p, i) for p in 1:3 for i in 1:3]
            append!(ops, [cdag(p, i) for p in 1:3 for i in 1:3])
            append!(ops, [
                cdag(1, 1) * c(2, 2),             # spin flip
                cdag(1, 1) * cdag(2, 3),          # pair
                c(2, 1) * c(1, 3) * cdag(1, 2),
                cdag(1, 1) * c(1, 2) * 2.0 + cdag(2, 3) * c(1, 1) * 0.5im,
                cdag(3, 1) * c(1, 2),
            ])
            for op in ops
                @test U * mat(op) * U' ≈ mat(symmetry_apply(g, op))
            end
        end
    end

    @testset "different fermion species commute" begin
        a = mat(c(1, 1))
        b = mat(c(2, 2))
        @test iszero(a * b - b * a)
        a2 = mat(c(1, 2))
        @test iszero(a * a2 + a2 * a)
    end
end
