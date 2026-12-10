using Test
using LinearAlgebra
using QuantumHamiltonianParticle
using QuantumHamiltonian
using LatticeTools
using GroupTools

@testset "symmetry of projector operators" begin
    ps = ParticleSector(Fermion(:up), Fermion(:dn), Boson(:b, 2))
    site = ParticleSite([ParticleState(ps, "$u$d$b", [u, d, b]) for u in 0:1 for d in 0:1 for b in 0:2])

    @testset "product of a sum and a unit projector" begin
        b = make_projector_operator(ParticleLadderUnit(ps, 3, 1, CREATION))
        f = make_projector_operator(ParticleLadderUnit(ps, 1, 2, ANNIHILATION))
        @test b isa ParticleProjectorSumOperator
        @test f isa ParticleProjectorUnitOperator
        @test b * f == b * ParticleProjectorSumOperator([f])
        @test f * b == ParticleProjectorSumOperator([f]) * b
    end

    nsites = 3
    hs = ParticleHilbertSpace([site for _ in 1:nsites])
    hsr = represent(hs)
    basis = get_basis_list(hsr)
    index = Dict(b => i for (i, b) in enumerate(basis))
    D = dimension(hsr)
    # U is a generalized permutation, U|b_i> = a_i |b_p(i)>, so U M U† is
    # M with rows and columns moved and rescaled
    function action(g)
        p = zeros(Int, D)
        a = zeros(ComplexF64, D)
        for (i, b) in enumerate(basis)
            (b2, ai) = symmetry_apply(hs, g, b)
            p[i] = index[b2]
            a[i] = ai
        end
        return (p, a)
    end
    function conjugate((p, a), M)
        out = zeros(ComplexF64, D, D)
        out[p, p] = a .* M .* a'
        return out
    end
    mat(op) = Matrix(represent(hsr, op))
    proj(op) = make_projector_operator(op)
    c(p, i) = ParticleLadderUnit(ps, p, i, ANNIHILATION)
    cdag(p, i) = ParticleLadderUnit(ps, p, i, CREATION)

    ladders = Any[c(p, i) for p in 1:3 for i in 1:nsites]
    append!(ladders, [cdag(p, i) for p in 1:3 for i in 1:nsites])
    append!(ladders, [
        cdag(1, 1) * c(1, 3),
        cdag(1, 1) * c(1, 2),
        cdag(1, 3) * c(2, 1),
        cdag(1, 1) * cdag(1, 3),
        cdag(1, 1) * cdag(2, 2) * c(2, 3) * c(1, 2),
        cdag(1, 2) * c(1, 2) * cdag(1, 1) * c(1, 3),
        cdag(3, 1) * c(3, 2) * cdag(1, 2) * c(1, 3),
        cdag(3, 1) * cdag(3, 1) * c(3, 3),
        cdag(1, 1) * c(1, 2) * 2.0 + cdag(2, 3) * c(1, 1) * 0.5im + cdag(3, 2) * c(3, 1) * 0.25,
    ])

    @testset "site permutation" begin
        for perm in ([2, 3, 1], [2, 1, 3], [3, 2, 1], [1, 2, 3], [3, 1, 2])
            g = SitePermutation(perm)
            U = action(g)
            @test isperm(U[1]) && all(abs.(U[2]) .≈ 1)
            for op in ladders
                p = proj(op)
                q = symmetry_apply(hs, g, p)
                @test q isa AbstractParticleProjectorOperator
                @test mat(q) ≈ conjugate(U, mat(p))
                # agrees with the action on ladder operators
                @test mat(q) ≈ mat(proj(symmetry_apply(g, op)))
            end
        end
    end

    @testset "orbital permutation" begin
        for (pu, pd) in ((0//1, 0//1), (1//2, 0//1), (1//4, 1//3))
            g = orbitalpermutation(ps, :up => (:dn, Phase(pu)), :dn => (:up, Phase(pd)))
            U = action(g)
            @test isperm(U[1]) && all(abs.(U[2]) .≈ 1)
            for op in ladders
                p = proj(op)
                q = symmetry_apply(hs, g, p)
                @test mat(q) ≈ conjugate(U, mat(p))
                @test mat(q) ≈ mat(proj(symmetry_apply(g, op)))
            end
        end
    end

    @testset "isinvariant" begin
        t = SitePermutation([2, 3, 1])
        hop = sum(cdag(p, i) * c(p, mod1(i + 1, nsites)) + cdag(p, mod1(i + 1, nsites)) * c(p, i) for p in 1:2 for i in 1:nsites)
        @test isinvariant(hs, t, proj(hop))
        @test !isinvariant(hs, t, proj(cdag(1, 1) * c(1, 2)))
        flip = orbitalpermutation(ps, :up => (:dn, Phase(0//1)), :dn => (:up, Phase(0//1)))
        @test isinvariant(hs, flip, proj(hop))
        @test !isinvariant(hs, flip, proj(cdag(1, 1) * c(1, 2)))
    end

    @testset "errors" begin
        p = ParticleProjectorUnitOperator(UInt(1) << 60, UInt(0), UInt(0), UInt(0), 1.0)
        @test_throws ArgumentError symmetry_apply(hs, SitePermutation([2, 3, 1]), p)
    end
end
