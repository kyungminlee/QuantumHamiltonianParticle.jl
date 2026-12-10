using Test
using LinearAlgebra
using QuantumHamiltonianParticle
using QuantumHamiltonian
using GroupTools

num(x) = x isa Phase ? x(1.0 + 0.0im) : x

@testset "LocalGeneralizedPermutation on states" begin
    ps = ParticleSector(Fermion(:f), Spin(:S, 1), Boson(:b, 2))
    # local states: (f, S, b)
    occs = [[0, 0, 0], [0, 1, 0], [1, 0, 0], [1, 1, 0], [0, 0, 2], [0, 1, 2]]
    site = ParticleSite([ParticleState(ps, join(o), o) for o in occs])
    hs = ParticleHilbertSpace([site, site, site])
    hsr = represent(hs)
    basis = get_basis_list(hsr)
    @test length(basis) == 6^3

    # spin flip with a phase on one of the two; fermion and boson occupations fixed
    flip = GeneralizedPermutation([2, 1, 4, 3, 6, 5], Phase.([0//1, 1//4, 0//1, 1//4, 0//1, 1//4]))
    ident = GeneralizedPermutation(collect(1:6), fill(Phase(0//1), 6))
    @test_throws ArgumentError symmetry_apply(hs, LocalGeneralizedPermutation([flip, flip]), basis[1])
    two = GeneralizedPermutation([2, 1], Phase.([0//1, 0//1]))
    @test_throws ArgumentError symmetry_apply(hs, LocalGeneralizedPermutation([two, two, two]), basis[1])

    for (ops, label) in (([ident, ident, ident], "identity"), ([flip, ident, flip], "mixed"), ([flip, flip, flip], "global"))
        g = LocalGeneralizedPermutation(ops)
        ginv = inv(g)
        for b in basis
            sv = occbin2statevec(hs, b)
            (b2, a) = symmetry_apply(hs, g, b)
            @test b2 isa typeof(b)
            # site by site, as the local operations say
            expected = [op.map[x] for (x, op) in zip(sv, ops)]
            @test occbin2statevec(hs, b2) == expected
            @test num(a) ≈ prod(num(op.phase[x]) for (x, op) in zip(sv, ops))
            # the amplitude argument is carried along
            (b3, a3) = symmetry_apply(hs, g, b, 2.0im)
            @test b3 == b2 && a3 ≈ 2.0im * num(a)
            # the inverse undoes it
            (b4, a4) = symmetry_apply(hs, ginv, b2, a)
            @test b4 == b && num(a4) ≈ 1
        end
    end

    # a unitary matrix, and a symmetry of the spin Sᶻ Sᶻ coupling written as a diagonal operator
    g = LocalGeneralizedPermutation([flip, flip, flip])
    index = Dict(b => i for (i, b) in enumerate(basis))
    U = zeros(ComplexF64, length(basis), length(basis))
    for (i, b) in enumerate(basis)
        (b2, a) = symmetry_apply(hs, g, b)
        U[index[b2], i] = a
    end
    @test U' * U ≈ I
    sz(sv, i) = occs[sv[i]][2] - 0.5
    Hd = Diagonal([sz(occbin2statevec(hs, b), 1) * sz(occbin2statevec(hs, b), 2) for b in basis])
    @test U * Hd * U' ≈ Hd
    Hz = Diagonal([sz(occbin2statevec(hs, b), 1) for b in basis])
    @test U * Hz * U' ≈ -Hz
end
