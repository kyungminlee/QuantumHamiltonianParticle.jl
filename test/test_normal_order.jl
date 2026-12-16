using Test
using Random
using LinearAlgebra
using QuantumHamiltonian
using QuantumHamiltonianParticle

function _no_matrix(op, hsr; projector::Bool=false)
    bl = get_basis_list(hsr)
    d = length(bl)
    M = zeros(ComplexF64, d, d)
    if projector
        op = make_projector_operator(op)
        iszero(op) && return M
    end
    for (i, b) in enumerate(bl), (bc, a) in get_row_iterator(op, b)
        j, a2 = get_basis_index_amplitude(hsr, bc)
        j > 0 && (M[i, j] += a * a2)
    end
    return M
end

function _no_hilbert(ps, nsites)
    maxes = [maxoccupancy(s) for s in getspecies(ps)]
    states = [ParticleState(ps, join(string.(occ)), collect(occ)) for occ in Iterators.product((0:m for m in maxes)...)]
    return represent(ParticleHilbertSpace(fill(ParticleSite(vec(states)), nsites)))
end

@testset "normal_order" begin
    @testset "random products vs matrices: $(getspecies(ps))" for (ps, nsites) in [
        (ParticleSector(Fermion(:f)), 2),
        (ParticleSector(Fermion(:u), Fermion(:d)), 2),
        (ParticleSector(HardcoreBoson(:h)), 2),
        (ParticleSector(Boson(:b, 3)), 2),
        (ParticleSector(Spin(:s, 1)), 2),
        (ParticleSector(Spin(:s, 2)), 2),
        (ParticleSector(Fermion(:f), Boson(:b, 2), Spin(:s, 2)), 1),
    ]
        rng = MersenneTwister(1)
        hsr = _no_hilbert(ps, nsites)
        units = [ParticleLadderUnit(ps, i, o, l)
                 for i in 1:length(getspecies(ps)) for o in 1:nsites for l in (CREATION, ANNIHILATION)]
        for _ in 1:50
            op = ParticleLadderProduct(rand(rng, units, rand(rng, 1:5)))
            s = simplify(op)
            M = _no_matrix(op, hsr)
            @test isapprox(_no_matrix(s, hsr), M; atol=1e-10)
            @test isapprox(_no_matrix(s, hsr; projector=true), M; atol=1e-10)
            @test all(issorted(t.factors) for (t, _) in s.terms)
            @test isapprox(_no_matrix(normal_order(op), hsr), M; atol=1e-10)
        end
    end

    @testset "identities" begin
        p = ParticleSector(Fermion(:f))
        c = ParticleLadderUnit(p, 1, 1, ANNIHILATION)
        cd = ParticleLadderUnit(p, 1, 1, CREATION)
        one_ = ParticleLadderProduct(ParticleLadderUnit{typeof(p), Int, Int}[])
        @test simplify(c * cd) == ParticleLadderSum([one_ => 1, cd * c => -1])
        @test iszero(simplify(c * c))

        p = ParticleSector(HardcoreBoson(:h))
        h = ParticleLadderUnit(p, 1, 1, ANNIHILATION)
        hd = ParticleLadderUnit(p, 1, 1, CREATION)
        @test iszero(simplify(h * hd + hd * h - 1))
        @test iszero(simplify(h * ParticleLadderUnit(p, 1, 2, CREATION) - ParticleLadderUnit(p, 1, 2, CREATION) * h))

        p = ParticleSector(Boson(:b, 3))
        b = ParticleLadderUnit(p, 1, 1, ANNIHILATION)
        bd = ParticleLadderUnit(p, 1, 1, CREATION)
        s = simplify(b * bd)
        @test s isa AbstractOperator{Rational{Int}}
        @test iszero(simplify(b * bd - bd * b - 1 + (4//6) * bd * bd * bd * b * b * b))

        p = ParticleSector(Spin(:s, 2))   # spin 1
        sp = ParticleLadderUnit(p, 1, 1, CREATION)
        sm = ParticleLadderUnit(p, 1, 1, ANNIHILATION)
        @test iszero(simplify(sm * sp - 2 + (1//2) * sp * sp * sm * sm))
    end

    @testset "tol and real conversion" begin
        p = ParticleSector(Fermion(:f))
        c = ParticleLadderUnit(p, 1, 1, ANNIHILATION)
        cd = ParticleLadderUnit(p, 1, 1, CREATION)
        @test iszero(simplify(0.1 * (cd * c) + 0.2 * (cd * c) - 0.3 * (cd * c)))
        @test !iszero(simplify(0.1 * (cd * c) + 0.2 * (cd * c) - 0.3 * (cd * c); tol=0))
        s = simplify((1.0 + 0im) * c * cd)
        @test s isa AbstractOperator{Float64}
        @test simplify((1.0 + 1im) * c * cd) isa AbstractOperator{ComplexF64}
        @test !iszero(simplify(1e-3 * (cd * c)))
        @test iszero(simplify(1e-3 * (cd * c); tol=1e-2))
    end

    @testset "make_projector_operator empty cases" begin
        p = ParticleSector(Fermion(:f))
        c = ParticleLadderUnit(p, 1, 1, ANNIHILATION)
        e = make_projector_operator(simplify(c * c))
        @test e isa ParticleProjectorSumOperator && isempty(e.terms)
        i = make_projector_operator(ParticleLadderProduct(ParticleLadderUnit{typeof(p), Int, Int}[]))
        @test i == one(ParticleProjectorUnitOperator{UInt, Int})
    end

    @testset "projector canonicalize" begin
        p = ParticleSector(Fermion(:f))
        c(o) = ParticleLadderUnit(p, 1, o, ANNIHILATION)
        cd(o) = ParticleLadderUnit(p, 1, o, CREATION)
        p1 = make_projector_operator(c(1) * cd(1))
        p2 = make_projector_operator(cd(1) * c(1))
        @test canonicalize(p1 + p2 - one(p1)) isa NullOperator
        @test canonicalize(p1 + p2) == one(p1)
        @test !(canonicalize(p1 - p2) isa NullOperator)
        h = make_projector_operator(cd(1) * c(2) + cd(2) * c(1))
        @test canonicalize(h - h) isa NullOperator
        @test canonicalize(make_projector_operator(cd(2) * c(1) * cd(1) * c(1) + cd(2) * c(1) * c(1) * cd(1)) -
                           make_projector_operator(cd(2) * c(1))) isa NullOperator
    end
end
