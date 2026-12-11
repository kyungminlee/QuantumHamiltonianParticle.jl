using Test
using QuantumHamiltonianParticle
using QuantumHamiltonian

@testset "prettyprint" begin

    buf = IOBuffer()
    p = ParticleSector(Fermion(:f), Boson(:b, 3))

    c(i, j) = ParticleLadderUnit(p, i, j, ANNIHILATION)
    cdag(i,j)=ParticleLadderUnit(p, i, j, CREATION)

    @testset "unit" begin
        val = c(1,"xx")
        prettyprint(buf, val)
        @test String(take!(buf)) == "ψ(f,xx)"
        val = cdag(1,"xx")
        prettyprint(buf, val)
        @test String(take!(buf)) == "ψ†(f,xx)"

        val = c(2,"xx")
        prettyprint(buf, val)
        @test String(take!(buf)) == "ψ(b,xx)"

        val = cdag(2,"xx")
        prettyprint(buf, val)
        @test String(take!(buf)) == "ψ†(b,xx)"
    end

    @testset "prod" begin
        val = cdag(1,"x") * c(2,"y")
        prettyprint(buf, val)
        @test String(take!(buf)) == "ψ†(f,x)⋅ψ(b,y)"
    end

    @testset "sum" begin
        val = cdag(1,"x") * c(2,"y")*2 - cdag(1,"z")*1.0
        prettyprint(buf, val)
        @test String(take!(buf)) == "(2.0)⋅ψ†(f,x)⋅ψ(b,y) + (-1.0)⋅ψ†(f,z)"
        prettyprintln(buf, val)
        @test String(take!(buf)) == "(2.0)⋅ψ†(f,x)⋅ψ(b,y) + (-1.0)⋅ψ†(f,z)\n"
    end

    @testset "sum from pairs" begin
        t1 = cdag(1,"x") * c(2,"y")
        t2 = cdag(1,"z") * c(2,"y")
        @test ParticleLadderSum(t1 => 2.0, t2 => -1.0) == ParticleLadderSum([t1 => 2.0, t2 => -1.0])
        @test ParticleLadderSum(t1 => 2.0) == ParticleLadderSum([t1 => 2.0])
        @test_throws MethodError ParticleLadderSum()
    end

    @testset "projector" begin
        op = ParticleProjectorUnitOperator(0b0011, 0b0001, 0b0010, 0b0000, 2.0)
        prettyprintln(buf, op)
        out = String(take!(buf))
        @test startswith(out, "ParticleProjectorUnitOperator\n")
        @test occursin("amplitude     : 2.0", out)
        prettyprintln(buf, op, "> ")
        @test all(startswith("> "), split(String(take!(buf)), "\n"; keepempty=false))
        @test hasmethod(prettyprintln, Tuple{typeof(op), String})
        @test !hasmethod(prettyprintln, Tuple{Int, Int})
    end
end
