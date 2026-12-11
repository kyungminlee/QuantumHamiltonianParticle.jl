using Test
using LatticeTools
using QuantumHamiltonian
using QuantumHamiltonianParticle
using LinearAlgebra

@testset begin
    f = Fermion("f")
    particle_sector = ParticleSector(f)
    site = ParticleSite([
        ParticleState(particle_sector, "_", [0], ( 0)),
        ParticleState(particle_sector, "f", [1], ( 1)),
    ])

    nsites = 6
    unitcell = makeunitcell(1.0; SiteType=String)
    addsite!(unitcell, "fermion orbital", FractCoord([0], [0.0]))
    lattice = makelattice(unitcell, nsites)

    tsym = FiniteTranslationSymmetry(lattice)
    psym = project(PointSymmetryDatabase.get3d(2), [1 0 0;])

    ssym = SymmorphicSymmetry(tsym, psym)
    tsymbed = embed(lattice, tsym)
    ssymbed = embed(lattice, ssym)

    hilbert_space = ParticleHilbertSpace([site for i in 1:nsites])

    f_dag(i::Integer) = ParticleLadderUnit(particle_sector, 1, i, CREATION)
    f(i::Integer) = ParticleLadderUnit(particle_sector, 1, i, ANNIHILATION)

    hopping_hamiltonian = simplify(sum(
        let j = mod(i, nsites) + 1
            f_dag(i) * f(j) + f_dag(j) * f(i)
        end
            for i in 1:nsites
    ))

    interaction_hamiltonian = simplify(sum(
        let j = mod(i, nsites) + 1
            f_dag(i) * f(i) * f_dag(j) * f(j)
        end
            for i in 1:nsites
    ))
    hamiltonian = hopping_hamiltonian + interaction_hamiltonian
    hamiltonian = make_projector_operator(hamiltonian)

    hsr = represent(hilbert_space)
    v1 = eigvals(Hermitian(Matrix(represent(hsr, hamiltonian))))
    v1[abs2.(v1) .< Base.rtoldefault(Float64)] .= 0
    @show v1


    v2 = Float64[]
    for sic in get_irrep_components(ssymbed)
        rhsr = symmetry_reduce(hsr, sic)
        h = represent(rhsr, hamiltonian)

        w = eigvals(Hermitian(Matrix(h)))
        append!(v2, w)
    end
    sort!(v2)

    @show v2

    dv = v1 - v2
    dv[abs2.(dv) .< 1E-16] .= 0
    @show dv
end
