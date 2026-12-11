using LatticeTools
using QuantumHamiltonian
using QuantumHamiltonianParticle

using LinearAlgebra

particle_sector, c, c_dag = electron_system()
site = ParticleSite([
    ParticleState(particle_sector, "em", [0,0], (0, 0)),
    ParticleState(particle_sector, "up", [1,0], (1, 1)),
    ParticleState(particle_sector, "dn", [0,1], (1,-1)),
    ParticleState(particle_sector, "ud", [1,1], (2, 0)),
])


nsites = 4
hs = ParticleHilbertSpace([site for i in 1:nsites])

hopping_nn = sum(
    let j = mod(i, nsites)+1
        c_dag(i, sp)*c(j, sp) + c_dag(j, sp)*c(i, sp)
    end
        for i in 1:nsites
        for sp in [:up, :dn]
)
hopping_2nn = sum(
    let j = mod(i+1, nsites)+1
        c_dag(i, sp)*c(j, sp) + c_dag(j, sp)*c(i, sp)
    end
        for i in 1:nsites
        for sp in [:up, :dn]
)

interaction = sum(
    c_dag(i, :up) * c(i, :up) * c_dag(i, :dn) * c(i, :dn)
    for i in 1:nsites
)


t = 1.0
tp = 0.6
U = 8.0
hamiltonian = -t * hopping_nn - tp * hopping_2nn + U * interaction

hsr = represent(hs)
hamrep = represent(hsr, hamiltonian)


unitcell = makeunitcell(1.0; SiteType=String)
addsite!(unitcell, "A", FractCoord([0], [0.0]))

lattice = makelattice(unitcell, 4)

tsym = FiniteTranslationSymmetry(lattice)
tsymbed = embed(lattice, tsym)

# Spectrum of the full Hamiltonian, for comparison.
eigenvalues_full = eigvals(Hermitian(Matrix(hamrep)))
println("Full Hilbert space: dimension = ", dimension(hsr), ", E0 = ", eigenvalues_full[1])

# The Hamiltonian commutes with the translations, so it is block diagonal in
# momentum. Diagonalize it in each momentum sector separately.
sector_dimensions = Int[]
eigenvalues_sectors = Float64[]
for tic in get_irrep_components(tsymbed)
    rhsr = symmetry_reduce(hsr, tic)
    rhamrep = represent(rhsr, hamiltonian)
    momentum = fractional_momentum(tsymbed, tic.irrep_index)
    push!(sector_dimensions, dimension(rhsr))
    dimension(rhsr) == 0 && continue
    eigenvalues = eigvals(Hermitian(Matrix(rhamrep)))
    append!(eigenvalues_sectors, eigenvalues)
    println("k = ", momentum, ": dimension = ", dimension(rhsr), ", E0 = ", eigenvalues[1])
end

# The sectors together make up the full Hilbert space and the full spectrum.
@assert sum(sector_dimensions) == dimension(hsr)
@assert isapprox(minimum(eigenvalues_sectors), eigenvalues_full[1]; atol=1E-8)
@assert isapprox(sort(eigenvalues_sectors), eigenvalues_full; atol=1E-8)
println("Sum of sector dimensions = ", sum(sector_dimensions), ", lowest energy = ", minimum(eigenvalues_sectors))
