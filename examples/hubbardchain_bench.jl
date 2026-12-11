using LatticeTools
using QuantumHamiltonian
using QuantumHamiltonianParticle
using LinearAlgebra
using BenchmarkTools

ps, c, c_dag = electron_system()
site = ParticleSite([
    ParticleState(ps, "em", [0,0], (0, 0)),
    ParticleState(ps, "up", [1,0], (1, 0)),
    ParticleState(ps, "dn", [0,1], (0, 1)),
    ParticleState(ps, "ud", [1,1], (1, 1)),
])

nsites = 6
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
hamiltonian_p = make_projector_operator(hamiltonian)

hsr = represent(hs)

hamrep = represent(hsr, hamiltonian)
hamrep_p = represent(hsr, hamiltonian_p)

v = rand(Float64, size(hamrep, 1))
v2 = zeros(Float64, size(hamrep, 1))
display(@benchmark mul!($v2, $hamrep, $v))
display(@benchmark mul!($v2, $hamrep_p, $v))


unitcell = makeunitcell(1.0; SiteType=String)
addsite!(unitcell, "A", FractCoord([0], [0.0]))

lattice = makelattice(unitcell, nsites)

tsym = FiniteTranslationSymmetry(lattice)
psym = project(PointSymmetryDatabase.find3d("-1"), [1 0 0;])

tsymbed = embed(lattice, tsym)
psymbed = embed(lattice, psym)

tsic = IrrepComponent(tsymbed, 1)
psymbed_little = little_symmetry(tsic, psymbed)
psic = IrrepComponent(psymbed_little, 1, 1)
ssic = SymmorphicIrrepComponent(tsic, psic)

hsr = represent(hs);

rhsr = symmetry_reduce(hsr, ssic);
h1 = represent(rhsr, hamiltonian);
h2 = represent(rhsr, hamiltonian_p);

v = rand(Float64, size(h1, 1));
v2 = zeros(Float64, size(h1, 1));
display(@benchmark mul!($v2, $h1, $v))
display(@benchmark mul!($v2, $h2, $v))
