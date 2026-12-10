export OrbitalPermutation

using GroupTools

export OrbitalPermutation
export orbitalpermutation

"""
    OrbitalPermutation(map, phase)

Permutation of particle species (orbitals, spin components, ...) acting on
every site alike. Species `p` is sent to species `map[p]`, and each particle
of species `p` picks up `phase[p]`:

    U c†(p, i) U† = phase[p] c†(map[p], i),    U c(p, i) U† = conj(phase[p]) c(map[p], i)

for the ladder operators of this package (see `symmetry_apply`).

# Sign convention

In this package ladder operators of *different* fermion species commute:
the Jordan-Wigner string of a fermion runs over the sites to its left of the
same species only. A species permutation therefore moves occupations without
any sign from reordering fermions of different species. An operator matrix
built with a string that runs over all species (fermions of different
species anticommuting) differs from this convention by a Klein factor, and
this operation is not its symmetry operation without a compensating sign.
"""
struct OrbitalPermutation{A} <: GroupTools.AbstractSymmetryOperation
    operation::GeneralizedPermutation{A}
    OrbitalPermutation(operations::GeneralizedPermutation{A}) where {A} = new{A}(operations)
    OrbitalPermutation(map::AbstractVector{<:Integer}, phase::AbstractVector{<:Phase}) = OrbitalPermutation(GeneralizedPermutation(map, phase))
end

function Base.:(*)(lhs::OrbitalPermutation, rhs::OrbitalPermutation)
    return OrbitalPermutation(lhs.operation * rhs.operation)
end

function LatticeTools.isidentity(arg::OrbitalPermutation)
    return all(LatticeTools.isidentity, arg.operation)
end

Base.inv(arg::OrbitalPermutation) = OrbitalPermutation(inv(arg.operation))

Base.hash(arg::L, h::UInt) where {L<:OrbitalPermutation} = hash(L, hash(arg.operation, h))

function Base.:(==)(lhs::OrbitalPermutation, rhs::OrbitalPermutation)
    return all(lhs.operation == rhs.operation)
end

(permutation::SitePermutation)(op::OrbitalPermutation) = op

function symmetry_apply(
    hs::ParticleHilbertSpace,
    perm::OrbitalPermutation{A},
    bitrep::BR,
    amplitude::S=one(Int)
) where {A, BR<:Unsigned, S<:Number}
    occmat = occbin2occmat(hs, bitrep)
    (nptl, nsite) = size(occmat)
    newoccmat = zeros(Int, (nptl, nsite))

    for isite in 1:nsite, iptl in 1:nptl
        p = occmat[iptl, isite]
        jptl = perm.operation.map[iptl]
        am = perm.operation.phase[iptl]
        newoccmat[jptl, isite] = p
        amplitude = (am^p)(amplitude)
    end
    newbinrep = occmat2occbin(hs, newoccmat)
    return (newbinrep, amplitude)
end


"""
    orbitalpermutation(particle_sector, source => (target, phase)...)

Build the [`OrbitalPermutation`](@ref) that sends species `source` to species
`target` with the given `Phase`. Species not mentioned stay where they are.
The result must be a permutation of the species, and a species can only be
sent to one of the same kind (same statistics and maximum occupancy).

# Example

```
orbitalpermutation(PS, :px => (:py, Phase(0//1)), :py => (:px, Phase(1//2)))
```
"""
function orbitalpermutation(
    ::Type{PS},
    mapping::Pair{Symbol, <:Tuple{Symbol, <:Phase}}...
) where {PS<:ParticleSector}
    np = numspecies(PS)
    mapping_index = collect(1:np)
    mapping_phase = ones(Phase{Rational{Int}}, np)
    for (s, (t, a)) in mapping
        si = findspeciesindex(PS, s)
        ti = findspeciesindex(PS, t)
        si > 0 || throw(ArgumentError("species $s not found in the particle sector"))
        ti > 0 || throw(ArgumentError("species $t not found in the particle sector"))
        if exchangesign(PS, si) != exchangesign(PS, ti) || maxoccupancy(PS, si) != maxoccupancy(PS, ti) ||
                isspin(getspecies(PS, si)) != isspin(getspecies(PS, ti))
            throw(ArgumentError("species $s cannot be mapped to species $t of a different kind"))
        end
        mapping_index[si] = ti
        mapping_phase[si] = a
    end
    isperm(mapping_index) || throw(ArgumentError("the species mapping is not a permutation"))
    return OrbitalPermutation(mapping_index, mapping_phase)
end

orbitalpermutation(::PS, args...) where {PS<:ParticleSector} = orbitalpermutation(PS, args...)


# === Species permutation of ladders ===
# The amplitude type depends on the phases, so these return (operator, amplitude)
# pieces that are assembled into a ParticleLadderSum.
function _orbital_apply(perm::OrbitalPermutation, op::ParticleLadderUnit{PS, <:Integer, <:Integer}) where PS
    phase = perm.operation.phase[op.particle_index]
    amplitude = op.ladder == CREATION ? phase(1) : conj(phase)(1)
    return (ParticleLadderUnit(PS, oftype(op.particle_index, perm.operation.map[op.particle_index]), op.orbital, op.ladder), amplitude)
end

function _orbital_apply(perm::OrbitalPermutation, op::ParticleLadderProduct{PS, P, O}) where {PS, P, O}
    factors = ParticleLadderUnit{PS, P, O}[]
    amplitude = 1
    for f in op.factors
        (g, a) = _orbital_apply(perm, f)
        push!(factors, g)
        amplitude *= a
    end
    return (ParticleLadderProduct(factors), amplitude)
end

"""
    symmetry_apply(permutation::OrbitalPermutation, op)

Image `U op U†` of a ladder operator under a species permutation, as a
`ParticleLadderSum`. No sign arises between different species, which commute
in this package (see [`OrbitalPermutation`](@ref)).
"""
function symmetry_apply(perm::OrbitalPermutation, op::Union{ParticleLadderUnit{PS, P, O}, ParticleLadderProduct{PS, P, O}}) where {PS, P<:Integer, O<:Integer}
    (g, a) = _orbital_apply(perm, op)
    g isa ParticleLadderUnit && (g = ParticleLadderProduct([g]))
    return ParticleLadderSum([g => a])
end

function symmetry_apply(perm::OrbitalPermutation, op::ParticleLadderSum{PS, P, O, S}) where {PS, P<:Integer, O<:Integer, S}
    items = [(_orbital_apply(perm, t), a) for (t, a) in op.terms]
    T = mapreduce(x -> typeof(x[1][2] * x[2]), promote_type, items; init=S)
    return ParticleLadderSum(Pair{ParticleLadderProduct{PS, P, O}, T}[g => convert(T, b * a) for ((g, b), a) in items])
end

function symmetry_apply(
    ::ParticleHilbertSpace{PS, BR, QN},
    permutation::OrbitalPermutation,
    op::AbstractParticleLadder{PS},
) where {PS, BR, QN}
    return symmetry_apply(permutation, op)
end

function isinvariant(permutation::OrbitalPermutation, op::AbstractParticleLadder)
    return iszero(simplify(symmetry_apply(permutation, op) - op))
end
