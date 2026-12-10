using LatticeTools
import QuantumHamiltonian.symmetry_apply

function symmetry_apply_naive(
    phs::ParticleHilbertSpace,
    permutation::SitePermutation,
    occbin::BR,
    phase::S=one(Int)
) where {BR<:Unsigned, S<:Number}
    nptls = speciescount(phs)
    nsites = numsites(phs)
    lv = [Int[] for _ in 1:nptls]
    for iptl in 1:nptls
        sizehint!(lv[iptl], nsites)
    end
    occbin2locvec!(lv, phs, occbin)
    # lv = occbin2locvec(phs, occbin)
    for iptl in 1:nptls
        for j in 1:length(lv[iptl])
            lv[iptl][j] = permutation(lv[iptl][j])
        end
    end
    # lv2 = [permutation.(x) for x in lv] # per particle
    occbin2, sgn = locvec2occbin(phs, lv)
    return (occbin2, sgn*phase)
end

function symmetry_apply_v1(
    phs::ParticleHilbertSpace{PS, BR, QN},
    permutation::SitePermutation,
    occbin::Unsigned,
    phase::S=one(Int)
) where {PS, BR<:Unsigned, QN, S<:Number}
    nptls::Int = speciescount(phs)
    nsites::Int = numsites(phs)
    occbin2 = zero(BR)
    pshift = 0
    for iptl in 1:nptls
        # pbw::Int = bitwidth(PS, iptl) # Keep this line for debugging purpose
        # pbm::BR = make_bitmask(pbw, BR) # Keep this line for debugging purpose
        pbw::Int = bitwidth(phs, iptl, 1)
        pbm::BR = get_bitmask(phs, iptl, 1) >> bitoffset(phs, iptl, 1)
        p_occbin2 = zero(BR)
        if exchangesign(PS, iptl) == 1
            for isite in 1:nsites
                jsite = permutation(isite)
                occ = (occbin >> bitoffset(phs, isite)) & pbm
                p_occbin2 |= occ << bitoffset(phs, jsite)
            end
        elseif exchangesign(PS, iptl) == -1
            for isite in 1:nsites
                jsite = permutation(isite)
                occ = (occbin >> bitoffset(phs, isite)) & pbm
                p_occbin2 |= occ << bitoffset(phs, jsite)
                if occ % 2 != 0
                    count = 0
                    for ksite in jsite+1:nsites
                        count += Int((p_occbin2 >> bitoffset(phs, ksite)) & pbm)
                    end
                    if count % 2 != 0
                        phase = -phase
                    end
                end
            end
        else
            throw(ArgumentError("Unsupported exchange sign $(exchangesign(getspecies(PS, iptl))) for $(getspecies(PS, iptl))")) # COV_EXCL_LINE
        end
        occbin >>= pbw
        occbin2 |= p_occbin2 << pshift
        pshift += pbw
    end
    return (occbin2, phase)
end


function symmetry_apply(
    phs::ParticleHilbertSpace{PS, BR, QN},
    permutation::SitePermutation,
    occbin::Unsigned,
    phase::S=one(Int)
) where {PS<:ParticleSector, BR<:Unsigned, QN, S<:Number}
    nptls::Int = speciescount(phs)
    nsites::Int = numsites(phs)
    occbin2 = zero(BR)
    for iptl in 1:nptls
        if exchangesign(PS, iptl) == 1
            for isite in 1:nsites
                jsite = permutation(isite)
                occbin2 |= ((occbin & get_bitmask(phs, iptl, isite)) >> bitoffset(phs, iptl, isite)) << bitoffset(phs, iptl, jsite)
            end
        elseif exchangesign(PS, iptl) == -1 # only fermion
            for isite in nsites:-1:1 # this order because of the fermion convention
                jsite = permutation(isite)
                occ = ((occbin & get_bitmask(phs, iptl, isite)) >> bitoffset(phs, iptl, isite))
                # @assert iszero(occ) || isone(occ)
                if !iszero(occ)
                    p = count_ones(occbin2 & get_parity_bitmask(phs, iptl, jsite))
                    if !iszero(p % 2)
                        phase = -phase
                    end
                end
                occbin2 |= occ << bitoffset(phs, iptl, jsite)
            end
        else
            throw(ArgumentError("Unsupported exchange sign $(exchangesign(PS, iptl)) for $(getspecies(PS, iptl))")) # COV_EXCL_LINE
        end
    end
    return (occbin2, phase)
end

"""
    symmetry_apply(phs, perm::LocalGeneralizedPermutation, occbin, amplitude=1)

Apply a site-local generalized permutation to the basis state `occbin`: the
operation at each site maps the index of the local state (its position in
`phs.sites[isite].states`) to a new index and multiplies the amplitude by a
phase.

The map acts on the basis states as labeled and adds no sign for reordering
fermions. It therefore represents a physical operation as is only when every
local operation preserves the occupation of each fermion species; an
operation that exchanges fermion species needs [`orbitalpermutation`](@ref),
which accounts for the reordering.
"""
function symmetry_apply(
    phs::ParticleHilbertSpace{PS, BR, QN},
    perm::LocalGeneralizedPermutation{A},
    occbin::Unsigned,
    amplitude::S=one(Int)
) where {PS, BR<:Unsigned, QN, A, S<:Number}
    if length(phs.sites) != length(perm.operations)
        throw(ArgumentError("number of sites should match"))
    end
    occbin2 = zero(BR)
    for (isite, (site, op)) in enumerate(zip(phs.sites, perm.operations))
        if dimension(site) != length(op.map)
            throw(ArgumentError("dimension mismatch at site $isite: $(dimension(site)) != $(length(op.map))"))
        end
        siteoccbin = (occbin & get_bitmask(phs, :, isite)) >> bitoffset(phs, isite)
        (istate, amplitude) = op(occbin2state(site, siteoccbin), amplitude)
        occbin2 |= BR(state2occbin(site, istate)) << bitoffset(phs, isite)
    end
    return (occbin2, amplitude)
end
