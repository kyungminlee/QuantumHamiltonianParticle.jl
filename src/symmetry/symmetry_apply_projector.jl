# Symmetry operations on projector operators.
#
# A unit projector maps a basis state b with (b & bitmask) == bitcol to the
# state with the masked bits replaced by bitrow, with the sign
# (-1)^count_ones(b & parity_bitmask). A site permutation or a species
# permutation U sends basis states to basis states, U|b> = a(b)|g(b)>, where
# g permutes the bits and a(b) is a product of one phase per particle and of
# fermion reordering signs. For the two states b, b' connected by the
# projector, which differ on the masked bits only, a(b') conj(a(b)) is a
# constant times a sign that is linear in the spectator bits. The image
# U P U† is therefore again a unit projector: permuted masks, a new amplitude,
# and a parity mask that absorbs the spectator-dependent reordering sign.

function _permute_bits(hs::ParticleHilbertSpace, g, bits::B) where {B<:Unsigned}
    out = zero(B)
    for k in 0:(bitwidth(hs)-1)
        e = one(B) << k
        iszero(bits & e) && continue
        out |= B(symmetry_apply(hs, g, e)[1])
    end
    return out
end

function _symmetry_apply_projector(hs::ParticleHilbertSpace, g, op::ParticleProjectorUnitOperator{B, S}) where {B, S}
    nbits = bitwidth(hs)
    if !iszero((op.bitmask | op.parity_bitmask) >> nbits)
        throw(ArgumentError("the operator acts on bits outside the Hilbert space"))
    end
    a(x) = symmetry_apply(hs, g, x, 1)[2]
    factor = a(op.bitrow) * conj(a(op.bitcol))
    parity = zero(B)
    for k in 0:(nbits-1)
        e = one(B) << k
        iszero(op.bitmask & e) || continue
        flip = real(a(op.bitrow | e) * conj(a(op.bitcol | e)) * conj(factor)) < 0
        if flip != !iszero(op.parity_bitmask & e)
            parity |= B(symmetry_apply(hs, g, e)[1])
        end
    end
    return ParticleProjectorUnitOperator(
        _permute_bits(hs, g, op.bitmask),
        _permute_bits(hs, g, op.bitrow),
        _permute_bits(hs, g, op.bitcol),
        parity,
        op.amplitude * factor,
    )
end

"""
    symmetry_apply(hs, g, op::AbstractParticleProjectorOperator)

Image `U op U†` of a projector operator under the site permutation or species
permutation `g`, where `U` acts on the basis states of `hs` as
`symmetry_apply(hs, g, state)` does. The Hilbert space is required: the
fermion reordering signs depend on the layout of the bits. The amplitude type
of the result follows the phases of `g`.

Operations that mix the states of a site (`LocalGeneralizedPermutation`) do
not map a projector to a projector and are not supported.
"""
function symmetry_apply(
    hs::ParticleHilbertSpace,
    g::Union{SitePermutation, OrbitalPermutation},
    op::ParticleProjectorUnitOperator,
)
    return _symmetry_apply_projector(hs, g, op)
end

function symmetry_apply(
    hs::ParticleHilbertSpace,
    g::Union{SitePermutation, OrbitalPermutation},
    op::ParticleProjectorSumOperator{B, S},
) where {B, S}
    terms = [_symmetry_apply_projector(hs, g, t) for t in op.terms]
    T = mapreduce(t -> typeof(t.amplitude), promote_type, terms; init=S)
    return ParticleProjectorSumOperator(ParticleProjectorUnitOperator{B, T}[convert(ParticleProjectorUnitOperator{B, T}, t) for t in terms])
end

"""
    isinvariant(hs, g, op::AbstractParticleProjectorOperator)

Whether the projector operator `op` commutes with the symmetry operation `g`
on the Hilbert space `hs`.
The two operators are compared through their standard forms ([`canonicalize`](@ref)).
"""
function isinvariant(
    hs::ParticleHilbertSpace,
    g::Union{SitePermutation, OrbitalPermutation},
    op::AbstractParticleProjectorOperator,
)
    return isa(canonicalize(symmetry_apply(hs, g, op) - op), NullOperator)
end
