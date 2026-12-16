import QuantumHamiltonian.simplify


function Base.isless(
    lhs::ParticleProjectorUnitOperator{BR, S1},
    rhs::ParticleProjectorUnitOperator{BR, S2},
) where {BR, S1, S2}
    lhs.bitmask < rhs.bitmask && return true
    lhs.bitmask > rhs.bitmask && return false
    lhs.bitrow < rhs.bitrow && return true
    lhs.bitrow > rhs.bitrow && return false
    lhs.bitcol < rhs.bitcol && return true
    lhs.bitcol > rhs.bitcol && return false
    lhs.parity_bitmask < rhs.parity_bitmask && return true
    lhs.parity_bitmask > rhs.parity_bitmask && return false
    real(lhs.amplitude) < real(rhs.amplitude) && return true
    real(lhs.amplitude) > real(rhs.amplitude) && return false
    imag(lhs.amplitude) < imag(rhs.amplitude) && return true
    imag(lhs.amplitude) > imag(rhs.amplitude) && return false
    return false
end


function QuantumHamiltonian.simplify(
    x::ParticleProjectorUnitOperator{BR, S};
    tol::Real=Base.rtoldefault(real(S))
) where {BR, S}
    if isapprox(x.amplitude, zero(S); atol=tol)
        return NullOperator()
    else
        if S <: Complex && isapprox(imag(x.amplitude), zero(real(S)); atol=tol)
            return real(x)
        else
            return x
        end
    end
end


QuantumHamiltonian.simplify(x::ParticleProjectorUnitOperator, tol::Real) = simplify(x; tol=tol)


function QuantumHamiltonian.simplify(
    x::ParticleProjectorSumOperator{BR, S};
    tol::Real=Base.rtoldefault(real(S))
) where {BR, S}
    PPUO = ParticleProjectorUnitOperator{BR, S}

    terms::Vector{PPUO} = filter(x -> !iszero(x), simplify.(x.terms; tol=tol))
    isempty(terms) && return NullOperator()

    sort!(terms; lt=isless)
    new_terms = PPUO[]

    t1 = terms[1]

    bm::BR  = t1.bitmask
    br::BR  = t1.bitrow
    bc::BR  = t1.bitcol
    pbm::BR = t1.parity_bitmask
    am::S   = t1.amplitude

    for t in terms[2:end]
        if (bm == t.bitmask) && (br == t.bitrow) && (bc == t.bitcol) && (pbm == t.parity_bitmask)
            am += t.amplitude
        else
            !isapprox(am, zero(S); atol=tol) && push!(new_terms, PPUO(bm, br, bc, pbm, am))
            bm = t.bitmask
            br = t.bitrow
            bc = t.bitcol
            pbm = t.parity_bitmask
            am = t.amplitude
        end
    end

    !isapprox(am, zero(S); atol=tol) && push!(new_terms, PPUO(bm, br, bc, pbm, am))

    isempty(new_terms) && return NullOperator()

    R = real(S)
    if S <: Complex && isapprox(maximum(abs(imag(t.amplitude)) for t in new_terms), zero(R); atol=tol)
        if length(new_terms) == 1
            return real(new_terms[1])
        else
            return ParticleProjectorSumOperator(real.(new_terms))
        end
    else
        if length(new_terms) == 1
            return new_terms[1]
        else
            return ParticleProjectorSumOperator(new_terms)
        end
    end
end


import QuantumHamiltonian.canonicalize

"""
    canonicalize(op::AbstractParticleProjectorOperator; tol=Base.rtoldefault(real(S)))

Return the standard form of `op`, the same as [`QuantumHamiltonian.canonicalize`](@ref) for
`PureOperator`s: within every term, each bit of `bitmask` with `bitrow` and `bitcol` both zero
(the projector ``|0⟩⟨0|`` on that bit) is rewritten as ``1 - |1⟩⟨1|``, and the result is simplified.
Two operators are equal on the bit space if and only if their standard forms are equal,
so `canonicalize(op)` is a `NullOperator` exactly when `op` is zero.

The standard form is unique on the space of all bit patterns. A species whose maximum occupancy is not
``2^b - 1`` for its bit width ``b`` (for example `Boson(:b, 2)`) has bit patterns that are not physical states,
and an operator that vanishes only on the physical states is not detected as zero.
"""
canonicalize(op::ParticleProjectorUnitOperator{BR, S}; tol::Real=Base.rtoldefault(real(S))) where {BR, S} =
    canonicalize(ParticleProjectorSumOperator([op]); tol=tol)

function canonicalize(op::ParticleProjectorSumOperator{BR, S}; tol::Real=Base.rtoldefault(real(S))) where {BR, S}
    T = typeof(zero(S) - one(S))
    terms = ParticleProjectorUnitOperator{BR, T}[]
    for t in op.terms
        p0 = t.bitmask & ~t.bitrow & ~t.bitcol
        sub = p0
        while true
            bm = t.bitmask & ~(p0 & ~sub)
            amp = isodd(count_ones(sub)) ? -T(t.amplitude) : T(t.amplitude)
            push!(terms, ParticleProjectorUnitOperator(bm, t.bitrow | sub, t.bitcol | sub, t.parity_bitmask, amp))
            iszero(sub) && break
            sub = (sub - one(BR)) & p0
        end
    end
    isempty(terms) && return NullOperator()
    return simplify(ParticleProjectorSumOperator(terms); tol=tol)
end
