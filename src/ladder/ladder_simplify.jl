export normal_order, simplify

import QuantumHamiltonian.simplify


"""
    normal_order(arg::ParticleLadderSum)
    normal_order(arg::ParticleLadderProduct)

Bring every term of `arg` into normal order. The result is exactly equal to `arg` as an operator
on the truncated local Hilbert space of every species
(occupation 0 to [`maxoccupancy`](@ref) for each orbital).

In a normal ordered product, all creation operators are to the left of all annihilation operators;
creation operators are sorted by increasing particle index and then increasing orbital,
and annihilation operators in the opposite order.
Operators of different modes are exchanged with the sign given by `exchangesign`
(``-1`` for two fermions of the same species, ``+1`` otherwise).
The product of the operators of one mode is expanded exactly into the basis
``(c^\\dagger)^{p} c^{q}`` with ``p, q ≤`` maximum occupancy, using the matrix elements of the species
(``\\sqrt{n+1}`` for bosons, ``\\sqrt{(n+1)(M-n)}`` for spins with ``M = 2S``, and ``1`` for fermions and hardcore bosons).
For example, ``c c^\\dagger = 1 - c^\\dagger c`` for a fermion or a hardcore boson,
and ``b b^\\dagger = 1 + b^\\dagger b - \\frac{M+1}{M!} (b^\\dagger)^M b^M`` for a boson of maximum occupancy ``M``.
Products that vanish on the truncated space are dropped.

If any species of the particle sector has maximum occupancy larger than one, the coefficients are promoted to
`Rational{Int}` (or a type that holds it, e.g. `Float64`).
Terms with identical products are not merged; use [`simplify`](@ref) for that.
"""
function normal_order(arg::ParticleLadderSum{PS, P, O, S}) where {PS, P, O, S}
    T = _normal_order_eltype(PS, S)
    out = Pair{ParticleLadderProduct{PS, P, O}, T}[]
    for (t, a) in arg.terms
        _normal_order!(out, t, convert(T, a))
    end
    return ParticleLadderSum(out)
end

normal_order(arg::ParticleLadderProduct) = normal_order(ParticleLadderSum(arg))
normal_order(arg::ParticleLadderUnit) = normal_order(ParticleLadderSum(arg))


"""
    simplify(arg::AbstractParticleLadder; tol=Base.rtoldefault(real(S)))

Normal order `arg` (see [`normal_order`](@ref)), merge terms with identical products,
and drop terms whose coefficient is within `tol` of zero.
If all coefficients are complex with imaginary parts within `tol` of zero, they are converted to real.
The result is a [`ParticleLadderSum`](@ref) (a [`ParticleLadderUnit`](@ref) is returned as is).
"""
simplify(arg::ParticleLadderUnit; tol::Real=0) = arg

simplify(arg::ParticleLadderProduct; tol::Real=0) = simplify(ParticleLadderSum(arg); tol=tol)

function simplify(
    arg::ParticleLadderSum{PS, P, O, S};
    tol::Real=Base.rtoldefault(real(_normal_order_eltype(PS, S))),
) where {PS, P, O, S}
    T = _normal_order_eltype(PS, S)
    PR = ParticleLadderProduct{PS, P, O}
    terms = normal_order(arg).terms
    sort!(terms; by=first)
    new_terms = Pair{PR, T}[]
    for (t, a) in terms
        if !isempty(new_terms) && new_terms[end].first == t
            new_terms[end] = t => (new_terms[end].second + a)
        else
            push!(new_terms, t => a)
        end
    end
    filter!(x -> !isapprox(x.second, zero(T); atol=tol), new_terms)
    if T <: Complex && all(isapprox(imag(a), zero(real(T)); atol=tol) for (_, a) in new_terms)
        return ParticleLadderSum(Pair{PR, real(T)}[t => real(a) for (t, a) in new_terms])
    end
    return ParticleLadderSum(new_terms)
end


# Implementation

function _normal_order_eltype(::Type{PS}, ::Type{S}) where {PS<:ParticleSector, S}
    return all(m -> m <= 1, _MaxOccupancies(PS)) ? S : promote_type(S, Rational{Int})
end


# Weight w(n) of the step n ↔ n+1: the matrix element of c† from n to n+1 is sqrt(w(n)).
function _step_weight(::Type{PT}, n::Integer) where {PT<:AbstractParticle}
    if isspin(PT)
        return (n + 1) * (maxoccupancy(PT) - n)
    elseif isboson(PT)
        return n + 1
    else
        return 1
    end
end


"""
    _mode_expand(PT, word)

Expand the product of the ladder operators `word` (in product order, the last acts first) of a single mode
of species `PT` into `(p, q, coefficient)` with the product equal to ``∑ coefficient (c^†)^p c^q``.

Both sides map ``|n⟩`` to ``|n+d⟩`` with ``d = p - q``, and every matrix element is of the form
``e_n \\sqrt{R_n}`` where ``R_n`` is the product of the step weights between ``n`` and ``n+d``,
common to all products of net offset ``d``. The integer parts ``e_n`` are matched order by order in ``n``.
"""
function _mode_expand(::Type{PT}, word::AbstractVector{LadderType}) where {PT<:AbstractParticle}
    M = maxoccupancy(PT)
    d = count(==(CREATION), word) - count(==(ANNIHILATION), word)
    out = Tuple{Int, Int, Rational{Int}}[]
    abs(d) > M && return out
    w = [_step_weight(PT, k) for k in 0:M-1]   # w[k+1] is the weight of the step k ↔ k+1
    nlo, nhi = max(0, -d), M - max(0, d)

    # integer part of the matrix element of the product of the word from n to n+d
    cnt = zeros(Int, M)
    function word_element(n::Int)
        fill!(cnt, 0)
        m = n
        for l in Iterators.reverse(word)
            if l == CREATION
                m == M && return 0
                cnt[m+1] += 1
                m += 1
            else
                m == 0 && return 0
                m -= 1
                cnt[m+1] += 1
            end
        end
        e = 1
        for k in 1:M
            for _ in 1:(cnt[k] ÷ 2)
                e = Base.checked_mul(e, w[k])
            end
        end
        return e
    end
    # integer part of the matrix element of (c†)^(q+d) c^q from n to n+d
    function monomial_element(q::Int, n::Int)
        n < q && return 0
        e = 1
        for k in (n-q):(min(n, n+d)-1)
            e = Base.checked_mul(e, w[k+1])
        end
        return e
    end

    coefs = Rational{Int}[]
    for n in nlo:nhi
        r = Rational{Int}(word_element(n))
        for (i, q) in enumerate(nlo:(n-1))
            r -= coefs[i] * monomial_element(q, n)
        end
        r //= monomial_element(n, n)
        push!(coefs, r)
        !iszero(r) && push!(out, (n + d, n, r))
    end
    return out
end


function _normal_order!(
    out::Vector{Pair{ParticleLadderProduct{PS, P, O}, T}},
    term::ParticleLadderProduct{PS, P, O},
    amplitude::T,
) where {PS, P, O, T}
    U = ParticleLadderUnit{PS, P, O}
    modekey(u) = (u.particle_index, u.orbital)

    # 1. Group the factors by mode (stable sort, so the order within a mode is kept).
    factors = copy(term.factors)
    sign = 1
    for i in 2:length(factors)
        j = i
        while j > 1 && isless(modekey(factors[j]), modekey(factors[j-1]))
            sign *= exchangesign(factors[j-1], factors[j])
            factors[j-1], factors[j] = factors[j], factors[j-1]
            j -= 1
        end
    end

    # 2. Expand the product of each mode into (c†)^p c^q.
    partial = [(U[], convert(T, sign * amplitude))]
    i = 1
    while i <= length(factors)
        j = i
        while j < length(factors) && modekey(factors[j+1]) == modekey(factors[i])
            j += 1
        end
        f = factors[i]
        expansion = _mode_expand(getspecies(PS, f.particle_index), [g.ladder for g in factors[i:j]])
        isempty(expansion) && return out
        cdag = ParticleLadderUnit(PS, f.particle_index, f.orbital, CREATION)
        c = ParticleLadderUnit(PS, f.particle_index, f.orbital, ANNIHILATION)
        partial = [
            (vcat(units, fill(cdag, p), fill(c, q)), a * convert(T, r))
            for (units, a) in partial for (p, q, r) in expansion
        ]
        i = j + 1
    end

    # 3. Sort into normal order. Only factors of different modes are exchanged here.
    for (units, a) in partial
        sign = 1
        for i in 2:length(units)
            j = i
            while j > 1 && isless(units[j], units[j-1])
                sign *= exchangesign(units[j-1], units[j])
                units[j-1], units[j] = units[j], units[j-1]
                j -= 1
            end
        end
        push!(out, ParticleLadderProduct(units) => (sign == 1 ? a : -a))
    end
    return out
end
