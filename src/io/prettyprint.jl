import QuantumHamiltonian.prettyprintln
export prettyprint
export prettyprintln

"""
    prettyprintln([io::IO=stdout], op)
    prettyprintln([io::IO=stdout], op::AbstractParticleProjectorOperator, prefix::AbstractString)

Print `op` to `io` in a human-readable form, followed by a newline.
Ladder operators are printed as by [`prettyprint`](@ref).
Projector operators are printed as a multi-line listing of their bit masks and
amplitudes in binary, with every line preceded by `prefix`.
"""
function prettyprintln(arg::AbstractParticleProjectorOperator, prefix::AbstractString)
    return prettyprintln(stdout, arg, prefix)
end

"""
    prettyprint([io::IO=stdout], op::AbstractParticleLadder)

Print the ladder operator `op` to `io` in a compact one-line form, without a trailing newline.
An annihilation operator of species `f` at orbital `i` is printed as `ψ(f,i)`,
and the corresponding creation operator as `ψ†(f,i)`.
Factors of a product are joined by `⋅`, and terms of a sum are printed as `(amplitude)⋅product` joined by ` + `.
"""
prettyprint(xs...) = prettyprint(stdout::IO, xs...)

function prettyprint(io::IO, arg::ParticleLadderUnit{PS, PI, OI}) where {PS, PI, OI}
    print(io, "ψ")
    arg.ladder == CREATION && print(io, "†")
    print(io, "(", getspeciesname(PS, arg.particle_index), ",", arg.orbital, ")")
end

function prettyprint(io::IO, arg::ParticleLadderProduct)
    first = true
    for f in arg.factors
        if !first
            print(io, "⋅")
        end
        prettyprint(io, f)
        first = false
    end
end

function prettyprint(io::IO, arg::ParticleLadderSum)
    if isempty(arg.terms)
        print(io, "0")
    else
        t, a = arg.terms[1]
        print(io, "(", a, ")")
        if !isempty(t.factors)
            print(io, "⋅")
            prettyprint(io, t)
        end
        for (t, a) in arg.terms[2:end]
            print(io, " + (", a, ")")
            if !isempty(t.factors)
                print(io, "⋅")
                prettyprint(io, t)
            end
        end
    end
end


function prettyprintln(io::IO, arg::ParticleLadderUnit)
    prettyprint(io, arg)
    println(io)
end

function prettyprintln(io::IO, arg::ParticleLadderProduct)
    prettyprint(io, arg)
    println(io)
end

function prettyprintln(io::IO, arg::ParticleLadderSum)
    prettyprint(io, arg)
    println(io)
end

function prettyprintln(io::IO, arg::ParticleProjectorUnitOperator{BR}, prefix::AbstractString="") where {BR}
    pad = sizeof(BR)*8
    println(io, prefix, "ParticleProjectorUnitOperator")
    println(io, prefix, "  - bitmask       : ", string(arg.bitmask, base=2, pad=pad))
    println(io, prefix, "  - bitrow        : ", string(arg.bitrow,  base=2, pad=pad))
    println(io, prefix, "  - bitcol        : ", string(arg.bitcol,  base=2, pad=pad))
    println(io, prefix, "  - paritybitmask : ", string(arg.parity_bitmask, base=2, pad=pad))
    println(io, prefix, "  - amplitude     : ", arg.amplitude)
end

function prettyprintln(io::IO, arg::ParticleProjectorSumOperator{BR, S}, prefix::AbstractString="") where {BR, S}
    println(io, prefix, "ParticleProjectorSumOperator")
    for term in arg.terms
        prettyprintln(io, term, prefix*"  ")
    end
end
