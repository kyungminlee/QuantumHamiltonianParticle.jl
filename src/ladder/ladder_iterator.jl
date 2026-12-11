import QuantumHamiltonian.apply
import QuantumHamiltonian.get_row_iterator
import QuantumHamiltonian.get_column_iterator
import QuantumHamiltonian.get_element

function get_row_iterator(
    op::ParticleLadderNull{PS},
    bvec::BR,
    ::Type{S}=Float64,
) where {PS, BR, S}
    return ((zero(BR) => zero(S)) for i in 1:0)
end

function get_column_iterator(
    op::ParticleLadderNull{PS},
    bvec::BR,
    ::Type{S}=Float64,
) where {PS, BR, S}
    return ((zero(BR) => zero(S)) for i in 1:0)
end

function get_row_iterator(
    op::ParticleLadderUnit{PS, <:Integer, <:Integer},
    bvec::BR,
    ::Type{S}=Float64,
) where {PS, BR, S<:Number}
    particle = getspecies(PS, op.particle_index)
    occupancy_at_site = get_occupancy(PS, op.particle_index, op.orbital, bvec)
    new_occupancy_at_site = zero(occupancy_at_site)

    newbvec::BR = zero(BR)
    match::Bool = false
    ampl::S = zero(S)

    if op.ladder == ANNIHILATION
        if 0 <= occupancy_at_site < maxoccupancy(particle)
            match = true
            new_occupancy_at_site = occupancy_at_site + 1
            newbvec = set_occupancy(PS, op.particle_index, op.orbital, bvec, new_occupancy_at_site)
            if isfermion(particle)
                ampl = get_fermion_parity(op, bvec) == 0 ? one(S) : -one(S)
            elseif isboson(particle)
                ampl = sqrt(S(new_occupancy_at_site))
            elseif isspin(particle)
                ampl = let M = maxoccupancy(particle),
                           n1 = occupancy_at_site,
                           n2 = new_occupancy_at_site
                           0.5 * sqrt(S(2*M*(1+n1+n2) - 4*n1*n2))
                       end
            else
                throw(ArgumentError("unsupported particle type $particle")) # COV_EXCL_LINE
            end
        end
    else # op.ladder == CREATION
        if 0 < occupancy_at_site <= maxoccupancy(particle)
            match = true
            new_occupancy_at_site = occupancy_at_site - 1
            newbvec = set_occupancy(PS, op.particle_index, op.orbital, bvec, new_occupancy_at_site)
            if isfermion(particle)
                ampl = get_fermion_parity(op, bvec) == 0 ? one(S) : -one(S)
            elseif isboson(particle)
                ampl = sqrt(S(occupancy_at_site))
            elseif isspin(particle)
                ampl = let M = maxoccupancy(particle), n1 = occupancy_at_site, n2 = new_occupancy_at_site
                    0.5 * sqrt(S(2*M*(1+n1+n2) - 4*n1*n2))
                end
            else
                throw(ArgumentError("unsupported particle type $particle")) # COV_EXCL_LINE
            end
        end
    end
    element::Pair{BR, S} = newbvec => ampl
    return (element for i in 1:(match ? 1 : 0))
end


function get_column_iterator(
    op::ParticleLadderUnit{PS, <:Integer, <:Integer},
    bvec::BR,
    ::Type{S}=Float64,
) where {PS, BR, S<:Number}
    particle = getspecies(PS, op.particle_index)
    occupancy_at_site = get_occupancy(PS, op.particle_index, op.orbital, bvec)
    new_occupancy_at_site = zero(occupancy_at_site)
    ref_occupancy_at_site = zero(occupancy_at_site)

    newbvec::BR = zero(BR)
    match::Bool = false
    ampl::S = zero(S)

    if op.ladder == CREATION
        if 0 <= occupancy_at_site < maxoccupancy(particle)
            match = true
            new_occupancy_at_site = occupancy_at_site + 1
            newbvec = set_occupancy(PS, op.particle_index, op.orbital, bvec, new_occupancy_at_site)
            if isfermion(particle)
                ampl = get_fermion_parity(op, bvec) == 0 ? one(S) : -one(S)
            elseif isboson(particle)
                ampl = sqrt(S(new_occupancy_at_site))
            elseif isspin(particle)
                ampl = let M = maxoccupancy(particle), n1 = occupancy_at_site, n2 = new_occupancy_at_site
                    0.5 * sqrt(S(2*M*(1+n1+n2) - 4*n1*n2))
                end
            else
                throw(ArgumentError("unsupported particle type $particle")) # COV_EXCL_LINE
            end
        end
    else # op.ladder == ANNIHILATION
        if 0 < occupancy_at_site <= maxoccupancy(particle)
            match = true
            new_occupancy_at_site = occupancy_at_site - 1
            newbvec = set_occupancy(PS, op.particle_index, op.orbital, bvec, new_occupancy_at_site)
            if isfermion(particle)
                ampl = get_fermion_parity(op, bvec) == 0 ? one(S) : -one(S)
            elseif isboson(particle)
                ampl = sqrt(S(occupancy_at_site))
            elseif isspin(particle)
                ampl = let M = maxoccupancy(particle), n1 = occupancy_at_site, n2 = new_occupancy_at_site
                    0.5 * sqrt(S(2*M*(1+n1+n2) - 4*n1*n2))
                end
            else
                throw(ArgumentError("unsupported particle type $particle")) # COV_EXCL_LINE
            end
        end
    end
    element::Pair{BR, S} = newbvec => ampl
    return (element for i in 1:(match ? 1 : 0))
end


function get_element(
    op::ParticleLadderUnit{PS, <:Integer, <:Integer},
    brow::BR, bcol::BR,
    ::Type{S}=Float64,
) where {PS, BR, S<:Number}
    particle = getspecies(PS, op.particle_index)
    occupancy_at_site = get_occupancy(PS, op.particle_index, op.orbital, bcol)
    new_occupancy_at_site = zero(occupancy_at_site)
    ref_occupancy_at_site = zero(occupancy_at_site)

    if op.ladder == CREATION
        if 0 <= occupancy_at_site < maxoccupancy(particle)
            new_occupancy_at_site = occupancy_at_site + 1
            ref_occupancy_at_site = occupancy_at_site + 1   # for amplitude sqrt(n) or sqrt(n+1)
        else
            return zero(S)
        end
    else
        if 0 < occupancy_at_site <= maxoccupancy(particle)
            new_occupancy_at_site = occupancy_at_site - 1
            ref_occupancy_at_site = occupancy_at_site       # for amplitude sqrt(n) or sqrt(n+1)
        else
            return zero(S)
        end
    end

    if brow == set_occupancy(PS, op.particle_index, op.orbital, bcol, new_occupancy_at_site)
        if isfermion(particle)
            ampl = get_fermion_parity(op, bcol) == 0 ? one(S) : -one(S)
        elseif isboson(particle)
            ampl = Base.sqrt(S(ref_occupancy_at_site))
        elseif isspin(particle)
            ampl = let M = maxoccupancy(particle), n1 = occupancy_at_site, n2 = new_occupancy_at_site
                0.5 * sqrt(S(2*M*(1+n1+n2) - 4*n1*n2))
            end
        else
            throw(ArgumentError("unsupported particle type $particle")) # COV_EXCL_LINE
        end
        return ampl
    else
        return zero(S)
    end
end


function get_row_iterator(
    op::ParticleLadderProduct{PS, <:Integer, <:Integer},
    bvec::BR,
   ::Type{S}=Float64,
) where {PS, BR, S<:Number}
    match::Bool = true
    ampl::S = one(S)
    for f in op.factors
        newout = get_row_iterator(f, bvec, S)
        if isempty(newout)
            bvec = zero(BR)
            ampl = zero(S)
            match = false
            break
        end
        @assert length(newout) == 1
        (newbvec, newampl) = first(newout)
        @assert !iszero(newampl)
        bvec = newbvec
        ampl *= newampl
    end
    element::Pair{BR, S} = (bvec => ampl)
    return (element for i in 1:(match ? 1 : 0))
end


function get_column_iterator(
    op::ParticleLadderProduct{PS, <:Integer, <:Integer},
    bvec::BR,
    ::Type{S}=Float64,
) where {PS, BR, S<:Number}
    match::Bool = true
    ampl::S = one(S)
    for f in reverse(op.factors)
        newout = get_column_iterator(f, bvec, S)
        if isempty(newout)
            bvec = zero(BR)
            ampl = zero(S)
            match = false
            break
        end
        @assert length(newout) == 1
        (newbvec, newampl) = first(newout)
        @assert !iszero(newampl)
        bvec = newbvec
        ampl *= newampl
    end
    element::Pair{BR, S} = (bvec => ampl)
    return (element for i in 1:(match ? 1 : 0))
end


function get_element(
    op::ParticleLadderProduct{PS, <:Integer, <:Integer},
    brow::BR, bcol::BR,
    ::Type{S}=Float64,
) where {PS, BR, S<:Number}
    bvec = brow
    ampl::S = one(S)
    for f in op.factors
        newout = get_row_iterator(f, bvec, S)
        isempty(newout) && return zero(S)
        @assert length(newout) == 1
        (newbvec, newampl) = first(newout)
        @assert !iszero(newampl)
        bvec = newbvec
        ampl *= newampl
    end
    return bvec == bcol ? ampl : zero(S)
end


function get_row_iterator(
    op::ParticleLadderSum{PS, <:Integer, <:Integer, S},
    bvec::BR,
    ::Type{Sout}=promote_type(S, Float64),
) where {PS, BR, S, Sout<:Number}
    return (
        newbvec => Sout(a * newampl)
            for (t, a) in op.terms
            for (newbvec, newampl) in get_row_iterator(t, bvec, Sout)
    )
end


function get_column_iterator(
    op::ParticleLadderSum{PS, <:Integer, <:Integer, S},
    bvec::BR,
    ::Type{Sout}=promote_type(S, Float64),
) where {PS, BR, S, Sout<:Number}
    return (
        newbvec => Sout(a * newampl)
            for (t, a) in op.terms
            for (newbvec, newampl) in get_column_iterator(t, bvec, Sout)
    )
end


function get_element(
    op::ParticleLadderSum{PS, <:Integer, <:Integer, S},
    brow::BR, bcol::BR,
    ::Type{Sout}=promote_type(S, Float64),
) where {PS, BR, S<:Number, Sout<:Number}
    out = zero(Sout)
    for (term, ampl) in op.terms
        out += get_element(term, brow, bcol, Sout) * ampl
    end
    return out
end
