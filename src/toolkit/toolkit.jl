using QuantumHamiltonian

export electron_system


"""
    electron_system()

Create the particle sector of spin-1/2 electrons, together with functions that build
the annihilation and creation operators.

Returns the 3-tuple `(particle_sector, c, cdag)`:
- `particle_sector`: `ParticleSector(Fermion("e↑"), Fermion("e↓"))`, i.e. species 1 is the
  up-spin electron and species 2 is the down-spin electron.
- `c(i::Integer, spin::Symbol)`: annihilation operator of an electron of the given spin at site `i`,
  as a [`ParticleLadderUnit`](@ref).
- `cdag(i::Integer, spin::Symbol)`: the corresponding creation operator.

`spin` is one of `:up`, `:Up`, `:UP`, `:↑` for up spin, and one of
`:dn`, `:Dn`, `:DN`, `:down`, `:Down`, `:DOWN`, `:↓` for down spin.
Any other symbol throws `ArgumentError`.

No site or Hilbert space is returned. Construct them from `particle_sector` with
[`ParticleSite`](@ref) and [`ParticleHilbertSpace`](@ref), build operators out of `c` and `cdag`
with `+`, `-` and `*`, and convert them with [`make_projector_operator`](@ref) to obtain
an operator that can be represented in the Hilbert space.

# Example
```
particle_sector, c, cdag = electron_system()
hopping = cdag(1, :up) * c(2, :up) + cdag(2, :up) * c(1, :up)
interaction = cdag(1, :up) * c(1, :up) * cdag(1, :dn) * c(1, :dn)
hamiltonian = make_projector_operator(-hopping + 4 * interaction)
```
"""
function electron_system()
    electron_up, electron_dn = Fermion("e↑"), Fermion("e↓")
    particle_sector = ParticleSector(electron_up, electron_dn)
    function c(i::Integer, spin::Symbol)
        if spin in [:up, :Up, :UP, :↑]
            return ParticleLadderUnit(particle_sector, 1, i, ANNIHILATION)
        elseif spin in [:dn, :Dn, :DN, :down, :Down, :DOWN, :↓]
            return ParticleLadderUnit(particle_sector, 2, i, ANNIHILATION)
        else
            throw(ArgumentError("unsupported spin $spin"))
        end
    end
    function cdag(i::Integer, spin::Symbol)
        if spin in [:up, :Up, :UP, :↑]
            return ParticleLadderUnit(particle_sector, 1, i, CREATION)
        elseif spin in [:dn, :Dn, :DN, :down, :Down, :DOWN, :↓]
            return ParticleLadderUnit(particle_sector, 2, i, CREATION)
        else
            throw(ArgumentError("unsupported spin $spin"))
        end
    end    
    return (particle_sector, c, cdag)
end
