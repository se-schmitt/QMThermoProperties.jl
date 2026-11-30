"""
    zero_point_energy(model::QMIdeal, z=SA[1.])
    zpe(model::QMIdeal, z=SA[1.])

Calculates the zero-point energy (ZPE), defined as:

```
ZPE = ∑zᵢN_A∑ₖhνᵢₖ/2
```

`model` can also be an equation of state with `QMIdeal` as ideal model.
"""
function zpe(model, z=CL.SA[1.0])
    ν = CL.idealmodel(model).params.ν
    return N_A*h/2*sum(z[i]*sum(ν[i]) for i in eachindex(z))
end

const zero_point_energy = zpe

"""
    reaction_property(model, p, T, z, ν, property)

    enthalpy_of_reaction(model, p, T, z, ν) = reaction_property(model, p, T, x, ν, enthalpy)

Claculates the reaction property Δyᴿ for the reaction 
    
    νᴬA + νᴮB + ... → νᶜC + νᴰD + ...

defined by `ν = [-νᴬ, -νᴮ, ..., νᶜ, νᴰ, ...]`. Δyᴿ is defined as:

    Δyᴿ = ∑ᵢ νᵢ yᵢ

with yᵢ being the partial molar property. The alias `enthalpy_of_reaction` can be used to calculate the enthalpy of reaction Δhᴿ.

Example:

```julia
using QMThermoProperties

model = QMIdeal(["hydrogen", "oxygen", "water"])
Δhᴿ = reaction_property(model, 1e5, 300., [1.,1.,1.], [-2,-1,2], enthalpy)
Δhᴿ = enthalpy_of_reaction(model, 1e5, 300., [1.,1.,1.], [-2,-1,2])
```
"""
function reaction_property(model, p, T, z, ν, property)
    return CL.dot(ν, partial_property(model, p, T, z, property))
end

enthalpy_of_reaction(model, p, T, z, ν) = reaction_property(model, p, T, z, ν, enthalpy)