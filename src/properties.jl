"""
    zero_point_energy(model::QMIdeal, z=SA[1.])
    zpe(model::QMIdeal, z=SA[1.])

Default units: `[J]`

Calculates the zero-point energy (ZPE), defined as:

```julia
ZPE = ∑zᵢN_A∑ₖhνᵢₖ/2
```

`model` can also be an equation of state with `QMIdeal` as ideal model.
"""
function zpe(model, z=CL.SA[1.0])
    ν = CL.idealmodel(model).params.ν
    return N_A*h/2*sum(z[i]*sum(ν[i]) for i in eachindex(z))
end

const zero_point_energy = zpe
