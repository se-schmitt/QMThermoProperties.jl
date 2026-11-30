# QMThermoProperties.jl

[![Build Status](https://github.com/se-schmitt/QMThermoProperties.jl/actions/workflows/CI.yml/badge.svg?branch=main)](https://github.com/se-schmitt/QMThermoProperties.jl/actions/workflows/CI.yml?query=branch%3Amain)
[![Coverage](https://codecov.io/gh/se-schmitt/QMThermoProperties.jl/branch/main/graph/badge.svg)](https://codecov.io/gh/se-schmitt/QMThermoProperties.jl)

Thermodynamic models built from quantum-mechanical (QM) molecular data in the [CHAOS database](https://doi.org/10.48550/arXiv.2511.19002), for use with [Clapeyron.jl](https://github.com/ClapeyronThermo/Clapeyron.jl).

| Model | Type | What it gives you |
|---|---|---|
| [`QMIdeal`](#qmideal-ideal-gas-model) | `Clapeyron.IdealModel` | Ideal-gas properties (`cₚ`, `h`, `s`, `g`, …) from statistical mechanics |
| [`COSMOSAC02_CHAOS`](#cosmo-sac-activity-coefficient-models) | `Clapeyron.COSMOSAC02` | COSMO-SAC (2002) activity coefficients with CHAOS sigma profiles |
| [`COSMOSAC10_CHAOS`](#cosmo-sac-activity-coefficient-models) | `Clapeyron.COSMOSAC10` | COSMO-SAC (2010) activity coefficients with CHAOS sigma profiles |

All models are regular Clapeyron models: every Clapeyron property and equilibrium function works with them, and `QMIdeal` can be used as the ideal part of any Clapeyron equation of state.

## Installation

```julia
using Pkg
Pkg.add("QMThermoProperties")
```

or in package mode:

```julia
pkg> add QMThermoProperties
```

The CHAOS data (~60 MB) is downloaded automatically when the first model is built. It is stored in a Julia [scratch space](https://github.com/JuliaPackaging/Scratch.jl) and persists across sessions and package updates. See [CHAOS database](#chaos-database) for details.

### RDKit (optional)

The CHAOS database is keyed by RDKit-canonical SMILES. When [RDKitMinimalLib.jl](https://github.com/eloyfelix/RDKitMinimalLib.jl) is loaded, the package canonicalizes the SMILES of your components automatically and can compute missing molar masses:

```julia
using QMThermoProperties, Clapeyron, RDKitMinimalLib
```

Without it, SMILES are used as given (with a one-time warning), so they must already be RDKit-canonical. RDKitMinimalLib.jl does not work on Windows.

## Quick start

```julia
using QMThermoProperties, Clapeyron, RDKitMinimalLib

# ideal gas heat capacity of an equimolar water/ethanol mixture
ideal = QMIdeal(["water", "ethanol"])
isobaric_heat_capacity(ideal, 1e5, 298.15, [0.5, 0.5])    # J mol⁻¹ K⁻¹

# QM ideal-gas part inside a cubic equation of state
model = PR(["water", "ethanol"]; idealmodel = QMIdeal)
enthalpy(model, 1e5, 400.0, [0.5, 0.5])

# activity coefficients from COSMO-SAC with CHAOS sigma profiles
act = COSMOSAC10_CHAOS(["water", "ethanol"])
activity_coefficient(act, 1e5, 298.15, [0.5, 0.5])        # ≈ [1.379, 1.115]
bubble_pressure(act, 298.15, [0.5, 0.5])
```

## Specifying components

Every model looks up its components in CHAOS by canonical SMILES. There are three ways to supply them:

1. **By name.** Names are resolved through Clapeyron's identifier database (`properties/identifiers.csv`), which provides the SMILES:
   ```julia
   QMIdeal(["water", "carbon dioxide"])
   ```
2. **By SMILES via Clapeyron's `smiles` string macro**, which also searches the identifier database (only works for SMILES listed there):
   ```julia
   QMIdeal(smiles"CCCO")
   COSMOSAC02_CHAOS([smiles"CCO", smiles"O"])
   ```
3. **Via `userlocations`**, for any molecule in CHAOS and with any name:
   ```julia
   QMIdeal("my propanol"; userlocations = (; SMILES = ["CCCO"]))

   # skip canonicalization (no RDKit needed): give the canonical SMILES directly
   QMIdeal("my propanol"; userlocations = (; canonicalsmiles = ["CCCO"], Mw = [60.096]))
   ```
   `userlocations` can also be a list of paths to CSV files in Clapeyron's format.

Recognized parameters:

| Parameter | Used by | Meaning |
|---|---|---|
| `SMILES` | all | SMILES string, canonicalized with RDKit before lookup |
| `canonicalsmiles` | all | RDKit-canonical SMILES, used as is (takes precedence over `SMILES`) |
| `Mw` | `QMIdeal` | molar mass in g mol⁻¹; if missing it is computed with RDKit |

A component that is not in CHAOS, or whose QM calculation is flagged as not converged in CHAOS, raises an error naming its SMILES.

## `QMIdeal`: ideal gas model

```julia
QMIdeal(components;
    userlocations = String[],
    reference_state = :qm,
    verbose = false,
    vib_correction = 0.95461)
```

Ideal-gas Helmholtz energy from the molecular partition function in the rigid-rotor / harmonic-oscillator approximation. All molecular data (vibrational frequencies, rotational constants, symmetry numbers, spin multiplicities, electronic energies) come from the QM calculations in CHAOS, so no fitted parameters are involved.

For a mixture with amounts $n_i$ in volume $V$, the reduced Helmholtz energy is

$$
\frac{A^\mathrm{ig}}{nRT} = \sum_i x_i \left[ \ln\left(\frac{n_i N_\mathrm{A}}{V}\Lambda_i^3\right) - \ln q_{\mathrm{rot},i} - \ln q_{\mathrm{vib},i} - \ln q_{\mathrm{el},i} \right] - 1,
\qquad
\Lambda_i = \frac{h}{\sqrt{2\pi m_i k_\mathrm{B} T}}
$$

with the molecular partition functions using

- **Translation:** molar mass `Mw` (from Clapeyron/RDKit/user, not CHAOS)
- **Rotation:** rotational constants and symmetry number (linear and nonlinear molecules)
- **Vibration:** harmonic frequencies, scaled by `vib_correction` (default `0.95461`, see Gond et al. (2025); use `1` for unscaled frequencies)
- **Electronic:** spin multiplicity $\omega_{0,i}$ and gas-phase self-consistent field (SCF) energy $E_{0,i}$ of the ground state, $q_{\mathrm{el},i} = \omega_{0,i} \exp(-E_{0,i}/RT)$

The vibrational partition function is referenced to the bottom of the potential well, so the internal energy contains the zero-point energy and the electronic energy $E_0$.

**Energy reference.** With the default `reference_state = :qm`, energies are absolute QM energies, relative to separated nuclei and electrons at rest. All molecules share this zero, so reaction enthalpies, reaction Gibbs energies and chemical equilibria follow directly from the model:

```julia
p, T = 1e5, 298.15
H(c) = enthalpy(QMIdeal(c), p, T)
ΔrH = 2H("water") - 2H("hydrogen") - H("oxygen")   # 2 H₂ + O₂ → 2 H₂O, J mol⁻¹
```

The accuracy is that of the underlying DFT calculations (≈ −439 kJ mol⁻¹ vs. −484 kJ mol⁻¹ experimentally for the example above).

### Usage

```julia
using QMThermoProperties, Clapeyron

ideal = QMIdeal("ethanol")

isobaric_heat_capacity(ideal, 1e5, 300.0)   # J mol⁻¹ K⁻¹
enthalpy(ideal, 1e5, 300.0)                 # J mol⁻¹
entropy(ideal, 1e5, 300.0)                  # J mol⁻¹ K⁻¹
gibbs_free_energy(ideal, 1e5, 300.0)        # J mol⁻¹
```

As the ideal part of an equation of state, pass the type (default settings) or a constructed model (custom settings):

```julia
PCSAFT("ethanol"; idealmodel = QMIdeal)
PCSAFT("ethanol"; idealmodel = QMIdeal("ethanol"; vib_correction = 1.0))
```

**Reference states.** Any Clapeyron reference state can be applied. It shifts the energies of every component separately and thereby removes $E_0$, so reaction properties are meaningless afterwards; keep `:qm` for those. Reference states that need a liquid phase (e.g. `:ashrae`, `:nbp`, `:iir`) only make sense on the full equation of state, not on `QMIdeal` alone:

```julia
PR("ethanol"; idealmodel = QMIdeal, reference_state = :ashrae)

# for the ideal gas alone: fix h and s at a chosen (T0, P0)
QMIdeal("ethanol"; reference_state = ReferenceState(:volume; T0 = 298.15, P0 = 1e5, H0 = 0.0, S0 = 0.0, phase = :vapour))
```

### Zero-point energy

```julia
zpe(model, z = [1.0])
```

Returns the zero-point energy in J of a `QMIdeal` model (or an equation of state using it) for the amounts `z` in mol, $\mathrm{ZPE} = \sum_i z_i N_\mathrm{A} \sum_k h\nu_{ik}/2$:

```julia
zpe(QMIdeal("water"))                              # J mol⁻¹
zpe(QMIdeal(["water", "ethanol"]), [0.5, 0.5])     # J for 0.5 mol each
```

## COSMO-SAC activity coefficient models

```julia
COSMOSAC02_CHAOS(components;
    puremodel = PR,
    userlocations = String[],
    pure_userlocations = String[],
    verbose = false,
    reference_state = nothing)

COSMOSAC10_CHAOS(components; ...)     # same keywords
```

These construct Clapeyron's `COSMOSAC02` and `COSMOSAC10` activity coefficient models with parameters taken from CHAOS instead of the default sigma-profile database. This makes COSMO-SAC available for every molecule in CHAOS.

| Model | Method | Parameters from CHAOS |
|---|---|---|
| `COSMOSAC02_CHAOS` | Lin & Sandler (2002) | total sigma profile `Pi`, cavity area `A` (Å²), cavity volume `V` (Å³) |
| `COSMOSAC10_CHAOS` | Hsieh, Sandler & Lin (2010) | sigma profiles split into non-hydrogen-bonding (`Pnhb`), hydroxyl (`POH`) and other hydrogen-bonding (`POT`) segments, `A`, `V` |

Sigma profiles use 51 bins from −0.025 to 0.025 e Å⁻². The models use the standard COSMO-SAC parameters implemented in Clapeyron.

`puremodel` is the equation of state for the pure components, used for vapour pressures and fugacities in phase equilibrium calculations (`pure_userlocations` goes to it).

```julia
using QMThermoProperties, Clapeyron, RDKitMinimalLib

model = COSMOSAC10_CHAOS(["toluene", "ethanol"])

activity_coefficient(model, 1e5, 300.0, [0.3, 0.7])
excess(model, 1e5, 300.0, [0.3, 0.7], gibbs_free_energy)   # J mol⁻¹
bubble_pressure(model, 300.0, [0.3, 0.7])

# different pure-component model, components given by SMILES
COSMOSAC02_CHAOS(["toluene", "ethanol"];
    userlocations = (; SMILES = ["CC1=CC=CC=C1", "CCO"]),
    puremodel = PCSAFT)
```

## References

1. D. Gond, J. Arweiler, T. Specht, H. Hasse, and F. Jirasek: CHAOS – A Consistent Large-Scale Database for Sigma-Profiles and Other Molecular Descriptors (2025), DOI: [10.48550/arXiv.2511.19002](https://doi.org/10.48550/arXiv.2511.19002).
2. A. Klamt: Conductor-like Screening Model for Real Solvents: A New Approach to the Quantitative Calculation of Solvation Phenomena, J. Phys. Chem. 99 (1995) 2224–2235, DOI: [10.1021/j100007a062](https://doi.org/10.1021/j100007a062).
3. S.-T. Lin and S. I. Sandler: A Priori Phase Equilibrium Prediction from a Segment Contribution Solvation Model, Ind. Eng. Chem. Res. 41 (2002) 899–913, DOI: [10.1021/ie001047w](https://doi.org/10.1021/ie001047w).
4. C.-M. Hsieh, S. I. Sandler, and S.-T. Lin: Improvements of COSMO-SAC for Vapor–Liquid and Liquid–Liquid Equilibrium Predictions, Fluid Phase Equilib. 297 (2010) 90–97, DOI: [10.1016/j.fluid.2010.06.011](https://doi.org/10.1016/j.fluid.2010.06.011).

If you use this package, please cite the CHAOS paper (1) and, for the COSMO-SAC models, the
corresponding method papers.

## License

MIT, see [LICENSE](LICENSE).
