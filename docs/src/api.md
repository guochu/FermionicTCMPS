# API reference

## Models

```@docs
SISBD
SIDBD
FermionicTCMPS.thermofield_couplings
```

## Thermo-field route

```@docs
mpo
fiducial_state
occupation_op
current_op
gf_greater_lesser_t
```

## Density-matrix route

```@docs
FermionicTCMPS.dm_chain_spec
liouvillian_mpo
rho0_state
pairing_state
trace_expectation
dm_observable
dm_occupation_op
dm_current_op
dm_bath_occupation_op
dm_gf_greater_lesser_t
```

## Evolution

```@docs
evolve!
FermionicTCMPS.default_trunc
FermionicTCMPS.dm_default_trunc
FermionicTCMPS.SectorSumState
```

`SectorSumState` is the thermo-field route's container for `evolve!` (a direct
sum of definite-charge MPS components with normalized weights); its components
evolve independently under any charge-conserving chain MPO. The density-matrix
route hands `evolve!` a plain `FMA.CanonicalMPS` instead (no sectors, the raw
norm in `scaling`); `evolve!` dispatches on the state type, and the dm route's
default truncation `dm_default_trunc()` carries the same numbers (D = 256,
ϵ = 1e-10, add_back = 10) typed for the dense backend.
