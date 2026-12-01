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
FermionicTCMPS.SectorSumState
```

`SectorSumState` is the container both routes hand to `evolve!` (a direct sum
of definite-charge MPS components with normalized weights); its components
evolve independently under any charge-conserving chain MPO.
