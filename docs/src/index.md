# FermionicTCMPS

Thermo-field chain-mapping solver for fermionic Anderson impurity models on a
TensorKit U₁×U₁ symmetric tensor stack. The single-impurity Anderson model with
a discrete fermionic bath is solved by real-time evolution with two-site TDVP,
in one of two equivalent encodings:

* **Thermo-field route** — the bath is doubled per mode into interleaved
  `(a₁, a₂)` branch sites and the thermal bath is represented by the
  Kohn–Santoro thermofield-double fiducial *pure state*.
* **Density-matrix route** — no purification and no auxiliary modes: the
  thermal bath is the product of per-mode diagonal Gibbs matrices, and the
  density matrix itself is evolved under the Liouville equation on a
  vectorized `(row, col)` chain.

Both routes share the same engine: finite-state-machine MPOs of the chain
Hamiltonian, mechanical Jordan–Wigner bookkeeping inside a bosonic U₁×U₁
symmetric representation, and the two-site TDVP2 sweep of the ported `DMRG`
stack.

```@contents
Pages = ["thermofield.md", "densitymatrix.md", "conventions.md", "gates.md"]
Depth = 1
```

## Quick start

```julia
using FermionicTCMPS

ws = [-0.9, -0.3, 0.5]           # bath mode frequencies
fs = [0.35, 0.45, 0.5]           # spectral values (couplings = √fs)
bath = discretefermionicbath(ws, fs; β = 1.0, μ = 0.0)   # or discretefermionicvacuum
model = SISBD(bath; U = 1.7, εd = -0.3, J = 1.1)         # single impurity, single bath
model = SIDBD(bathl, bathr; U, εd, Jl, Jr)               # single impurity, two baths

# thermo-field route
h  = mpo(model)                  # FSM MPO of the doubled chain
ψ0 = fiducial_state(model)       # thermofield-double fiducial (sector-sum state)
evolve!(ψ0, h, (0.0, 1.0); δt = 0.02)

# density-matrix route
ρ = rho0_state(model; imp_up = 1, imp_down = 0)
evolve!(ρ, liouvillian_mpo(model); δt = 0.02, nsteps = 20)
```

Both routes are sudden-quench protocols: the impurity starts in a sharp
occupation configuration, the bath in its thermal state, and the decoupled
parts are joined at t = 0. Observables are impurity occupations, currents, and
real-time Green's functions — see the two route pages for the measurement
APIs.

## Package layout

| File | Content |
|---|---|
| `src/siteops.jl` | local operator tables, charges, parity machinery |
| `src/models.jl` | model types, thermofield couplings, chain specs |
| `src/mpoconstruction.jl` | FSM MPO assembly (Schur tensors, channel slots) |
| `src/states.jl` | sector-sum states, channel-entry MPS assembly |
| `src/timeevo.jl` | TDVP2 driver and truncation defaults |
| `src/observables.jl` | thermo-field-route observables and GF sandwich |
| `src/densitymatrix.jl` | density-matrix route end to end |
