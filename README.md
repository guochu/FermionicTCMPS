# FermionicTCMPS

Thermo-field chain-mapping solver for fermionic Anderson impurity models. The
single-impurity Anderson model with a discrete fermionic bath is doubled via the
Kohn–Santoro thermo-field mapping ([arXiv:2012.01424](https://arxiv.org/abs/2012.01424));
the impurity dynamics is then obtained by real-time evolution of a separable
product state with two-site TDVP, with the impurity state stored as an MPS.
The package carries TWO routes with two tensor backends:

* **Thermo-field route** — TensorKit U₁×U₁ symmetric tensors (DMRG engine): the
  state is a sector sum of definite-charge MPS components.
* **Density-matrix route** — plain dense MPS (FiniteMPSAlgorithms engine): the
  vectorized ρ lives on one dense chain, no sectors, no sector bookkeeping.

## Scope

```julia
using FermionicTCMPS

ws = [-0.9, -0.3, 0.5]           # bath mode frequencies
fs = [0.35, 0.45, 0.5]           # spectral values (couplings = √fs)
bath = discretefermionicbath(ws, fs; β = 1.0, μ = 0.0)   # or discretefermionicvacuum
model = SISBD(bath; U = 1.7, εd = -0.3, J = 1.1)         # single impurity, single bath
model = SIDBD(bathl, bathr; U, εd, Jl, Jr)               # single impurity, two baths

h  = mpo(model)                  # FSM MPO (bond dimension 6, constant along the chain)
ψ0 = fiducial_state(model)       # thermofield-double fiducial (sector-sum state)
evolve!(ψ0, h, (0.0, 1.0); δt = 0.02, trunc = truncdimcutoff(D = 256, ϵ = 1e-10))

occ = occupation_op(model; spin = :up)
⟨n_d↑⟩ = real(expectationvalue(occ, ψ0))
jop = current_op(model)          # J(t) = 2 Im⟨J⟩
gt, lt = gf_greater_lesser_t(model, 0:0.1:1.0; δt = 0.02)
```

Exports: `SISBD`, `SIDBD`, `mpo`, `fiducial_state`, `evolve!`, `default_trunc`,
`occupation_op`, `current_op`, `gf_greater_lesser_t`, `rho0_state`,
`pairing_state`, `liouvillian_mpo`, `trace_expectation`, `dm_observable`,
`dm_occupation_op`, `dm_current_op`, `dm_bath_occupation_op`,
`dm_gf_greater_lesser_t`, `dm_default_trunc`.

## Constructions

* **FSM MPO** (`src/mpoconstruction.jl`): each hopping direction is one finite-state
  channel; coefficients sit at the non-shared end (the impurity is shared by all
  terms). Channel bond slots carry single U₁×U₁ charges, so the bond dimension is
  constant (vacuum + 4 channels + final = 6). Every term carries the explicit
  Jordan–Wigner string `c̃_a† (∏_{min ≤ t < max} P_t) c̃_b` with intra-site phases
  folded into the local tables (`src/siteops.jl`).
* **Thermo-field mapping** (`src/models.jl`): each bath mode splits into an a₁
  branch (coupling `V√(1−n)`) and an a₂ branch in the particle–hole representation
  (coupling `V√n`, ordinary hopping in hole variables, `+ω n_h` on-site), sites
  interleaved `(a₁, a₂)` per mode. Exact per Kohn–Santoro; the supplemented chain
  Hamiltonian is diagonal in the fiducial bath state.
* **Green's functions** (`src/observables.jl`): the thermofield-double fiducial is
  NOT a Hamiltonian eigenstate (the branch hoppings act on the doubles), so the
  correlators are sampled as sandwiches of forward-evolved states,
  `G^>(t) = −i ⟨ψ(t)| d_σ |χ(t)⟩` with `χ = d†|ψ₀⟩` and
  `G^<(t) = +i ⟨η(t)| d_σ |ψ(t)⟩` with `η = d|ψ₀⟩`, all chains evolved in
  lockstep. The insertions are applied mechanically per charge sector (exact
  per-configuration Jordan–Wigner strings, tree-level `_apply_dag`).

## Correctness gates

* **G2** (`test/g2_dense_anchor.jl`): the MPO is compared element-wise against a
  dense Hamiltonian assembled by mechanical Jordan–Wigner transformation
  (independent plain-matrix code) for one/two baths × vacuum/finite-β, at machine
  precision. This pins the intra-site JW phases, the string rule, the coefficient
  placement and the a₂ particle–hole convention.
* **G3** (`test/g3_dynamics.jl`): finite-β greater/lesser functions vs exact
  star-frame free-fermion evolution, occupied-spin lesser analytic value,
  impurity occupation vs exact star evolution, conserved-charge checks, and the
  sweep-drift regression gate of the plain pipeline.
* **Exact dynamics validation** (`scripts/exact_validation.jl`): three independent
  legs per config — dense mechanical-JW evolution, `DMRG.exact_timeevolution` on
  our MPO (ExactMPS, lossless), and the sweep-TDVP pipeline. The two exact legs
  agree to machine precision on every config; the sweep leg is quantified
  against them — see the accuracy table below.
* **G4** (`test/gtempo_crosscheck.jl` + `scripts/`): crosscheck against GTEMPO.
  The GTEMPO-side values are produced by
  `scripts/gtempo_benchmark.jl` (run inside the GTEMPO project) into a CSV that
  the test consumes; `scripts/compare_gtempo.jl` prints the full grid comparison.
  (Kept as two processes — the GTEMPO project pins its own dependency set, and
  mixing dev'd stacks in one environment is fragile.)
  The single-mode zero-temperature config agrees on the full complex greater
  function to ≤ 5e-3 (thermal impurity weight `(1−⟨n↑⟩)` per band, our spin-summed
  gt halved). The multi-mode finite-β configs show deviations growing with time
  from the sweep-TDVP cascade limitation below — compare with that envelope in
  mind (|Δ| ≈ 1e-3 up to t ≈ 0.3, O(0.1) by t = 1).

## Sweep accuracy (plain route)

The pipeline is plain-only: sharp thermofield-double fiducial, mechanical
insertions, two-site TDVP with the Kohn–Santoro minimum-bond crutch
(`add_back = MIND = 10`). The two-site projection seeds the far-pair amplitudes
only at O(δt·v), so the scheme is effectively FIRST order in δt (halving δt
halves the error — measured on the double-bath insertion overlap, and flat
against fresh vs incremental environments). The exact legs stay at machine
precision on every config class; the numbers below are the sweep-level
systematic only.

Maximum sweep error over t ≤ 1.0 at δt = 0.02, D = 256, ϵ = 1e-10
(`scripts/exact_validation.jl`, configs A–G, dense ED reference):

| Config class | max\|ΔG^>\| | max\|ΔG^<\| | max\|Δn_d\| |
|---|---|---|---|
| Vacuum above μ, cold impurity (C) | 0.0 (exact) | 0 | 0.0 |
| Vacuum above μ, hot impurity (F) | 1.2e-5 | 0 | 0.0 |
| Finite-β single bath, U = 0 (A) | 4.9e-3 | 0 | 7.1e-4 |
| Finite-β single bath, U = 1.7 (B) | 5.2e-3 | 0 | 7.0e-4 |
| Finite-β double bath, cold impurity (E) | 2.1e-3 | 0 | 5.0e-4 |
| Finite-β double bath, hot impurity (G) | 5.7e-4 | 1.1e-3 | 3.9e-4 |
| Zero-temperature Fermi sea straddling μ, U = 1.7 (D) | 1.8e-2 | 0 | 0.0 |

G^< is identically zero for a cold impurity (the annihilation kills the state)
and exact on every class. The vacuum-above-μ class is exact because its
fiducial reduces to the product vacuum; the straddling zero-temperature Fermi
sea is the worst class because the saturated \|11⟩ thermofield branches put the
largest thermal weight exactly on the far-pair directions the two-site window
cannot seed.

## Density-matrix route (no thermo-field doubling)

The alternative pipeline evolves the DENSITY MATRIX directly: no purification,
no auxiliary modes. The bath initial state is the product of per-mode diagonal
Gibbs matrices ρ₀ = |imp⟩⟨imp| ⊗ ⊗_k[(1−n_k)|0⟩⟨0| + n_k|1⟩⟨1|], and the
Liouville equation i∂_tρ = [H, ρ] runs under the ORIGINAL star Hamiltonian
(plain couplings J·V_k, no branch structure) via the vectorized generator
L = H⊗I − I⊗Hᵀ as an FSM MPO on a doubled chain — every physical site becomes
an interleaved (row, col) pair of sites (row = ket occupation, col = bra
occupation), so the plain two-site TDVP2 machinery applies unchanged. The
vectorized ρ is ONE DENSE MPS on the FiniteMPSAlgorithms backend: the thermal
bath is a superposition of all occupation configurations and the dense bond
superposes them — no charge sectors, no sector weights, one TDVP2 sweep per
time step (the symmetric backend swept once per sector).

```julia
ρ   = rho0_state(model; imp_up = 1, imp_down = 0)   # FMA.CanonicalMPS
evolve!(ρ, liouvillian_mpo(model); δt = 0.02, nsteps = 20, trunc = dm_default_trunc())
n   = dm_observable(dm_occupation_op(model; spin = :up), model, ρ)   # Tr[nρ]/Tr[ρ]
j   = dm_observable(dm_current_op(model), model, ρ)                  # J = 2 Im Tr[Jρ]
gt, lt = dm_gf_greater_lesser_t(model, 0:0.05:0.3; δt = 0.01)
```

Sign structure: the interleaving bijection demands that row operators carry the
parity of the ROW subchain only (a contiguous JW string would count col
occupations). Channels therefore propagate their parity on same-family sites
and the identity on the other family; endpoint composites follow the standard
convention (the local tables are self-transposing, c̃ᵀ = c̃†, so the col family
is the same channel topology with transposed composites and negated
coefficients). Tr[Oρ] contracts against the pairing MPS |I_vec⟩ =
⊗_s(Σ_a|a⟩_row|a⟩_col) as a plain dense contraction; the raw norm
(Tr[ρ₀²] ≠ 1) lives in the chain's `scaling` field and is divided out at the
observable level, with Tr[ρ(t)]−1 doubling as the charge-drift diagnostic (the
MPO conserves charge matrix-element-wise, but truncation no longer has sector
protection).

Cut entropies: on the interleaved chain the spatial cut after s physical sites
is bond 2s — the OSEE of a physical cut is the plain Schmidt entropy
`FMA.entanglement_entropy(canon; bond = 2s)` after one `FMA.canonicalize`
(odd bonds are the purification entanglement INSIDE a (row, col) pair, not
spatial entropy). No physical-vector assembly needed, at any K.

Measured accuracy (dense star-chain references, `test/densitymatrix.jl`;
dense-backend values, same gates as the symmetric backend):
the Liouville MPO is element-wise MACHINE ZERO against the dense Kronecker
Liouvillian (SISBD + SIDBD, families split), and charge-non-conserving matrix
elements are exactly 0; Tr[ρ(t)] drifts at second order in δt
(3.2e-6 → 1.8e-7 → 1.1e-8 for δt = 0.1/0.05/0.025 at t = 0.4 — the symmetric
backend sat at 3.8e-3 → 9.4e-4 → 2.4e-4); the evolution residual is the same
two-site TDVP seeding crimp as the thermo-field route — at matched settings
both routes agree to ~4e-4 (K=2 finite-β) and sit at n-error 1e-2-level at
K = 3 (current channel ~5e-2). Green's functions: single-bath vacuum is
machine exact on BOTH channels (1e-15 — the symmetric backend carried a 2.5e-4
seeding drag on G^>); on the double-bath GF both routes share the same
δt-flat budget (~2e-2 / 6e-2 at t ≤ 0.2) and agree with each other to ≤ 2e-3.
Multi-sector models run ~9× faster per step (one sweep instead of one per
sector); large-single-sector models (bond dimension in the hundreds) run
~2–6× slower.

## Known limitations

The sweep-based two-site TDVP grows entanglement pair-by-pair: from a sharp
product state it cannot seed hopping terms whose support spans more than the
current pair when the intervening sites carry no direct coupling (e.g. the
escape into bath modes other than the first one at zero temperature, where
`v₂ = 0` removes the a₂-branch seeds). This is precisely the situation the
Kohn–Santoro equilibration ramp addresses; the ramp is intentionally out of
scope here (rev-2 decision). The mitigations that were implemented against it —
the equivalent initial-state expansion and the WI/WII sparse warm-up — were
REMOVED (2026-11-26 decision): the package is plain-route only, with the error
envelope of the accuracy table above. Consequences: zero-temperature multi-mode
baths and the thermal lesser function / `n_d(t)` / `J(t)` of the thermal
impurity are not captured by the bare separable evolution — the greater
function at finite temperature is fully validated (the a₂ branch seeds the
cascade). A practical size limit of the THERMO-FIELD route: the plain
fiducial's bond carries ~4(K/2)² charge-bookkeeping labels (measured 400 at
K = 10), which collides with the default D = 256 truncation — beyond K ≈ 6–8
the cap would cut charge sectors and rewrite the thermal weight distribution.
The DENSITY-MATRIX route carries no charge labels (dense backend, 2026-12-10
migration); the D cap there acts on the whole state, and K = 20-style thermal
baths are limited only by cost, not by sector bookkeeping.

## Running tests

```sh
julia --project=test test/runtests.jl
```

## Documentation

Documenter-based docs live in `docs/` (built pages land in `docs/build/`,
git-ignored):

```sh
julia --project=docs docs/make.jl
```

The docs environment develops the Missile-tree packages
(`FermionicTCMPS`, `DMRG`, `ImpurityModelBase`, `ExpExp`) — rerun the dev
block in the setup above if the manifest needs rebuilding. Isolate from the
shared `~/.julia/environments/v1.10` with `JULIA_LOAD_PATH="@:@stdlib"` if it
pins an incompatible TensorKit.

Dependencies: `TensorKit` (0.17 stack via the ported engine), `DMRG` (dev path
`../DMRG`, the Missile-level engine snapshot — the TensorKit 0.17 port with
`MatrixAlgebraKit` and an `ExpExp` dependency, both dev'd from the Missile tree),
`FiniteMPSAlgorithms` (dev path `../../Meteor/FiniteMPSAlgorithms`, the dense
backend of the dm route), `ImpurityModelBase` (dev path `../ImpurityModelBase`),
`LinearAlgebra`.

If the shared `~/.julia/environments/v1.10` pins an incompatible TensorKit,
isolate Pkg operations: `JULIA_LOAD_PATH="@:@stdlib" julia --project=. -e '...'`.
