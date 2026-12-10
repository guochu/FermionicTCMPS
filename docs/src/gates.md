# Correctness gates

Every convention above is pinned numerically. The gates live in `test/` and
run in the standard suite (`julia --project=test test/runtests.jl`, single
thread).

## Thermo-field route

* **G2 dense anchor** (`test/g2_dense_anchor.jl`): the FSM MPO is compared
  element-wise against a dense Hamiltonian assembled by mechanical JW
  transformation (independent plain-matrix code) for one/two baths ×
  vacuum/finite-β, at machine precision. Pins the intra-site JW phases, the
  string rule, the coefficient placement and the a₂ convention.
* **G3 dynamics** (`test/g3_dynamics.jl`): finite-β greater/lesser functions
  vs exact star-frame free-fermion evolution, occupied-spin lesser analytic
  value, impurity occupation vs exact star evolution, conserved-charge checks,
  sweep-drift regression gate.
* **G5 observables** (`test/g5_observables.jl`): single/double-bath GF +
  occupation + current vs dense ED; the accuracy table of the thermo-field
  page comes from `scripts/exact_validation.jl`.
* **G4 crosscheck** (`test/gtempo_crosscheck.jl`): agreement with the GTEMPO
  package on the full complex greater function for the single-mode
  zero-temperature config (≤ 5e-3 with the thermal-impurity weight folded in).

## Density-matrix route

* **Liouville element anchor**: the vectorized MPO is compared element-wise
  against the dense Kronecker Liouvillian P(H⊗I − I⊗Hᵀ)Pᵀ in the interleaved
  site convention, SISBD and SIDBD, 300 charge-admissible pairs each —
  **machine zero** (4.4e-16). Charge-non-conserving pairs must be EXACTLY 0:
  the symmetric backend guaranteed this by tensor type; on the dense backend
  it genuinely tests the rendered MPO. This pins the transposed col family,
  the negation, the subchain propagation rule and the kink slot unions.
* **Renderer cross-check**: the dense FSM renderer is compared against the
  G2-anchored symmetric renderer on the TFD chain topologies (pairing
  channels, :full-family strings, left kinks — the topologies the dm chain
  never exercises), 1500 basis pairs per model, at machine precision.
* **ρ₀ static gate**: trace = 1 (1e-15), impurity occupations exact, per-mode
  thermal occupations exact, Tr[ρ₀²] against the analytic product, the
  represented vector against the analytic interleaved vector (pins the local
  basis order and the interleave), vacuum and finite-β and double-bath models.
* **Lossless engine**: ρ₀ zero-padded to its full bond profile
  (`FMA.changebond!`) and evolved with truncation-free TDVP2 reproduces
  e^{−iHt}ρ₀e^{iHt} to 1e-14 (K = 1: three δt entries; K = 2: two) — the
  former `DMRG.ExactMPS` + exact-exponentiation gate, re-expressed on the
  dense backend where the FMA suite pins the same TDVP2 losslessness.
* **Evolution anchor**: occupation/current vs exact dense ρ(t) = e^{−iHt}ρ₀e^{iHt}
  on the undoubled star chain, single bath (finite-β, vacuum), double bath,
  and a K = 3 vacuum class. The residual is the shared two-site TDVP seeding
  crimp (δt-flat, D-flat, matched by the thermo-field route at matched
  settings — the gates sit at the measured budgets and the cross-route
  difference is the tight gate, 4.4e-16 / 3.6e-4 on the two single-bath
  classes).
* **Trace conservation**: Tr[ρ(t)]−1 is a fixed first-step offset, falling
  ~16× per δt halving on the dense backend (3.2e-6 → 1.8e-7 → 1.1e-8 at
  δt = 0.1/0.05/0.025); it doubles as the charge-drift diagnostic (the MPO
  conserves charge element-wise, but truncation no longer has sector
  protection).
* **Cut entropies**: the direct Schmidt readout at bond 2s equals the cut SVD
  of the dense vector (1e-15); every physical cut of ρ₀ is unentangled.
* **GF anchors**: dense star-chain sandwich references for the spin-summed
  greater/lesser functions, with a NEW t = 0 identity gate
  (G^>(0) = −iΣ(1−n_σ), G^<(0) = +iΣn_σ, machine exact on all four insertion
  channels — the wiring proof for the surgeries, strings and bra pairing).
  Single-bath vacuum: both channels machine exact (1e-15). Double bath: the
  evolved residual is δt-flat and matched by the thermo-field route on the
  same model; the cross-route difference is gated at 2e-3 (measured 2.2e-5).

## What the gates deliberately do NOT claim

The sweep-level error of both routes is dominated by the two-site TDVP
projection crimp on sharp initial states (Kohn–Santoro 2107.02807, Appendix
C). It is documented — first-order in δt where it converges, δt-flat on sharp
double-bath coherences — rather than hidden behind loose tolerances. The
element-level anchors above are the correctness statements; the accuracy
tables on the route pages are the performance statements.
