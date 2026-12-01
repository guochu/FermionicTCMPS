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
  **machine zero**, with the on-site/row/col families split and checked
  individually. This pins the transposed col family, the negation, the
  subchain propagation rule and the kink slot unions.
* **ρ₀ static gate**: trace = 1, impurity occupations exact, per-mode thermal
  occupations exact, Tr[ρ₀²] against the analytic product, vacuum and finite-β
  and double-bath models.
* **Evolution anchor**: occupation/current vs exact dense ρ(t) = e^{−iHt}ρ₀e^{iHt}
  on the undoubled star chain, single bath (finite-β, vacuum), double bath,
  and a K = 3 vacuum class. The residual is the shared two-site TDVP seeding
  crimp (δt-flat, D-flat, matched by the thermo-field route at matched
  settings — the gates sit at the measured budgets and the cross-route
  difference is the tight gate, ~1e-3).
* **Trace conservation**: Tr[ρ(t)] drifts at second order in δt (ratios ≈ 4
  under halving); sector weights are static by construction and Tr[ρ²] is
  conserved exactly.
* **GF anchors**: dense star-chain sandwich references for the spin-summed
  greater/lesser functions. Single-bath vacuum: G^< machine exact (1e-15),
  G^> 2.5e-4. Double bath: the evolved residual is δt-flat and matched by the
  thermo-field route on the same model; the cross-route difference is gated at
  2e-3 (measured 7.0e-4 / 4.9e-4). The t = 0 sandwiches are machine exact on
  all four insertion channels — the wiring proof for the surgeries, strings,
  sector pairing and weights.

## What the gates deliberately do NOT claim

The sweep-level error of both routes is dominated by the two-site TDVP
projection crimp on sharp initial states (Kohn–Santoro 2107.02807, Appendix
C). It is documented — first-order in δt where it converges, δt-flat on sharp
double-bath coherences — rather than hidden behind loose tolerances. The
element-level anchors above are the correctness statements; the accuracy
tables on the route pages are the performance statements.
