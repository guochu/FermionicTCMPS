# Thermo-field route

The Kohn–Santoro thermo-field mapping turns the thermal bath into a pure state
on a doubled chain. Every bath mode k (frequency ω_k, spectral coupling
V_k = √f_k, thermal occupation n_k = fermidirac(β, μ, ω_k)) is doubled into an
interleaved `(a₁, a₂)` pair of particle-labelled sites, with the physical
thermal mode the Bogoliubov combination

```
c̃ₖ = √(1−n_k) f̂₁ₖ + √n_k f̂₂ₖ .
```

The chain Hamiltonian is the exact Bogoliubov image of the star Hamiltonian,

```
H = εd·n_d + U·n↑n↓
  + Σₖ [ ωₖ(1−nₖ)·n_a₁ + ωₖ nₖ·n_a₂ + ωₖ√(nₖ(1−nₖ))(a₁†a₂ + a₂†a₁) ]
  + Σₖ [ J·Vₖ√(1−nₖ)(d†a₁ + h.c.) + J·Vₖ√nₖ(d†a₂ + h.c.) ] ,
```

and the fiducial state (impurity occupations ⊗ ⊗_k
Σ_σ(√(1−n_k)|00⟩ + √n_k|11⟩) on the interleaved pair) is the exact pure-state
image of the thermal star density matrix: every impurity observable of the
sudden protocol — equal-time occupation/current **and** (0, t) Green's
functions alike — is reproduced exactly. Sites are interleaved `(a₁, a₂)` per
mode; the impurity sits at the left end (single bath) or in the middle (double
bath). This fixes the earlier construction of KS 2012.01424 (Eq. (9)):
unweighted on-sites with a particle–hole-labelled a₂ branch only mimic the
bath occupation factors and fail the equal-time dynamics at O(t³).

## Fiducial state

The fiducial mixes conserved-charge sectors (each TFD pair superposes the
|00⟩ and |11⟩ branches), so it cannot live in a single U₁×U₁ sector. It is
assembled as ONE multi-sector chain via the channel-entry machinery and then
split into definite-charge components — a [`SectorSumState`](@ref FermionicTCMPS.SectorSumState) whose
components evolve independently under the (charge-conserving) chain
Hamiltonian and whose observables are weighted sums. See
[`fiducial_state`](@ref).

## Evolution

[`mpo`](@ref) assembles the FSM MPO of the doubled chain; [`evolve!`](@ref)
runs the two-site TDVP sweep.

Two-site TDVP from a sharp product state cannot seed hopping terms whose
support reaches beyond the current sweep pair; the pipeline therefore uses the
Kohn–Santoro minimum-bond crutch (`truncdimcutoff(...; add_back = MIND = 10)`)
by default, which keeps the discarded singular directions available for
amplitude growth. The residual scheme error is documented in the accuracy
table below.

## Observables

The measurement MPOs are [`occupation_op`](@ref) and [`current_op`]; the
Green's functions come from [`gf_greater_lesser_t`](@ref).

The physical current is `J(t) = 2·Im⟨J⟩(t)`; the Green's function routes
evolve three chains in lockstep (the fiducial plus one mechanically-inserted
state per correlator), with the sandwich taken per charge sector.

## Accuracy (sweep-level systematic)

Maximum sweep error over t ≤ 1.0 at δt = 0.02, D = 256, ϵ = 1e-10
(configs A–G of `scripts/exact_validation.jl`, dense ED reference):

| Config class | max\|ΔG^>\| | max\|ΔG^<\| | max\|Δn_d\| |
|---|---|---|---|
| Vacuum above μ, cold impurity | 0 (exact) | 0 | 0.0 |
| Vacuum above μ, hot impurity | 1.2e-5 | 0 | 0.0 |
| Finite-β single bath, U = 0 | 4.9e-3 | 0 | 7.1e-4 |
| Finite-β single bath, U = 1.7 | 5.2e-3 | 0 | 7.0e-4 |
| Finite-β double bath, cold impurity | 2.1e-3 | 0 | 5.0e-4 |
| Finite-β double bath, hot impurity | 5.7e-4 | 1.1e-3 | 3.9e-4 |
| Zero-T Fermi sea straddling μ, U = 1.7 | 1.8e-2 | 0 | 0.0 |

The scheme is effectively first order in δt (halving δt halves the error).
The vacuum classes are exact because their fiducial reduces to the product
vacuum; the straddling zero-temperature Fermi sea is the worst class because
the saturated |11⟩ branches put the largest thermal weight exactly on the
far-pair directions the two-site window cannot seed. See
[Correctness gates](@ref) for the validation legs behind these numbers.
