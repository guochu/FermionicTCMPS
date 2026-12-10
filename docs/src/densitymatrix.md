# Density-matrix route

The alternative pipeline evolves the DENSITY MATRIX directly: no purification,
no auxiliary modes, no thermofield branch structure. The bath initial state is
the product of per-mode diagonal Gibbs matrices

```
ρ₀ = |imp⟩⟨imp| ⊗ ⊗ₖ [(1−nₖ)|0⟩⟨0| + nₖ|1⟩⟨1|],
```

tensored with the sharp impurity projector, and the Liouville equation
i∂_tρ = [H, ρ] runs under the ORIGINAL star Hamiltonian — plain couplings
J·Vₖ, temperature enters only through ρ₀.

## Vectorized chain

ρ is represented by its vectorization on a doubled chain: every physical site
s becomes an interleaved `(row, col)` pair of sites (doubled site 2s−1 carries
the row/ket occupation i_s, site 2s the col/bra occupation j_s), so ρ lives as
the MPS |ρ⟩⟩ = Σ_{ij} ρ_{ij}|i⟩_row ⊗ |j⟩_col. The pairs are interleaved — NOT
blocked (all rows, then all cols) — because ρ₀'s row/col correlations are per
mode: on the interleaved chain ρ₀ is a product with bond 2 inside each pair
and bond 1 across pairs, while the blocked layout would push all of them
through one middle bond of size (L+1)² per spin.

The Liouville generator is the MPO of

```
L = H⊗I − I⊗Hᵀ .
```

The **row family** carries the star Hamiltonian terms on the row sites; the
**col family** carries the same topology on the col sites with every local
factor transposed and negated coefficients. In the local tables the transpose
is self-paired — c̃ᵀ = c̃† (the intra-site JW phases survive the swap of key
pairs) and Pᵀ = P — so a transposed endpoint factor flips
creation/annihilation and swaps the two endpoint composites: bare c̃ ↔ bare
c̃†, c̃†P ↔ Pc̃.

## Sign structure: subchain fermions

The interleaving bijection demands that the lift of c_s⊗I carries the parity
of the ROW subchain prefix only — a contiguous JW string would count the col
occupations in between and pick up spurious (−1)^{n_col} phases. Channels
therefore propagate their parity on same-family sites and the identity on the
other family (`FSMChannel` `fam` field; the default `:full` keeps the
thermo-field chains byte-identical). On each family the operators are exact
subchain JW fermions, so L's matrix elements reproduce i[H, ρ] exactly.

For double-bath models the two families meet at TWO kink sites (the impurity
row site and the impurity col site): the left col family closes one site
further than the left row family and propagates through the imp row site. The
Schur slot structure requires rows(k) = cols(k−1) as ordered lists (slot
alignment) and upper-triangular tensors (a channel propagating through a site
needs rowpos ≤ colpos), which forces the union slot lists
`vcat(right row channels, left col channels)` at both kink sites.

## Initial state, evolution, readout

The initial state comes from [`rho0_state`](@ref), the generator from
[`liouvillian_mpo`](@ref), and the evolution is the plain [`evolve!`](@ref)
(FiniteMPSAlgorithms backend; `trunc = dm_default_trunc()` mirrors the
thermo-field defaults, D = 256, ϵ = 1e-10, add_back = 10). The pairing state
[`pairing_state`](@ref) is the trace bra. Both are plain DENSE MPS
(`FMA.CanonicalMPS`): the thermal bath is a superposition of all occupation
configurations and the dense bond superposes them — no charge sectors, no
sector weights, one TDVP2 sweep per time step. The raw norm (‖ρ₀‖² = Tr[ρ₀²])
lives in the chain's `scaling` field and `dot`/`expectation` apply it
automatically.

Traces are read out as plain dense contractions against the identity-pairing
MPS: [`trace_expectation`](@ref) for the raw sandwich,
[`dm_observable`](@ref) for the normalized Tr[Oρ]/Tr[ρ], and the readout MPOs
[`dm_occupation_op`](@ref), [`dm_current_op`](@ref),
[`dm_bath_occupation_op`](@ref). The MPO conserves charge matrix-element-wise
(exactly 0 on charge-changing basis pairs — pinned in the element anchor), but
truncation no longer has sector protection, so Tr[ρ(t)]−1 doubles as the
charge-drift diagnostic.

## Cut entropies

On the interleaved chain the spatial cut after s physical sites is bond 2s:

```julia
canon, _ = FMA.canonicalize(ρ)
S(s) = FMA.entanglement_entropy(canon; bond = 2s)
```

is the entanglement (OSEE) of the physical cut, at any bath size K — no
assembly of the 4ᴸ-dimensional physical vector, no non-dense entropy
algorithm. Odd bonds 2s−1 lie INSIDE a (row, col) pair; their entropy is the
purification entanglement between ket and bra occupations, not spatial
entropy. At t = 0 every physical cut has entropy 0 (ρ₀ is a product over
complete pairs), which the test suite pins as well.

## Green's functions

[`dm_gf_greater_lesser_t`](@ref) implements the identities behind the sandwich,

```
G^>(t) = −i ⟨I_vec| d̂_row e^{−iLt} (d̂†_row ρ̂0),
G^<(t) = +i ⟨I_vec| d̂_row e^{−iLt} (d̂_col ρ̂0),
```

which hold because L annihilates the pairing state (Tr[Hρ] − Tr[ρH] = 0): per
surviving spin channel (empty impurity spin → the G^> creation insertion on
the row side; occupied → the G^< annihilation insertion on the col side) the
ket is the inserted ρ̂0 and the bra the SAME spin's d†-inserted pairing state,
STATIC — only the inserted kets evolve, with the PLAIN forward Liouville
sign. One dense ket/bra pair per channel; the unnormalized whole-state inner
product reproduces the old per-sector weighted sum (√(μν) weights and
charge-matched pairing included) automatically. The insertions are mechanical
surgeries (`_dm_insert`): the subchain strings are applied as plain diagonal
site factors (−1)^{n↑+n↓} on same-family sites left of the insertion, and the
insertion site mixes its physical index with the bare amplitude table — the
bond data is untouched (the symmetric backend additionally shifted every
downstream bond charge; the dense bond carries no charge labels).

## Measured accuracy

Dense star-chain references (`test/densitymatrix.jl`; dense-backend values,
same gates as the symmetric backend):

* the Liouville MPO is element-wise **machine zero** (4.4e-16) against the
  dense Kronecker Liouvillian in the interleaved convention (SISBD + SIDBD,
  300 charge-admissible pairs each), and charge-non-conserving pairs are
  exactly 0;
* ρ₀ thermal data exact (trace = 1 to 1e-15, impurity occupations exact,
  per-mode thermal occupations exact, Tr[ρ₀²] analytic to 8.9e-16, the
  represented vector equal to the analytic interleaved vector to 1e-15);
* the lossless engine (ρ₀ zero-padded to full bond dimension, truncation-free
  TDVP2) reproduces e^{−iHt}ρ₀e^{iHt} to 1e-14 on K = 1 and K = 2;
* Tr[ρ(t)] drifts steeply with δt (3.2e-6 → 1.8e-7 → 1.1e-8 for
  δt = 0.1/0.05/0.025 at t = 0.4 — the symmetric backend sat at 3.8e-3 →
  9.4e-4 → 2.4e-4); the offset is a fixed first-step effect, not accumulating;
* the evolution residual is the same two-site TDVP seeding crimp as the
  thermo-field route: at matched settings the routes agree to 4.4e-16 (K = 1
  vacuum), 3.6e-4 (K = 2 finite-β) and sit at n-error 1e-2-level at K = 3
  (current channel ~5e-2, borderline stable against which tiny Schmidt values
  survive truncation);
* Green's functions: single-bath vacuum is machine exact on BOTH channels
  (1e-15 — the symmetric backend carried a 2.5e-4 seeding drag on G^>); the
  t = 0 sandwiches are machine exact on all four insertion channels; on the
  double-bath GF both routes share the same δt-flat budget (~2e-2 / 6e-2 at
  t ≤ 0.2) and agree with each other to 2.2e-5.

One structural difference to be aware of: on single-bath vacuum models the
thermo-field fiducial lives in the Kohn–Santoro invariant subspace and its
occupation observable is MACHINE exact under the same sweep, while the
density-matrix route must seed its coherences dynamically from the product ρ₀
(the dense backend is exact here too, thanks to the four-slot initial pairs;
the symmetric backend sat at ~2e-3 at t = 0.3). The two routes agree everywhere
within their shared budget; the crimp itself is documented in the thermo-field
accuracy table.

Costs: multi-sector models run ~9× faster per step than the symmetric backend
(one sweep per step instead of one per charge sector — (K+1)² of them at
finite temperature); single-sector models with bond dimensions in the hundreds
run ~2–6× slower at matched ϵ.
