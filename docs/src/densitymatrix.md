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
[`liouvillian_mpo`](@ref), and the evolution is the plain [`evolve!`](@ref).
The pairing state [`pairing_state`](@ref) is the trace bra.

Traces are read out against the identity-pairing MPS per charge sector, with
RAW sector weights (their sum is Tr[ρ₀²], conserved exactly because
e^{−iLt} is unitary on every sector component): [`trace_expectation`](@ref)
for the raw sandwich, [`dm_observable`](@ref) for the normalized
Tr[Oρ]/Tr[ρ], and the readout MPOs [`dm_occupation_op`](@ref),
[`dm_current_op`](@ref), [`dm_bath_occupation_op`](@ref).

## Green's functions

[`dm_gf_greater_lesser_t`](@ref) implements the identities behind the sandwich,

```
G^>(t) = −i ⟨I_vec| d̂_row e^{−iLt} (d̂†_row ρ̂0),
G^<(t) = +i ⟨I_vec| d̂_row e^{−iLt} (d̂_col ρ̂0),
```

hold because L annihilates the pairing state (Tr[Hρ] − Tr[ρH] = 0): the bras
are static and only the inserted states evolve — with the PLAIN forward
Liouville sign. The insertions are mechanical surgeries (`_dm_insert`); their
subchain strings are applied as plain diagonal site factors on same-family
sites left of the insertion, since on the doubled chain the string parity is
NOT readable from the bond charge (one ql sector mixes row/col
distributions).

## Measured accuracy

Dense star-chain references (`test/densitymatrix.jl`):

* the Liouville MPO is element-wise **machine zero** against the dense
  Kronecker Liouvillian in the interleaved convention (SISBD + SIDBD, 300
  charge-admissible pairs each, on-site/row/col/full families split);
* ρ₀ thermal data exact (trace = 1, impurity occupations exact, per-mode
  thermal occupations to 7 digits, Tr[ρ₀²] analytic);
* Tr[ρ(t)] drifts at **second order** in δt (3.8e-3 → 9.4e-4 → 2.4e-4 for
  δt = 0.1/0.05/0.025 at t = 0.4);
* the evolution residual is the same two-site TDVP seeding crimp as the
  thermo-field route: at matched settings both routes agree to ~1e-3 (K = 2)
  and sit at n-error 1e-2-level at K = 3 (current channel ~5e-2); D = 512 is
  bit-identical to D = 256, i.e. it is not a truncation effect;
* Green's functions: G^< is machine exact on single-bath vacuum (1e-15 — the
  col-inserted state's evolution stays exactly representable), G^> carries the
  2.5e-4 seeding drag; on the double-bath GF both routes share the same
  δt-flat budget (~2e-2 / 6e-2 at t ≤ 0.2) and agree with each other to
  ≤ 2e-3.

One structural difference to be aware of: on single-bath vacuum models the
thermo-field fiducial lives in the Kohn–Santoro invariant subspace and its
occupation observable is MACHINE exact under the same sweep, while the
density-matrix route must seed its coherences dynamically from the product ρ₀
(~2e-3 at t = 0.3, linear in t and in δt). The two routes agree everywhere
within their shared budget; the crimp itself is documented in the
thermo-field accuracy table.
