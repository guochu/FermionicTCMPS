# Sign conventions

The whole package works in a bosonic U₁×U₁ symmetric representation with
explicit Jordan–Wigner bookkeeping (no fermionic grading):

* local basis |0⟩, |↑⟩, |↓⟩, |↑↓⟩ per site with |↑↓⟩ = c̃↑†c̃↓†|0⟩ (up-first
  ordering); the local operators c̃ carry the intra-site JW phases (the
  amplitude tables in `src/siteops.jl`: e.g. a_down maps (1,1)→(1,0) with
  amplitude −1);
* `Charge = (n↑, n↓)` labels sectors; `P = (−1)^n` is the local parity
  (charge (0,0));
* a two-body term c̃_a†c̃_b between chain positions p_a ≠ p_b reads

```
c̃_a† (∏_{min(p) ≤ t < max(p)} P_t) c̃_b ,
```

  i.e. the LEFTMOST endpoint carries the adjacent parity — trailing for a
  creation (c̃†P) and leading for an annihilation (Pc̃) — while the rightmost
  endpoint is bare. These conventions are inherited from GeneralHamiltonians
  `sp_u1u1` and pinned by the dense G2 anchor (`test/g2_dense_anchor.jl`).

These conventions were fixed by the earlier thermo-field construction and are
byte-identical across both routes. On top of them, the density-matrix chain
adds one structural rule:

## Subchain fermions (density-matrix chain)

Doubling every physical site into an interleaved `(row, col)` pair and
mapping the vectorized density matrix onto it requires that the lift of a
row-side operator carries the parity of the ROW subchain prefix ONLY — a
contiguous string would count the col occupations in between and produce
spurious (−1)^{n_col} phases (the lift of c_s⊗I must be independent of the
col configuration). Therefore:

* FSM channels carry a `fam` field (`:full`, `:row`, `:col`). `:full`
  propagates the JW parity on every intermediate site (thermo-field chains,
  the default); `:row`/`:col` propagate the parity on same-family sites only —
  on a doubled chain odd sites are row, even sites are col.
* Endpoint composites follow the standard convention unchanged: the leftmost
  endpoint's parity sits at the endpoint itself, which is always same-family.
* Mechanical insertions (`_apply_dag` on thermo-field chains,
  `_dm_insert` on density-matrix chains) apply the string as explicit factors.
  On the doubled chain the string parity is not readable from any stored
  label, so `_dm_insert` applies the string first as plain diagonal site
  factors — the local parity (−1)^{n↑+n↓} on same-family sites strictly left
  of the insertion — and then mixes the insertion site's physical index with
  the bare amplitude table. The bond data is untouched (the symmetric backend
  additionally shifted every downstream bond charge; the dense backend carries
  no charge labels).

## Local basis order (dense dm chain)

The dense backend (density-matrix route) uses plain 4-dimensional physical
indices. The package carries THREE "four states in a row" conventions; the
first fixes the dense chain, the second the 4×4 OUTPUT matrices, and they
must not be mixed:

| Convention | Order | Where |
|---|---|---|
| dense chain index = 1 + n↑ + 2n↓ | (\|0⟩, \|↑⟩, \|↓⟩, \|↑↓⟩) → 1,2,3,4 | dense chain physical legs; `dense_table` / `_dm_insert` / `_dm_pair_state`; all dense test references (`_occ_of`, `_LOC`) |
| `_fock_order` index = 1 + 2n↑ + n↓ | same tuple, different addressing | the 4×4 matrices returned by `reduceddensitymatrix` / `dm_reduceddensitymatrix` (GTEMPO `FockMatrix` labelling) |
| `convert(Array, ::TensorMap)` sector order | (0,0),(0,1),(1,0),(1,1) as TensorKit orders them | only inside debug probes that densify a symmetric MPS |

The amplitude tables (`_a_up`, `_adag_down`, …) are keyed by CHARGES and are
order-agnostic; `dense_table` converts them to dense matrices in the first
convention.

## Slot alignment (double-bath density-matrix chains)

The FSM MPO tensors are upper-triangular Schur operator matrices over
`[closed, channels…, final]` bond slots. Two invariants govern the per-site
channel lists:

1. **slot alignment** — rows(k) must equal cols(k−1) as ordered lists: an
   opening writes into a column slot and the continuation reads the SAME slot
   from the row side of the next site;
2. **upper triangularity** — a channel propagating THROUGH a site needs
   rowpos ≤ colpos (ideally rowpos = colpos, keeping the propagation on the
   diagonal).

Thermo-field chains have a single kink (the impurity): the left region ends
there and no channel propagates through it. Density-matrix double-bath chains
have TWO kink sites and the left col family closes one site further, so both
kink sites carry the union lists `vcat(right row channels, left col
channels)` — the ordering is forced by the two invariants.
