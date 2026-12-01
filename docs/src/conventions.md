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
  On the doubled chain the string parity is NOT readable from the bond charge
  (one ql sector mixes row/col distributions), so `_dm_insert` applies the
  string first as plain diagonal site factors — per fusion tree
  (−1)^{|phys charge|} — and then inserts the bare table with the downstream
  charge shift.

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
