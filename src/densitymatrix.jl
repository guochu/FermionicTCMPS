# ==============================================================================
# Direct density-matrix route: thermal baths WITHOUT thermo-field doubling.
#
# The bath initial state is the product of per-mode diagonal Gibbs matrices
# ρ_bath = ⊗_k [(1−n_k)|0⟩⟨0| + n_k|1⟩⟨1|] tensored with the sharp impurity
# projector; the total ρ₀ is evolved with the Liouville equation
# i∂_tρ = [H, ρ] under the ORIGINAL star Hamiltonian (no branch structure, no
# auxiliary modes — the couplings are the plain J·V_k).
#
# Representation: every physical site s of the star chain is doubled into an
# interleaved (row, col) pair of sites (doubled site 2s−1 carries the row/ket
# occupation i_s, site 2s the col/bra occupation j_s), so ρ lives as the
# vectorized MPS |ρ⟩⟩ = Σ_{ij} ρ_{ij}|i⟩_row ⊗ |j⟩_col. The pairs are
# interleaved — NOT blocked (all rows, then all cols) — because ρ₀'s row/col
# correlations are per mode: on the interleaved chain ρ₀ is a product with
# bond 2 inside each pair and bond 1 across pairs, while the blocked layout
# would push all of them through one middle bond of size (L+1)² per spin.
#
# Liouville generator: L = H⊗I − I⊗Hᵀ as an FSM MPO. The row family carries
# the star Hamiltonian terms on the row sites (original couplings); the col
# family carries the same topology on the col sites with every local factor
# transposed and negated coefficients. In the local tables the transpose is
# self-paired — c̃ᵀ = c̃† (the intra-site JW phases survive the swap of key
# pairs) and Pᵀ = P — so a transposed endpoint factor flips
# creation/annihilation and swaps the two endpoint composites:
#     bare c̃ ↔ bare c̃†,  c̃†P ↔ Pc̃.
#
# Sign structure (subchain fermions): the interleaving bijection demands that
# the lift of c_s⊗I carries the parity of the ROW subchain prefix only — a
# contiguous JW string would count the col occupations in between and pick up
# spurious (−1)^{n_col} phases. The FSM therefore propagates :row/:col
# channels with the parity on same-family sites and the identity on the other
# family (the `fam` field); endpoint composites follow the standard convention
# unchanged (the leftmost endpoint's parity sits at the endpoint itself, which
# is always same-family). On each family the operators are exact subchain JW
# fermions, so L's matrix elements reproduce i[H, ρ] exactly; this is pinned
# element-wise against a dense Kronecker Liouvillian in
# test/densitymatrix.jl, and end-to-end by exact evolution anchors.
#
# Trace readout: Tr[Oρ(t)] = ⟨I_vec|(O⊗I)|ρ(t)⟩ with the pairing MPS
# |I_vec⟩ = ⊗_s (Σ_a |a⟩_row|a⟩_col). ρ and I_vec are PLAIN DENSE MPS on the
# FiniteMPSAlgorithms backend (FMA.CanonicalMPS): no charge sectors, no sector
# weights — the vectorized thermal bath is a superposition of total-charge
# configurations and a dense bond just superposes them. The raw norm lives in
# the chain's `scaling` field (Tr[ρ₀²] = ‖ρ₀‖² ≠ 1 by construction);
# `trace_expectation` divides it out at the observable level, and Tr[ρ(t)]'s
# deviation from 1 doubles as the charge-drift diagnostic the symmetric
# backend used to guarantee by construction.
# ==============================================================================

"physical site s → its (row, col) sites on the doubled chain (odd = row)"
_dm_pair(s::Int) = (2s - 1, 2s)

"negate every amplitude of an on-site table (the −I⊗Hᵀ family's on-sites)"
_negate_onsite(t::OpTable) = OpTable([Pair(p.first, -p.second) for p in t])

"""
    dm_chain_spec(x::Union{SISBD,SIDBD}) -> ChainSpec

Chain spec of the doubled density-matrix chain: physical site s occupies the
interleaved (row, col) pair `(2s−1, 2s)`. On-site amplitudes: row sites carry
the physical on-site energies, col sites their negates. Channels: the star
hoppings J·V_k on row sites (fam `:row`) and their transposed partners with
negated coefficients on col sites (fam `:col`). The impurity site is its row
site.
"""
function dm_chain_spec(x::SISBD)
    ws = frequencies(x.bath.f)
    vs = spectrumcouplings(x.bath.f)
    K = length(ws)
    L = 2(K + 1)
    spaces = fill(particle_space(), L)
    kinds = fill(:particle, L)
    onsite = Vector{OpTable}(undef, L)
    onsite[1] = _impurity_onsite(x.εd, x.U)
    onsite[2] = _negate_onsite(_impurity_onsite(x.εd, x.U))
    for k in 1:K
        r, c = _dm_pair(k + 1)
        onsite[r] = _branch_onsite(ws[k], 1.0)
        onsite[c] = _negate_onsite(_branch_onsite(ws[k], 1.0))
    end

    # row family (H⊗I): the physical hoppings, coefficients at the closing end
    r_hop_up = FSMChannel(:up_hop, :right, :row, (1, 0),
                          [OpenEnd(1, 1.0, compose(_adag_up, _parity))], CloseEnd[])
    r_hop_dn = FSMChannel(:down_hop, :right, :row, (0, 1),
                          [OpenEnd(1, 1.0, compose(_adag_down, _parity))], CloseEnd[])
    r_hc_up = FSMChannel(:up_hc, :right, :row, (-1, 0),
                         [OpenEnd(1, 1.0, compose(_parity, _a_up))], CloseEnd[])
    r_hc_dn = FSMChannel(:down_hc, :right, :row, (0, -1),
                         [OpenEnd(1, 1.0, compose(_parity, _a_down))], CloseEnd[])
    # col family (−I⊗Hᵀ): transposed endpoint factors, negated coefficients
    c_hop_up = FSMChannel(:up_hop, :right, :col, (-1, 0),
                          [OpenEnd(2, 1.0, compose(_parity, _a_up))], CloseEnd[])
    c_hop_dn = FSMChannel(:down_hop, :right, :col, (0, -1),
                          [OpenEnd(2, 1.0, compose(_parity, _a_down))], CloseEnd[])
    c_hc_up = FSMChannel(:up_hc, :right, :col, (1, 0),
                         [OpenEnd(2, 1.0, compose(_adag_up, _parity))], CloseEnd[])
    c_hc_dn = FSMChannel(:down_hc, :right, :col, (0, 1),
                         [OpenEnd(2, 1.0, compose(_adag_down, _parity))], CloseEnd[])
    for k in 1:K
        r, c = _dm_pair(k + 1)
        push!(r_hop_up.closes, CloseEnd(r, x.J * vs[k], _a_up))
        push!(r_hop_dn.closes, CloseEnd(r, x.J * vs[k], _a_down))
        push!(r_hc_up.closes, CloseEnd(r, x.J * vs[k], _adag_up))
        push!(r_hc_dn.closes, CloseEnd(r, x.J * vs[k], _adag_down))
        push!(c_hop_up.closes, CloseEnd(c, -x.J * vs[k], _adag_up))
        push!(c_hop_dn.closes, CloseEnd(c, -x.J * vs[k], _adag_down))
        push!(c_hc_up.closes, CloseEnd(c, -x.J * vs[k], _a_up))
        push!(c_hc_dn.closes, CloseEnd(c, -x.J * vs[k], _a_down))
    end

    channels = FSMChannel[r_hop_up, r_hop_dn, r_hc_up, r_hc_dn,
                          c_hop_up, c_hop_dn, c_hc_up, c_hc_dn]
    _drop_zero_ends!.(channels)
    return ChainSpec(1, kinds, spaces, onsite, channels)
end

function dm_chain_spec(x::SIDBD)
    wsl = frequencies(x.bathl.f)
    vsl = spectrumcouplings(x.bathl.f)
    wsr = frequencies(x.bathr.f)
    vsr = spectrumcouplings(x.bathr.f)
    Kl, Kr = length(wsl), length(wsr)
    imp_phys = Kl + 1                          # star chain: left bath modes = sites 1..Kl
    L = 2(Kl + 1 + Kr)
    imp = 2imp_phys - 1                       # impurity row site (odd)
    spaces = fill(particle_space(), L)
    kinds = fill(:particle, L)
    onsite = Vector{OpTable}(undef, L)
    for k in 1:Kl
        r, c = _dm_pair(k)
        onsite[r] = _branch_onsite(wsl[k], 1.0)
        onsite[c] = _negate_onsite(_branch_onsite(wsl[k], 1.0))
    end
    onsite[imp] = _impurity_onsite(x.εd, x.U)
    onsite[imp + 1] = _negate_onsite(_impurity_onsite(x.εd, x.U))
    for k in 1:Kr
        r, c = _dm_pair(imp_phys + k)
        onsite[r] = _branch_onsite(wsr[k], 1.0)
        onsite[c] = _negate_onsite(_branch_onsite(wsr[k], 1.0))
    end

    # left bath: coefficient at the opening (bath) end, closes at the impurity
    l_hop_up = FSMChannel(:up_hop, :left, :row, (-1, 0), OpenEnd[],
                          [CloseEnd(imp, 1.0, _adag_up)])
    l_hop_dn = FSMChannel(:down_hop, :left, :row, (0, -1), OpenEnd[],
                          [CloseEnd(imp, 1.0, _adag_down)])
    l_hc_up = FSMChannel(:up_hc, :left, :row, (1, 0), OpenEnd[],
                         [CloseEnd(imp, 1.0, _a_up)])
    l_hc_dn = FSMChannel(:down_hc, :left, :row, (0, 1), OpenEnd[],
                         [CloseEnd(imp, 1.0, _a_down)])
    l_hop_up_c = FSMChannel(:up_hop, :left, :col, (1, 0), OpenEnd[],
                            [CloseEnd(imp + 1, 1.0, _a_up)])
    l_hop_dn_c = FSMChannel(:down_hop, :left, :col, (0, 1), OpenEnd[],
                            [CloseEnd(imp + 1, 1.0, _a_down)])
    l_hc_up_c = FSMChannel(:up_hc, :left, :col, (-1, 0), OpenEnd[],
                           [CloseEnd(imp + 1, 1.0, _adag_up)])
    l_hc_dn_c = FSMChannel(:down_hc, :left, :col, (0, -1), OpenEnd[],
                           [CloseEnd(imp + 1, 1.0, _adag_down)])
    # right bath: coefficient at the closing (bath) end, opens at the impurity
    r_hop_up = FSMChannel(:up_hop, :right, :row, (1, 0),
                          [OpenEnd(imp, 1.0, compose(_adag_up, _parity))], CloseEnd[])
    r_hop_dn = FSMChannel(:down_hop, :right, :row, (0, 1),
                          [OpenEnd(imp, 1.0, compose(_adag_down, _parity))], CloseEnd[])
    r_hc_up = FSMChannel(:up_hc, :right, :row, (-1, 0),
                         [OpenEnd(imp, 1.0, compose(_parity, _a_up))], CloseEnd[])
    r_hc_dn = FSMChannel(:down_hc, :right, :row, (0, -1),
                         [OpenEnd(imp, 1.0, compose(_parity, _a_down))], CloseEnd[])
    r_hop_up_c = FSMChannel(:up_hop, :right, :col, (-1, 0),
                            [OpenEnd(imp + 1, 1.0, compose(_parity, _a_up))], CloseEnd[])
    r_hop_dn_c = FSMChannel(:down_hop, :right, :col, (0, -1),
                            [OpenEnd(imp + 1, 1.0, compose(_parity, _a_down))], CloseEnd[])
    r_hc_up_c = FSMChannel(:up_hc, :right, :col, (1, 0),
                           [OpenEnd(imp + 1, 1.0, compose(_adag_up, _parity))], CloseEnd[])
    r_hc_dn_c = FSMChannel(:down_hc, :right, :col, (0, 1),
                           [OpenEnd(imp + 1, 1.0, compose(_adag_down, _parity))], CloseEnd[])

    for k in 1:Kl
        r, c = _dm_pair(k)
        push!(l_hop_up.opens, OpenEnd(r, x.Jl * vsl[k], compose(_parity, _a_up)))
        push!(l_hop_dn.opens, OpenEnd(r, x.Jl * vsl[k], compose(_parity, _a_down)))
        push!(l_hc_up.opens, OpenEnd(r, x.Jl * vsl[k], compose(_adag_up, _parity)))
        push!(l_hc_dn.opens, OpenEnd(r, x.Jl * vsl[k], compose(_adag_down, _parity)))
        push!(l_hop_up_c.opens, OpenEnd(c, -x.Jl * vsl[k], compose(_adag_up, _parity)))
        push!(l_hop_dn_c.opens, OpenEnd(c, -x.Jl * vsl[k], compose(_adag_down, _parity)))
        push!(l_hc_up_c.opens, OpenEnd(c, -x.Jl * vsl[k], compose(_parity, _a_up)))
        push!(l_hc_dn_c.opens, OpenEnd(c, -x.Jl * vsl[k], compose(_parity, _a_down)))
    end
    for k in 1:Kr
        r, c = _dm_pair(imp_phys + k)
        push!(r_hop_up.closes, CloseEnd(r, x.Jr * vsr[k], _a_up))
        push!(r_hop_dn.closes, CloseEnd(r, x.Jr * vsr[k], _a_down))
        push!(r_hc_up.closes, CloseEnd(r, x.Jr * vsr[k], _adag_up))
        push!(r_hc_dn.closes, CloseEnd(r, x.Jr * vsr[k], _adag_down))
        push!(r_hop_up_c.closes, CloseEnd(c, -x.Jr * vsr[k], _adag_up))
        push!(r_hop_dn_c.closes, CloseEnd(c, -x.Jr * vsr[k], _adag_down))
        push!(r_hc_up_c.closes, CloseEnd(c, -x.Jr * vsr[k], _a_up))
        push!(r_hc_dn_c.closes, CloseEnd(c, -x.Jr * vsr[k], _a_down))
    end

    channels = FSMChannel[l_hop_up, l_hop_dn, l_hc_up, l_hc_dn,
                          l_hop_up_c, l_hop_dn_c, l_hc_up_c, l_hc_dn_c,
                          r_hop_up, r_hop_dn, r_hc_up, r_hc_dn,
                          r_hop_up_c, r_hop_dn_c, r_hc_up_c, r_hc_dn_c]
    _drop_zero_ends!.(channels)
    return ChainSpec(imp, kinds, spaces, onsite, channels)
end

"""
    liouvillian_mpo(x::Union{SISBD,SIDBD}) -> FMA.MPOHamiltonian{Float64}

FSM MPO of the vectorized Liouvillian L = H⊗I − I⊗Hᵀ on the doubled chain,
dense-backend (FiniteMPSAlgorithms Schur tensors, bond dimension 10). L is
Hermitian under the Hilbert–Schmidt inner product, so the state evolves with
the plain two-site TDVP (`evolve!`, stepsize = −im·δt); e^{−iLt} preserves
Tr[ρ²] and Tr[ρ] exactly. The sparse generators convert it to a plain
`FMA.MPO` at cache-construction time.
"""
liouvillian_mpo(x::Union{SISBD,SIDBD}) =
    _fsm_mpo_dense(dm_chain_spec(x), dm_chain_spec(x).channels; onsite = true)

# ---------------- initial state ----------------

"(row site, col site, n_k) of every bath mode of the doubled chain"
function _dm_mode_pairs(x::SISBD)
    _, _, _, ns = thermofield_couplings(x.bath)
    [(_dm_pair(k + 1)..., ns[k]) for k in eachindex(ns)]
end
function _dm_mode_pairs(x::SIDBD)
    _, _, _, nsl = thermofield_couplings(x.bathl)
    _, _, _, nsr = thermofield_couplings(x.bathr)
    imp_phys = length(nsl) + 1
    return vcat([(_dm_pair(k)..., nsl[k]) for k in eachindex(nsl)],
                [(_dm_pair(imp_phys + k)..., nsr[k]) for k in eachindex(nsr)])
end

"""
    _dm_pair_state(x, imps, wfun, T)

Pair-product chain state for the dm route: per (row, col) pair the row site
opens the pair's occupation slots with weights `wfun(n_k, τ)` on the diagonal
`A[1, τ, τ]` and the col site closes them with unit blocks. The impurity pair
carries the sharp occupations `imps`; every bath pair allocates ALL FOUR
occupation slots even when their Gibbs weight is zero — the dense analogue of
the KS seeding headroom (with minimal non-zero-weight slots the K=1 vacuum
evolution loses ⟨n_d↑⟩ to ~1e-3; with four slots it is exact to machine
precision). Finalized right-canonical with pure QR — a pure factorization;
the represented norm moves into `scaling`, which `dot`/`expectation` apply
automatically (no separate `weights`).
"""
function _dm_pair_state(x::Union{SISBD,SIDBD}, imps::Vector{Charge}, wfun::Function,
                        T::Type{<:Number})
    spec = dm_chain_spec(x)
    rown = Dict{Int,Float64}(r => n for (r, c, n) in _dm_mode_pairs(x))
    data = Vector{Array{T,3}}(undef, length(spec.kinds))
    for r in 1:2:length(spec.kinds)
        A = zeros(T, 1, _LOCAL_DIM, _LOCAL_DIM)
        B = zeros(T, _LOCAL_DIM, _LOCAL_DIM, 1)
        τs = (r == spec.imp_site) ? imps : collect(_OCCUPATIONS)
        for τ in τs
            a = _basis_index(τ)
            A[1, a, a] = (r == spec.imp_site) ? one(T) : T(wfun(rown[r], τ))
            B[a, a, 1] = one(T)
        end
        data[r] = A
        data[r + 1] = B
    end
    ψ = FMA.CanonicalMPS(data)
    FMA.rightorth!(ψ; alg = FMA.Orthogonalize(FMA.QR()))   # returns (ψ, err); pure QR
    return ψ
end

"gibbs weight of one mode pair: p_τ = (1−n)^{2−|τ|}·n^{|τ|} — LINEAR thermal
weights, the exact diagonal of the mode's Gibbs state (the thermo-field
fiducial's √p is a purification amplitude and is deliberately NOT used here)"
_gibbs_weight(n::Float64, τ::Charge) = (1 - n)^(2 - τ[1] - τ[2]) * n^(τ[1] + τ[2])

"""
    rho0_state(x::Union{SISBD,SIDBD}; imp_up=0, imp_down=0, T=ComplexF64) -> FMA.CanonicalMPS

Density-matrix initial state of the sudden protocol, as a DENSE vectorized MPS
on the doubled chain (FiniteMPSAlgorithms backend):
ρ₀ = |imp_up imp_down⟩⟨·| ⊗ ⊗_k [(1−n_k)|0⟩⟨0| + n_k|1⟩⟨1|]. The state is a
superposition of all bath configurations — the dense bond superposes them, so
there are no sectors and no sector weights. The raw norm (‖ρ₀‖² = Tr[ρ₀²])
lives in `scaling`; `trace_expectation`/`dm_observable` normalize it out.
"""
function rho0_state(x::Union{SISBD,SIDBD}; imp_up::Int = 0, imp_down::Int = 0,
                    T::Type{<:Number} = ComplexF64)
    (imp_up in (0, 1) && imp_down in (0, 1)) || throw(ArgumentError("impurity occupations must be 0 or 1"))
    return _dm_pair_state(x, Charge[(imp_up, imp_down)], _gibbs_weight, T)
end

"""
    pairing_state(x::Union{SISBD,SIDBD}; T=ComplexF64) -> FMA.CanonicalMPS

Trace pairing MPS |I_vec⟩ = ⊗_s (Σ_a |a⟩_row |a⟩_col) on the doubled chain:
Tr[X] = ⟨I_vec|X⟩ (plain contraction, the signs live inside X). Same pair-product
construction as `rho0_state` with unit pair weights.
"""
function pairing_state(x::Union{SISBD,SIDBD}; T::Type{<:Number} = ComplexF64)
    return _dm_pair_state(x, collect(_OCCUPATIONS), (_, _) -> 1.0, T)
end

# ---------------- readout ----------------

"""
    trace_expectation(op, pair::FMA.CanonicalMPS, rho::FMA.CanonicalMPS) -> ComplexF64

Tr[Oρ] = ⟨I_vec|(O⊗I)|ρ⟩ as a plain dense three-chain contraction; `op === nothing`
contracts the identity, giving Tr[ρ]. The states' raw `scaling` norms enter the
contraction exactly as represented (no sector pairing any more — the dense
superposition IS the weighted sector sum).
"""
function trace_expectation(op::Union{Nothing,FMA.AbstractMPO,FMA.MPOHamiltonian},
                           pair::FMA.CanonicalMPS, rho::FMA.CanonicalMPS)
    return op === nothing ? FMA.dot(pair, rho) : FMA.expectation(pair, op, rho)
end

"""
    dm_observable([op,] x, rho::FMA.CanonicalMPS) -> ComplexF64

⟨O⟩(t) = Tr[Oρ(t)]/Tr[ρ(t)] on the density-matrix route; `op === nothing`
returns Tr[ρ(t)] itself (conserved, = 1). Tr[Oρ] with O = n_dσ / Jσ is real or
imaginary according to the observable's symmetry, exactly as on the
thermo-field route.
"""
function dm_observable(op::Union{Nothing,FMA.AbstractMPO,FMA.MPOHamiltonian}, x::Union{SISBD,SIDBD},
                       rho::FMA.CanonicalMPS)
    pair = pairing_state(x)
    tr = trace_expectation(op, pair, rho)
    n = trace_expectation(nothing, pair, rho)
    return tr / n
end
dm_observable(x::Union{SISBD,SIDBD}, rho::FMA.CanonicalMPS) = dm_observable(nothing, x, rho)

"""
    dm_occupation_op(x::Union{SISBD,SIDBD}; spin=:up)

Tr[Oρ] readout MPO for the impurity number n_{dσ}: the number operator at the
impurity ROW site of the doubled chain (the col side stays identity, closing
the trace).
"""
function dm_occupation_op(x::Union{SISBD,SIDBD}; spin::Symbol = :up)
    (spin === :up || spin === :down) || throw(ArgumentError("spin must be :up or :down"))
    spec = dm_chain_spec(x)
    amps = spin === :up ? _n_up : _n_down
    return site_operator_dense(spec, spec.imp_site, amps)
end

"""
    dm_current_op(x::Union{SISBD,SIDBD}; spin=:both)

Tr[Jρ] readout MPO: the row-family one-direction current Σ_k J·V_k c†_k c_d of
the star chain (same convention as `current_op`; the physical current is
J(t) = 2·Im Tr[Jρ(t)]).
"""
function dm_current_op(x::Union{SISBD,SIDBD}; spin::Symbol = :both)
    spec = dm_chain_spec(x)
    selected = filter(spec.channels) do c
        spinok = spin === :both || (spin === :up && c.name === :up_hc) ||
                 (spin === :down && c.name === :down_hc)
        spinok && c.fam === :row
    end
    isempty(selected) && throw(ArgumentError("no current channels selected for spin = $spin"))
    return _fsm_mpo_dense(spec, selected; onsite = false)
end

"""
    dm_bath_occupation_op(x, k; spin=:up)

Tr[Oρ] readout MPO for the number operator of bath mode `k` (1-based, left
bath modes first, then right), on its row site — used to verify that ρ₀
carries the thermal occupations.
"""
function dm_bath_occupation_op(x::Union{SISBD,SIDBD}, k::Int; spin::Symbol = :up)
    (spin === :up || spin === :down) || throw(ArgumentError("spin must be :up or :down"))
    pairs = _dm_mode_pairs(x)
    (1 <= k <= length(pairs)) || throw(ArgumentError("bath mode index out of range"))
    row = first(pairs[k])
    amps = spin === :up ? _n_up : _n_down
    return site_operator_dense(dm_chain_spec(x), row, amps)
end

"""
    dm_reduceddensitymatrix(x, rho::FMA.CanonicalMPS) -> Matrix{ComplexF64}

Impurity reduced density matrix on the density-matrix route, Tr_bath[ρ̂]/Tr[ρ̂],
as a 4×4 matrix in the GTEMPO `FockMatrix` occupation labelling (row/col index
= 1 + 2·n↑ + n↓ over (|0⟩, |↑⟩, |↓⟩, |↑↓⟩)). Diagonal by construction, exactly
as on the thermo-field route: the doubled chain conserves (N↑, N↓), so an
off-diagonal element would pair two configurations of different total charge.
The four diagonal entries are the projector expectations
⟨I_vec|(E_a ⊗ I)|ρ̂⟩/Tr[ρ̂] via `trace_expectation`, with E_a at the impurity
row site (the col side stays identity and closes the trace).
"""
function dm_reduceddensitymatrix(x::Union{SISBD,SIDBD}, rho::FMA.CanonicalMPS)
    spec = dm_chain_spec(x)
    pair = pairing_state(x)
    n = trace_expectation(nothing, pair, rho)     # Tr[ρ̂] — conserved, = 1
    ρ = zeros(ComplexF64, 4, 4)
    for (a, q) in enumerate(_fock_order)
        op = site_operator_dense(spec, spec.imp_site, table((q, q) => 1.0))
        ρ[a, a] = trace_expectation(op, pair, rho) / n
    end
    return ρ
end

# ---------------- Green's functions ----------------

"""
    _dm_insert(x, ψ::FMA.CanonicalMPS, side::Symbol, spin::Symbol) -> FMA.CanonicalMPS

Mechanically apply an impurity subchain operator to a doubled-chain MPS:
`side = :row` inserts the row-subchain creator c̃†_{dσ} at the impurity row
site, `side = :col` the col-subchain annihilator c̃_{dσ} at the impurity col
site — exactly the operators the GF sandwiches need (G^> inserts d† on the
row side of ρ0, G^< inserts d on the col side, and the G^< bra re-inserts d†
on the row side of the pairing state).

Sign structure (dense backend): the subchain string — parities (−1)^{n↑+n↓} on
the SAME-FAMILY sites strictly left of the insertion site — is applied first,
as plain diagonal site factors (a contiguous JW string would count the other
family's occupations in between and pick up spurious (−1)^{n} phases). The
insertion site then mixes its physical index with the bare table amplitude.
The bond data is untouched (the original sector version additionally shifted
every downstream bond charge — the dense bond carries no charge labels).
Real-valued input states are complexified first; the site arrays are replaced
whole (never mutated in place) so the input chain stays intact. No re-gauging
afterwards — the cache constructor resets the gauge, exactly as on the
thermo-field route.
"""
function _dm_insert(x::Union{SISBD,SIDBD}, ψ::FMA.CanonicalMPS, side::Symbol, spin::Symbol)
    (side === :row || side === :col) || throw(ArgumentError("side must be :row or :col"))
    (spin === :up || spin === :down) || throw(ArgumentError("spin must be :up or :down"))
    spec = dm_chain_spec(x)
    site = side === :row ? spec.imp_site : spec.imp_site + 1
    tbl = side === :row ? (spin === :up ? _adag_up : _adag_down) :
          (spin === :up ? _a_up : _a_down)
    φ = copy(ψ)
    scalartype(ψ) <: Complex || (φ = complex(φ))
    FMA.unset_svectors!(φ)                       # the site surgery voids the bond Schmidt data
    for k in 1:(site - 1)                        # subchain string: same-family sites strictly left
        (side === :row ? isodd(k) : iseven(k)) || continue
        φ[k] = φ[k] .* reshape(_LOCAL_PARITY, 1, _LOCAL_DIM, 1)
    end
    M = dense_table(ComplexF64, tbl)
    A = φ[site]
    B = zeros(ComplexF64, size(A))
    for po in 1:_LOCAL_DIM, pi in 1:_LOCAL_DIM
        iszero(M[po, pi]) || (B[:, po, :] .+= M[po, pi] .* A[:, pi, :])
    end
    φ[site] = B
    return φ
end

"""
    dm_gf_greater_lesser_t(x, times; imp_up=0, imp_down=0, δt, trunc=dm_default_trunc()) -> (gt, lt)

Spin-summed real-time impurity Green's function of the density-matrix route,
G^>(t) = −i⟨d(t)d†(0)⟩ and G^<(t) = +i⟨d†(0)d(t)⟩, from the exact operator
identities
    G^>(t) = −i ⟨I_vec| d̂_row e^{−iLt} (d̂†_row ρ̂0) ,
    G^<(t) = +i ⟨I_vec| d̂_row e^{−iLt} (d̂_col ρ̂0) ,
with d̂_row/d̂_col the row/col subchain lifts at the impurity pair. Per spin the
surviving channel is picked by the impurity occupation (empty → the G^>
creation channel on the row side; occupied → the G^< annihilation channel on
the col side); its bra is the SAME spin's d† insertion on the pairing state —
a single dense ket/bra pair per channel, no sector pairing or √(μν) weights
(the unnormalized whole-state inner product reproduces the old weighted
sector sum). L annihilates the pairing state, so the sandwich pairs the STATIC
bra with the FORWARD-evolved inserted ket (e^{−iLt}, the same sign as the
state evolution). `times` must be sorted, non-negative and on the δt grid.
The scheme inherits the two-site TDVP seeding drag documented for the
thermo-field route.
"""
function dm_gf_greater_lesser_t(x::Union{SISBD,SIDBD}, times::AbstractVector{<:Real};
                                imp_up::Int = 0, imp_down::Int = 0, δt::Real,
                                trunc::FMA.TruncationScheme = dm_default_trunc())
    steps = round.(Int, times ./ δt)
    all(abs(s * δt - t) ≤ 1e-8 * max(1.0, abs(t)) for (s, t) in zip(steps, times)) ||
        throw(ArgumentError("times must lie on the δt grid"))
    (issorted(times) && first(times) ≥ 0) || throw(ArgumentError("times must be sorted and non-negative"))

    h = FMA.MPO(liouvillian_mpo(x))       # densify the Schur blocks once, up front
    ρ0 = rho0_state(x; imp_up, imp_down)
    pair = pairing_state(x)
    alg = FMA.TDVP2(stepsize = -im * δt, trunc = trunc, ishermitian = true, verbosity = 0)

    # GF channels: per spin, the surviving insertion — ket = inserted ρ0,
    # bra = row d†-inserted pairing state (STATIC; L annihilates it)
    ket = FMA.CanonicalMPS[]
    bra = FMA.CanonicalMPS[]
    kind = Symbol[]
    for spin in (:up, :down)
        occ = spin === :up ? imp_up : imp_down
        side = occ == 0 ? :row : :col     # empty impurity spin → G^>; occupied → G^<
        push!(ket, _dm_insert(x, ρ0, side, spin))
        push!(bra, _dm_insert(x, pair, :row, spin))
        push!(kind, occ == 0 ? :gt : :lt)
    end
    gt = zeros(ComplexF64, length(times))
    lt = zeros(ComplexF64, length(times))
    isempty(ket) && return gt, lt

    # evolve every inserted ket forward in lockstep; read the static bra against it
    caches = [FMA.DMRGCache(k, h) for k in ket]
    prev = 0
    for (i, n) in enumerate(steps)
        for _ in (prev + 1):n
            foreach(c -> FMA.sweep!(c, alg), caches)
        end
        prev = n
        for (ci, ch) in enumerate(kind)
            v = FMA.dot(bra[ci], caches[ci].ket)
            if ch === :gt
                gt[i] += -im * v
            else
                lt[i] += im * v
            end
        end
    end
    return gt, lt
end
