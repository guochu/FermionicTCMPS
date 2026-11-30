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
# |I_vec⟩ = ⊗_s (Σ_a |a⟩_row|a⟩_col), evaluated per charge sector with the
# plain three-argument DMRG.expectation and normalized by Tr[ρ(t)]. Both ρ₀
# and I_vec are decomposed into definite doubled-chain-charge sectors (raw
# weights kept — |ρ⟩⟩'s norm² is Tr[ρ₀²], not 1); the sector weights are
# conserved by the Liouville evolution, so they stay fixed while the
# components evolve independently (SectorSumState).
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
    liouvillian_mpo(x::Union{SISBD,SIDBD})

FSM MPO of the vectorized Liouvillian L = H⊗I − I⊗Hᵀ on the doubled chain.
L is Hermitian under the Hilbert–Schmidt inner product, so the state evolves
with the plain two-site TDVP (`evolve!`, stepsize = −im·δt); e^{−iLt} preserves
Tr[ρ²] and Tr[ρ] exactly.
"""
liouvillian_mpo(x::Union{SISBD,SIDBD}) =
    _fsm_mpo(dm_chain_spec(x), dm_chain_spec(x).channels; onsite = true)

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
    _dm_diagonal_entries(x, imp_up, imp_down, wfun; imp_all = false)

Per-site channel entries of a pair-diagonal chain vector: per (row, col) pair
the occupations τ sit identically on row and col with weight `wfun(n_k, τ)` on
the row site and unit closing blocks on the col site. The impurity pair
carries the sharp occupations `(imp_up, imp_down)`, or all four when
`imp_all` (the pairing state).
"""
function _dm_diagonal_entries(x::Union{SISBD,SIDBD}, imp_up::Int, imp_down::Int,
                              wfun::Function; imp_all::Bool = false)
    (imp_up in (0, 1) && imp_down in (0, 1)) || throw(ArgumentError("impurity occupations must be 0 or 1"))
    spec = dm_chain_spec(x)
    L = length(spec.kinds)
    imp = spec.imp_site
    rown = Dict{Int,Float64}(r => n for (r, c, n) in _dm_mode_pairs(x))
    τs = ((0, 0), (1, 0), (0, 1), (1, 1))
    imps = imp_all ? collect(τs) : ((imp_up, imp_down),)

    qs = Charge[(0, 0)]
    pairentries = Tuple{Charge,Charge,Charge,Float64}[]
    entries = Vector{Vector{Tuple{Charge,Charge,Charge,Float64}}}(undef, L)
    for i in 1:L
        es = Tuple{Charge,Charge,Charge,Float64}[]
        if i == imp
            # the impurity is a pair like any other: row site opens with the
            # sharp occupations (weight 1), its col site closes via the branch
            # below — on the doubled chain the imp col site follows immediately
            pairentries = Tuple{Charge,Charge,Charge,Float64}[]
            for q in sort(qs), p in imps
                push!(pairentries, (q, p, _add(q, p), 1.0))
            end
            for (qin, p, m, v) in pairentries
                push!(es, (qin, p, m, v))
            end
            qs = sort(unique(_add(m, p) for (qin, p, m, _) in pairentries))
        elseif haskey(rown, i)
            n = rown[i]
            pairentries = Tuple{Charge,Charge,Charge,Float64}[]
            for qin in sort(qs), τ in τs
                v = wfun(n, τ)
                iszero(v) && continue
                push!(pairentries, (qin, τ, _add(qin, τ), v))
            end
            for (qin, τ, m, v) in pairentries
                push!(es, (qin, τ, m, v))
            end
            qs = sort(unique(_add(m, τ) for (qin, τ, m, _) in pairentries))
        else                                     # col site: close the pair
            for (qin, τ, m, v) in pairentries
                push!(es, (m, τ, _add(m, τ), 1.0))
            end
            qs = sort(unique(_add(m, τ) for (qin, τ, m, _) in pairentries))
        end
        entries[i] = es
    end
    return entries
end

"gibbs weight of one mode pair: p_τ = (1−n)^{2−|τ|}·n^{|τ|} — LINEAR thermal
weights, the exact diagonal of the mode's Gibbs state (the thermo-field
fiducial's √p is a purification amplitude and is deliberately NOT used here)"
_gibbs_weight(n::Float64, τ::Charge) = (1 - n)^(2 - τ[1] - τ[2]) * n^(τ[1] + τ[2])

"sector-split a merged pair-diagonal chain vector, keeping RAW sector weights
(norm² of each sector component; their sum is the vector's norm², i.e.
Tr[ρ₀²] for ρ₀ and the config count for the pairing state)"
function _split_dm_state(x, entries; T::Type{<:Number})
    spec = dm_chain_spec(x)
    L = length(spec.kinds)
    lookup = Dict(_sector((q1, q2)) => (q1, q2) for q1 in 0:L for q2 in 0:L)
    ψ = _merge_channels(spec, [_ExpansionChannel(entries, 1.0)]; T)
    ss = _split_sectors(ψ, lookup, T)
    total = real(dot(ψ, ψ))
    return SectorSumState(ss.comps, ss.weights .* total, ss.charges)
end

"""
    rho0_state(x::Union{SISBD,SIDBD}; imp_up=0, imp_down=0, T=ComplexF64) -> SectorSumState

Density-matrix initial state of the sudden protocol, as a vectorized MPS on
the doubled chain: ρ₀ = |imp_up imp_down⟩⟨·| ⊗ ⊗_k [(1−n_k)|0⟩⟨0| + n_k|1⟩⟨1|].
Components carry the doubled-chain total charges (twice a physical
configuration's charge); `weights` are the RAW sector norms so that
Σ_j weights_j = Tr[ρ₀²].
"""
function rho0_state(x::Union{SISBD,SIDBD}; imp_up::Int = 0, imp_down::Int = 0,
                    T::Type{<:Number} = ComplexF64)
    return _split_dm_state(x,
        _dm_diagonal_entries(x, imp_up, imp_down, _gibbs_weight); T)
end

"""
    pairing_state(x::Union{SISBD,SIDBD}; T=ComplexF64) -> SectorSumState

Trace pairing MPS |I_vec⟩ = ⊗_s (Σ_a |a⟩_row |a⟩_col) on the doubled chain:
Tr[X] = ⟨I_vec|X⟩ (plain contraction, the signs live inside X). Components and
raw sector weights mirror `rho0_state`.
"""
function pairing_state(x::Union{SISBD,SIDBD}; T::Type{<:Number} = ComplexF64)
    return _split_dm_state(x,
        _dm_diagonal_entries(x, 0, 0, (n, τ) -> 1.0; imp_all = true); T)
end

# ---------------- readout ----------------

"""
    trace_expectation(op, pair::SectorSumState, rho::SectorSumState) -> ComplexF64

Tr[Oρ] = Σ_j √(μ_j ν_j)·⟨I_j|O|ρ_j⟩ over the charge-matched sector pairs (μ, ν
= the raw sector weights of the pairing and rho states; O must conserve the
doubled-chain charge, as the diagonal readout operators do). `op === nothing`
contracts the identity, giving Tr[ρ].
"""
function trace_expectation(op::Union{Nothing,DMRG.AbstractMPO,DMRG.MPOHamiltonian},
                           pair::SectorSumState, rho::SectorSumState)
    pidx = Dict(q => j for (j, q) in enumerate(pair.charges))
    acc = zero(ComplexF64)
    for (j, q) in enumerate(rho.charges)
        i = get(pidx, q, nothing)
        i === nothing && continue
        c = sqrt(pair.weights[i] * rho.weights[j])
        iszero(c) && continue
        v = op === nothing ? dot(pair.comps[i], rho.comps[j]) :
                             DMRG.expectation(pair.comps[i], op, rho.comps[j])
        acc += c * v
    end
    return acc
end

"""
    dm_observable([op,] x, rho::SectorSumState) -> ComplexF64

⟨O⟩(t) = Tr[Oρ(t)]/Tr[ρ(t)] on the density-matrix route; `op === nothing`
returns Tr[ρ(t)] itself (conserved, = 1). Tr[Oρ] with O = n_dσ / Jσ is real or
imaginary according to the observable's symmetry, exactly as on the
thermo-field route.
"""
function dm_observable(op::Union{Nothing,DMRG.AbstractMPO,DMRG.MPOHamiltonian}, x::Union{SISBD,SIDBD},
                       rho::SectorSumState)
    pair = pairing_state(x)
    tr = trace_expectation(op, pair, rho)
    n = trace_expectation(nothing, pair, rho)
    return tr / n
end
dm_observable(x::Union{SISBD,SIDBD}, rho::SectorSumState) = dm_observable(nothing, x, rho)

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
    return site_operator_mpo(spec.spaces, spec.imp_site, amps)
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
    return _fsm_mpo(spec, selected; onsite = false)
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
    return site_operator_mpo(dm_chain_spec(x).spaces, row, amps)
end
