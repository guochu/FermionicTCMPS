# ==============================================================================
# FSM MPO construction.
#
# Per chain site the MPO tensor is a Schur (upper triangular) operator matrix over
# the bond slots [closed, channel 1 …, channel n, final]:
#
#       1   openings   on-site
#       0   P-lifts    closings
#       0   0          1
#
# Coefficients are always placed at the NON-SHARED end (the impurity is shared by
# all hopping terms): right-bath channels carry them in the closing entries,
# left-bath channels in the opening entries. Every bond slot is a one-dimensional
# single-charge space (channels carry the charge of their opening operator), so
# the bond dimension is constant along the chain (vacuum + channels + final = 6
# for single and double bath alike). The Schur tensors are assembled with fully
# explicit slot spaces — no inference and no `isid` scalarization, so charged
# slots keep their charges uniformly along the chain.
# ==============================================================================

"""
    mpo(x::Union{SISBD,SIDBD}) -> DMRG.MPOHamiltonian

Finite-state-machine MPO of the thermo-field chain Hamiltonian, constructed
channel-wise and stored as `DMRG.SchurMPOTensor`s.
"""
mpo(x::Union{SISBD,SIDBD}) = _fsm_mpo(chain_spec(x), chain_spec(x).channels; onsite = true)

_split(channels::Vector{FSMChannel}) =
    (filter(c -> c.side === :left, channels), filter(c -> c.side === :right, channels))

# a site's rows carry channels reaching leftward of it, its columns channels
# reaching rightward; single-bath models have only :right channels, so their
# impurity rows are padded with the :right family (the extra slots stay dead).
#
# Slot-alignment invariant: rows(k) must equal cols(k−1) as ordered lists — an
# opening writes into a column slot and the continuation reads the SAME slot
# from the row side of the next site — AND the Schur tensors are upper
# triangular, so a channel propagating THROUGH a site needs rowpos ≤ colpos
# (ideally rowpos = colpos, keeping the propagation on the diagonal). Thermo-
# field chains: the left region ends at the impurity (its channels close
# there), so one boundary site suffices and no channel propagates through it.
# Density-matrix chains have TWO kink sites: the left COL family closes one
# site further (the imp col site) and PROPAGATES THROUGH the imp row site, so
# both kink sites carry the union list vcat(right row channels, left col
# channels) — the left col channels keep their left-list slot positions
# (diagonal propagation on both kink sites), the right row channels slot ahead
# of them.
function _dm_families(channels::Vector{FSMChannel})
    left, right = _split(channels)
    return vcat(filter(c -> c.fam === :row, right), filter(c -> c.fam === :col, left))
end

function _row_channels(spec::ChainSpec, channels::Vector{FSMChannel}, k::Int)
    left, right = _split(channels)
    isempty(left) && return right
    if any(c -> c.fam !== :full, channels)
        k > spec.imp_site + 1 && return right
        k == spec.imp_site + 1 && return _dm_families(channels)
        return left
    end
    (k > spec.imp_site) && return right
    return left
end
function _col_channels(spec::ChainSpec, channels::Vector{FSMChannel}, k::Int)
    left, right = _split(channels)
    isempty(left) && return right
    if any(c -> c.fam !== :full, channels)
        k > spec.imp_site && return right
        k == spec.imp_site && return _dm_families(channels)
        return left
    end
    (k < spec.imp_site) && return left
    return right
end

"""
    _schur_tensor([T=Float64], mat, row_charges, col_charges, pspace)

Assemble a `DMRG.SchurMPOTensor` from a `Matrix{Any}` of scalars/tensors plus the
explicit per-slot charge lists.
"""
function _schur_tensor(::Type{T}, mat::Matrix{Any},
                       row_charges::Vector{Charge}, col_charges::Vector{Charge},
                       pspace::S) where {T<:Number, S<:ElementarySpace}
    M = mpotensortype(S, T)
    nr, nc = size(mat)
    (length(row_charges) == nr && length(col_charges) == nc) ||
        throw(DimensionMismatch("slot charge lists must match the matrix size"))
    Os = Matrix{Union{M,T}}(undef, nr, nc)
    for i in 1:nr, j in 1:nc
        e = mat[i, j]
        if e isa AbstractTensorMap
            Os[i, j] = convert(M, e)
        elseif e isa Number
            Os[i, j] = convert(T, e)
        else
            throw(ArgumentError("entries must be tensors or numbers"))
        end
    end
    leftspaces = S[slot_space(q) for q in row_charges]
    rightspaces = S[slot_space(q) for q in col_charges]
    return SchurMPOTensor{S,M,T}(Os, leftspaces, rightspaces, pspace)
end

function _fsm_mpo(spec::ChainSpec, channels::Vector{FSMChannel}; onsite::Bool, T::Type = Float64)
    L = length(spec.kinds)
    boundary = _boundary_channels(channels)
    ws = Vector{Any}(undef, L)
    for k in 1:L
        row_ch = (k == 1) ? boundary : _row_channels(spec, channels, k)
        col_ch = (k == L) ? boundary : _col_channels(spec, channels, k)
        ws[k] = _site_tensor(spec, k, row_ch, col_ch, onsite, T)
    end
    return SchurMPO([w for w in ws])
end

# MPOHamiltonian requires the first tensor's left slots to equal the last tensor's
# right slots; double-bath models get the union of both families there (the foreign
# slots stay dead).
function _boundary_channels(channels::Vector{FSMChannel})
    left, right = _split(channels)
    (isempty(left) || isempty(right)) && return isempty(left) ? right : left
    return vcat(left, right)
end

"propagate a channel through site k iff it opened strictly left of k and can still close to its right"
_should_propagate(c::FSMChannel, k::Int) =
    (c.opens[1].site < k) && any(cl.site > k for cl in c.closes)

"propagation operator of a channel through site k: the JW parity for :full
channels (single-family chains). Density-matrix chains double every physical
site into a (row, col) pair (odd doubled sites = row); :row/:col channels are
subchain fermions, so the parity only counts same-family occupations — the
other family's sites carry the identity. Endpoint composites follow the
standard convention unchanged (the leftmost endpoint's parity sits at the
endpoint itself, which is always same-family)."
function _propagation_op(c::FSMChannel, k::Int)
    c.fam === :full && return _parity
    return isodd(k) == (c.fam === :row) ? _parity : _id_table
end

"""
    _site_blocks(spec, k, row_ch, col_ch, onsite)

Logical block matrix of MPO site `k`: `nothing` = structurally zero, `true` = the
unit Schur corner, otherwise an OpTable. Slot layout (rows = incoming channel
slots, columns = outgoing): `[1,1]` the vacuum identity, `[1,nc]` the on-site
term, `[1, j+1]` the openings of column channel `j`, `[j+1, j+1]` its
propagation, `[j+1, nc]` the closing of row channel `j`, `[nr,nc]` the final
identity. Both renderers (symmetric `_site_tensor`, dense `_dense_schur_tensor`)
consume this; the slot POSITIONS carry all the structure, which is why the
upper-triangular and slot-alignment invariants hold for both backends alike.
"""
function _site_blocks(spec::ChainSpec, k::Int, row_ch::Vector{FSMChannel},
                      col_ch::Vector{FSMChannel}, onsite::Bool)
    nr, nc = length(row_ch) + 2, length(col_ch) + 2
    blocks = Matrix{Any}(nothing, nr, nc)
    blocks[1, 1] = true
    blocks[nr, nc] = true
    if onsite && !isempty(spec.onsite[k])
        blocks[1, nc] = spec.onsite[k]
    end
    for (j, c) in enumerate(col_ch)
        for o in c.opens
            (o.site == k) && (blocks[1, j + 1] = scale(o.amps, o.coef))
        end
        _should_propagate(c, k) && (blocks[j + 1, j + 1] = _propagation_op(c, k))
    end
    for (j, c) in enumerate(row_ch), cl in c.closes
        (cl.site == k) && (blocks[j + 1, nc] = scale(cl.amps, cl.coef))
    end
    return blocks
end

function _site_tensor(spec::ChainSpec, k::Int, row_ch::Vector{FSMChannel}, col_ch::Vector{FSMChannel},
                      onsite::Bool, ::Type{T}) where {T<:Number}
    blocks = _site_blocks(spec, k, row_ch, col_ch, onsite)
    ps = spec.spaces[k]
    row_charges = vcat([SLOT_CLOSED], [c.charge for c in row_ch], [SLOT_FINAL])
    col_charges = vcat([SLOT_CLOSED], [c.charge for c in col_ch], [SLOT_FINAL])
    mat = Matrix{Any}(undef, size(blocks))
    for i in axes(blocks, 1), j in axes(blocks, 2)
        b = blocks[i, j]
        mat[i, j] = b === nothing ? zero(T) :
                    b === true ? one(T) : entry_tensor(T, row_charges[i], col_charges[j], ps, b)
    end
    return _schur_tensor(T, mat, row_charges, col_charges, ps)
end

"dense render of a site's logical block matrix: every OpTable becomes a dense
4×4 local operator, `true` corners become scalar units, `nothing` stays missing"
function _dense_schur_tensor(::Type{T}, blocks::Matrix{Any}) where {T<:Number}
    W = Matrix{Any}(missing, size(blocks))
    for i in axes(blocks, 1), j in axes(blocks, 2)
        b = blocks[i, j]
        b === nothing && continue
        W[i, j] = b === true ? one(T) : dense_table(T, b)
    end
    return FMA.SchurMPOTensor{T}(W, _LOCAL_DIM)
end

"""
    _fsm_mpo_dense(spec, channels; onsite, T=Float64) -> FMA.MPOHamiltonian

Dense-backend twin of `_fsm_mpo`: same finite-state-machine channel layout, same
slot alignment, rendered into `FMA.SchurMPOTensor`s (bond dimension = channels+2,
physical dimension 4 per site).
"""
function _fsm_mpo_dense(spec::ChainSpec, channels::Vector{FSMChannel};
                        onsite::Bool, T::Type = Float64)
    L = length(spec.kinds)
    boundary = _boundary_channels(channels)
    ws = Vector{FMA.SchurMPOTensor{T}}(undef, L)     # concrete eltype: FMA.MPOHamiltonian rejects Vector{Any}
    for k in 1:L
        row_ch = (k == 1) ? boundary : _row_channels(spec, channels, k)
        col_ch = (k == L) ? boundary : _col_channels(spec, channels, k)
        ws[k] = _dense_schur_tensor(T, _site_blocks(spec, k, row_ch, col_ch, onsite))
    end
    return FMA.MPOHamiltonian(ws)
end

"""
    site_operator_dense([T=Float64], spec, position, amps) -> FMA.MPO

Bond-dimension-1 dense MPO with the single-site operator `amps` inserted at
`position` (the dm route's occupation / bath-occupation / projector readouts).
"""
site_operator_dense(::Type{T}, spec::ChainSpec, position::Int, amps::OpTable) where {T<:Number} =
    FMA.prodmpo(T, fill(_LOCAL_DIM, length(spec.kinds)), position, dense_table(T, amps))
site_operator_dense(spec::ChainSpec, position::Int, amps::OpTable) =
    site_operator_dense(Float64, spec, position, amps)

const _id_table = table(
    (P_VAC, P_VAC) => 1.0,
    (P_UP, P_UP) => 1.0,
    (P_DOWN, P_DOWN) => 1.0,
    (P_FULL, P_FULL) => 1.0,
)

"""
    site_operator_mpo([T=Float64], spaces, position, amps)

Identity MPO with the single-site operator `amps` inserted at `position`. The two
slots are [closed (charge 0), inserted (charge = q_out − q_in of the operator)], so
charge-changing insertions (e.g. Green's function operators) contract cleanly
between states whose total charges differ by exactly that operator charge.
"""
function site_operator_mpo(::Type{T}, spaces::Vector{<:ElementarySpace}, position::Int, amps::OpTable) where {T<:Number}
    deltas = Charge[_add(p.first[1], (-p.first[2][1], -p.first[2][2])) for p in amps]
    isempty(deltas) && throw(ArgumentError("empty operator table"))
    all(==(deltas[1]), deltas) || throw(ArgumentError("operator table is not charge-pure"))
    q_op = deltas[1]

    ws = Vector{Any}(undef, length(spaces))
    for k in eachindex(spaces)
        mat = Matrix{Any}(undef, 2, 2)
        fill!(mat, zero(T))
        mat[1, 1] = one(T)
        mat[2, 2] = entry_tensor(T, q_op, q_op, spaces[k], _id_table)
        (k == position) && (mat[1, 2] = entry_tensor(T, SLOT_CLOSED, q_op, spaces[k], amps))
        ws[k] = _schur_tensor(T, mat, [SLOT_CLOSED, q_op], [SLOT_CLOSED, q_op], spaces[k])
    end
    return SchurMPO([w for w in ws])
end
site_operator_mpo(spaces::Vector{<:ElementarySpace}, position::Int, amps::OpTable) =
    site_operator_mpo(Float64, spaces, position, amps)
