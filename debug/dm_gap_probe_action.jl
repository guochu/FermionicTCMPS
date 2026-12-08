# Action-level probe: which machinery deviates from the dense Liouvillian?
#
# For basis states on the K=1 doubled chain ([imp_row, imp_col, bath_row, bath_col])
# compare, element by element:
#   (a) dense interleaved L  (the trusted anchor convention),
#   (b) DMRG.expectation(bra, Lmpo, ket)   (element-anchor machinery),
#   (c) the engine path: ExactCache environments + ac_prime on the ExactMPS center.
using FermionicTCMPS
using DMRG
using TensorKit
using ImpurityModelBase: discretefermionicbath
using LinearAlgebra

Γ = 0.1
V = sqrt((2 / (pi * Γ)) * 0.2)
x = SISBD(discretefermionicbath([0.0], [V]; β = 10.0, μ = 0.0); U = 0.0, εd = 0.0, J = 1.0)
spec = FermionicTCMPS.dm_chain_spec(x)
L = length(spec.kinds)
println("doubled sites: ", L)

# ---------- dense reference (same helpers as test/densitymatrix.jl) ----------
function _dense_star_hamiltonian(ws, coupl; imp = 1, εd = 0.0, U = 0.0)
    K = length(ws); Lp = K + 1
    _kron3(A, B, C) = kron(A, B, C)
    _suffix_id(n) = Matrix(1.0 * I, 4^n, 4^n)
    par = Diagonal([1.0, -1.0, -1.0, 1.0])
    cup = zeros(4, 4); cdn = zeros(4, 4)
    cup[1, 2] = 1.0; cdn[1, 3] = 1.0          # |vac⟩→|up⟩, |vac⟩→|dn⟩ (4=up+dn)
    nup = cup' * cup; ndn = cdn' * cdn
    prefixes = Vector{Any}(undef, Lp + 1)
    prefixes[1] = ones(1, 1)
    for s in 1:Lp
        prefixes[s+1] = kron(prefixes[s], par)
    end
    d = 4^Lp
    H = zeros(d, d)
    sitename(M, s) = _kron3(_suffix_id(s - 1), M, _suffix_id(Lp - s))
    H .+= εd .* (sitename(nup, imp) .+ sitename(ndn, imp))
    (U != 0.0) && (H .+= U .* sitename(nup * ndn, imp))
    imp_ops = (_kron3(prefixes[imp], cup, _suffix_id(Lp - imp)),
               _kron3(prefixes[imp], cdn, _suffix_id(Lp - imp)))
    modes = filter(s -> s != imp, 1:Lp)
    for (k, s) in enumerate(modes)
        ops = (_kron3(prefixes[s], cup, _suffix_id(Lp - s)),
               _kron3(prefixes[s], cdn, _suffix_id(Lp - s)))
        H .+= ws[k] .* (ops[1]' * ops[1] .+ ops[2]' * ops[2])
        for σ in 1:2
            H .+= coupl[k] .* (imp_ops[σ]' * ops[σ] .+ ops[σ]' * imp_ops[σ])
        end
    end
    return H
end
function interleave_idx(i, j, Lp)
    dst = 0
    for s in 1:Lp
        di = (i ÷ 4^(Lp - s)) % 4
        dj = (j ÷ 4^(Lp - s)) % 4
        dst = dst * 16 + di * 4 + dj
    end
    return dst
end
function _dense_liouvillian_interleaved(H, Lp)
    n = 4^Lp
    I_n = Matrix(1.0 * I, n, n)
    P = zeros(n * n, n * n)
    for j in 0:(n-1), i in 0:(n-1)
        P[interleave_idx(i, j, Lp) + 1, i * n + j + 1] = 1.0
    end
    return P * (kron(H, I_n) - kron(I_n, transpose(Matrix(H)))) * transpose(P)
end

# ---------- machine helpers ----------
_dm_site_sector(d) = FermionicTCMPS._sector(((d == 1 || d == 3) ? 1 : 0, d >= 2 ? 1 : 0))
function _dm_basis_mps(i, j, Lp)
    secs = []
    for s in 1:Lp
        push!(secs, _dm_site_sector((i ÷ 4^(Lp - s)) % 4))
        push!(secs, _dm_site_sector((j ÷ 4^(Lp - s)) % 4))
    end
    return prodmps(ComplexF64, spec.spaces, secs)
end
function _dm_qtotal(i, j, Lp)
    q = (0, 0)
    for s in 1:Lp
        for d in ((i ÷ 4^(Lp - s)) % 4, (j ÷ 4^(Lp - s)) % 4)
            q = q .+ ((d == 1 || d == 3) ? 1 : 0, d >= 2 ? 1 : 0)
        end
    end
    return q
end
"⟨a|b⟩ via DMRG.expectation with an identity MPO (both sides converted to the
same concrete MPS type)"
function _mps_overlap(a, b)
    I = FermionicTCMPS.site_operator_mpo(ComplexF64, spec.spaces, 1, FermionicTCMPS._id_table)
    a2 = DMRG.MPS(DMRG.ExactMPS(a))
    b2 = DMRG.MPS(DMRG.ExactMPS(b))
    return DMRG.expectation(a2, I, b2)
end

"engine-path element: ⟨bra|L|ket⟩ with ExactCache + ac_prime on the ExactMPS center"
function _engine_element(bra, ket, h)
    env = DMRG.environments(h, DMRG.ExactMPS(ket))
    c = env.state.center
    θp = DMRG.ac_prime(env.state[c], h[c], env.left, env.right)
    ψp = DMRG.MPS(DMRG.ExactMPS([i == c ? θp : env.state[i] for i in 1:length(env.state)],
                                c))
    return _mps_overlap(bra, ψp)
end

# ---------- run the probe ----------
ws = [0.0]; vs = FermionicTCMPS.spectrumcouplings(x.bath.f)
H = _dense_star_hamiltonian(ws, x.J .* vs; εd = x.εd, U = x.U)
Lint = _dense_liouvillian_interleaved(H, 2)
h = liouvillian_mpo(x)

# probe configs: physical sites [imp, bath], base-4 digits d = 2·n_up + n_down
# (0=vac, 1=up, 2=down, 3=full); (row_cfg, col_cfg)
cfg(dr, dc, br_, bc_) = (4 * dr + br_, 4 * dc + bc_)
probes = [
    cfg(1, 0, 0, 0) => cfg(0, 0, 1, 0),      # row hop: imp up → bath up
    cfg(0, 0, 1, 0) => cfg(1, 0, 0, 0),      # row hop reverse
    cfg(0, 1, 0, 0) => cfg(0, 0, 0, 1),      # col hop: imp up → bath up
    cfg(0, 0, 0, 1) => cfg(0, 1, 0, 0),      # col hop reverse
    cfg(1, 1, 0, 0) => cfg(0, 0, 1, 1),      # row hop with col occupied on both
    cfg(1, 0, 0, 1) => cfg(0, 0, 1, 0),      # row hop, col particle elsewhere
    cfg(2, 0, 0, 0) => cfg(0, 0, 2, 0),      # GAP-doc element: row dn hop
    cfg(0, 0, 2, 0) => cfg(2, 0, 0, 0),
    cfg(1, 1, 1, 1) => cfg(1, 1, 1, 1),      # fully occupied diag
    cfg(2, 1, 1, 0) => cfg(1, 0, 2, 1),      # row hop in a busy config
    cfg(3, 0, 0, 0) => cfg(0, 0, 3, 0),      # row full hop (up+dn)
    cfg(0, 3, 0, 0) => cfg(0, 0, 0, 3),      # col full hop
]

println("ket=(row,col) → bra=(row,col):   dense        expectation    engine")
worst = 0.0
for (ket_cfg, bra_cfg) in probes
    (kr, kc) = ket_cfg; (br, bc) = bra_cfg
    ket = _dm_basis_mps(kr, kc, 2)
    bra = _dm_basis_mps(br, bc, 2)
    _dm_qtotal(kr, kc, 2) == _dm_qtotal(br, bc, 2) || continue
    ref = Lint[interleave_idx(br, bc, 2) + 1, interleave_idx(kr, kc, 2) + 1]
    exp1 = DMRG.expectation(bra, h, ket)
    eng = _engine_element(bra, ket, h)
    de = abs(exp1 - ref); dee = abs(eng - ref)
    global worst = max(worst, dee)
    flag = dee > 1e-10 ? "  ← engine off" : (de > 1e-10 ? "  ← expectation off" : "")
    println("ket=($kr,$kc) bra=($br,$bc):  $(round(ref, digits=6))   $(round(real(exp1), digits=6))   $(round(real(eng), digits=6))$flag")
end
println("worst engine deviation: ", worst)
