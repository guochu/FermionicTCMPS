isdefined(Main, :_LOC) || include("anchor_util.jl")

# ==============================================================================
# Density-matrix route (no thermo-field doubling): dense anchors and gates.
#
# The doubled (row, col) chain carries the vectorized ρ as a PLAIN DENSE MPS
# (FiniteMPSAlgorithms backend); the Liouville MPO L = H⊗I − I⊗Hᵀ is pinned
# element-wise against a dense Kronecker Liouvillian in the INTERLEAVED site
# convention (physical site s ↔ doubled pair (2s−1, 2s)), and the evolution
# end-to-end against exact dense ρ(t) = e^{−iHt}ρ₀e^{iHt} on the undoubled
# star chain. The TFD route must reproduce the same physics.
#
# Local basis of the dense chain: index = 1 + n↑ + 2n↓ per site (up-first),
# the convention of _occ_of/_LOC and the GF channel tables.
# ==============================================================================

# ---------- dense star chain helpers (undoubled physical sites) ----------

"star Hamiltonian, mechanical JW: sites [bath modes…, imp, bath modes…] per `imp`
(1-based physical impurity site), coupl[k] = J·V_k of mode k"
function _dense_star_hamiltonian(ws, coupl; imp = 1, εd = 0.0, U = 0.0)
    K = length(ws); L = K + 1
    prefixes = Vector{Any}(undef, L + 1)
    prefixes[1] = ones(1, 1)
    for s in 1:L
        prefixes[s+1] = kron(prefixes[s], _LOC.par)
    end
    d = 4^L
    H = zeros(d, d)
    sitename(M, s) = _kron3(_suffix_id(s - 1), M, _suffix_id(L - s))
    H .+= εd .* (sitename(_LOC.nup, imp) .+ sitename(_LOC.ndn, imp))
    (U != 0.0) && (H .+= U .* sitename(_LOC.nn, imp))
    imp_ops = (_kron3(prefixes[imp], _LOC.cup, _suffix_id(L - imp)),
               _kron3(prefixes[imp], _LOC.cdn, _suffix_id(L - imp)))
    modes = filter(s -> s != imp, 1:L)        # physical sites of the bath modes
    for (k, s) in enumerate(modes)
        ops = (_kron3(prefixes[s], _LOC.cup, _suffix_id(L - s)),
               _kron3(prefixes[s], _LOC.cdn, _suffix_id(L - s)))
        H .+= ws[k] .* (ops[1]' * ops[1] .+ ops[2]' * ops[2])
        for σ in 1:2
            H .+= coupl[k] .* (imp_ops[σ]' * ops[σ] .+ ops[σ]' * imp_ops[σ])
        end
    end
    return H
end

"one-direction star current Σ_k coupl[k]·c†_k c_imp per spin (matches dm_current_op)"
function _dense_star_current(ws, coupl; imp = 1, spin = :up)
    K = length(ws); L = K + 1
    prefixes = Vector{Any}(undef, L + 1)
    prefixes[1] = ones(1, 1)
    for s in 1:L
        prefixes[s+1] = kron(prefixes[s], _LOC.par)
    end
    lo = spin === :up ? _LOC.cup : _LOC.cdn
    imp_op = _kron3(prefixes[imp], lo, _suffix_id(L - imp))
    Jm = zeros(4^L, 4^L)
    for (k, s) in enumerate(filter(s -> s != imp, 1:L))
        op = _kron3(prefixes[s], lo, _suffix_id(L - s))
        Jm .+= coupl[k] .* (op' * imp_op)
    end
    return Jm
end

"flat index of the doubled basis (physical site s ↔ pair (2s−1, 2s), site 1 most significant)"
function interleave_idx(i, j, L)
    dst = 0
    for s in 1:L
        di = (i ÷ 4^(L - s)) % 4
        dj = (j ÷ 4^(L - s)) % 4
        dst = dst * 16 + di * 4 + dj
    end
    return dst
end

"dense interleaved Liouvillian P(H⊗I − I⊗Hᵀ)Pᵀ"
function _dense_liouvillian_interleaved(H, L)
    n = 4^L
    I_n = Matrix(1.0 * I, n, n)
    P = zeros(n * n, n * n)
    for j in 0:(n-1), i in 0:(n-1)
        P[interleave_idx(i, j, L) + 1, i * n + j + 1] = 1.0
    end
    return P * (kron(H, I_n) - kron(I_n, transpose(Matrix(H)))) * transpose(P)
end

"dense diagonal of ρ₀ over the star fock basis (imp sharp at physical site `imp`
+ per-mode Gibbs weights over the remaining sites)"
function _dense_rho0_diag(ns, imp_up, imp_down; imp = 1)
    L = length(ns) + 1
    d = zeros(ComplexF64, 4^L)
    modes = filter(s -> s != imp, 1:L)
    for idx in 1:(4^L)
        occs = _occ_of(L, idx)
        occs[imp] == (imp_up, imp_down) || continue
        p = 1.0
        for (k, s) in enumerate(modes)
            τ = occs[s]
            p *= (1 - ns[k])^(2 - τ[1] - τ[2]) * ns[k]^(τ[1] + τ[2])
        end
        d[idx] = p
    end
    return d
end

"dense ρ(t) = e^{−iHt}ρ₀e^{iHt} on the star chain"
function _dense_star_evolved(H, diag0, t)
    E, V = eigen(Hermitian(Matrix(H)))
    U = V * diagm(exp.(.-im .* E .* t)) * V'
    return U * diagm(diag0) * U'
end

"dense (⟨n_up⟩, ⟨n_down⟩, Tr ρ, Tr[Jρ]) from a star-chain ρ matrix"
function _dense_star_observables(ρ, Jm = nothing; imp = 1)
    L = round(Int, log(4, size(ρ, 1)))
    nup = _kron3(_suffix_id(imp - 1), _LOC.nup, _suffix_id(L - imp))
    ndn = _kron3(_suffix_id(imp - 1), _LOC.ndn, _suffix_id(L - imp))
    n_u = real(sum(diag(nup) .* diag(ρ)))
    n_d = real(sum(diag(ndn) .* diag(ρ)))
    tr = real(sum(diag(ρ)))
    J = Jm === nothing ? nothing : sum(Jm .* transpose(ρ))
    return n_u, n_d, tr, J
end

"doubled-chain dense basis MPS (FiniteMPSAlgorithms): digit = 1 + n↑ + 2n↓ per
site, (row, col) pairs interleaved, site 1 most significant"
function _dm_basis_mps(i, j, L)
    digits = Int[]
    for s in 1:L
        push!(digits, (i ÷ 4^(L - s)) % 4 + 1)
        push!(digits, (j ÷ 4^(L - s)) % 4 + 1)
    end
    return FMA.prodmps(ComplexF64, fill(4, 2L), digits)
end

"single-chain dense basis MPS for the TFD topology (renderer cross-check)"
function _tfd_basis_mps(L, i)
    return FMA.prodmps(ComplexF64, fill(4, L), [(i ÷ 4^(L - s)) % 4 + 1 for s in 1:L])
end

"analytic interleaved ρ₀ vector from its star-chain diagonal"
function _dm_analytic_vec(diag0)
    L = round(Int, log(4, length(diag0)))
    v = zeros(ComplexF64, 16^L)
    for i in 0:(length(diag0) - 1)
        v[interleave_idx(i, i, L) + 1] = diag0[i + 1]
    end
    return v
end

"total doubled-chain charge of a basis configuration (conservation filter)"
function _dm_qtotal(i, j, L)
    q = (0, 0)
    for s in 1:L
        for d in ((i ÷ 4^(L - s)) % 4, (j ÷ 4^(L - s)) % 4)
            q = q .+ ((d == 1 || d == 3) ? 1 : 0, d >= 2 ? 1 : 0)
        end
    end
    return q
end

# ==============================================================================

@testset "DM static: rho0 thermal data" begin
    Random.seed!(20261130)

    ws = [-0.9, 0.5]; fs = [0.35, 0.55]
    x = SISBD(discretefermionicbath(ws, fs; β = 0.8, μ = 0.0); U = 1.7, εd = -0.3, J = 1.1)
    _, _, _, ns = FermionicTCMPS.thermofield_couplings(x.bath)
    ρ = rho0_state(x; imp_up = 1, imp_down = 0)
    pair = pairing_state(x)
    tr = trace_expectation(nothing, pair, ρ)
    @test tr ≈ 1.0 atol = 1e-13
    @test real(dm_observable(x, ρ)) ≈ 1.0 atol = 1e-13
    n_u = dm_observable(dm_occupation_op(x; spin = :up), x, ρ)
    n_d = dm_observable(dm_occupation_op(x; spin = :down), x, ρ)
    @test real(n_u) ≈ 1.0 atol = 1e-13
    @test abs(imag(n_u)) < 1e-12
    @test abs(n_d) < 1e-13
    for k in 1:2
        nk = dm_observable(dm_bath_occupation_op(x, k; spin = :up), x, ρ)
        @test real(nk) ≈ ns[k] atol = 1e-12
        @test abs(imag(nk)) < 1e-12
    end
    J = dm_observable(dm_current_op(x), x, ρ)
    @test abs(J) < 1e-12                                   # no current at t = 0
    # ‖ρ₀‖² = Tr[ρ₀²] = Π_k [(1−n)²+n²]²  (impurity sharp: contributes 1) —
    # the raw norm lives in `scaling` and FMA.dot applies it
    @test real(FMA.dot(ρ, ρ)) ≈ prod(((1 - n)^2 + n^2)^2 for n in ns) atol = 1e-13
    # the represented vector vs the analytic interleaved one — pins the local
    # basis order (1 + n↑ + 2n↓) AND the (row, col) interleave in one go
    diag0 = _dense_rho0_diag(ns, 1, 0)
    @test norm(FMA.todense(ρ) - _dm_analytic_vec(diag0)) < 1e-13
    pairref = zeros(ComplexF64, 16^3)
    for i in 0:63
        pairref[interleave_idx(i, i, 3) + 1] = 1.0
    end
    @test norm(FMA.todense(pair) - pairref) < 1e-13

    # vacuum bath: n ∈ {0,1} — pure product projector, Tr[ρ₀²] = 1
    xv = SISBD(discretefermionicvacuum([-0.9, 0.5], [0.35, 0.55]; μ = 0.0); U = 1.1, εd = 0.2, J = 0.9)
    ρv = rho0_state(xv; imp_up = 0, imp_down = 1)
    pairv = pairing_state(xv)
    @test trace_expectation(nothing, pairv, ρv) ≈ 1.0 atol = 1e-13
    @test real(FMA.dot(ρv, ρv)) ≈ 1.0 atol = 1e-13
    @test real(dm_observable(dm_occupation_op(xv; spin = :down), xv, ρv)) ≈ 1.0 atol = 1e-13
    _, _, _, nsv = FermionicTCMPS.thermofield_couplings(xv.bath)
    for k in 1:2
        @test real(dm_observable(dm_bath_occupation_op(xv, k; spin = :up), xv, ρv)) ≈ nsv[k] atol = 1e-12
    end

    # SIDBD
    xl = discretefermionicbath([-0.8], [0.6]; β = 1.2, μ = 0.0)
    xr = discretefermionicbath([0.7], [0.35]; β = 0.6, μ = 0.1)
    xd = SIDBD(xl, xr; U = 0.8, εd = -0.2, Jl = 1.0, Jr = 1.0)
    ρd = rho0_state(xd; imp_up = 1, imp_down = 1)
    paird = pairing_state(xd)
    @test trace_expectation(nothing, paird, ρd) ≈ 1.0 atol = 1e-13
    @test real(dm_observable(dm_occupation_op(xd; spin = :up), xd, ρd)) ≈ 1.0 atol = 1e-13
    _, _, _, nsl = FermionicTCMPS.thermofield_couplings(xd.bathl)
    _, _, _, nsr = FermionicTCMPS.thermofield_couplings(xd.bathr)
    @test real(dm_observable(dm_bath_occupation_op(xd, 1; spin = :up), xd, ρd)) ≈ nsl[1] atol = 1e-12
    @test real(dm_observable(dm_bath_occupation_op(xd, 2; spin = :up), xd, ρd)) ≈ nsr[1] atol = 1e-12
end

@testset "DM dense anchor: Liouville MPO elements" begin
    Random.seed!(3112026)

    # SISBD: physical chain [imp, b1, b2] → doubled 6 sites
    ws = [-0.9, 0.5]; fs = [0.35, 0.55]
    x = SISBD(discretefermionicbath(ws, fs; β = 0.8, μ = 0.0); U = 1.7, εd = -0.3, J = 1.1)
    vs = FermionicTCMPS.spectrumcouplings(x.bath.f)
    H = _dense_star_hamiltonian(ws, x.J .* vs; εd = x.εd, U = x.U)
    Lint = _dense_liouvillian_interleaved(H, 3)
    @test norm(Lint - Lint') < 1e-12                      # L is Hermitian
    lm = liouvillian_mpo(x)
    n = 4^3
    err = 0.0; errnc = 0.0; nsample = 0
    while nsample < 300
        i = rand(0:(n-1)); j = rand(0:(n-1)); i2 = rand(0:(n-1)); j2 = rand(0:(n-1))
        if _dm_qtotal(i, j, 3) == _dm_qtotal(i2, j2, 3)
            v = FMA.expectation(_dm_basis_mps(i2, j2, 3), lm, _dm_basis_mps(i, j, 3))
            ref = Lint[interleave_idx(i2, j2, 3) + 1, interleave_idx(i, j, 3) + 1]
            err = max(err, abs(v - ref))
            err = max(err, abs(conj(FMA.expectation(_dm_basis_mps(i, j, 3), lm, _dm_basis_mps(i2, j2, 3))) - v))
        else
            # charge-non-conserving pairs: the symmetric backend guaranteed this
            # by tensor type; the dense backend has no sector structure, so the
            # matrix element must be EXACTLY zero — this really tests the MPO
            vnc = FMA.expectation(_dm_basis_mps(i2, j2, 3), lm, _dm_basis_mps(i, j, 3))
            errnc = max(errnc, abs(vnc))
        end
        nsample += 1
    end
    @test err < 1e-12
    @test errnc == 0.0

    # SIDBD: physical chain [bL, imp, bR] → doubled 6 sites
    xl = discretefermionicbath([-0.8], [0.6]; β = 1.2, μ = 0.0)
    xr = discretefermionicbath([0.7], [0.35]; β = 0.6, μ = 0.1)
    xd = SIDBD(xl, xr; U = 0.8, εd = -0.2, Jl = 1.3, Jr = 0.8)
    H = _dense_star_hamiltonian([-0.8, 0.7], [xd.Jl * sqrt(0.6), xd.Jr * sqrt(0.35)]; imp = 2, εd = xd.εd, U = xd.U)
    Lint = _dense_liouvillian_interleaved(H, 3)
    lm = liouvillian_mpo(xd)
    err = 0.0; errnc = 0.0; nsample = 0
    while nsample < 300
        i = rand(0:(n-1)); j = rand(0:(n-1)); i2 = rand(0:(n-1)); j2 = rand(0:(n-1))
        if _dm_qtotal(i, j, 3) == _dm_qtotal(i2, j2, 3)
            v = FMA.expectation(_dm_basis_mps(i2, j2, 3), lm, _dm_basis_mps(i, j, 3))
            ref = Lint[interleave_idx(i2, j2, 3) + 1, interleave_idx(i, j, 3) + 1]
            err = max(err, abs(v - ref))
        else
            vnc = FMA.expectation(_dm_basis_mps(i2, j2, 3), lm, _dm_basis_mps(i, j, 3))
            errnc = max(errnc, abs(vnc))
        end
        nsample += 1
    end
    @test err < 1e-12
    @test errnc == 0.0
end

@testset "DM dense anchor: lossless engine end-to-end" begin
    # The lossless engine on the dense backend: ρ₀ zero-padded to its FULL bond
    # profile (FMA.changebond!) and evolved with truncation-free two-site TDVP2
    # must reproduce e^{−iHt}ρ₀e^{iHt} to machine precision on the per-spin
    # impurity occupation (measured 1e-16..1e-14; the FMA suite pins the same
    # losslessness property of TDVP2 at full bond dimension). The stepsize is
    # NOT irrelevant here (unlike the previous exact exponentiation backend):
    # the δt-independence is what the three K=1 entries pin. Regression anchor
    # for the 2026-12-03 "dm route deviates from ED" investigation — see
    # docs/tutorials/osee/OSEE_DM_GAP.md (the value 0.40835442887407 there is
    # reproduced by this engine).
    Random.seed!(5112026)

    "lossless-evolve ρ₀ (impurity vacuum) to time t, read ⟨n_d↑⟩ per spin"
    function _lossless_n(x, t; δt, D = 64)
        h = liouvillian_mpo(x)
        ρ = rho0_state(x; imp_up = 0, imp_down = 0)
        FMA.changebond!(ρ; D = D, noise = 0)              # zero-pad to the full profile
        evolve!(ρ, h; δt, nsteps = round(Int, t / δt), trunc = FMA.NoTruncation())
        return real(dm_observable(dm_occupation_op(x; spin = :up), x, ρ))
    end

    # K=1 thermal (β=10, n=0.5), U=εd=0 — the Γ=0.1 semicircular minimal model
    # with the correct coupling convention (bath values f = ρ(ω)·Δω, hopping
    # V = √f); per-spin analytic: ⟨n⟩(t) = n·sin²(J·V·t)
    Δω = 0.2
    x1 = SISBD(discretefermionicbath([0.0], [(2 / (pi * 0.1)) * Δω]; β = 10.0, μ = 0.0);
               U = 0.0, εd = 0.0, J = 1.0)
    vs1 = spectrumcouplings(x1.bath.f)
    H1 = Hermitian(_dense_star_hamiltonian([0.0], x1.J .* vs1; εd = x1.εd, U = x1.U))
    diag01 = _dense_rho0_diag([fermidirac(10.0, 0.0, 0.0)], 0, 0)
    for (t, δt) in ((0.25, 0.05), (1.0, 0.05), (1.0, 0.01))
        n_ref = first(_dense_star_observables(_dense_star_evolved(H1, diag01, t)))
        n = _lossless_n(x1, t; δt)
        println("   K=1 t=$t δt=$δt: lossless ⟨n⟩ = ", n, "   dense = ", n_ref,
                "   Δ = ", abs(n - n_ref))
        @test abs(n - n_ref) < 1e-9
    end

    # K=2 (ω=∓0.05, Δω=0.1): the multi-configuration thermal bath, engine exactness carries over
    Δω2 = 0.1
    ρs(ω) = (2 / (pi * 0.1^2)) * sqrt(max(0.1^2 - ω^2, 0.0))
    x2 = SISBD(discretefermionicbath([-0.05, 0.05], [ρs(-0.05) * Δω2, ρs(0.05) * Δω2];
                                     β = 10.0, μ = 0.0); U = 0.0, εd = 0.0, J = 1.0)
    vs2 = spectrumcouplings(x2.bath.f)
    H2 = Hermitian(_dense_star_hamiltonian([-0.05, 0.05], x2.J .* vs2; εd = x2.εd, U = x2.U))
    diag02 = _dense_rho0_diag(fermidirac.(10.0, 0.0, [-0.05, 0.05]), 0, 0)
    for (t, δt) in ((0.25, 0.05), (1.0, 0.05))
        n_ref = first(_dense_star_observables(_dense_star_evolved(H2, diag02, t)))
        n = _lossless_n(x2, t; δt)
        println("   K=2 t=$t δt=$δt: lossless ⟨n⟩ = ", n, "   dense = ", n_ref,
                "   Δ = ", abs(n - n_ref))
        @test abs(n - n_ref) < 1e-9
    end
end

@testset "DM dense anchor: Liouville evolution" begin
    Random.seed!(4112026)

    # SISBD K=2, finite β, impurity (1,0): MPS route vs exact dense evolution
    ws = [-0.9, 0.5]; fs = [0.35, 0.55]
    x = SISBD(discretefermionicbath(ws, fs; β = 0.8, μ = 0.0); U = 1.7, εd = -0.3, J = 1.1)
    _, _, _, ns = FermionicTCMPS.thermofield_couplings(x.bath)
    vs = FermionicTCMPS.spectrumcouplings(x.bath.f)
    H = Hermitian(_dense_star_hamiltonian(ws, x.J .* vs; εd = x.εd, U = x.U))
    Ju = _dense_star_current(ws, x.J .* vs; spin = :up)
    diag0 = _dense_rho0_diag(ns, 1, 0)

    δt = 0.02
    h = liouvillian_mpo(x)
    pair = pairing_state(x)
    ρ = rho0_state(x; imp_up = 1, imp_down = 0)
    trunc = FMA.truncdimcutoff(D = 512, ϵ = 1.0e-13, add_back = FermionicTCMPS.MIND)
    prev = 0
    for (t, n) in [(0.12, 6), (0.28, 14), (0.4, 20)]
        evolve!(ρ, h; δt, nsteps = n - prev, trunc = trunc)
        prev = n
        tr = trace_expectation(nothing, pair, ρ)
        n_u = trace_expectation(dm_occupation_op(x; spin = :up), pair, ρ) / tr
        n_d = trace_expectation(dm_occupation_op(x; spin = :down), pair, ρ) / tr
        J_u = trace_expectation(dm_current_op(x; spin = :up), pair, ρ) / tr
        ρd = _dense_star_evolved(H, diag0, t)
        n_u0, n_d0, _, J_u0 = _dense_star_observables(ρd, Ju)
        e = max(abs(n_u - n_u0), abs(n_d - n_d0), abs(J_u - J_u0))
        println("   t=$t: err = ", e, "   Tr ρ = ", round(real(tr), digits = 8))
        # the residual is the two-site TDVP seeding drag (KS defect, shared with
        # the thermo-field route at matched settings; the machinery itself is
        # pinned at 1e-12 by the element anchor above)
        @test e < 1.0e-2
        @test abs(tr - 1.0) < 3e-4
    end

    # vacuum bath + full impurity (U active): pure projector initial state
    xv = SISBD(discretefermionicvacuum([-0.9, 0.5], [0.35, 0.55]; μ = 0.0); U = 1.1, εd = 0.2, J = 0.9)
    Hv = Hermitian(_dense_star_hamiltonian([-0.9, 0.5], xv.J .* sqrt.([0.35, 0.55]); εd = xv.εd, U = xv.U))
    Juv = _dense_star_current([-0.9, 0.5], xv.J .* sqrt.([0.35, 0.55]); spin = :up)
    diag0v = _dense_rho0_diag([0.0, 1.0], 1, 1)
    hv = liouvillian_mpo(xv)
    pairv = pairing_state(xv)
    ρv = rho0_state(xv; imp_up = 1, imp_down = 1)
    prev = 0
    for (t, n) in [(0.15, 5), (0.35, 15)]
        evolve!(ρv, hv; δt, nsteps = n - prev, trunc = trunc)
        prev = n
        tr = trace_expectation(nothing, pairv, ρv)
        n_u = trace_expectation(dm_occupation_op(xv; spin = :up), pairv, ρv) / tr
        J_u = trace_expectation(dm_current_op(xv; spin = :up), pairv, ρv) / tr
        ρd = _dense_star_evolved(Hv, diag0v, t)
        n_u0, _, _, J_u0 = _dense_star_observables(ρd, Juv)
        e = max(abs(n_u - n_u0), abs(J_u - J_u0))
        println("   vacuum t=$t: err = ", e, "   Tr ρ = ", round(real(tr), digits = 8))
        @test e < (t <= 0.15 ? 1.5e-2 : 5e-2)
        @test abs(tr - 1.0) < 3e-4
    end

    # SIDBD K=1+1
    xl = discretefermionicbath([-0.8], [0.6]; β = 1.2, μ = 0.0)
    xr = discretefermionicbath([0.7], [0.35]; β = 0.6, μ = 0.1)
    xd = SIDBD(xl, xr; U = 0.8, εd = -0.2, Jl = 1.3, Jr = 0.8)
    nsl = fermidirac.(1.2, xl.μ, [-0.8]); nsr = fermidirac.(0.6, xr.μ, [0.7])
    Hd = Hermitian(_dense_star_hamiltonian([-0.8, 0.7], [xd.Jl * sqrt(0.6), xd.Jr * sqrt(0.35)]; imp = 2, εd = xd.εd, U = xd.U))
    Jud = _dense_star_current([-0.8, 0.7], [xd.Jl * sqrt(0.6), xd.Jr * sqrt(0.35)]; imp = 2, spin = :up)
    diag0d = _dense_rho0_diag(vcat(nsl, nsr), 0, 0; imp = 2)
    hd = liouvillian_mpo(xd)
    paird = pairing_state(xd)
    ρd = rho0_state(xd; imp_up = 0, imp_down = 0)
    prev = 0
    for (t, n) in [(0.1, 5), (0.3, 15)]
        evolve!(ρd, hd; δt, nsteps = n - prev, trunc = trunc)
        prev = n
        tr = trace_expectation(nothing, paird, ρd)
        n_u = trace_expectation(dm_occupation_op(xd; spin = :up), paird, ρd) / tr
        J_u = trace_expectation(dm_current_op(xd; spin = :up), paird, ρd) / tr
        ρd0 = _dense_star_evolved(Hd, diag0d, t)
        n_u0, _, _, J_u0 = _dense_star_observables(ρd0, Jud; imp = 2)
        e = max(abs(n_u - n_u0), abs(J_u - J_u0))
        println("   SIDBD t=$t: err = ", e, "   Tr ρ = ", round(real(tr), digits = 8))
        @test e < 1.2e-2
        @test abs(tr - 1.0) < 3e-4
    end

    # K=3 vacuum, hot impurity: error growth with bath size at fixed settings
    x3 = SISBD(discretefermionicvacuum([-0.9, -0.2, 0.5], [0.35, 0.45, 0.55]; μ = 0.0);
               U = 1.1, εd = 0.2, J = 0.9)
    vs3 = FermionicTCMPS.spectrumcouplings(x3.bath.f)
    H3 = Hermitian(_dense_star_hamiltonian([-0.9, -0.2, 0.5], x3.J .* vs3;
                                           εd = x3.εd, U = x3.U))
    Ju3 = _dense_star_current([-0.9, -0.2, 0.5], x3.J .* vs3; spin = :up)
    diag03 = _dense_rho0_diag([0.0, 0.0, 1.0], 1, 0)
    h3 = liouvillian_mpo(x3)
    pair3 = pairing_state(x3)
    ρ3 = rho0_state(x3; imp_up = 1, imp_down = 0)
    trunc3 = FMA.truncdimcutoff(D = 256, ϵ = 1.0e-13, add_back = FermionicTCMPS.MIND)
    for (t, dn) in [(0.1, 5), (0.2, 5)]
        evolve!(ρ3, h3; δt, nsteps = dn, trunc = trunc3)
        tr = trace_expectation(nothing, pair3, ρ3)
        n_u = trace_expectation(dm_occupation_op(x3; spin = :up), pair3, ρ3) / tr
        J_u = trace_expectation(dm_current_op(x3; spin = :up), pair3, ρ3) / tr
        ρd = _dense_star_evolved(H3, diag03, t)
        n_u0, _, _, J_u0 = _dense_star_observables(ρd, Ju3)
        println("   K=3 t=$t: |Δn| = ", abs(n_u - n_u0), "   |ΔJ| = ", abs(J_u - J_u0),
                "   Tr ρ = ", round(real(tr), digits = 6))
        # occupation matches the symmetric-backend budget on this model (3.7e-3 /
        # 1.14e-2 there, same here); the current channel drags harder (≈5e-2,
        # borderline stable against which tiny Schmidt values survive: 4.8e-2–5.2e-2
        # across runs). D- and mildly δt-flat: the shared two-site TDVP seeding
        # crimp, not truncation.
        @test abs(n_u - n_u0) < 2e-2
        @test abs(J_u - J_u0) < 6e-2
        @test abs(tr - 1.0) < 3e-4
    end
end

@testset "DM cross-check: thermo-field route vs density-matrix route" begin
    # the two routes encode the same physics: at matched δt/truncation their
    # observables must agree to within their shared TDVP2 seeding systematics
    Random.seed!(7112026)

    # K=1 vacuum, hot impurity (the thermo-field route is machine exact here —
    # the KS invariant subspace — so the bound measures the density-matrix
    # route's drag alone)
    x = SISBD(discretefermionicvacuum([0.4], [0.55]; μ = 0.0); U = 1.7, εd = 0.2, J = 1.1)
    δt = 0.01
    trunc_dm = FMA.truncdimcutoff(D = 256, ϵ = 1.0e-13, add_back = FermionicTCMPS.MIND)
    trunc_tfd = truncdimcutoff(D = 256, ϵ = 1.0e-13, add_back = FermionicTCMPS.MIND)
    hv = liouvillian_mpo(x); hf = mpo(x)
    pair = pairing_state(x)
    ρ = rho0_state(x; imp_up = 1, imp_down = 0)
    ψ = fiducial_state(x; imp_up = 1, imp_down = 0)
    evolve!(ρ, hv; δt, nsteps = 30, trunc = trunc_dm)
    evolve!(ψ, hf; δt, nsteps = 30, trunc = trunc_tfd)
    n_dm = dm_observable(dm_occupation_op(x; spin = :up), x, ρ)
    n_tfd = expectationvalue(occupation_op(x; spin = :up), ψ)
    println("   K=1 vacuum t=0.3: DM = ", real(n_dm), "  TFD = ", real(n_tfd), "  Δ = ", abs(n_dm - n_tfd))
    @test abs(n_dm - n_tfd) < 4e-3

    # K=2 finite-β: both routes carry their own drag; agreement bound is wider
    x2 = SISBD(discretefermionicbath([-0.9, 0.5], [0.35, 0.55]; β = 0.8, μ = 0.0); U = 1.7, εd = -0.3, J = 1.1)
    hv2 = liouvillian_mpo(x2); hf2 = mpo(x2)
    pair2 = pairing_state(x2)
    ρ2 = rho0_state(x2; imp_up = 1, imp_down = 0)
    ψ2 = fiducial_state(x2; imp_up = 1, imp_down = 0)
    evolve!(ρ2, hv2; δt, nsteps = 30, trunc = trunc_dm)
    evolve!(ψ2, hf2; δt, nsteps = 30, trunc = trunc_tfd)
    n_dm2 = dm_observable(dm_occupation_op(x2; spin = :up), x2, ρ2)
    n_tfd2 = expectationvalue(occupation_op(x2; spin = :up), ψ2)
    println("   K=2 finite-β t=0.3: DM = ", real(n_dm2), "  TFD = ", real(n_tfd2), "  Δ = ", abs(n_dm2 - n_tfd2))
    @test abs(n_dm2 - n_tfd2) < 5e-3
end

@testset "DM scaling documentation: trace order 2, seeding drag" begin
    x = SISBD(discretefermionicbath([-0.9, 0.5], [0.35, 0.55]; β = 0.8, μ = 0.0); U = 1.7, εd = -0.3, J = 1.1)
    h = liouvillian_mpo(x)
    pair = pairing_state(x)
    tfix = 0.4
    drifts = Float64[]
    for δt in (0.1, 0.05, 0.025)
        ρ = rho0_state(x; imp_up = 1, imp_down = 0)
        evolve!(ρ, h; δt, nsteps = round(Int, tfix / δt),
                trunc = FMA.truncdimcutoff(D = 512, ϵ = 1.0e-13, add_back = FermionicTCMPS.MIND))
        d = abs(real(trace_expectation(nothing, pair, ρ)) - 1.0)
        push!(drifts, d)
        println("   δt=$δt: trace drift = ", d)
    end
    # the trace drift is the two-site projection error: it falls steeply with δt
    # (the dense backend lands 3.2e-6 → 1.8e-7 → 1.1e-8, i.e. ~order 2 in δt with
    # a fixed first-step offset far below the symmetric backend's 3.8e-3 → 9.4e-4
    # → 2.4e-4; the multiplicative gates below pin the ordering, not the constant)
    @test drifts[2] < drifts[1] / 3
    @test drifts[3] < drifts[2] / 3
    # the occupation error of the KS seeding drag is NOT cleanly ordered in δt
    # (per-step lag samples the dynamics phase); document the measured values
    obs = Float64[]
    xk = SISBD(discretefermionicvacuum([0.4], [0.55]; μ = 0.0); U = 1.7, εd = 0.2, J = 1.1)
    hk = liouvillian_mpo(xk)
    pairk = pairing_state(xk)
    vs = FermionicTCMPS.spectrumcouplings(xk.bath.f)
    Hk = Hermitian(_dense_star_hamiltonian([0.4], xk.J .* vs; εd = xk.εd, U = xk.U))
    E, V = eigen(Hermitian(Matrix(Hk)))
    diag0 = _dense_rho0_diag([0.0], 1, 0)
    for δt in (0.02, 0.01)
        ρ = rho0_state(xk; imp_up = 1, imp_down = 0)
        evolve!(ρ, hk; δt, nsteps = round(Int, 0.3 / δt),
                trunc = FMA.truncdimcutoff(D = 256, ϵ = 1.0e-13, add_back = FermionicTCMPS.MIND))
        n_dm = real(dm_observable(dm_occupation_op(xk; spin = :up), xk, ρ))
        U0 = V * diagm(exp.(.-im .* E .* 0.3)) * V'
        ρd = U0 * diagm(diag0) * U0'
        n_d0 = real(sum(diag(_kron3(_suffix_id(0), _LOC.nup, _suffix_id(1))) .* diag(ρd)))
        push!(obs, abs(n_dm - n_d0))
        println("   K=1 vacuum δt=$δt: occupation err = ", abs(n_dm - n_d0))
    end
    @test obs[1] < 5e-3 && obs[2] < 5e-3
end

using LinearAlgebra: tr

"dense spin-resolved GF of the density-matrix route on the star chain:
G^> = −i Tr[d(t)d†ρ0], G^< = +i Tr[ρ0d†d(t)] with d(t) = U†dU"
function _dense_dm_gf(H, diag0, times; imp, spin)
    lo = spin === :up ? _LOC.cup : _LOC.cdn
    L = round(Int, log(4, size(H, 1)))
    d = _kron3(_suffix_id(imp - 1), lo, _suffix_id(L - imp))
    ρ0 = diagm(diag0)
    E, V = eigen(Hermitian(Matrix(H)))
    gt = zeros(ComplexF64, length(times))
    lt = zeros(ComplexF64, length(times))
    for (i, t) in enumerate(times)
        U = V * diagm(exp.(.-im .* E .* t)) * V'
        gt[i] = -im * tr(d * U * (d' * ρ0) * U')
        lt[i] = im * tr((U * ρ0 * d') * U' * d)
    end
    return gt, lt
end

@testset "DM GF dense anchor" begin
    Random.seed!(9112026)
    ws = [0.4]; fs = [0.55]
    x = SISBD(discretefermionicvacuum(ws, fs; μ = 0.0); U = 1.7, εd = 0.2, J = 1.1)
    vs = FermionicTCMPS.spectrumcouplings(x.bath.f)
    H = _dense_star_hamiltonian(ws, x.J .* vs; εd = x.εd, U = x.U)
    δt = 0.01
    times = [0.0, 0.05, 0.1, 0.2, 0.3]
    trunc = FMA.truncdimcutoff(D = 256, ϵ = 1.0e-13, add_back = FermionicTCMPS.MIND)
    for (iu, id) in ((0, 1), (1, 0))
        gt_d = zeros(ComplexF64, length(times))
        lt_d = zeros(ComplexF64, length(times))
        for spin in (:up, :down)
            g1, l1 = _dense_dm_gf(H, _dense_rho0_diag([0.0], iu, id), times; imp = 1, spin)
            gt_d .+= g1; lt_d .+= l1
        end
        gt, lt = dm_gf_greater_lesser_t(x, times; imp_up = iu, imp_down = id, δt, trunc)
        # t = 0 identities: G^>(0) = −i·Σ_σ(1−n_σ), G^<(0) = +i·Σ_σ n_σ — exact,
        # un-evolved sandwiches (wiring proof for insertions and subchain strings)
        @test abs(gt[1] + im * (2 - iu - id)) < 1e-10
        @test abs(lt[1] - im * (iu + id)) < 1e-10
        eg = maximum(abs.(gt .- gt_d))
        el = maximum(abs.(lt .- lt_d))
        println("   imp=($iu,$id): |Δgt| = ", eg, "   |Δlt| = ", el)
        # gt carries the two-site TDVP seeding drag (2.5e-4 on the symmetric
        # backend; the dense one is machine-exact to 3e-15 here — but the gate
        # stays at the symmetric budget, see D6); the lt sandwich is MACHINE
        # exact on this class (observed 1e-15), pinned at 1e-10 to keep the
        # gate structural rather than accidental
        @test eg < 2e-3
        @test el < 1e-10
    end

    # SIDBD: mid-chain impurity — the insertions cross the kink geometry
    # (row string on the left-bath row site, col string on its col site)
    xl = discretefermionicbath([-0.8], [0.6]; β = 1.2, μ = 0.0)
    xr = discretefermionicbath([0.7], [0.35]; β = 0.6, μ = 0.1)
    xd = SIDBD(xl, xr; U = 0.8, εd = -0.2, Jl = 1.3, Jr = 0.8)
    nsl = fermidirac.(1.2, xl.μ, [-0.8]); nsr = fermidirac.(0.6, xr.μ, [0.7])
    Hd = _dense_star_hamiltonian([-0.8, 0.7], [xd.Jl * sqrt(0.6), xd.Jr * sqrt(0.35)];
                                 imp = 2, εd = xd.εd, U = xd.U)
    times = [0.0, 0.05, 0.1, 0.15, 0.2]
    for (iu, id) in ((0, 1), (1, 0))
        gt_d = zeros(ComplexF64, length(times))
        lt_d = zeros(ComplexF64, length(times))
        for spin in (:up, :down)
            g1, l1 = _dense_dm_gf(Hd, _dense_rho0_diag(vcat(nsl, nsr), iu, id; imp = 2),
                                  times; imp = 2, spin)
            gt_d .+= g1; lt_d .+= l1
        end
        gt, lt = dm_gf_greater_lesser_t(xd, times; imp_up = iu, imp_down = id,
                                        δt = 0.01, trunc = FMA.truncdimcutoff(D = 256, ϵ = 1.0e-13,
                                                                              add_back = FermionicTCMPS.MIND))
        @test abs(gt[1] + im * (2 - iu - id)) < 1e-10
        @test abs(lt[1] - im * (iu + id)) < 1e-10
        eg = maximum(abs.(gt .- gt_d))
        el = maximum(abs.(lt .- lt_d))
        println("   SIDBD imp=($iu,$id): |Δgt| = ", eg, "   |Δlt| = ", el)
        # the t=0 sandwiches are machine exact on all four channels (wiring
        # proof: insertions, subchain strings, bra pairing); the EVOLVED
        # residual is δt-FLAT and matched by the thermo-field route on the same
        # model (2.16e-2 / 5.62e-2 — same numbers on both backends) — the shared
        # two-site TDVP projection crimp on mid-chain coherences, not a
        # density-matrix-route defect. Gates sit at that measured budget.
        @test eg < 3e-2
        @test el < 7e-2
    end
end

@testset "DM GF cross-check vs thermo-field route" begin
    # K=1 vacuum hot impurity: both GF routes on the same physical model
    x = SISBD(discretefermionicvacuum([0.4], [0.55]; μ = 0.0); U = 1.7, εd = 0.2, J = 1.1)
    δt = 0.01
    times = [0.05, 0.1, 0.15, 0.2]
    gt_dm, lt_dm = dm_gf_greater_lesser_t(x, times; imp_up = 1, imp_down = 0, δt)
    gt_tfd, lt_tfd = gf_greater_lesser_t(x, times; imp_up = 1, imp_down = 0, δt)
    println("   GF cross: |Δgt| = ", maximum(abs.(gt_dm .- gt_tfd)),
            "   |Δlt| = ", maximum(abs.(lt_dm .- lt_tfd)))
    @test maximum(abs.(gt_dm .- gt_tfd)) < 2e-3
    @test maximum(abs.(lt_dm .- lt_tfd)) < 1e-10

    # SIDBD double bath: both routes carry the same crimp, their DIFFERENCE is
    # the tight gate
    xl = discretefermionicbath([-0.8], [0.6]; β = 1.2, μ = 0.0)
    xr = discretefermionicbath([0.7], [0.35]; β = 0.6, μ = 0.1)
    xd = SIDBD(xl, xr; U = 0.8, εd = -0.2, Jl = 1.3, Jr = 0.8)
    times2 = [0.05, 0.1, 0.15, 0.2]
    gtd, ltd = dm_gf_greater_lesser_t(xd, times2; imp_up = 0, imp_down = 1, δt)
    gtf, ltf = gf_greater_lesser_t(xd, times2; imp_up = 0, imp_down = 1, δt)
    println("   SIDBD GF cross: |Δgt| = ", maximum(abs.(gtd .- gtf)),
            "   |Δlt| = ", maximum(abs.(ltd .- ltf)))
    @test maximum(abs.(gtd .- gtf)) < 2e-3
    @test maximum(abs.(ltd .- ltf)) < 2e-3
end

@testset "DM reduceddensitymatrix: impurity block, both routes" begin
    Random.seed!(3112026)

    "4×4 impurity reduced density matrix of a dense star-frame ρ (site basis
    up-first, impurity at kron position `imp`) — the reference for the GTEMPO
    FockMatrix-ordered readout"
    function _dense_star_impurity_rdm(ρ, imp = 1)
        L = round(Int, log(4, size(ρ, 1)))
        rdm = zeros(ComplexF64, 4, 4)
        for b in 1:4, a in 1:4
            E = zeros(4, 4); E[a, b] = 1.0            # |a⟩⟨b| at the impurity site
            rdm[a, b] = tr(_kron3(_suffix_id(imp - 1), E, _suffix_id(L - imp)) * ρ)
        end
        return rdm
    end

    # ---- static gates: the band ordering is pinned against the GTEMPO
    # FockMatrix convention (band 1 = spin up = most significant bit, index
    # 1 + 2n↑ + n↓); the product initial states are exact on both routes
    x = SISBD(discretefermionicbath([-0.9, 0.5], [0.35, 0.55]; β = 0.8, μ = 0.0);
              U = 1.7, εd = -0.3, J = 1.1)
    @test reduceddensitymatrix(x, fiducial_state(x; imp_up = 1, imp_down = 0)) ≈
          Diagonal(ComplexF64[0, 1, 0, 0]) atol = 1e-12
    @test reduceddensitymatrix(x, fiducial_state(x; imp_up = 0, imp_down = 1)) ≈
          Diagonal(ComplexF64[0, 0, 1, 0]) atol = 1e-12
    @test dm_reduceddensitymatrix(x, rho0_state(x; imp_up = 1, imp_down = 0)) ≈
          Diagonal(ComplexF64[0, 1, 0, 0]) atol = 1e-12
    @test dm_reduceddensitymatrix(x, rho0_state(x; imp_up = 0, imp_down = 1)) ≈
          Diagonal(ComplexF64[0, 0, 1, 0]) atol = 1e-12
    # SIDBD mid-chain impurity: same ordering pin on the doubled chain
    xl = discretefermionicbath([-0.8], [0.6]; β = 1.2, μ = 0.0)
    xr = discretefermionicbath([0.7], [0.35]; β = 0.6, μ = 0.1)
    xd = SIDBD(xl, xr; U = 0.8, εd = -0.2, Jl = 1.3, Jr = 0.8)
    @test dm_reduceddensitymatrix(xd, rho0_state(xd; imp_up = 1, imp_down = 0)) ≈
          Diagonal(ComplexF64[0, 1, 0, 0]) atol = 1e-12

    # ---- finite-β dynamics vs the dense star frame (U active, K=2): the RDM
    # diagonal inherits the documented two-site TDVP seeding budget of the
    # occupation gates (1e-2 class); off-diagonals are structurally zero — the
    # U₁×U₁-conserving class cannot cohost two impurity occupations on one bath
    # configuration, on either route
    vs = FermionicTCMPS.spectrumcouplings(x.bath.f)
    _, _, _, ns = FermionicTCMPS.thermofield_couplings(x.bath)
    H = Hermitian(_dense_star_hamiltonian([-0.9, 0.5], x.J .* vs; εd = x.εd, U = x.U))
    diag0 = _dense_rho0_diag(ns, 1, 0)
    h = liouvillian_mpo(x); hf = mpo(x)
    ρ = rho0_state(x; imp_up = 1, imp_down = 0)
    ψ = fiducial_state(x; imp_up = 1, imp_down = 0)
    δt = 0.02
    trunc_dm = FMA.truncdimcutoff(D = 512, ϵ = 1.0e-13, add_back = FermionicTCMPS.MIND)
    trunc_tfd = truncdimcutoff(D = 512, ϵ = 1.0e-13, add_back = FermionicTCMPS.MIND)
    prev = 0
    for (t, n) in [(0.12, 6), (0.28, 14), (0.4, 20)]
        evolve!(ρ, h; δt, nsteps = n - prev, trunc = trunc_dm)
        prev = n
        rdm_dm = dm_reduceddensitymatrix(x, ρ)
        rdm_ref = _dense_star_impurity_rdm(_dense_star_evolved(H, diag0, t))
        e_dm = maximum(abs.(rdm_dm .- rdm_ref))
        println("   DM t=$t: max|RDM − star| = ", e_dm)
        @test e_dm < 2.5e-2
        @test abs(tr(rdm_dm) - 1.0) < 3e-4
    end
    prevf = 0
    for (t, n) in [(0.12, 6), (0.28, 14), (0.4, 20)]
        evolve!(ψ, hf; δt, nsteps = n - prevf, trunc = trunc_tfd)
        prevf = n
        rdm_tf = reduceddensitymatrix(x, ψ)
        rdm_ref = _dense_star_impurity_rdm(_dense_star_evolved(H, diag0, t))
        e_tf = maximum(abs.(rdm_tf .- rdm_ref))
        println("   TFD t=$t: max|RDM − star| = ", e_tf)
        @test e_tf < 2.5e-2
        @test abs(tr(rdm_tf) - 1.0) < 1e-8
    end
end

@testset "DM dense backend: renderer cross-check vs symmetric (TFD topologies)" begin
    # _site_blocks feeds both renderers. The TFD topologies (a₁–a₂ pairing
    # channels, :full-family parity strings, left-bath opening coefficients, the
    # SIDBD kink) are the ones the dm Liouville never exercises — pin the dense
    # renderer against the G2-anchored symmetric one, matrix element by matrix
    # element over sampled basis pairs.
    Random.seed!(6112026)
    xt = SISBD(discretefermionicbath([-0.9, 0.5], [0.35, 0.55]; β = 0.8, μ = 0.0); U = 1.7, εd = -0.3, J = 1.1)
    xv = SISBD(discretefermionicvacuum([-0.9, 0.5], [0.35, 0.55]; μ = 0.0); U = 1.1, εd = 0.2, J = 0.9)
    xdl = discretefermionicbath([-0.8], [0.6]; β = 1.2, μ = 0.0)
    xdr = discretefermionicbath([0.7], [0.35]; β = 0.6, μ = 0.1)
    xd = SIDBD(xdl, xdr; U = 0.8, εd = -0.2, Jl = 1.3, Jr = 0.8)
    for (mi, x) in enumerate((xt, xv, xd))
        spec = FermionicTCMPS.chain_spec(x)
        hs = mpo(x)                                       # symmetric renderer (G2-pinned)
        hd = FermionicTCMPS._fsm_mpo_dense(spec, spec.channels; onsite = true)
        L = length(spec.kinds); n = 4^L
        err = 0.0; nsample = 0
        while nsample < 1500
            i = rand(0:(n-1)); i2 = rand(0:(n-1))
            _qtotal(spec, _occ_of(L, i + 1)) == _qtotal(spec, _occ_of(L, i2 + 1)) || continue
            vs = DMRG.expectation(_basis_state(spec, _occ_of(L, i2 + 1)), hs, _basis_state(spec, _occ_of(L, i + 1)))
            vd = FMA.expectation(_tfd_basis_mps(L, i2), hd, _tfd_basis_mps(L, i))
            err = max(err, abs(vs - vd))
            nsample += 1
        end
        println("   renderer model $mi: err = ", err)
        @test err < 1e-12
    end
end

@testset "DM dense backend: cut entropies read off the bond" begin
    # the physical cut after s sites of the star chain = bond 2s of the doubled
    # chain: the direct Schmidt readout must equal the cut SVD of the dense
    # vector (the 4^L physical-vector construction is gone)
    Random.seed!(7112026)
    ws = [-0.9, 0.5]; fs = [0.35, 0.55]
    x = SISBD(discretefermionicbath(ws, fs; β = 0.8, μ = 0.0); U = 1.7, εd = -0.3, J = 1.1)
    _, _, _, ns = FermionicTCMPS.thermofield_couplings(x.bath)
    vsc = FermionicTCMPS.spectrumcouplings(x.bath.f)
    H = Hermitian(_dense_star_hamiltonian(ws, x.J .* vsc; εd = x.εd, U = x.U))
    diag0 = _dense_rho0_diag(ns, 1, 0)
    δt = 0.02; L = 3
    h = liouvillian_mpo(x)
    ρ = rho0_state(x; imp_up = 1, imp_down = 0)
    evolve!(ρ, h; δt, nsteps = 20,
            trunc = FMA.truncdimcutoff(D = 512, ϵ = 1.0e-13, add_back = FermionicTCMPS.MIND))
    canon, _ = FMA.canonicalize(ρ)
    v = FMA.todense(ρ)
    for s in 1:(L - 1)
        e_bond = FMA.entanglement_entropy(canon; bond = 2s)
        # column-major reshape: rows take the LEAST significant digits = the
        # trailing sites, so rows = 16^(L−s) (first L−s sites) | cols = last s
        sv = svdvals(reshape(v, 16^(L - s), 16^s))
        p = abs2.(sv); p = p[p .> 1e-300]; p = p / sum(p)
        e_svd = -sum(p .* log.(p))
        println("   cut s=$s: bond entropy = ", e_bond, "   dense-SVD entropy = ", e_svd)
        @test abs(e_bond - e_svd) < 1e-10
    end
    # t = 0: ρ₀ is a product over complete (row, col) pairs — every physical
    # cut of the interleaved chain is unentangled
    ρ0 = rho0_state(x; imp_up = 1, imp_down = 0)
    canon0, _ = FMA.canonicalize(ρ0)
    for s in 1:(L - 1)
        @test FMA.entanglement_entropy(canon0; bond = 2s) < 1e-12
    end
end

@testset "DM dense backend: truncation respects the bond cap" begin
    x = SISBD(discretefermionicbath([-0.9, 0.5], [0.35, 0.55]; β = 0.8, μ = 0.0); U = 1.7, εd = -0.3, J = 1.1)
    h = liouvillian_mpo(x)
    ρ = rho0_state(x; imp_up = 1, imp_down = 0)
    evolve!(ρ, h; δt = 0.02, nsteps = 20,
            trunc = FMA.truncdimcutoff(D = 64, ϵ = 1.0e-13, add_back = FermionicTCMPS.MIND))
    println("   bond dims at D=64: ", FMA.bonddims(ρ))
    @test FMA.bonddim(ρ) <= 64
end
