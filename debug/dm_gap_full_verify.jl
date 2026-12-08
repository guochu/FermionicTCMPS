# Full verification of the dm route against CORRECT-convention dense ED:
#   - K=1 lossless engine: ⟨n⟩(t=1) + OSEE cut1
#   - K=2 lossless engine: ⟨n⟩(t=0.25, 1) + OSEE cut1/cut2
#   - K=2 TDVP2 (package evolve!): the documented gates on the correct reference
#
# Coupling convention: bath stores spectral values f_k = ρ(ω_k)·Δω, hopping
# V_k = √f_k (ImpurityModelBase spectrumcouplings). The GAP doc's dense
# reference used the raw √-preprocessed input as the hopping — a different model.
include("dm_gap_dense_helpers.jl")
using FermionicTCMPS
using DMRG
using TensorKit
using ImpurityModelBase: discretefermionicbath, spectrumcouplings, fermidirac
using LinearAlgebra, Random

ρs(ω) = (2 / (pi * 0.1^2)) * sqrt(max(0.1^2 - ω^2, 0.0))   # semicircular Γ=0.1

_dm_site_sector(d) = FermionicTCMPS._sector(((d == 1 || d == 3) ? 1 : 0, d >= 2 ? 1 : 0))
function _dm_basis_mps(spec, i, j, Lp)
    secs = []
    for s in 1:Lp
        push!(secs, _dm_site_sector((i ÷ 4^(Lp - s)) % 4))
        push!(secs, _dm_site_sector((j ÷ 4^(Lp - s)) % 4))
    end
    return prodmps(ComplexF64, spec.spaces, secs)
end

"⟨a|b⟩ via expectation with an identity MPO (matching concrete MPS types)"
function _mps_dot(a, b, spec)
    I = FermionicTCMPS.site_operator_mpo(ComplexF64, spec.spaces, 1, FermionicTCMPS._id_table)
    return DMRG.expectation(DMRG.MPS(DMRG.ExactMPS(a)), I, DMRG.MPS(DMRG.ExactMPS(b)))
end

_dm_obs(op, x, rho, pair) = begin
    tr = FermionicTCMPS.trace_expectation(op, pair, rho)
    n = FermionicTCMPS.trace_expectation(nothing, pair, rho)
    tr / n
end

"dense OSEE of ρ(t) on the star frame: entropy of the singular spectrum of the
(site-prefix | rest) block of the interleaved vectorized ρ — cut c ↔ the 4c×4c
block of ρ on the first c physical sites"

# ---------------- K=1 ----------------
println("== K=1 (ω=0, Δω=0.2): lossless engine vs correct dense ED ==")
let
    f1 = ρs(0.0) * 0.2
    x = SISBD(discretefermionicbath([0.0], [f1]; β = 10.0, μ = 0.0); U = 0.0, εd = 0.0, J = 1.0)
    V = spectrumcouplings(x.bath.f)[1]
    println("  f=$f1  V=$V")
    H = dense_star_hamiltonian([0.0], [V]; εd = 0.0, U = 0.0)
    ns = fermidirac.(10.0, 0.0, [0.0])
    diag0 = dense_rho0_diag(ns, 0, 0)

    h = liouvillian_mpo(x)
    ρ = rho0_state(x; imp_up = 0, imp_down = 0)
    pair = pairing_state(x)
    pair2 = FermionicTCMPS.SectorSumState([DMRG.MPS(DMRG.ExactMPS(c)) for c in pair.comps],
                                          pair.weights, pair.charges, pair.phase)
    envs = [DMRG.environments(h, DMRG.ExactMPS(c)) for c in ρ.comps]
    δt = 0.01
    for step in 1:100
        foreach(e -> DMRG.exact_timeevolution!(e, -im * δt; ishermitian = true), envs)
        if step in (25, 100)
            t = step * δt
            ρt = FermionicTCMPS.SectorSumState([DMRG.MPS(e.state) for e in envs],
                                               ρ.weights, ρ.charges, ρ.phase)
            n = real(_dm_obs(dm_occupation_op(x), x, ρt, pair2))
            ρd = dense_star_evolved(H, diag0, t)
            nu, nd = dense_star_occupations(ρd)
            println("  t=$t: machine ⟨n⟩ = $(round(n, digits=6))   ED total = $(round(nu+nd, digits=6))   Δ = $(abs(n - nu - nd))")
        end
    end
    # OSEE cut1 at t=1: dense = entropy of the impurity 4×4 block
    ρd = dense_star_evolved(H, diag0, 1.0)
    blk = ρd[1:4, 1:4]
    s = svdvals(blk); s = s[s .> 1e-14]
    sOSE = -sum(abs2.(s) .* log.(abs2.(s)))
    ρt = FermionicTCMPS.SectorSumState([DMRG.MPS(e.state) for e in envs],
                                       ρ.weights, ρ.charges, ρ.phase)
    println("  dense OSEE cut1 (imp block) = ", sOSE)
end

# ---------------- K=2 ----------------
println("== K=2 (ω=∓0.05, Δω=0.1): lossless engine vs correct dense ED ==")
let
    Δω = 0.1
    f = [ρs(-0.05) * Δω, ρs(0.05) * Δω]
    x = SISBD(discretefermionicbath([-0.05, 0.05], f; β = 10.0, μ = 0.0); U = 0.0, εd = 0.0, J = 1.0)
    V = spectrumcouplings(x.bath.f)
    println("  f=$f  V=$V")
    H = dense_star_hamiltonian([-0.05, 0.05], V; εd = 0.0, U = 0.0)
    ns = fermidirac.(10.0, 0.0, [-0.05, 0.05])
    diag0 = dense_rho0_diag(ns, 0, 0)

    h = liouvillian_mpo(x)
    ρ = rho0_state(x; imp_up = 0, imp_down = 0)
    pair = pairing_state(x)
    pair2 = FermionicTCMPS.SectorSumState([DMRG.MPS(DMRG.ExactMPS(c)) for c in pair.comps],
                                          pair.weights, pair.charges, pair.phase)
    envs = [DMRG.environments(h, DMRG.ExactMPS(c)) for c in ρ.comps]
    δt = 0.01
    for step in 1:100
        foreach(e -> DMRG.exact_timeevolution!(e, -im * δt; ishermitian = true), envs)
        if step in (25, 100)
            t = step * δt
            ρt = FermionicTCMPS.SectorSumState([DMRG.MPS(e.state) for e in envs],
                                               ρ.weights, ρ.charges, ρ.phase)
            n = real(_dm_obs(dm_occupation_op(x), x, ρt, pair2))
            ρd = dense_star_evolved(H, diag0, t)
            nu, nd = dense_star_occupations(ρd)
            println("  t=$t: machine ⟨n⟩ = $(round(n, digits=6))   ED total = $(round(nu+nd, digits=6))   Δ = $(abs(n - nu - nd))")
            # OSEE cuts: cut1 = first doubled site pair (imp), cut2 = imp+bath1
            ρm = Matrix(ρd)
            for cut in (1, 2)
                dA = 4^cut
                v = zeros(ComplexF64, 16 * 16)
                n_ = 16
                for j in 0:(n_-1), i in 0:(n_-1)
                    dst = 0
                    for s in 1:2
                        di = (i ÷ 4^(2 - s)) % 4
                        dj = (j ÷ 4^(2 - s)) % 4
                        dst = dst * 16 + di * 4 + dj
                    end
                    v[dst + 1] = ρm[i + 1, j + 1]
                end
                vv = reshape(v, dA, :)
                sv = svdvals(vv); sv = sv[sv .> 1e-14]
                so = -sum(abs2.(sv) .* log.(abs2.(sv)))
                println("    dense OSEE cut$cut(t=$t) = ", round(so, digits = 6))
            end
        end
    end
end

# ---------------- K=2 TDVP2 (the package pipeline) ----------------
println("== K=2 TDVP2 (package evolve!, δt refinement) vs correct dense ED ==")
let
    Δω = 0.1
    f = [ρs(-0.05) * Δω, ρs(0.05) * Δω]
    x = SISBD(discretefermionicbath([-0.05, 0.05], f; β = 10.0, μ = 0.0); U = 0.0, εd = 0.0, J = 1.0)
    V = spectrumcouplings(x.bath.f)
    H = dense_star_hamiltonian([-0.05, 0.05], V; εd = 0.0, U = 0.0)
    ns = fermidirac.(10.0, 0.0, [-0.05, 0.05])
    diag0 = dense_rho0_diag(ns, 0, 0)
    h = liouvillian_mpo(x)
    pair = pairing_state(x)
    for δt in (0.05, 0.01)
        ρ = rho0_state(x; imp_up = 0, imp_down = 0)
        for (t, nsteps) in [(0.25, round(Int, 0.25 / δt)), (1.0, round(Int, 1.0 / δt))]
            nsteps = nsteps - (t == 1.0 ? round(Int, 0.25 / δt) : 0)
            evolve!(ρ, h; δt, nsteps, trunc = truncdimcutoff(D = 256, ϵ = 1.0e-12, add_back = FermionicTCMPS.MIND))
            ρd = dense_star_evolved(H, diag0, t)
            nu, nd = dense_star_occupations(ρd)
            n = real(_dm_obs(dm_occupation_op(x), x, ρ, pair))
            println("  δt=$δt t=$t: TDVP2 ⟨n⟩ = $(round(n, digits=6))   ED total = $(round(nu+nd, digits=6))   Δ = $(round(abs(n - nu - nd), sigdigits=3))")
        end
    end
end
