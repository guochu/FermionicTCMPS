# Minimal repro of the dm-route (Liouville SchurMPO) evolution defect.
# GAP doc anchors: K=1 ⟨n⟩(t=1, per spin) ED = 0.408354 (buggy engine ≈ 0.381461).
using FermionicTCMPS
using DMRG
using ImpurityModelBase: discretefermionicbath
using LinearAlgebra

# dm_observable with an externally supplied pair (components rebuilt through the
# same MPS constructor path as the evolved ones, so DMRG.expectation sees
# matching concrete types)
function _dm_obs(op, x, rho, pair)
    tr = FermionicTCMPS.trace_expectation(op, pair, rho)
    n = FermionicTCMPS.trace_expectation(nothing, pair, rho)
    return tr / n
end

Γ = 0.1
V = sqrt((2 / (pi * Γ)) * 0.2)          # ρs(0)·0.2 with ρs(0)=2/(πΓ)
println("V = ", V)                       # expect 1.1284

x = SISBD(discretefermionicbath([0.0], [V]; β = 10.0, μ = 0.0); U = 0.0, εd = 0.0, J = 1.0)

function main(x)
    ρ = rho0_state(x; imp_up = 0, imp_down = 0)
    println("components: ", length(ρ.comps), "   weights: ", ρ.weights, "   charges: ", ρ.charges)
    println("static ⟨n_up⟩ = ", real(dm_observable(dm_occupation_op(x; spin = :up), x, ρ)))

    h = liouvillian_mpo(x)
    pair = pairing_state(x)
    pair = FermionicTCMPS.SectorSumState([DMRG.MPS(DMRG.ExactMPS(c)) for c in pair.comps],
                                         pair.weights, pair.charges, pair.phase)
    for δt in (0.05, 0.01)
        envs = [DMRG.environments(h, DMRG.ExactMPS(c)) for c in ρ.comps]
        for _ in 1:round(Int, 1.0 / δt)
            foreach(e -> DMRG.exact_timeevolution!(e, -im * δt; ishermitian = true), envs)
        end
        ρt = FermionicTCMPS.SectorSumState([DMRG.MPS(e.state) for e in envs],
                                           ρ.weights, ρ.charges, ρ.phase)
        n = real(_dm_obs(dm_occupation_op(x; spin = :up), x, ρt, pair))
        println("δt=$δt: ⟨n_up⟩(t=1) = ", n, "   (GAP doc claims ED = 0.408354)")
    end
end
main(x)

# ---------- decisive check: dense ED with the CORRECT coupling convention ----------
include("dm_gap_dense_helpers.jl")
let
    vs = FermionicTCMPS.spectrumcouplings(x.bath.f)
    println("spectrumcouplings (actual machine hopping) = ", vs)
    H = dense_star_hamiltonian([0.0], x.J .* vs; εd = x.εd, U = x.U)
    # impurity vacuum initial state, single spin sector decouples
    ns = FermionicTCMPS.fermidirac.(10.0, 0.0, [0.0])
    diag0 = dense_rho0_diag(ns, 0, 0)
    ρd = dense_star_evolved(H, diag0, 1.0)
    n_up, n_dn = dense_star_occupations(ρd)
    println("ED (correct couplings): ⟨n_up⟩(t=1) = ", n_up, "   ⟨n_dn⟩(t=1) = ", n_dn)
end
