# Zero-temperature OSEE profiles: dm-route MPS vs the exact free-fermion reference.
#
# Setup: β = ∞ with μ = 0 on the Γ=0.1 semicircle — a Fermi sea (modes below μ
# doubly filled, modes above empty), empty impurity at εd = μ. Since the
# dense-backend migration (2026-12-10) ρ is ONE dense MPS regardless of charge
# content; the physical OSEE is the plain Schmidt entropy at bond 2s
# (`entanglement_entropy(bond = 2s)` after one canonicalize).
#
# Reference (per spin): the evolved state is a Slater determinant with
# one-particle correlation G(t) = U₁ G₀ U₁†, G₀ = diag(impurity occupation,
# Fermi occupations θ(μ−ω_k)); the operator-space entropy of vec(ρσ(t)) across
# the interleaved cut after s sites is 2 × S_sp(cut), with S_sp from the
# eigenvalues of the prefix block G[1:s, 1:s] (each ν ∈ (0,1) contributing the
# binary entropy). Both spins evolve identically, so the identity under test is
# MPS(two-spin) = 2 × reference(single-spin) = 4 × S_sp.
#
# NOTE on GaussianStates: purify(exp(·)) cannot reach this class — any uniform
# e^{−xN} regularization commutes with the number-conserving evolution
# (stationary), and the sharp Fermi-sea/vacuum projectors are singular limits.
# The correlation-matrix formula above IS the polynomial-time reference.
#
# Results provenance: the committed CSV/SVG were produced by the PRE-migration
# symmetric backend (single-sector SectorSumState); the script has been
# migrated to the dense backend but its results have NOT been re-run.
using FermionicTCMPS
import FiniteMPSAlgorithms as FMA
using ImpurityModelBase: discretefermionicbath, spectrumcouplings
using LinearAlgebra

const Γ = 0.1
const K = 6
const Δω = 2Γ / K
const ws = [-Γ + (2k - 1) * Δω / 2 for k in 1:K]     # midpoint nodes, none at μ=0
const L = 2(K + 1)
const nsp = K + 1
const TIMES = [1.0, 2.0, 3.0, 4.0, 5.0]
const δt = 0.05
const DMAX = 256

ρsf(ω) = (2 / (pi * Γ^2)) * sqrt(max(Γ^2 - ω^2, 0.0))

x = SISBD(discretefermionicbath(ws, [ρsf(ω) * Δω for ω in ws]; β = Inf, μ = 0.0);
          U = 0.0, εd = 0.0, J = 1.0)
V = spectrumcouplings(x.bath.f)
println("zero-T Fermi-sea quench (μ=0): ω = ", round.(ws, digits = 4), "  V = ", round.(V, digits = 4))

function main()
    ρ = rho0_state(x; imp_up = 0, imp_down = 0)
    println("dense MPS, sites = ", length(ρ.data))

    # exact per-spin reference: S_sp(cut) from the correlation matrix block
    h1 = zeros(nsp, nsp)
    for k in 1:K
        h1[1, k+1] = V[k]; h1[k+1, 1] = V[k]; h1[k+1, k+1] = ws[k]
    end
    G0 = diagm(vcat(0.0, Float64.(ws .< 0.0)))        # empty impurity, Fermi sea below μ
    function ref_osee(t, s)
        U1 = exp(-im * t .* h1)
        G = U1 * G0 * adjoint(U1)
        νs = clamp.(real.(eigvals(Hermitian(G[1:s, 1:s]))), 0.0, 1.0)
        νs = νs[1e-14 .< νs .< 1 - 1e-14]
        s_ent = -sum(νs .* log.(νs) .+ (1 .- νs) .* log.(1 .- νs))
        return 2 * s_ent                              # OSEE of vec(ρσ) across the interleaved cut
    end

    hmpo = liouvillian_mpo(x)
    trunc = FMA.truncdimcutoff(D = DMAX, ϵ = 1.0e-13, add_back = FermionicTCMPS.MIND)

    results = NamedTuple[]
    done = 0
    for t in TIMES
        nsteps = round(Int, t / δt) - done
        t0 = time()
        evolve!(ρ, hmpo; δt, nsteps, trunc)
        done = round(Int, t / δt)
        println("evolved to t=$t ($(round(time() - t0, digits=1)) s)")
        canon, _ = FMA.canonicalize(ρ)
        for s in 1:K
            g = ref_osee(t, s)                # single-spin OSEE = 2 × S_sp
            m = FMA.entanglement_entropy(canon; bond = 2s)   # two-spin MPS cut after pair s
            push!(results, (t = t, s = s, gaussian = g, mps = m, delta = m - 2g))
        end
    end
    return results
end

results = main()

mkpath(joinpath(@__DIR__, "results"))
csv = joinpath(@__DIR__, "results", "osee_profiles_zeroT.csv")
open(csv, "w") do io
    println(io, "t,s,reference_single_spin,mps,delta(mps-2ref)")
    for r in results
        println(io, "$(r.t),$(r.s),$(r.gaussian),$(r.mps),$(r.delta)")
    end
end
println("wrote ", csv)
for r in results
    println("t=$(r.t) s=$(r.s):  ref=$(round(r.gaussian, digits=4))  mps=$(round(r.mps, digits=4))  Δ=$(round(r.delta, digits=4))")
end

include(joinpath(@__DIR__, "plot_profiles_svg.jl"))
plot_profiles_svg(results, joinpath(@__DIR__, "results", "osee_profiles_zeroT.svg"))
println("wrote ", joinpath(@__DIR__, "results", "osee_profiles_zeroT.svg"))
