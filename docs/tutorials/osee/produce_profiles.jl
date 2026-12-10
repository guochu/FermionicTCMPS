# OSEE profile comparison: dm-route MPS vs GaussianStates purification.
#
# Scale note: the target scenario (Γ=0.1, K=20, t=1..5) is beyond this script's
# dense readout (physical vectors 4^{2(K+1)}); this production runs K=3 midpoint
# quadrature (Δω = 0.2/3), β=10, U=εd=0, t=1..3 at δt=0.05, D=256 — the same
# narrow-band physics at a scale where the MPS side stays exact-readable.
#
# Conventions (validated against dense ED at K=2, see debug/osee_*.jl):
#   - Gaussian side: purify(exp(QuadraticOperator(U x₀ U†))) with the impurity
#     log-weight at −20 (−40 breaks the annihilator QR numerically); the bath
#     stores spectral values f = ρ(ω)·Δω so the hopping is V = √f.
#   - OSEE(s) = entropy of the purified vector across the interleaved cut after
#     physical site s = entropy(psi, vcat(1:s, n+1:n+s)).
#   - MPS side: the physical two-spin vector = Σ_j √w_j · vec-component j
#     (SectorSumState); its cut entropy is the Schmidt spectrum of the summed
#     coefficient matrix — NOT the registered merged MPS (its channel-slot final
#     bond pollutes the spectrum) and NOT the per-component weighted sum (misses
#     cross-sector terms).
#   - U=0 identity under test: MPS(two-spin) = 2 × Gaussian(single-spin).
using FermionicTCMPS
using DMRG
using TensorKit
using GaussianStates
using ImpurityModelBase: discretefermionicbath, spectrumcouplings, fermidirac
using LinearAlgebra

const Γ = 0.1
const K = 3
const Δω = 2Γ / K
const ws = [-Γ + (2k - 1) * Δω / 2 for k in 1:K]
const β = 10.0
const L = 2(K + 1)          # doubled-chain sites
const nsp = K + 1           # single-spin single-particle sites
const TIMES = [1.0, 2.0, 3.0]
const δt = 0.05
const DMAX = 256

ρsf(ω) = (2 / (pi * Γ^2)) * sqrt(max(Γ^2 - ω^2, 0.0))

const D2I = Dict(0 => 1, 2 => 2, 1 => 3, 3 => 4)   # digit → sorted-sector array index

x = SISBD(discretefermionicbath(ws, [ρsf(ω) * Δω for ω in ws]; β, μ = 0.0);
          U = 0.0, εd = 0.0, J = 1.0)
println("model: ω = ", ws, "  Δω = ", Δω, "  V = ", spectrumcouplings(x.bath.f))

# ---------------- Gaussian side (single spin, exact) ----------------
n = nsp
h = zeros(n, n)
for k in 1:K
    h[1, k+1] = spectrumcouplings(x.bath.f)[k]; h[k+1, 1] = h[1, k+1]
    h[k+1, k+1] = ws[k]
end
ns = fermidirac.(β, 0.0, ws)

function gaussian_osee(t, s)
    x0 = diagm(vcat([-20.0], [log(nn / (1 - nn)) for nn in ns]))
    Xt = exp(-im * t .* h) * x0 * adjoint(exp(-im * t .* h))
    op = exp(FermionicQuadraticOperator(Xt, zeros(n, n), zeros(n, n)))
    psi = purify(op)
    return entropy(psi, vcat(1:s, n .+ (1:s)))
end

# ---------------- MPS side (two spins, dm route TDVP2) ----------------
"component MPS → dense vector (physical legs in sorted-sector order)"
function mps_dense(ψ)
    acc = ones(ComplexF64, 1, 1)
    for i in 1:length(ψ)
        din = dim(space(ψ[i], 1)); dout = dim(space(ψ[i], 3))
        A = reshape(convert(Array, ψ[i]), din, 4, dout)
        new = zeros(ComplexF64, dout, size(acc, 2) * 4)
        for bo in 1:dout, po in 1:4, bin in 1:din, p in 1:size(acc, 2)
            new[bo, (p - 1) * 4 + po] += acc[bin, p] * A[bin, po, bo]
        end
        acc = new
    end
    return vec(sum(acc, dims = 1))       # comps: single-charge final bond
end

"physical vector = Σ_j √w_j · comp_j"
function physical_vector(ρs)
    v = zeros(ComplexF64, 4^L)
    for (j, c) in enumerate(ρs.comps)
        v .+= sqrt(ρs.weights[j]) .* mps_dense(c)
    end
    return v
end

"entropy across the cut after `cut` leading sites (slow digits, column-major)"
function vec_cut_entropy(v, cut)
    dA = 4^cut
    M = reshape(v, length(v) ÷ dA, dA)
    sv = svdvals(M)
    p = abs2.(sv)
    p = p[p .> 1e-14]
    p ./= sum(p)
    return -sum(p .* log.(p))
end

function main()
    ρ = rho0_state(x; imp_up = 0, imp_down = 0)
    println("comps = ", length(ρ.comps))
    hmpo = liouvillian_mpo(x)
    trunc = DMRG.truncdimcutoff(D = DMAX, ϵ = 1.0e-13, add_back = FermionicTCMPS.MIND)

    results = NamedTuple[]
    done = 0
    for t in TIMES
        nsteps = round(Int, t / δt) - done
        t0 = time()
        evolve!(ρ, hmpo; δt, nsteps, trunc)
        done = round(Int, t / δt)
        println("evolved to t=$t ($(round(time() - t0, digits=1)) s)")
        v = physical_vector(ρ)
        for s in 1:K
            g = gaussian_osee(t, s)
            m = vec_cut_entropy(v, 2s)      # interleaved cut after pair s
            push!(results, (t = t, s = s, gaussian = g, mps = m, delta = m - 2g))
        end
    end
    return results
end

results = main()

# ---------------- output ----------------
mkpath(joinpath(@__DIR__, "results"))
csv = joinpath(@__DIR__, "results", "osee_profiles.csv")
open(csv, "w") do io
    println(io, "t,s,gaussian,mps,delta(mps-2gauss)")
    for r in results
        println(io, "$(r.t),$(r.s),$(r.gaussian),$(r.mps),$(r.delta)")
    end
end
println("wrote ", csv)
for r in results
    println("t=$(r.t) s=$(r.s):  gauss=$(round(r.gaussian, digits=4))  mps=$(round(r.mps, digits=4))  Δ=$(round(r.delta, digits=4))")
end

# ---------------- SVG figure ----------------
include(joinpath(@__DIR__, "plot_profiles_svg.jl"))
plot_profiles_svg(results, joinpath(@__DIR__, "results", "osee_profiles.svg"))
println("wrote ", joinpath(@__DIR__, "results", "osee_profiles.svg"))
