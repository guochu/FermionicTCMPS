# Interacting zero-T quench: TDVP2 dm-route OSEE vs exact (ED) evolution.
#
# Model: Γ=0.1 semicircle, K=4 midpoint modes (ED-friendly: many-body dim
# 4^(K+1) = 1024), β=Inf, μ=0 (Fermi sea), U = 2/4/6/8 at the particle-hole
# symmetric half-filled point εd = −U/2; impurity initially (1,0). Since the
# dense-backend migration (2026-12-10) ρ is ONE dense MPS; the physical OSEE
# is the plain Schmidt entropy at bond 2s after one canonicalize.
#
# Reference: strict dense evolution of |ψ₀⟩ (a Fock basis state) under the
# U·n↑n↓ star Hamiltonian, ψ(t) via eigh; OSEE_ed(t, s) = 2 × S_ent(|ψ(t)⟩,
# cut after physical site s) from the reshape-SVD spectrum.
#
# Scan: χ (bond dimension) ∈ {50, 100} at δt = 0.05, t = 1..5; the deviation
# MPS − ED quantifies the truncation impact of χ at each U.
#
# Results provenance: the committed CSV/SVG were produced by the PRE-migration
# symmetric backend (single-sector SectorSumState); the script has been
# migrated to the dense backend but its results have NOT been re-run.
using FermionicTCMPS
import FiniteMPSAlgorithms as FMA
using ImpurityModelBase: discretefermionicbath, spectrumcouplings
using LinearAlgebra

const Γ = 0.1
const K = 4
const Δω = 2Γ / K
const ws = [-Γ + (2k - 1) * Δω / 2 for k in 1:K]     # ±0.075, ±0.025, none at μ
const L = K + 1                                       # star sites (imp + modes)
const TIMES = [1.0, 2.0, 3.0, 4.0, 5.0]
const δt = 0.05
const CHIS = [50, 100]
const US = [2.0, 4.0, 6.0, 8.0]

ρsf(ω) = (2 / (pi * Γ^2)) * sqrt(max(Γ^2 - ω^2, 0.0))

"dense star Hamiltonian with U·n↑n↓ at the impurity (site 1, JW mechanical)"
function star_hamiltonian(εd, U)
    _kron3(a, b, c) = kron(a, b, c)
    _sid(n) = Matrix(1.0 * I, 4^n, 4^n)
    par = Diagonal([1.0, -1.0, -1.0, 1.0])
    cup = zeros(4, 4); cup[1, 2] = 1.0; cup[3, 4] = 1.0
    cdn = zeros(4, 4); cdn[1, 3] = 1.0; cdn[2, 4] = -1.0
    nup = cup' * cup; ndn = cdn' * cdn
    prefixes = Vector{Any}(undef, L + 1); prefixes[1] = ones(1, 1)
    for s in 1:L; prefixes[s+1] = kron(prefixes[s], par); end
    sitename(M, s) = _kron3(_sid(s - 1), M, _sid(L - s))
    H = zeros(4^L, 4^L)
    H .+= εd .* (sitename(nup, 1) .+ sitename(ndn, 1))
    (U != 0.0) && (H .+= U .* sitename(nup * ndn, 1))
    imp_ops = (_kron3(prefixes[1], cup, _sid(L - 1)), _kron3(prefixes[1], cdn, _sid(L - 1)))
    for s in 2:L
        ops = (_kron3(prefixes[s], cup, _sid(L - s)), _kron3(prefixes[s], cdn, _sid(L - s)))
        H .+= ws[s-1] .* (ops[1]' * ops[1] .+ ops[2]' * ops[2])
        for σ in 1:2
            H .+= (J * V[s-1]) .* (imp_ops[σ]' * ops[σ] .+ ops[σ]' * imp_ops[σ])
        end
    end
    return H
end

const J = 1.0
V = spectrumcouplings(discretefermionicbath(ws, [ρsf(ω) * Δω for ω in ws]; β = Inf, μ = 0.0).f)

"Fock basis index of the initial state: imp (1,0); bath modes below μ doubly filled"
function initial_index()
    idx = 0
    d_imp = 1                                    # 2n↑+n↓ = 1: up occupied
    idx = idx * 4 + d_imp
    for ω in ws
        idx = idx * 4 + (ω < 0 ? 3 : 0)          # below μ: doubly occupied
    end
    return idx + 1
end

"entanglement of |ψ⟩ across the cut after s leading sites (site 1 = slowest digits)"
function ent_entropy(ψ, s)
    dA = 4^s
    M = reshape(ψ, length(ψ) ÷ dA, dA)
    sv = svdvals(M)
    p = abs2.(sv)
    p = p[p .> 1e-14]
    p ./= sum(p)
    return -sum(p .* log.(p))
end

# ---------------- exact reference ----------------
println("ED reference: dim = ", 4^L)
ed_cache = Dict{Float64,Dict{Float64,Float64}}()          # U → t → 2×S_ent at mid cut? (full: per s)
ed_all = Dict{Float64,Dict{Tuple{Float64,Int},Float64}}() # U → (t, s) → OSEE
for U in US
    H = star_hamiltonian(-U / 2, U)                        # half filling: εd = −U/2
    E, Vm = eigen(Hermitian(H))
    ψ0 = zeros(ComplexF64, 4^L)
    ψ0[initial_index()] = 1.0
    per = Dict{Tuple{Float64,Int},Float64}()
    for t in TIMES
        Ut = Vm * diagm(exp.(-im .* E .* t)) * adjoint(Vm)
        ψt = Ut * ψ0
        for s in 1:K
            per[(t, s)] = 2 * ent_entropy(ψt, s)           # OSEE of vec(ρ(t)) = 2 × |ψ(t)⟩ entanglement
        end
    end
    ed_all[U] = per
    println("  U=$U: ED done (εd = $(-U/2))")
end

# ---------------- TDVP2 scan ----------------
rows = NamedTuple[]
for U in US
    x = SISBD(discretefermionicbath(ws, [ρsf(ω) * Δω for ω in ws]; β = Inf, μ = 0.0);
              U = U, εd = -U / 2, J = J)
    for χ in CHIS
        ρ = rho0_state(x; imp_up = 1, imp_down = 0)
        hmpo = liouvillian_mpo(x)
        trunc = FMA.truncdimcutoff(D = χ, ϵ = 1.0e-13, add_back = FermionicTCMPS.MIND)
        done = 0
        t0 = time()
        for t in TIMES
            evolve!(ρ, hmpo; δt, nsteps = round(Int, t / δt) - done, trunc)
            done = round(Int, t / δt)
            canon, _ = FMA.canonicalize(ρ)
            for s in 1:K
                push!(rows, (U = U, chi = χ, t = t, s = s,
                             mps = FMA.entanglement_entropy(canon; bond = 2s),
                             ed = ed_all[U][(t, s)]))
            end
        end
        dev = maximum(abs(r.mps - r.ed) for r in rows if r.U == U && r.chi == χ)
        println("U=$U χ=$χ: done ($(round(time() - t0, digits=0)) s)   max|Δ| = ", round(dev, digits = 4))
    end
end

# ---------------- output ----------------
mkpath(joinpath(@__DIR__, "results"))
csv = joinpath(@__DIR__, "results", "osee_U_scan.csv")
open(csv, "w") do io
    println(io, "U,chi,t,s,mps,ed,delta")
    for r in rows
        println(io, "$(r.U),$(r.chi),$(r.t),$(r.s),$(r.mps),$(r.ed),$(r.mps - r.ed)")
    end
end
println("wrote ", csv)

println("\nmax|Δ| summary (over t=1..5, s=1..K):")
for U in US, χ in CHIS
    devs = [abs(r.mps - r.ed) for r in rows if r.U == U && r.chi == χ]
    dev = maximum(devs)
    rms = sqrt(sum(devs .^ 2) / length(devs))
    println("  U=$U χ=$χ:  max = ", round(dev, digits = 4), "   rms = ", round(rms, digits = 4))
end

# ---------------- SVG: OSEE vs t at the mid cut, ED vs χ50 vs χ100, one panel per U ----------------
include(joinpath(@__DIR__, "plot_U_scan_svg.jl"))
plot_U_scan_svg(rows, joinpath(@__DIR__, "results", "osee_U_scan.svg"))
println("wrote ", joinpath(@__DIR__, "results", "osee_U_scan.svg"))
