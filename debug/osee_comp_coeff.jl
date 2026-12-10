# Sector-component coefficient-matrix readout: C = Σ_j √w_j C^j, entropy per cut.
# Self-validated against analytic vec(ρ₀) at t=0, then cross-checked vs
# dense/Gaussian at t=0.5. This is the MPS-side physical-entropy route.
using FermionicTCMPS
using DMRG
using TensorKit
using GaussianStates
using ImpurityModelBase: discretefermionicbath, spectrumcouplings, fermidirac
using LinearAlgebra

ws = [-0.05, 0.05]
Δω = 0.1
ρs(ω) = (2 / (pi * 0.1^2)) * sqrt(max(0.1^2 - ω^2, 0.0))
x = SISBD(discretefermionicbath(ws, [ρs(-0.05) * Δω, ρs(0.05) * Δω]; β = 10.0, μ = 0.0);
          U = 0.0, εd = 0.0, J = 1.0)
V = spectrumcouplings(x.bath.f)
ns = fermidirac.(10.0, 0.0, ws)
L = 6
np = 3                          # single-spin single-particle sites (K+1)

# phys-leg array index of digit d (sorted U₁×U₁ sectors: (0,0),(0,1),(1,0),(1,1))
const D2I = Dict(0 => 1, 2 => 2, 1 => 3, 3 => 4)

"MPS → dense coefficient vector; index = Σ mapped-digit·4^(L−k); final bond summed
per charge sector (single-charge comps: final bond = one (q)→(q) identity block)"
function mps_dense(ψ; physmap = D2I)
    Ll = length(ψ)
    acc = ones(ComplexF64, 1, 1)
    for i in 1:Ll
        din = dim(space(ψ[i], 1)); dout = dim(space(ψ[i], 3))
        A = reshape(convert(Array, ψ[i]), din, 4, dout)
        new = zeros(ComplexF64, dout, size(acc, 2) * 4)
        for bo in 1:dout, po in 1:4, bin in 1:din, p in 1:size(acc, 2)
            new[bo, (p - 1) * 4 + po] += acc[bin, p] * A[bin, po, bo]
        end
        acc = new
    end
    # final bond: (dout, 4^L); comps carry the total charge in the final bond's
    # single sector — the represented chain vector = Σ_slots block
    return vec(sum(acc, dims = 1))
end

ρ = rho0_state(x; imp_up = 0, imp_down = 0)
v0 = zeros(ComplexF64, 4^L)
for (j, c) in enumerate(ρ.comps)
    vj = mps_dense(c)
    v0 .+= sqrt(ρ.weights[j]) .* vj
end
println("t=0: Σ√w·comp norm = ", round(norm(v0), digits = 6),
        "   Tr ρ₀² = ", round(real(dot(ρ, ρ)), digits = 6))

# analytic vec(ρ₀)
amp = zeros(ComplexF64, 4^L)
q(d) = ((d == 1 || d == 3) ? 1 : 0, d >= 2 ? 1 : 0)
for d1 in 0:3, d2 in 0:3, d3 in 0:3, d4 in 0:3, d5 in 0:3, d6 in 0:3
    (d1 == d2 == 0 && d3 == d4 && d5 == d6) || continue
    a3, a5 = q(d3), q(d5)
    a = (1 - ns[1])^(2 - a3[1] - a3[2]) * ns[1]^(a3[1] + a3[2]) *
        (1 - ns[2])^(2 - a5[1] - a5[2]) * ns[2]^(a5[1] + a5[2])
    idx = 0
    for d in (d1, d2, d3, d4, d5, d6); idx = idx * 4 + (D2I[d] - 1); end
    amp[idx + 1] = a
end
println("t=0 analytic norm = ", round(norm(amp), digits = 6),
        "   max|Δ| vs comps-sum = ", maximum(abs.(v0 .- amp)))

"physical cut entropy from a dense vector (bilinear-form Schmidt spectrum)"
function vec_cut_entropy(v, c)
    dA = 4^c
    M = reshape(v, length(v) ÷ dA, dA)   # prefix digits vary slowly (column-major)
    sv = svdvals(M); p = abs2.(sv); p = p[p .> 1e-14]; p ./= sum(p)
    return -sum(p .* log.(p))
end
println("t=0 cuts: ", [round(vec_cut_entropy(v0, c), digits = 6) for c in 1:L-1], "  (expect 0)")

# ---------- t=0.5 cross-check ----------
t = 0.5
ρt = deepcopy(ρ)
h = liouvillian_mpo(x)
trunc = truncdimcutoff(D = 512, ϵ = 1.0e-13, add_back = FermionicTCMPS.MIND)
evolve!(ρt, h; δt = 0.05, nsteps = 10, trunc)
vt = zeros(ComplexF64, 4^L)
for (j, c) in enumerate(ρt.comps)
    vt .+= sqrt(ρ.weights[j]) .* mps_dense(c)
end
mps_cuts = [vec_cut_entropy(vt, c) for c in 1:L-1]
println("t=0.5 MPS cuts:      ", round.(mps_cuts, digits = 4))
println("  pair cuts (2,4) vs 2×dense [1.381, 0.5616]:  ",
            round.([mps_cuts[2], mps_cuts[4]], digits = 4))

# dense single-spin reference ×2
n = np
pref = Vector{Any}(undef, n + 1); pref[1] = ones(1, 1)
for j in 1:n; pref[j+1] = kron(pref[j], Diagonal([1.0, -1.0])); end
c1(j) = kron(kron(pref[j], [0.0 1.0; 0.0 0.0]), Matrix(1.0 * I, 2^(n - j), 2^(n - j)))
sitename(M, j) = kron(kron(Matrix(1.0 * I, 2^(j - 1), 2^(j - 1)), M), Matrix(1.0 * I, 2^(n - j), 2^(n - j)))
H = zeros(8, 8)
for k in 1:2
    H .+= ws[k] .* sitename(Diagonal([0.0, 1.0]), k + 1)
    H .+= V[k] .* (c1(1)' * c1(k + 1) .+ c1(k + 1)' * c1(1))
end
d0 = zeros(8)
for idx in 0:7
    occs = [(idx ÷ 2^(n - j)) % 2 for j in 1:n]
    occs[1] == 0 || continue
    p = 1.0
    for k in 1:2; p *= occs[k + 1] == 0 ? (1 - ns[k]) : ns[k]; end
    d0[idx + 1] = p
end
E, evv = eigen(Hermitian(H))
ρm = evv * diagm(exp.(-im .* E .* t)) * evv' * diagm(d0) * (evv * diagm(exp.(-im .* E .* t)) * evv')
ref = Float64[]
for s in 1:2
    dP = 2^s; dR = 2^(n - s)
    M = zeros(ComplexF64, dP^2, dR^2)
    for row in 0:7, col in 0:7
        M[(row ÷ dR) * dP + (col ÷ dR) + 1, (row % dR) * dR + (col % dR) + 1] = ρm[row + 1, col + 1]
    end
    sv = svdvals(M); p = abs2.(sv); p = p[p .> 1e-14]; p ./= sum(p)
    push!(ref, -sum(p .* log.(p)))
end
println("dense 2× ref:        ", round.(2 .* ref, digits = 4))

# ---------- lossless engine with the coefficient readout ----------
envs = [DMRG.environments(h, DMRG.ExactMPS(c)) for c in ρ.comps]
for _ in 1:10
    foreach(e -> DMRG.exact_timeevolution!(e, -im * 0.05; ishermitian = true), envs)
end
vl = zeros(ComplexF64, 4^L)
for (j, e) in enumerate(envs)
    vl .+= sqrt(ρ.weights[j]) .* mps_dense(DMRG.MPS(e.state))
end
println("\nlossless norm = ", round(norm(vl), digits = 6))
println("lossless cuts: ", round.([vec_cut_entropy(vl, c) for c in 1:L-1], digits = 4),
        "   (dense 2× ref: [1.3811, 0.5617])")

# ---------- TDVP2 accuracy scan ----------
for (δt, D) in ((0.05, 512), (0.01, 512), (0.01, 1024))
    ρx = deepcopy(ρ)
    evolve!(ρx, h; δt, nsteps = round(Int, 0.5 / δt),
            trunc = truncdimcutoff(D = D, ϵ = 1.0e-13, add_back = FermionicTCMPS.MIND))
    vx = zeros(ComplexF64, 4^L)
    for (j, c) in enumerate(ρx.comps)
        vx .+= sqrt(ρ.weights[j]) .* mps_dense(c)
    end
    cuts = [vec_cut_entropy(vx, c) for c in 1:L-1]
    println("TDVP2 δt=$δt D=$D: cuts = ", round.(cuts, digits = 4),
            "   pair-Δ = ", round.([cuts[2] - 1.3811, cuts[4] - 0.5617], digits = 4))
end
