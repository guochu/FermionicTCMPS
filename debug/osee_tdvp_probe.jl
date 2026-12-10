# MPS-side accuracy probe at K=2: lossless engine (exact) vs TDVP2 settings.
using FermionicTCMPS
using DMRG
using GaussianStates
using ImpurityModelBase: discretefermionicbath, spectrumcouplings, fermidirac
using LinearAlgebra, Random

K = 2
ws = [-0.05, 0.05]
Δω = 0.1
ρs(ω) = (2 / (pi * 0.1^2)) * sqrt(max(0.1^2 - ω^2, 0.0))
fs = [ρs(ω) * Δω for ω in ws]
β = 10.0
x = SISBD(discretefermionicbath(ws, fs; β, μ = 0.0); U = 0.0, εd = 0.0, J = 1.0)
V = spectrumcouplings(x.bath.f)
ns = fermidirac.(β, 0.0, ws)

n = K + 1
h = zeros(n, n)
for k in 1:K
    h[1, k+1] = V[k]; h[k+1, 1] = V[k]; h[k+1, k+1] = ws[k]
end
U1(t) = exp(-im * t .* h)

function dense_osee_single(t, s)
    # dense single-spin ρ(t), operator-Schmidt entropy across prefix s
    prefixes = Vector{Any}(undef, n + 1); prefixes[1] = ones(1, 1)
    for j in 1:n; prefixes[j+1] = kron(prefixes[j], Diagonal([1.0, -1.0])); end
    c(j) = kron(kron(prefixes[j], [0.0 1.0; 0.0 0.0]), Matrix(1.0 * I, 2^(n - j), 2^(n - j)))
    sitename(M, j) = kron(kron(Matrix(1.0 * I, 2^(j - 1), 2^(j - 1)), M), Matrix(1.0 * I, 2^(n - j), 2^(n - j)))
    H = zeros(2^n, 2^n)
    for k in 1:K
        H .+= ws[k] .* sitename(Diagonal([0.0, 1.0]), k + 1)
        H .+= V[k] .* (c(1)' * c(k + 1) .+ c(k + 1)' * c(1))
    end
    diag0 = zeros(2^n)
    for idx in 0:(2^n - 1)
        occs = [(idx ÷ 2^(n - j)) % 2 for j in 1:n]
        occs[1] == 0 || continue
        p = 1.0
        for k in 1:K; p *= occs[k + 1] == 0 ? (1 - ns[k]) : ns[k]; end
        diag0[idx + 1] = p
    end
    E, ev = eigen(Hermitian(H))
    Um = ev * diagm(exp.(-im .* E .* t)) * ev'
    ρ = Um * diagm(diag0) * Um'
    dP = 2^s; dR = 2^(n - s)
    M = zeros(ComplexF64, dP^2, dR^2)
    for row in 0:(2^n - 1), col in 0:(2^n - 1)
        aket = row ÷ dR; bket = row % dR
        abra = col ÷ dR; dbra = col % dR
        M[aket * dP + abra + 1, bket * dR + dbra + 1] = ρ[row + 1, col + 1]
    end
    sv = svdvals(M); sv = sv[sv .> 1e-14]; p = abs2.(sv); p ./= sum(p)
    return -sum(p .* log.(p))
end

function gaussian_osee(t, s)
    x0 = diagm(vcat([-20.0], [log(nn / (1 - nn)) for nn in ns]))
    Xt = U1(t) * x0 * adjoint(U1(t))
    op = exp(FermionicQuadraticOperator(Xt, zeros(n, n), zeros(n, n)))
    psi = purify(op)
    return entropy(psi, vcat(1:s, n .+ (1:s)))
end

"merged dm MPS helpers"
function merged_rho0()
    spec = FermionicTCMPS.dm_chain_spec(x)
    entries = FermionicTCMPS._dm_diagonal_entries(x, 0, 0, FermionicTCMPS._gibbs_weight)
    return FermionicTCMPS._merge_channels(spec, [FermionicTCMPS._ExpansionChannel(entries, 1.0)])
end

function entropies_of(ψ)
    canonicalize!(ψ, alg = DMRG.Orthogonalize(DMRG.SVD(), DMRG.notrunc(), normalize = true))
    return DMRG.renyi_entropies(ψ)
end

for t in (0.5, 1.0)
    println("== t = $t ==")
    ref = [dense_osee_single(t, s) for s in 1:n-1]
    println("  exact (2×dense/2... per-spin):  ", round.(ref, digits = 6))
    g = [gaussian_osee(t, s) for s in 1:n-1]
    println("  gaussian check:                ", round.(g, digits = 6),
            "   max|Δ| = ", maximum(abs.(ref .- g)))

    # lossless engine on the merged state
    ψ = merged_rho0()
    hmpo = liouvillian_mpo(x)
    env = DMRG.environments(hmpo, DMRG.ExactMPS(ψ))
    δt = 0.05
    for _ in 1:round(Int, t / δt)
        DMRG.exact_timeevolution!(env, -im * δt; ishermitian = true)
    end
    ents = entropies_of(DMRG.MPS(env.state))
    println("  lossless  OSEE/2:              ", round.([ents[2s] / 2 for s in 1:n-1], digits = 6))

    for (δt, D, ab) in ((0.05, 256, FermionicTCMPS.MIND), (0.05, 256, 0),
                        (0.05, 512, FermionicTCMPS.MIND), (0.01, 256, FermionicTCMPS.MIND))
        ψ = merged_rho0()
        trunc = truncdimcutoff(D = D, ϵ = 1.0e-13, add_back = ab)
        evolve!(ψ, hmpo; δt, nsteps = round(Int, t / δt), trunc)
        ents = entropies_of(ψ)
        vals = [ents[2s] / 2 for s in 1:n-1]
        println("  TDVP2 δt=$δt D=$D ab=$ab:  ", round.(vals, digits = 6),
                "   max|Δ| = ", round(maximum(abs.(vals .- ref)), digits = 4))
    end
end
