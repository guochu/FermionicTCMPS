# K=2 three-way OSEE convention check (single spin, U=0):
#   dense operator-Schmidt entropy  vs  GaussianStates purify  vs  merged-MPS TDVP2.
using FermionicTCMPS
using DMRG
using GaussianStates
using ImpurityModelBase: discretefermionicbath, spectrumcouplings, fermidirac
using LinearAlgebra, Random

# ---------- model ----------
K = 2
ws = [-0.05, 0.05]
Δω = 0.1
ρs(ω) = (2 / (pi * 0.1^2)) * sqrt(max(0.1^2 - ω^2, 0.0))
fs = [ρs(ω) * Δω for ω in ws]
β = 10.0
x = SISBD(discretefermionicbath(ws, fs; β, μ = 0.0); U = 0.0, εd = 0.0, J = 1.0)
V = spectrumcouplings(x.bath.f)
ns = fermidirac.(β, 0.0, ws)
println("V = ", V, "   ns = ", ns)

# ---------- single-particle star (sites [imp, m1, m2]) ----------
n = K + 1
h = zeros(n, n)
for k in 1:K
    h[1, k+1] = V[k]; h[k+1, 1] = V[k]
    h[k+1, k+1] = ws[k]
end
U1(t) = exp(-im * t .* h)

_suffix_id(nn) = Matrix(1.0 * I, 2^nn, 2^nn)
_kron3(a, b, c) = kron(a, b, c)

# ---------- dense single-spin ρ(t) (8×8) and operator-Schmidt OSEE ----------
function dense_rho_single(t)
    d = 2^n
    prefixes = Vector{Any}(undef, n + 1); prefixes[1] = ones(1, 1)
    for s in 1:n
        prefixes[s+1] = kron(prefixes[s], Diagonal([1.0, -1.0]))
    end
    c(j) = _kron3(prefixes[j], [0.0 1.0; 0.0 0.0], _suffix_id(n - j))
    H = zeros(d, d)
    sitename(M, j) = _kron3(_suffix_id(j - 1), M, _suffix_id(n - j))
    for k in 1:K
        H .+= ws[k] .* sitename(Diagonal([0.0, 1.0]), k + 1)
        H .+= V[k] .* (c(1)' * c(k+1) .+ c(k+1)' * c(1))
    end
    diag0 = zeros(d)
    for idx in 0:(d - 1)
        occs = [(idx ÷ 2^(n - s)) % 2 for s in 1:n]
        occs[1] == 0 || continue
        p = 1.0
        for k in 1:K
            p *= occs[k+1] == 0 ? (1 - ns[k]) : ns[k]
        end
        diag0[idx + 1] = p
    end
    E, ev = eigen(Hermitian(H))
    Um = ev * diagm(exp.(-im .* E .* t)) * ev'
    return Um * diagm(diag0) * Um'
end

"operator-Schmidt entropy across the prefix-s | rest cut of ρ"
function dense_osee(ρ, s)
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

# ---------- GaussianStates OSEE ----------
function gaussian_osee(t, s)
    x0 = diagm(vcat([-20.0], [log(nn / (1 - nn)) for nn in ns]))
    Xt = U1(t) * x0 * adjoint(U1(t))          # ρ(t) = e^{U x₀ U†}
    op = exp(FermionicQuadraticOperator(Xt, zeros(n, n), zeros(n, n)))
    psi = purify(op)
    return entropy(psi, vcat(1:s, n .+ (1:s)))
end

# ---------- MPS merged route (two spins; expect OSEE_MPS = 2 × single-spin) ----------
function mps_entropies(t; δt, D)
    spec = FermionicTCMPS.dm_chain_spec(x)
    entries = FermionicTCMPS._dm_diagonal_entries(x, 0, 0, FermionicTCMPS._gibbs_weight)
    ψ = FermionicTCMPS._merge_channels(spec, [FermionicTCMPS._ExpansionChannel(entries, 1.0)])
    h = liouvillian_mpo(x)
    trunc = truncdimcutoff(D = D, ϵ = 1.0e-13, add_back = FermionicTCMPS.MIND)
    evolve!(ψ, h; δt, nsteps = round(Int, t / δt), trunc)
    canonicalize!(ψ, alg = DMRG.Orthogonalize(DMRG.SVD(), DMRG.notrunc(), normalize = true))
    return DMRG.renyi_entropies(ψ)
end

# ---------- run ----------
ρ0 = dense_rho_single(0.0)
println("ρ₀ trace = ", real(sum(diag(ρ0))))

for t in (0.5, 1.0)
    ρ = dense_rho_single(t)
    println("\n== t = $t ==")
    print("dense  OSEE (s=1..$n): ")
    for s in 1:n
        print(round(dense_osee(ρ, s), digits = 6), "  ")
    end
    println()
    print("gauss  OSEE (s=1..$n): ")
    for s in 1:n
        print(round(gaussian_osee(t, s), digits = 6), "  ")
    end
    println()
    ents = mps_entropies(t; δt = 0.05, D = 256)
    print("MPS    OSEE/2        : ")
    for s in 1:n-1
        print(round(ents[2s] / 2, digits = 6), "  ")
    end
    println("   (δt=0.05, D=256)")
    ents = mps_entropies(t; δt = 0.01, D = 512)
    print("MPS    OSEE/2        : ")
    for s in 1:n-1
        print(round(ents[2s] / 2, digits = 6), "  ")
    end
    println("   (δt=0.01, D=512)")
end
