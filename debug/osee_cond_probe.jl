# Numerical conditioning ladder for the general-exp purify path: impurity log-weight.
using GaussianStates, LinearAlgebra

n = 3
ws = [-0.05, 0.05]
V = [1.0495225056914449, 1.0495225056914449]
ns = 1 ./ (exp.(10 .* ws) .+ 1)
h = zeros(n, n)
for k in 1:2
    h[1, k+1] = V[k]; h[k+1, 1] = V[k]; h[k+1, k+1] = ws[k]
end
t = 0.5
U1 = exp(-im * t .* h)

# dense many-body ρ(t)
prefixes = Vector{Any}(undef, 4); prefixes[1] = ones(1, 1)
for s in 1:3; prefixes[s+1] = kron(prefixes[s], Diagonal([1.0, -1.0])); end
c(j) = kron(kron(prefixes[j], [0.0 1.0; 0.0 0.0]), Matrix(1.0 * I, 2^(3 - j), 2^(3 - j)))
sitename(M, j) = kron(kron(Matrix(1.0 * I, 2^(j - 1), 2^(j - 1)), M), Matrix(1.0 * I, 2^(3 - j), 2^(3 - j)))
H = zeros(8, 8)
for k in 1:2
    global H
    H .+= ws[k] .* sitename(Diagonal([0.0, 1.0]), k + 1)
    H .+= V[k] .* (c(1)' * c(k + 1) .+ c(k + 1)' * c(1))
end
diag0 = zeros(8)
for idx in 0:7
    occs = [(idx ÷ 2^(3 - s)) % 2 for s in 1:3]
    occs[1] == 0 || continue
    p = 1.0
    for k in 1:2; p *= occs[k + 1] == 0 ? (1 - ns[k]) : ns[k]; end
    diag0[idx + 1] = p
end
E, ev = eigen(Hermitian(H))
Um = ev * diagm(exp.(-im .* E .* t)) * ev'
ρ = Um * diagm(diag0) * Um'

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

for ximp in (-5.0, -10.0, -20.0, -40.0)
    x0 = diagm(vcat([ximp], [log(nn / (1 - nn)) for nn in ns]))
    Xt = U1 * x0 * adjoint(U1)
    op = exp(FermionicQuadraticOperator(Xt, zeros(n, n), zeros(n, n)))
    psi = purify(op)
    println("ximp=$ximp: ispure = ", ispure(psi), "  purity = ", round(purity(psi), digits = 6),
            "  S(cut1) = ", round(entropy(psi, [1, n + 1]), digits = 6),
            "  S(cut2) = ", round(entropy(psi, [1, 2, n + 1, n + 2]), digits = 6))
end
println("dense:      S(cut1) = ", round(dense_osee(ρ, 1), digits = 6),
        "  S(cut2) = ", round(dense_osee(ρ, 2), digits = 6))
