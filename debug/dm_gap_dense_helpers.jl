# Dense star-chain helpers (undoubled physical sites), shared by the dm-gap debug
# scripts. Site ordering: bath modes first, then the impurity at position `imp`,
# with |vac,up,dn,full⟩ per site (d = 2·n_up + n_down) and JW parity on kron order.
using LinearAlgebra

_kron3(A, B, C) = kron(A, B, C)
_suffix_id(n) = Matrix(1.0 * I, 4^n, 4^n)
const _PAR = Diagonal([1.0, -1.0, -1.0, 1.0])
const _CUP = begin m = zeros(4, 4); m[1, 2] = 1.0; m[3, 4] = 1.0; m end   # c↑|up⟩=|0⟩, c↑|↑↓⟩=|↓⟩
const _CDN = begin m = zeros(4, 4); m[1, 3] = 1.0; m[2, 4] = -1.0; m end  # c↓|dn⟩=|0⟩, c↓|↑↓⟩=−|↑⟩
const _NUP = _CUP' * _CUP
const _NDN = _CDN' * _CDN

function dense_star_hamiltonian(ws, coupl; imp = 1, εd = 0.0, U = 0.0)
    K = length(ws); L = K + 1
    prefixes = Vector{Any}(undef, L + 1)
    prefixes[1] = ones(1, 1)
    for s in 1:L
        prefixes[s+1] = kron(prefixes[s], _PAR)
    end
    d = 4^L
    H = zeros(d, d)
    sitename(M, s) = _kron3(_suffix_id(s - 1), M, _suffix_id(L - s))
    H .+= εd .* (sitename(_NUP, imp) .+ sitename(_NDN, imp))
    (U != 0.0) && (H .+= U .* sitename(_NUP * _NDN, imp))
    imp_ops = (_kron3(prefixes[imp], _CUP, _suffix_id(L - imp)),
               _kron3(prefixes[imp], _CDN, _suffix_id(L - imp)))
    modes = filter(s -> s != imp, 1:L)
    for (k, s) in enumerate(modes)
        ops = (_kron3(prefixes[s], _CUP, _suffix_id(L - s)),
               _kron3(prefixes[s], _CDN, _suffix_id(L - s)))
        H .+= ws[k] .* (ops[1]' * ops[1] .+ ops[2]' * ops[2])
        for σ in 1:2
            H .+= coupl[k] .* (imp_ops[σ]' * ops[σ] .+ ops[σ]' * imp_ops[σ])
        end
    end
    return H
end

_occ_of(L, idx) = begin
    occs = Vector{Tuple{Int,Int}}(undef, L)
    for s in 1:L
        d = (idx - 1) ÷ 4^(L - s) % 4
        occs[s] = (d == 1 || d == 3 ? 1 : 0, d >= 2 ? 1 : 0)
    end
    occs
end

"dense diagonal of ρ₀ over the star fock basis (imp sharp at physical site `imp`
+ per-mode Gibbs weights over the remaining sites)"
function dense_rho0_diag(ns, imp_up, imp_down; imp = 1)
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

function dense_star_evolved(H, diag0, t)
    E, V = eigen(Hermitian(Matrix(H)))
    U = V * diagm(exp.(.-im .* E .* t)) * V'
    return U * diagm(diag0) * U'
end

"(⟨n_up⟩, ⟨n_dn⟩) at physical site `imp` of a star-chain ρ matrix"
function dense_star_occupations(ρ; imp = 1)
    L = round(Int, log(4, size(ρ, 1)))
    nup = _kron3(_suffix_id(imp - 1), _NUP, _suffix_id(L - imp))
    ndn = _kron3(_suffix_id(imp - 1), _NDN, _suffix_id(L - imp))
    return real(sum(diag(nup) .* diag(ρ))), real(sum(diag(ndn) .* diag(ρ)))
end
