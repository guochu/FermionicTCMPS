# ==============================================================================
# Real-time evolution driven by two-site TDVP.
#
# Projection note (seeding): with coupling terms spanning beyond the current
# sweep pair, the two-site projection zeroes the corresponding amplitudes when
# the bond spaces carry no directions for them yet — from a sharp product state
# the dynamics then gets stuck (Kohn–Santoro 2107.02807, Appendix C, "TDVP
# beyond nearest neighbor"). The prescribed cure is a minimum bond dimension:
# keep discarded singular directions via the truncation's add_back, so the
# tangent space retains room for the not-yet-seeded amplitudes. The pipeline
# defaults therefore use truncdimcutoff(D, ϵ, add_back = MIND) with MIND = 10
# (the value validated in the KS appendix).
# ==============================================================================

const MIND = 10   # minimum bond dimension kept for the projection directions

"pipeline default truncation for real-time evolution: D=256, ϵ=1e-10, two-site
projection seeding crutch `add_back = MIND` (KS 2107.02807 App. C)"
default_trunc() = truncdimcutoff(D = 256, ϵ = 1.0e-10, add_back = MIND)

"dm-route default truncation: SAME numbers as `default_trunc()` (D=256, ϵ=1e-10,
add_back = MIND), typed for the dense FiniteMPSAlgorithms backend"
dm_default_trunc() = FMA.truncdimcutoff(D = 256, ϵ = 1.0e-10, add_back = MIND)

function _tdvp2(δt::Real, trunc::DMRG.TruncationDimCutoff)
    return TDVP2(stepsize = -im * δt, ishermitian = true, trunc = trunc)
end

"""
    evolve!(ψ, h; δt, nsteps, trunc=default_trunc())
    evolve!(ψ::FMA.CanonicalMPS, h::FMA.AbstractMPO; δt, nsteps, trunc=dm_default_trunc())
    evolve!(ψ, h, tspan; δt, trunc=default_trunc())

Evolve `ψ` under the MPO Hamiltonian `h` in real time (|ψ⟩ → exp(−iHt)|ψ⟩) with
two-site TDVP, one full left+right sweep per step, truncating with `trunc`.
`tspan = (t₀, t₁)` evolves for `(t₁ − t₀)/δt` steps; the MPS is modified in place
and returned. The `FMA.CanonicalMPS` method drives the dense backend (dm route);
`h` may be an `FMA.MPOHamiltonian` (converted to a plain `FMA.MPO` once, so the
two-site effective Hamiltonian does not re-densify the Schur blocks at every
local multiplication).
"""
function evolve!(ψ::FMA.CanonicalMPS, h::FMA.AbstractMPO; δt::Real, nsteps::Integer,
                 trunc::FMA.TruncationScheme = dm_default_trunc())
    alg = FMA.TDVP2(stepsize = -im * δt, trunc = trunc, ishermitian = true, verbosity = 0)
    cache = FMA.DMRGCache(ψ, h isa FMA.MPOHamiltonian ? FMA.MPO(h) : h)
    for _ in 1:nsteps
        FMA.sweep!(cache, alg)
    end
    return ψ
end

"""
    evolve!(ψ, h; δt, nsteps, trunc=default_trunc())
    evolve!(ψ, h, tspan; δt, trunc=default_trunc())

Evolve `ψ` under the MPO Hamiltonian `h` in real time (|ψ⟩ → exp(−iHt)|ψ⟩) with
two-site TDVP, one full left+right sweep per step, truncating with `trunc`.
`tspan = (t₀, t₁)` evolves for `(t₁ − t₀)/δt` steps; the MPS is modified in place
and returned.
"""
function evolve!(ψ, h; δt::Real, nsteps::Integer,
                 trunc::DMRG.TruncationDimCutoff = default_trunc())
    alg = _tdvp2(δt, trunc)
    cache = environments(h, ψ)
    for _ in 1:nsteps
        sweep!(cache, alg)
    end
    return ψ
end

function evolve!(ψ, h, tspan::Tuple{<:Real,<:Real}; δt::Real, kwargs...)
    nsteps = round(Int, (tspan[2] - tspan[1]) / δt)
    return evolve!(ψ, h; δt = δt, nsteps = nsteps, kwargs...)
end
