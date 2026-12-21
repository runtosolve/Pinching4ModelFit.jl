# Fit of the Pinching4 pinching and damage parameters to a cyclic history, with a backbone whose first two forces float.
# This is the "float-backbone, two-stage" calibration that Z. Yeaser developed at RunToSolve for cyclic tests of steel
# deck connections: same free parameters, bounds, objective and search.

"the 38 values of the OpenSees `uniaxialMaterial Pinching4` command, in its order (the damage type follows them)"
const PARAMETER_NAMES = ["ePf1", "ePd1", "ePf2", "ePd2", "ePf3", "ePd3", "ePf4", "ePd4",
                         "eNf1", "eNd1", "eNf2", "eNd2", "eNf3", "eNd3", "eNf4", "eNd4",
                         "rDispP", "rForceP", "uForceP", "rDispN", "rForceN", "uForceN",
                         "gammaK1", "gammaK2", "gammaK3", "gammaK4", "gammaKLimit",
                         "gammaD1", "gammaD2", "gammaD3", "gammaD4", "gammaDLimit",
                         "gammaF1", "gammaF2", "gammaF3", "gammaF4", "gammaFLimit", "gE"]

# the 15 free pinching and damage parameters: rDispP rForceP uForceP rDispN rForceN uForceN, gammaD1-4 gammaDLimit,
# gammaF1 gammaF3 gammaFLimit, gE. Fixed: gammaK = (0, 0, 1, 1, 0), gammaF2 = 0, gammaF4 = 1.
const FREE_LOWER = [0.05, 0.0, 0.0, 0.05, 0.0, 0.0, 0.0, 0.0, 0.01, 0.01, 0.0, 0.0, 0.01, 0.0, 1.0]
const FREE_UPPER = [1.0, 1.0, 0.5, 1.0, 1.0, 0.5, 1.0, 2.0, 4.0, 4.0, 0.95, 1.0, 4.0, 0.95, 60.0]
"default start of the 15 free parameters (the best set of the study in which the method was developed)"
const FREE_START = [0.8837292015072434, 0.582777569846206, 1.5322195303287399e-9, 0.4578112154362586, 0.3892154479252484, 0.00075505229196399,
                    0.22546512224198562, 0.8843772974065527, 0.10000001675565995, 1.8114976278550792, 0.2354231730794618,
                    0.6014762277872481, 1.8031948819572217, 0.2189133588939834, 29.249319177584727]

"the 38 OpenSees values of a set of 19 fit variables (15 free parameters, then the forces of points 1 and 2 each way)"
function opensees_values(θ::AbstractVector, bb::Backbone)
    return [θ[16], bb.strain_p[1], θ[17], bb.strain_p[2], bb.stress_p[3], bb.strain_p[3], bb.stress_p[4], bb.strain_p[4],
            θ[18], bb.strain_n[1], θ[19], bb.strain_n[2], bb.stress_n[3], bb.strain_n[3], bb.stress_n[4], bb.strain_n[4],
            θ[1], θ[2], θ[3], θ[4], θ[5], θ[6],
            0.0, 0.0, 1.0, 1.0, 0.0,
            θ[7], θ[8], θ[9], θ[10], θ[11],
            θ[12], 0.0, θ[13], 1.0, θ[14],
            θ[15]]
end

"""
    simulate(values, d; dmgtype = "cycle") -> force history

The response of the Pinching4 model with the 38 OpenSees values `values` (see [`PARAMETER_NAMES`](@ref)) to the
displacement history `d`, computed with Pinching4Model.jl.
"""
function simulate(v::AbstractVector, d::Vector{Float64}; dmgtype::String = "cycle")
    return Pinching4Model.response(Pinching4Model.Inputs(d, dmgtype, v[2], v[4], v[6], v[8], v[10], v[12], v[14], v[16],
        v[1], v[3], v[5], v[7], v[9], v[11], v[13], v[15], v[17], v[18], v[19], v[20], v[21], v[22],
        v[23], v[24], v[25], v[26], v[27], v[28], v[29], v[30], v[31], v[32], v[33], v[34], v[35], v[36], v[37], v[38]))
end

"""
    fit_pinching4(d, P; backbone = cyclic_backbone(d, P), kwargs...)

Fit a Pinching4 model to the cyclic history `(d, P)` (displacement and force, any consistent units).

The displacements of the backbone and the forces of its points 3 and 4 are kept; the forces of point 1 (within ±40 %)
and of point 2, the peak (within ±20 %), are fitted in each direction together with 15 pinching and damage parameters.
The objective is the squared force error relative to the squared force, plus `w_energy` times the squared relative
error of the total dissipated energy, `w_peak` times the squared errors of the peak forces of each significant cycle,
and `w_backbone` times the squared relative change of the floated backbone forces. The search is a Nelder-Mead
refinement from `start`, then `nseed` particle swarm searches each polished with Nelder-Mead; the best is returned.

Keyword arguments: `dmgtype = "cycle"`, `niter = 120` (swarm iterations), `nmiter = 1500` (Nelder-Mead iterations),
`nseed = 2`, `start = FREE_START`, `cycle_span = 0.06` (cycles whose force range exceeds this fraction of the whole
force range count in the peak term), `min_points = 10` (see [`zero_crossings`](@ref)), `log = nothing` (a function
called with progress text).

Returns a named tuple: `values` (the 38 OpenSees values, see [`PARAMETER_NAMES`](@ref)), `dmgtype`, `force` (the model
response to `d`), `backbone` (as fitted), `metrics` (objective, rmse, nrmse_percent, energy_model, energy_data,
energy_error_percent, peak_positive_model, peak_positive_data, peak_negative_model, peak_negative_data) and `theta`.
"""
function fit_pinching4(d::AbstractVector, P::AbstractVector; backbone::Backbone = cyclic_backbone(d, P), dmgtype::String = "cycle",
                       niter::Int = 120, nmiter::Int = 1500, nseed::Int = 2, start::AbstractVector = FREE_START,
                       w_energy::Float64 = 50.0, w_peak::Float64 = 3.0, w_backbone::Float64 = 0.2,
                       cycle_span::Float64 = 0.06, min_points::Int = 10, log = nothing)
    d = collect(Float64, d); P = collect(Float64, P); bb = backbone
    say(args...) = log === nothing ? nothing : log(string(args...))
    dd = diff(d); SP2 = sum(abs2, P); maxP = maximum(P); minP = minimum(P); Prange = maxP - minP; Pscale = max(maxP, -minP)
    energy(F) = (s = 0.0; @inbounds for i in 1:length(F)-1; s += 0.5 * (F[i] + F[i+1]) * dd[i]; end; s)
    E_data = energy(P)

    # the significant cycles, for the peak term
    zc = zero_crossings(d; min_points)
    cycles = [(zc[i], zc[i+2]) for i in 1:2:length(zc)-2]
    cmax = [maximum(@view P[a:b]) for (a, b) in cycles]; cmin = [minimum(@view P[a:b]) for (a, b) in cycles]
    sel = findall(>(cycle_span * Prange), cmax .- cmin)
    cycles = cycles[sel]; cmax = cmax[sel]; cmin = cmin[sel]; w = cmax .- cmin; sw = sum(w)
    function peak_term(F)
        pk = 0.0
        @inbounds for (j, (a, b)) in enumerate(cycles)
            mx = -Inf; mn = Inf
            for i in a:b
                F[i] > mx && (mx = F[i]); F[i] < mn && (mn = F[i])
            end
            pk += w[j] * (((mx - cmax[j]) / Pscale)^2 + ((mn - cmin[j]) / Pscale)^2)
        end
        return isempty(cycles) ? 0.0 : pk / sw
    end

    lohi(m, frac) = minmax((1 - frac) * m, (1 + frac) * m)
    F0 = [bb.stress_p[1], bb.stress_p[2], bb.stress_n[1], bb.stress_n[2]]            # floated forces, as measured
    lims = [lohi(F0[1], 0.40), lohi(F0[2], 0.20), lohi(F0[3], 0.40), lohi(F0[4], 0.20)]
    LO = vcat(FREE_LOWER, first.(lims)); HI = vcat(FREE_UPPER, last.(lims))
    backbone_term(θ) = sum(((θ[15+k] - F0[k]) / F0[k])^2 for k in 1:4)
    function objective(θ)
        (any(θ .< LO) || any(θ .> HI)) && return 1e18
        F = simulate(opensees_values(θ, bb), d; dmgtype)
        any(!isfinite, F) && return 1e18
        s = 0.0
        @inbounds for i in eachindex(F); s += (F[i] - P[i])^2; end
        return s / SP2 + w_energy * (energy(F) / E_data - 1)^2 + w_peak * peak_term(F) + w_backbone * backbone_term(θ)
    end

    warm = clamp.(vcat(start, F0), LO, HI)
    best = clamp.(Optim.minimizer(optimize(objective, warm, NelderMead(), Optim.Options(iterations = nmiter))), LO, HI); fbest = objective(best)
    say("Nelder-Mead from the start: objective ", round(fbest; sigdigits = 5))
    for seed in 1:nseed
        Random.seed!(seed)
        θs = clamp.(Optim.minimizer(optimize(objective, LO, HI, warm, ParticleSwarm(lower = LO, upper = HI, n_particles = 50), Optim.Options(iterations = niter))), LO, HI)
        θp = clamp.(Optim.minimizer(optimize(objective, θs, NelderMead(), Optim.Options(iterations = nmiter))), LO, HI)
        θk = objective(θp) < objective(θs) ? θp : θs; fk = objective(θk)
        fk < fbest && ((best, fbest) = (θk, fk))
        say("seed ", seed, ": objective ", round(fk; sigdigits = 5), ", best ", round(fbest; sigdigits = 5))
    end

    values = opensees_values(best, bb); F = simulate(values, d; dmgtype)
    rmse = sqrt(sum(abs2, F .- P) / length(F)); E_model = energy(F)
    metrics = (objective = fbest, rmse = rmse, nrmse_percent = 100 * rmse / Prange, energy_model = E_model, energy_data = E_data,
               energy_error_percent = 100 * (E_model - E_data) / E_data, peak_positive_model = maximum(F), peak_positive_data = maxP,
               peak_negative_model = minimum(F), peak_negative_data = minP)
    fitted = Backbone([bb.strain_p...], [best[16], best[17], bb.stress_p[3], bb.stress_p[4]], [bb.strain_n...], [best[18], best[19], bb.stress_n[3], bb.stress_n[4]])
    return (values = values, dmgtype = dmgtype, force = F, backbone = fitted, metrics = metrics, theta = best)
end

"""
    opensees_command(fit; tag = 1) -> String

The OpenSees Tcl command of a fitted model, `uniaxialMaterial Pinching4 tag ... dmgtype`.
"""
opensees_command(fit; tag::Int = 1) = "uniaxialMaterial Pinching4 $tag " * join((string(round(v; sigdigits = 8)) for v in fit.values), " ") * " " * fit.dmgtype

"""
    write_parameters(path, fit)

The 38 values and the damage type of a fitted model as a CSV file with the columns `parameter,value`.
"""
function write_parameters(path::AbstractString, fit)
    open(path, "w") do io
        println(io, "parameter,value")
        for (n, v) in zip(PARAMETER_NAMES, fit.values); println(io, n, ",", v); end
        println(io, "dmgtype,", fit.dmgtype)
    end
    return path
end
