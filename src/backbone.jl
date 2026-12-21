# Backbone of a Pinching4 model from test or analysis data: four points each way, the peak at point 2.
# After the float-backbone work of Z. Yeaser (RunToSolve).

"trapezoidal integral of `y` over `x`"
function trapz(x::AbstractVector, y::AbstractVector)
    s = 0.0
    @inbounds for i in 1:length(x)-1
        s += 0.5 * (y[i] + y[i+1]) * (x[i+1] - x[i])
    end
    return s
end

"the `x` where `y` first crosses `ylev`, by linear interpolation; `x[end]` when it never does"
function first_crossing(x::AbstractVector, y::AbstractVector, ylev::Real)
    @inbounds for i in 2:length(x)
        if (y[i-1] - ylev) * (y[i] - ylev) <= 0 && y[i] != y[i-1]
            return x[i-1] + (ylev - y[i-1]) / (y[i] - y[i-1]) * (x[i] - x[i-1])
        end
    end
    return x[end]
end

"""
    zero_crossings(d; min_points = 10)

Indices that split a cyclic displacement history into half cycles: the start, then every sign change of `d` that is
more than `min_points` points after the one before (closer ones are noise about zero). A history with fewer points
than that in its smallest half cycle should be passed through [`resample`](@ref) first.
"""
function zero_crossings(d::AbstractVector; min_points::Int = 10)
    n = length(d)
    zc = vcat(1, findall(<=(0.0), d[1:n-1] .* d[2:n]))
    return zc[vcat(1, 1 .+ findall(>(min_points), diff(zc)))]
end

"""
    resample(d, P, n) -> (d, P)

The history at `n` points equally spaced along the travel (the sum of |Δd|), by linear interpolation. Use it for a
history with few or unevenly spaced points, e.g. the converged increments of a finite element run.
"""
function resample(d::AbstractVector, P::AbstractVector, n::Int)
    trav = [0.0; cumsum(abs.(diff(d)))]
    keep = [true; diff(trav) .> 0]; trav = trav[keep]; d0 = d[keep]; P0 = P[keep]
    s = range(0, trav[end], length = n); dn = zeros(n); Pn = zeros(n); k = 1
    for (i, si) in enumerate(s)
        while k < length(trav) - 1 && trav[k+1] < si; k += 1; end
        t = (si - trav[k]) / (trav[k+1] - trav[k])
        dn[i] = d0[k] + t * (d0[k+1] - d0[k]); Pn[i] = P0[k] + t * (P0[k+1] - P0[k])
    end
    return dn, Pn
end

"""
    first_increment_envelope(d, P) -> (negative, positive)

The first-cycle envelope of a cyclic history: for every half cycle that reaches a new displacement amplitude, the point
of largest force of that half cycle. Each is a vector of `(displacement, force)`, by increasing |displacement|.
"""
function first_increment_envelope(d::AbstractVector, P::AbstractVector; min_points::Int = 10)
    zc = zero_crossings(d; min_points)
    pos = Tuple{Float64,Float64}[]; neg = Tuple{Float64,Float64}[]; maxpos = 0.0; maxneg = 0.0
    for i in 1:length(zc)-1
        a, b = zc[i], zc[i+1]; rng = a:b
        dext = d[a + findmax(abs.(@view d[rng]))[2] - 1]
        if dext > maxpos + 1e-6 * max(1.0, abs(maxpos))
            idx = a + findmax(@view P[rng])[2] - 1; push!(pos, (d[idx], P[idx])); maxpos = dext
        elseif dext < maxneg - 1e-6 * max(1.0, abs(maxneg))
            idx = a + findmin(@view P[rng])[2] - 1; push!(neg, (d[idx], P[idx])); maxneg = dext
        end
    end
    return neg, pos
end

"""
    reduce_curve_to_4(D, P; k1 = 0.40, k3 = 0.80) -> 4×2 matrix [d p]

Four backbone points from a positive force-displacement curve (`D` increasing from zero, `P` rising to a peak and then
softening), keeping the area under the rising and the softening branch:

1. before the peak, at the force `k1 Pmax` (its displacement from the area under the rising branch);
2. the peak;
3. after the peak, at the force `k3 Pmax` (its displacement from the area under the softening branch);
4. the end of the curve.

When the area gives a displacement outside its branch, the displacement where the curve crosses that force is used.
A curve that ends at its peak gets a mild assumed softening branch (to 0.4 Pmax at 1.6 times the peak displacement).
"""
function reduce_curve_to_4(D::AbstractVector, P::AbstractVector; k1::Float64 = 0.40, k3::Float64 = 0.80)
    Pmax, ip = findmax(P); Dpk = D[ip]
    Dr = collect(Float64, @view D[1:ip]); Pr = collect(Float64, @view P[1:ip])
    if Dr[1] > 1e-9 * Dpk
        pushfirst!(Dr, 0.0); pushfirst!(Pr, 0.0)
    end
    P1 = k1 * Pmax
    D1 = ((P1 + Pmax) * Dpk - 2 * trapz(Dr, Pr)) / Pmax
    (isfinite(D1) && 0.0 < D1 < Dpk) || (D1 = first_crossing(Dr, Pr, P1))
    D1 = clamp(D1, 0.03 * Dpk, 0.7 * Dpk)                 # a point 1 at zero displacement would make the initial stiffness infinite
    Dend = D[end]; Pend = P[end]
    if ip < length(D) && Dend > Dpk * (1 + 1e-9)
        Dd = collect(Float64, @view D[ip:end]); Pd = collect(Float64, @view P[ip:end])
        P3 = clamp(k3 * Pmax, min(Pend, Pmax) + 1e-6 * Pmax, max(Pend, Pmax) - 1e-6 * Pmax)
        D3 = abs(Pmax - Pend) > 1e-9 * Pmax ? (2 * trapz(Dd, Pd) + (Pmax + P3) * Dpk - (P3 + Pend) * Dend) / (Pmax - Pend) : 0.5 * (Dpk + Dend)
        (isfinite(D3) && Dpk < D3 < Dend) || (D3 = first_crossing(Dd, Pd, P3))
        D3 = clamp(D3, Dpk + 0.03 * (Dend - Dpk), Dend - 0.03 * (Dend - Dpk))
    else
        P3 = k3 * Pmax; D3 = 1.25 * Dpk; Dend = 1.6 * Dpk; Pend = 0.4 * Pmax
    end
    return [D1 P1; Dpk Pmax; D3 P3; Dend Pend]
end

"""
    Backbone(strain_p, stress_p, strain_n, stress_n)

The eight points of a Pinching4 envelope: points 1 to 4 on the positive side and on the negative side (negative values).
"""
struct Backbone
    strain_p::Vector{Float64}
    stress_p::Vector{Float64}
    strain_n::Vector{Float64}
    stress_n::Vector{Float64}
end

"""
    cyclic_backbone(d, P; monotonic = nothing) -> Backbone

The backbone of a cyclic history `(d, P)`, reduced from its first-cycle envelope with [`reduce_curve_to_4`](@ref).
With `monotonic = (D, P)` the positive side comes from that monotonic curve instead (the usual choice when a
monotonic test of the same specimen type exists).
"""
function cyclic_backbone(d::AbstractVector, P::AbstractVector; monotonic = nothing, min_points::Int = 10)
    neg, pos = first_increment_envelope(d, P; min_points)
    length(neg) >= 2 || error("the negative envelope has fewer than 2 points")
    n4 = reduce_curve_to_4([-p[1] for p in neg], [-p[2] for p in neg])
    if monotonic === nothing
        length(pos) >= 2 || error("the positive envelope has fewer than 2 points")
        p4 = reduce_curve_to_4([p[1] for p in pos], [p[2] for p in pos])
    else
        D, Pm = monotonic; keep = D .>= 0
        p4 = reduce_curve_to_4(D[keep], Pm[keep])
    end
    return Backbone(p4[:, 1], p4[:, 2], -n4[:, 1], -n4[:, 2])
end
