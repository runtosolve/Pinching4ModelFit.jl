using Pinching4ModelFit, Test, DelimitedFiles

# Reference: the official OpenSees Pinching4 material (openseespy 3.8.0) driven through displacement histories by
# test/opensees_reference/opensees_reference.py. Cases: the OpenSees wiki example (RCyclicPinch.tcl) with the damage
# types "energy" and "cycle", and the same kind of model on an envelope that softens after its second point.
const REF = joinpath(@__DIR__, "opensees_reference")
const CASES = readdlm(joinpath(REF, "cases.csv"), ',', header = true)[1]
reference(name) = (h = readdlm(joinpath(REF, name * ".csv"), ',', header = true)[1]; (Float64.(h[:, 1]), Float64.(h[:, 2])))
row(name) = findfirst(==(name), CASES[:, 1])

@testset "the model reproduces OpenSees" begin
    for k in axes(CASES, 1)
        d, F = reference(CASES[k, 1])
        Fm = simulate(Float64.(CASES[k, 3:40]), d; dmgtype = String(CASES[k, 2]))
        @test maximum(abs, Fm .- F) < 1e-9 * maximum(abs, F)        # the reference file holds 12 significant digits
    end
end

@testset "backbone reduction" begin
    D = collect(0:0.01:3.0); P = [x <= 1 ? 10 * sqrt(x) : 10 - 3 * (x - 1) for x in D]     # peak 10 at 1, then softening to 4 at 3
    b = reduce_curve_to_4(D, P)
    @test b[2, :] ≈ [1.0, 10.0]
    @test b[1, 2] ≈ 4.0 && b[3, 2] ≈ 8.0 && b[4, :] ≈ [3.0, 4.0]
    @test issorted(b[:, 1])
    area(x, y) = sum(0.5 * (y[i] + y[i+1]) * (x[i+1] - x[i]) for i in 1:length(x)-1)
    @test area([0; b[1:2, 1]], [0; b[1:2, 2]]) ≈ area(D[1:101], P[1:101]) rtol = 1e-6       # the rising branch keeps its area
    @test area(b[2:4, 1], b[2:4, 2]) ≈ area(D[101:end], P[101:end]) rtol = 1e-6             # and so does the softening branch
    @test reduce_curve_to_4(D[1:101], P[1:101])[3:4, 1] ≈ [1.25, 1.6]                      # no softening in the data: an assumed tail

    d, F = reference("softening_cycle")
    bb = cyclic_backbone(d, F)
    @test bb.stress_p[2] ≈ maximum(F) && bb.stress_n[2] ≈ minimum(F)
    @test 0.004 < bb.strain_p[2] < 0.007 && issorted(bb.strain_p) && issorted(bb.strain_n; rev = true)
    dr, Fr = resample(d[1:50:end], F[1:50:end], 5000)
    @test length(dr) == 5000 && dr[1] == d[1] && Fr[end] ≈ F[1:50:end][end]
    @test maximum(Fr) <= maximum(F[1:50:end])
    @test maximum(Fr) ≈ maximum(F[1:50:end]) rtol = 0.02          # interpolation only
end

@testset "the fit recovers an OpenSees response" begin
    # fit the OpenSees response of a known model (every fourth point, one search seed, to keep the test short)
    k = row("softening_cycle"); d, F = reference("softening_cycle"); d = d[1:4:end]; F = F[1:4:end]; v = Float64.(CASES[k, 3:40])
    fit = fit_pinching4(d, F; nseed = 1)
    m = fit.metrics
    @test m.nrmse_percent < 4.0                                     # force history
    @test abs(m.energy_error_percent) < 1.0                         # dissipated energy
    @test isapprox(m.peak_positive_model, m.peak_positive_data; rtol = 0.08) && isapprox(m.peak_negative_model, m.peak_negative_data; rtol = 0.08)
    names = PARAMETER_NAMES; val(n) = fit.values[findfirst(==(n), names)]; ref(n) = v[findfirst(==(n), names)]
    @test isapprox(val("rDispP"), ref("rDispP"); atol = 0.1) && isapprox(val("rForceP"), ref("rForceP"); atol = 0.1)      # the pinching point
    @test isapprox(val("ePd2"), ref("ePd2"); rtol = 0.15) && isapprox(val("ePf2"), ref("ePf2"); rtol = 0.10)              # the peak of the envelope
    @test val("gammaK1") == 0 && val("gammaK3") == 1 && val("gammaF2") == 0 && val("gammaF4") == 1                        # the fixed values
    @test fit.force == simulate(fit.values, d; dmgtype = fit.dmgtype)
    cmd = opensees_command(fit; tag = 7)
    @test startswith(cmd, "uniaxialMaterial Pinching4 7 ") && endswith(cmd, " cycle") && length(split(cmd)) == 3 + 38 + 1
    path = write_parameters(joinpath(mktempdir(), "p.csv"), fit); t = readdlm(path, ',')
    @test size(t) == (40, 2) && t[2, 1] == "ePf1" && t[40, 2] == "cycle"
end
