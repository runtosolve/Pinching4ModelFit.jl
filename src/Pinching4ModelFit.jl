module Pinching4ModelFit

using Statistics, Random, Optim, Pinching4Model

export Backbone, cyclic_backbone, first_increment_envelope, reduce_curve_to_4, resample
export fit_pinching4, simulate, opensees_command, write_parameters, PARAMETER_NAMES

include("backbone.jl")
include("fit.jl")

function define_cyclic_loops(Disp, Force)

    signs = sign.(Force)

    crossing_index = []
    for i=1:(size(signs)[1] - 1)

        if signs[i+1] != signs[i]
            push!(crossing_index, i)
        end

    end

    num_half_loops = length(crossing_index) - 1

    half_loops = []
    for i=1:num_half_loops

        half_loop = (Δ = Disp[crossing_index[i]:crossing_index[i+1]], F = Force[crossing_index[i]:crossing_index[i+1]])
        push!(half_loops, half_loop)

    end


    # index = 2
    # scatterlines(half_loops[index].Δ, half_loops[index].F)



    num_loops = floor(Int, num_half_loops / 2)

    loops = []

    for i=1:num_loops
        loop = (Δ = [half_loops[1 + 2*(i-1)].Δ; half_loops[2 + 2*(i-1)].Δ[2:end-1]], F = [half_loops[1 + 2*(i-1)].F; half_loops[2 + 2*(i-1)].F[2:end-1]])
        push!(loops, loop)
    end

    return loops 

end




function calculate_energy_per_loop(loops)

    E_loops = []

    for i in eachindex(loops)

        F = loops[i].F 
        Δ = loops[i].Δ

        # Fi = [mean([F[i], F[i+1]]) for i = 1:length(F)-1]
        # Δi = diff(Δ)

        # E_total = Fi' * Δi

        E = calculate_energy(Δ, F)

        push!(E_loops, E)

    end

    return E_loops

end


function calculate_energy(Δ, F)

    Fi = [mean([F[i], F[i+1]]) for i = 1:length(F)-1]
    Δi = diff(Δ)

    E = Fi' * Δi

    return E

end






function P4_objective_function(x, p)

    E_test_loops, d, dmgtype, backbone, loop_indices = p


    #map backbone 
    strain1p = backbone.strain[1]
    strain2p = backbone.strain[2]
    strain3p = backbone.strain[3]
    strain4p = backbone.strain[4]
    strain1n = -strain1p
    strain2n = -strain2p
    strain3n = -strain3p
    strain4n = -strain4p

    stress1p = backbone.stress[1]
    stress2p = backbone.stress[2]
    stress3p = backbone.stress[3]
    stress4p = backbone.stress[4]
    stress1n = -stress1p
    stress2n = -stress2p
    stress3n = -stress3p
    stress4n = -stress4p

    #map dependent variables that will be solved for 
    rDispP,
    rForceP,
    uForceP,
    rDispN,
    rForceN,
    uForceN,


    gammaK1,
    gammaK2,
    gammaK3,
    gammaK4,
    gammaKLimit,

    gammaD1,
    gammaD2,
    gammaD3,
    gammaD4,
    gammaDLimit,

    gammaF1,
    gammaF2,
    gammaF3,
    gammaF4,
    gammaFLimit,

    gE = x

    #define P4 inputs 
    inputs = Pinching4Model.Inputs(
        d,
        dmgtype,


        strain1p,
        strain2p,
        strain3p,
        strain4p,
        strain1n,
        strain2n,
        strain3n,
        strain4n,

        stress1p,
        stress2p,
        stress3p,
        stress4p,
        stress1n,
        stress2n,
        stress3n,
        stress4n,


        rDispP,
        rForceP,
        uForceP,
        rDispN,
        rForceN,
        uForceN,


        gammaK1,
        gammaK2,
        gammaK3,
        gammaK4,
        gammaKLimit,

        gammaD1,
        gammaD2,
        gammaD3,
        gammaD4,
        gammaDLimit,

        gammaF1,
        gammaF2,
        gammaF3,
        gammaF4,
        gammaFLimit,

        gE
    )

    #P4 response
    F_P4 = Pinching4Model.response(inputs)

    #P4 loops
    P4_loops = get_loops_from_indices(loop_indices, d, F_P4)

    #P4 energy per loop 
    E_P4_loops = Pinching4ModelFit.calculate_energy_per_loop(P4_loops)

    #SSE 
    E_diff = (E_test_loops .- E_P4_loops).^2
    SSE = sqrt(sum(E_diff))

    println(SSE)

    return SSE 

end






function P4_objective_function_no_damage(x, p)

    E_test_loops, d, dmgtype, backbone, loop_indices = p


    #map backbone 
    strain1p = backbone.strain[1]
    strain2p = backbone.strain[2]
    strain3p = backbone.strain[3]
    strain4p = backbone.strain[4]
    strain1n = -strain1p
    strain2n = -strain2p
    strain3n = -strain3p
    strain4n = -strain4p

    stress1p = backbone.stress[1]
    stress2p = backbone.stress[2]
    stress3p = backbone.stress[3]
    stress4p = backbone.stress[4]
    stress1n = -stress1p
    stress2n = -stress2p
    stress3n = -stress3p
    stress4n = -stress4p

    #map dependent variables that will be solved for 
    rDispP,
    rForceP,
    uForceP,
    rDispN,
    rForceN,
    uForceN = x

    # no damage 
    gammaK1 = 0.0
    gammaK2 = 0.0
    gammaK3 = 0.0
    gammaK4 = 0.0
    gammaKLimit = 0.0

    gammaD1 = 0.0
    gammaD2 = 0.0
    gammaD3 = 0.0
    gammaD4 = 0.0
    gammaDLimit = 0.0

    gammaF1 = 0.0
    gammaF2 = 0.0
    gammaF3 = 0.0
    gammaF4 = 0.0
    gammaFLimit = 0.0

    gE = 0.0

    #define P4 inputs 
    inputs = Pinching4Model.Inputs(
        d,
        dmgtype,


        strain1p,
        strain2p,
        strain3p,
        strain4p,
        strain1n,
        strain2n,
        strain3n,
        strain4n,

        stress1p,
        stress2p,
        stress3p,
        stress4p,
        stress1n,
        stress2n,
        stress3n,
        stress4n,


        rDispP,
        rForceP,
        uForceP,
        rDispN,
        rForceN,
        uForceN,


        gammaK1,
        gammaK2,
        gammaK3,
        gammaK4,
        gammaKLimit,

        gammaD1,
        gammaD2,
        gammaD3,
        gammaD4,
        gammaDLimit,

        gammaF1,
        gammaF2,
        gammaF3,
        gammaF4,
        gammaFLimit,

        gE
    )

    #P4 response
    F_P4 = Pinching4Model.response(inputs)

    #P4 loops
    P4_loops = get_loops_from_indices(loop_indices, d, F_P4)

    #P4 energy per loop 
    E_P4_loops = Pinching4ModelFit.calculate_energy_per_loop(P4_loops)

    #SSE 
    E_diff = (E_test_loops .- E_P4_loops).^2
    SSE = sqrt(sum(E_diff))

    println(SSE)

    return SSE 

end




function get_loop_indices(loops)

    num_points_per_loop = [length(loops[i].F) for i in eachindex(loops)]

    loop_index_sums = cumsum(num_points_per_loop)

    sum(num_points_per_loop)

    loop_indices = []
    for i in eachindex(loops)

        if i == 1
            loop_index = 1:loop_index_sums[i]
        else
            loop_index = loop_index_sums[i-1]+1:loop_index_sums[i]
        end

        push!(loop_indices, loop_index)

    end

    return loop_indices

end


function get_loops_from_indices(loop_indices, Δ, F)

    loops = []
    for i in eachindex(loop_indices)
        loop = (Δ = Δ[loop_indices[i]], F = F[loop_indices[i]])
        push!(loops, loop)
    end

    return loops

end



end # module Pinching4ModelFit
