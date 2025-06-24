module Pinching4ModelFit

using Statistics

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


end # module Pinching4ModelFit
