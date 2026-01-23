module Misc

export calculate_fitnesses, ensure_package,  format_time

function calculate_fitnesses(selection_coefficient::Float64,
                             dominance_coefficient_winter::Float64,
                             dominance_coefficient_summer::Float64,
                             vp::Float64)::NTuple{2,NTuple{4,NTuple{3, Float64}}}
    @assert vp in [0., 0.5] "value of vp not implemented"

    total_fitnesses::NTuple{4,NTuple{3, Float64}} = ((1. + selection_coefficient * dominance_coefficient_winter , 1., 1. - selection_coefficient), #winter first half
                                                     (1. - selection_coefficient                                , 1., 1. + selection_coefficient), #winter second half
                                                     (1. + selection_coefficient * dominance_coefficient_summer , 1., 1. - selection_coefficient), #summer first half
                                                     (1. - selection_coefficient                                , 1., 1. + selection_coefficient)) #summer second half
    total_fitnesses = (x -> round.(x, digits = 6)).(total_fitnesses)
    if vp == 0.
        return (total_fitnesses, (x -> x .* 0).(total_fitnesses))
    end

    return ((x -> sqrt.(x)).(total_fitnesses), (x -> sqrt.(x)).(total_fitnesses))
end

#=
function calculate_fitnesses(selection_coefficient::Float64,
                             dominance_coefficient_winter::Float64,
                             dominance_coefficient_summer::Float64,
                             vp::Float64)::NTuple{2,NTuple{4,NTuple{3, Float64}}}
    @assert vp in [0., 0.5] "value of vp not implemented"
    #@assert selection_coefficient >= round(1/(dominance_coefficient_winter - 1))
    #@assert selection_coefficient >= round(1/(dominance_coefficient_summer - 1))
    total_fitnesses::NTuple{4,NTuple{3, Float64}} = ((1.                        , 1. - dominance_coefficient_winter * selection_coefficient , 1. - selection_coefficient), #winter first half
                                                     (1. - selection_coefficient, 1. - .5selection_coefficient                              , 1.                        ), #winter second half
                                                     (1.                        , 1. - dominance_coefficient_summer * selection_coefficient , 1. - selection_coefficient), #summer first half
                                                     (1. - selection_coefficient, 1. - .5selection_coefficient                              , 1.                        )) #summer second half
    total_fitnesses = (x -> round.(x, digits = 6)).(total_fitnesses)
    if vp == 0.
        return (total_fitnesses, (x -> x .* 0).(total_fitnesses))
    end

    return ((x -> sqrt.(x)).(total_fitnesses), (x -> sqrt.(x)).(total_fitnesses))
end
=#
#=
function ensure_package(pkg::String)
    # Check if package is already available
    if !haskey(Pkg.project().dependencies, pkg)
        @info "Installing package $pkg..."
        Pkg.add(pkg)
    end
end
=#
#=
Converts time in seconds to a string in "hh:mm:ss" format
=# 
function format_time(time_s::Float64)::String
    if isnan(time_s)
        return "NaN"
    else
        hours = floor(Int,time_s/3600)
        minutes = floor(Int,(time_s - hours*3600)/60)
        seconds = round(Int,time_s%60)
        return "$hours:$minutes:$seconds"
    end
end


function predicted_allele_frequency(x::Float64, selection_cofficient::Float64, dispersal_distance::Float64)::Float64
    if x >= 0
        return -1/2 + 3/2 * tanh(sqrt(selection_cofficient/(2*dispersal_distance^2))*x+ atanh(sqrt(2/3)))^2
    else
        return 3/2 - 3/2 * tanh(-sqrt(selection_cofficient/(2*dispersal_distance^2))*x + atanh(sqrt(2/3)))^2
    end
end

end
