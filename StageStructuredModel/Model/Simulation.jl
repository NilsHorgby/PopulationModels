module Simulation
using Main.Initialisation, Main.Mating, Main.Migration
using ProgressBars
export run_simulation, repeated_simulation!

function calc_genotype_counts!(population, arr::Array{UInt16,4}, index::Int64)::Nothing
    arr[index, :, :, 1] .= ((x,y) -> sum(sum.(x) .== 0) + sum(sum.(y) .== 0)).(population.males,population.females)
    arr[index, :, :, 2] .= ((x,y) -> sum(sum.(x) .== 1) + sum(sum.(y) .== 1)).(population.males,population.females)
    arr[index, :, :, 3] .= ((x,y) -> sum(sum.(x) .== 2) + sum(sum.(y) .== 2)).(population.males,population.females)
    return nothing
end

#=
selection_cofficients are tuples, the first value being the selection_coefficient of the first half of the habitat.
=#
function run_simulation(number_of_patches::Int64,
                        individuals_per_patch::Int64,
                        carring_capacity::Int64,
                        dispersal_distance::Float64,
                        reproductive_rate::Float64,
                        time_span::Int64,
                        fittnesses_by_genotype_first_half_reproductive_winter::NTuple{3,Float64},
                        fittnesses_by_genotype_second_half_reproductive_winter::NTuple{3,Float64},
                        fittnesses_by_genotype_first_half_reproductive_summer::NTuple{3,Float64},
                        fittnesses_by_genotype_second_half_reproductive_summer::NTuple{3,Float64},
                        fittnesses_by_genotype_first_half_viability_winter::NTuple{3,Float64},
                        fittnesses_by_genotype_second_half_viability_winter::NTuple{3,Float64},
                        fittnesses_by_genotype_first_half_viability_summer::NTuple{3,Float64},
                        fittnesses_by_genotype_second_half_viability_summer::NTuple{3,Float64},
                        viability_selection_ages::AbstractVector,
                        refrence_fitness::Float64,
                        refrence_survival::Float64,
                        time_point_is_tracked::Function
                        )::Array{UInt16,4}
    number_of_samples::Int64 = sum(time_point_is_tracked.(1:time_span))

    genotype_counts = Array{UInt16}(undef, number_of_samples, number_of_patches, 5, 3)
    population = create_population(number_of_patches, individuals_per_patch)
    
    index = 0
    for t in 1:time_span
        migration!(population, dispersal_distance)
        if t%2 == 0
            age_population!(population,
                            fittnesses_by_genotype_first_half_reproductive_winter::NTuple{3,Float64}, #(AA, Aa, aa)
                            fittnesses_by_genotype_second_half_reproductive_winter::NTuple{3,Float64},
                            fittnesses_by_genotype_first_half_viability_winter::NTuple{3,Float64},
                            fittnesses_by_genotype_second_half_viability_winter::NTuple{3,Float64},
                            carring_capacity,
                            reproductive_rate,
                            number_of_patches,
                            refrence_fitness,
                            refrence_survival,
                            viability_selection_ages)
        else
            age_population!(population,
                            fittnesses_by_genotype_first_half_reproductive_summer::NTuple{3,Float64},
                            fittnesses_by_genotype_second_half_reproductive_summer::NTuple{3,Float64},
                            fittnesses_by_genotype_first_half_viability_summer::NTuple{3,Float64},
                            fittnesses_by_genotype_second_half_viability_summer::NTuple{3,Float64},
                            carring_capacity,
                            reproductive_rate,
                            number_of_patches,
                            refrence_fitness,
                            refrence_survival,
                            viability_selection_ages)
        end
        if time_point_is_tracked(t)
            index += 1
            calc_genotype_counts!(population, genotype_counts, index)
        end
    end
    return genotype_counts
end

function repeated_simulation!(genotype_counts_cache::Array{UInt16,5},
                              n_runs::Int64,
                              number_of_patches::Int64,
                              individuals_per_patch::Int64,
                              carring_capacity::Int64,
                              dispersal_distance::Float64,
                              reproductive_rate::Float64,
                              time_span::Int64,
                              reproductive_fitnesses::NTuple{4,NTuple{3, Float64}},
                              viablility_fitnesses::NTuple{4,NTuple{3, Float64}},
                              viability_selection_ages::AbstractVector,
                              refrence_fitness::Float64,
                              refrence_survival::Float64,
                              time_point_is_tracked::Function
                              )::Nothing
    Base.Threads.@threads for run in ProgressBar(1:n_runs)
        genotype_counts_cache[run,:,:,:,:] .= run_simulation(number_of_patches,
                                                             individuals_per_patch,
                                                             carring_capacity,
                                                             dispersal_distance,
                                                             reproductive_rate,
                                                             time_span,
                                                             reproductive_fitnesses...,
                                                             viablility_fitnesses...,
                                                             viability_selection_ages,
                                                             refrence_fitness,
                                                             refrence_survival,
                                                             time_point_is_tracked)
    end
    return 
end
end