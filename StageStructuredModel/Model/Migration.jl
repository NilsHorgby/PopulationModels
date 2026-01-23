module Migration

using .Main.Initialisation

using Distributions: Normal

export migration!

#=
in: A Patch number
out: A patch number placed between 0 and N

•Guarantees that the patch number is between 0 and N 
=#
function put_within_boundaries(new_patch::I, number_of_patches::I) where I<:Integer
    if new_patch <= 0
        return 1
    elseif new_patch > number_of_patches
        return number_of_patches
    else 
        return new_patch
    end
end

#=
in: params
out: A random integer distrubuted according to dicretized normal distrubtion
=#
function discrete_distrubution(dispersal_distance::Real, location::I)::I where I<:Integer
    return round(Int,rand(Normal(location,dispersal_distance)))
end

#=
in: one age group of a population
out: the same age group after migration

•Note, mutates input as side-effect. 

This code is likley inefficent. Idealy, one would avoid the "push!" operation as this is an expensive operation. 
A future implemtation would likley look like

# this is pseudo-julia
function migrate()
    next_population = [
        allocate a Vector as fill((0,0), number_of_patches) where N is larger than the 99th procentile of values.
        for each patch
    ]
    next_population_sizes = fill(0, number_of_patches)

    #=
    Each individual is copied to the next_population Vector.
    The next_population's first index is the patch, and the second index is the population in that patch
    Since we now have initialized filled with (0,0), we have to keep track of the population size so that these (0,0)-s are not included in the output
    We move each individual to the another patch. 
    We increment the population size in that patch, this also tells us the first unoccupied slot in that patch, with we copy the individual to.
    =# 
    for location_i in each location
        for individual_j in each individual in location_x
            next_index = j + RNG # the patch we will move individual_j to
            next_population_sizes[next_index] += 1
            population_size_at_next_index = next_population_sizes[next_index]
            if next_population_sizes[next_index] > N
                realocate next_population[next_index] to a larger size
            end
            next_population[next_index][population_size_at_next_index] = individual_j
        end
    end
    
    Either we trim the "null" individual's:
        return [next_population[i][1:next_population_sizes[i]] for i in 1:number_of_patches]
    or we don't and rework the rest of the codebase to also ignore these values:
        return next_population
    Doing the latter would allow more reuse of memory and likley be faster, though it would be more complicated to implement
end
=#

function migrate(population::AbstractArray{SubPopulation},
                  next_population::Vector{SubPopulation},
                  dispersal_distance::Float64)::Vector{SubPopulation}
    number_of_patches::Int64 = length(population)
    for location in 1:number_of_patches
        for individual_index in 1:length(population[location]) 
            next_location::Integer = put_within_boundaries(discrete_distrubution(dispersal_distance,location), number_of_patches)
            push!(next_population[next_location],population[location][individual_index])
        end
    end
    #population .= next_population
    return next_population
end 



#=
in: A population
out: Population after migration

•Applies "migrate" on each age group (except newborns) and sex
•Note, mutates input


=#
function migration!(population::Population, dispersal_distance::Float64)::Nothing
    #newborns don't migrate
    next_individuals = [[Vector{Tuple{Bool,Bool}}() for i=eachindex(population.males[:,2])] for j=2:5]

    population.males[:,2:5] .= hcat(migrate.(eachcol(population.males[:,2:5]),next_individuals,dispersal_distance/2)...)

    next_individuals .= [[Vector{Tuple{Bool,Bool}}() for i=eachindex(population.females[:,2])] for j=2:5]
    population.females[:,2:5] .= hcat(migrate.(eachcol(population.females[:,2:5]),next_individuals,dispersal_distance/2)...)

    return nothing
end

end