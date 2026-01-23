module Initialisation

export Patch, create_subpopulation, create_population, Population

Population= Vector{Tuple{Bool,Bool}}

#A patch has a location and a list of individual-genomes
struct Patch
    females:: Vector{Tuple{Bool,Bool}}
    males:: Vector{Tuple{Bool,Bool}}
    location:: Int
end
function boolrand(p::Float64)::Bool
    return rand() < p
end
#create the population of a single patch
function create_subpopulation(location::Int64, individuals_per_patch::Int64, p::Float64)
    females = [(boolrand(p),boolrand(p)) for i=1:individuals_per_patch]
    males = [(boolrand(p),boolrand(p)) for i=1:individuals_per_patch]
    return Patch(females,males,location)
end

function create_population(number_of_patches::Int64, individuals_per_patch::Int64, p::Float64)
    return create_subpopulation.(1:number_of_patches,individuals_per_patch, p)
end

end



