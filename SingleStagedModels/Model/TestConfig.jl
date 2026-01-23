#=
#change values here to change the behavior of the model
#the model should run as long as the types of the parameters aren't changed
=#
module Config
carring_capacity::Int64 = 200
reproductive_rate::Float64 = 1.1
number_of_patches::Int64 = 300
individuals_per_patch::Int64 = 100
generations::Int64 = 20
n_runs::Int64 = 100
mating_types = ["Poisson", "ConstPop"]
selection_coefficients::Vector{Float64} = [0.1, 0.2, 0.3]
dispersal_distances::Vector{Float64} = [1.0]
output_dir::String = joinpath("SingleStagedModels", "results", "raw_output")
end
