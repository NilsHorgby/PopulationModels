module Config

#=
Change values here to change the behavior of the model.
The model should run as long as the types of the parameters aren't changed
Some of the values have domain restrictions. The least obvious being that of right_aa_survival.
"right_aa_survival" can't exceed sqrt((1+s)/(1+s*(1-h_min))), or the most fit individuals will have a survival rate of above 1
=#
const selection_coefficients::Vector{Float64} = [0.2]  
const viability_proportions::Vector{Float64} = [0.5] 
const dispersal_distances::Vector{Float64} = [1.] 
const dominances::Vector{NTuple{2,Float64}} = [(-1, 3)] #the first one is winter and the second one is summer
const carring_capacity::Int64 = 200 
const reproductive_rate::Float64 = 1.1 
const number_of_patches::Int64 = 100 
const individuals_per_patch::Int64 = 100 
const time_span::Int64 = 2000
time_point_is_tracked(t::Int64)::Bool = (t in [time_span-1, time_span]) 
const n_runs::Int64 = 10 
const is_test::Bool = false 
const output_dir::String = joinpath("StageStructuredModel", "test_results", "raw_output")
const right_aa_survival::Float64 = .75

@assert 0 <= right_aa_survival <= 1 "right_aa_survival outside its domain"
let h_min = minimum(minimum.(dominances))
    @assert all(
        right_aa_survival .< sqrt.((1 .+selection_coefficients) ./ (1 .+ selection_coefficients .* (1 - h_min)))
    ) "right_aa_survival too large, maximum is $(sqrt.((1 .+selection_coefficients) ./ (1 .+ selection_coefficients .* (1 - h_min))))"
end

const is_reversed = false 
const viability_selection_ages::Vector{AbstractVector} = [[2]]

end

 
