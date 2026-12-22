using Base.Threads, LinearAlgebra

export StellarModelSet, interpolate_grid_quantity

"""
    StellarModelSet

A collection of evolution models forming a grid in the
input-parameter space, used for interpolation.

# Fields
- `models::Vector{SimulationData}`: individual model simulations.
- `inputs::Matrix{String}`: input parameter values as strings.
- `input_names::Vector{Symbol}`: names of the input parameters.
- `input_values::Matrix{Float64}`: parsed numeric input values.
- `simplex_interpolant::SimplexInterpolant`: simplicial decomposition of the parameter space.
- `can_interpolate_simplex::Vector{Bool}`: flag that indicates whether the
  surrounding models are compatible for interpolation.
- `metric::METRIC`: metric used to compute distances along evolutionary tracks.
"""
mutable struct StellarModelSet{N,P,LU,E,V,METRIC}
    models::Vector{SimulationData}
    inputs::Matrix{String}
    input_names::Vector{Symbol}
    input_values::Matrix{Float64}
    simplex_interpolant::SimplexInterpolant{N,P,LU,E,V}
    can_interpolate_simplex::Vector{Bool}
    metric::METRIC
end
#Extra field to StellarModelSet a vector of booleans

"""
    StellarModelSet(inputs, input_names, path_constructor, dataframe_loader,
                    EEP_and_distance_calculator!, metric; input_values = nothing)

Construct a `StellarModelSet` by loading and preparing each simulation.

# Arguments
- `inputs`: matrix of input parameter values.
- `input_names`: vector of `Symbol`s naming each row of `inputs`.
- `path_constructor`: function building the path to the data for a simulation.
- `dataframe_loader`: function loading a simulation data table.
- `EEP_and_distance_calculator!`: function that computes equvalent qvalutionary points and distances along a model's track.
- `metric`: metric used to compute distances along evolutionary tracks.
- `input_values`: (optional) pre-parsed numeric values of `inputs`, if `nothing`,
  `inputs` is parsed as `Float64`.

# Returns
A `StellarModelSet` with all models loaded, distances computed, and interpolation validity flags set.
"""
function StellarModelSet(inputs, input_names, path_constructor, dataframe_loader, EEP_and_distance_calculator!, metric; input_values = nothing) 
  
    if isnothing(input_values)
        input_values = parse.(Float64, inputs)
    else
        if size(input_values) != size(inputs)
            throw(DomainError(input_values, "Length of input_names and input_values must match"))
        end
    end
    models = Vector{SimulationData}(undef,size(inputs)[2])
    # load up data
    @threads for i in 1:(size(inputs)[2])
        strings = Vector{String}(undef, length(input_names))
        for j in eachindex(input_names)
            strings[j] = inputs[j, i]
        end
        
        models[i] = SimulationData(strings, input_names, path_constructor, dataframe_loader, EEP_and_distance_calculator!)
        distance_along_curve!(models[i], metric)
    end
    simplex_interpolant = SimplexInterpolant(input_values)
    all_good = 1
    check_interpolation = zeros(Bool,length(simplex_interpolant.simplexes))
   
    # for each simplex, verify if all vertices share all EEPS which means they are safe to interpolate
    for i in eachindex(simplex_interpolant.simplexes)
        simplex = simplex_interpolant.simplexes[i]
        all_good = check_names_of_EEPs(simplex, models)
        check_interpolation[i] =  all_good
    end

    return StellarModelSet(models,inputs,input_names, input_values, simplex_interpolant, check_interpolation, metric)
end

function interpolate_grid_quantity(grid::StellarModelSet{N,P,LU,E,V}, grid_parameters, interpolated_quantity, x::T) where{N,P,LU,E,V,T}
    models = grid.models
    coords, indeces, simplex_id  = interpolation_info(grid_parameters,grid.simplex_interpolant)

    if maximum(coords)==0
        return NaN
    end

    # get value of quantity to interpolate at vertices at a given x
    yvalues::Vector{T} = zeros(T,length(grid.input_names)+1) # if data dimensions are N, interpolating simplex has N+1 points (eg triangle in 2D)
    for i in eachindex(indeces)
        model = models[indeces[i]]
        try
            yvalues[i] = get_secondary_EEP(x, model.df, interpolated_quantity)
        catch
            return NaN
        end
    end

    return dot(coords, yvalues)
end

"""
    refine_model_set_failed_interpolation(model_set::StellarModelSet)

Return a dictionary with parameters for new simulations to be run, for simplexes where interpolation fails.

For each failed simplex, the midpoint of the longest edge (2D) or of the largest
triangle (3D) is suggested, together with the corresponding `:simplex_id` and
`:distance`.

# Returns
A `Dict` with keys:
- one entry per input parameter name,
- `:distance`,
- `:simplex_id`.

Duplicates are removed.

WARNING FOR PABLO!!!! Do we want 3D case be separate or should it be always longest edge/centroid?
"""
function refine_model_set_failed_interpolation(model_set::StellarModelSet)

    models = model_set.models
    suggested_sims = Dict()
    for input_param in model_set.input_names
        suggested_sims[input_param] = zeros(Float64, 0)
    end
    suggested_sims[:distance] = zeros(Float64, 0)
    suggested_sims[:simplex_id] = zeros(Int, 0)

    #create arrays to return
    for i in eachindex(model_set.simplex_interpolant.simplexes)
        simplex = model_set.simplex_interpolant.simplexes[i]
        if !model_set.can_interpolate_simplex[i]  
            append!(suggested_sims[:simplex_id], simplex.id)
            #HERE I ADD A FUNCTION FOR 3D with AREA
            if (length(model_set.input_names) == 3)
                models_ids, dist = calculate_max_area(models, simplex) 
                for s in 1:length(model_set.input_names)
                    mean_param = (parse(Float64,models[models_ids[1]].input_params[s])+parse(Float64,models[models_ids[2]].input_params[s])+parse(Float64,models[models_ids[3]].input_params[s]))/3
                    append!(suggested_sims[model_set.input_names[s]], mean_param)  
                end

            else
                models_ids, dist = calculate_longest_edge(models, simplex) 
                #The idea is to devide this edge into half and provide new parameters to calculated models  
                for s in 1:length(model_set.input_names)
                    mean_param = (parse(Float64,models[models_ids[1]].input_params[s])+parse(Float64,models[models_ids[2]].input_params[s]))/2
                    append!(suggested_sims[model_set.input_names[s]], mean_param)  
                end
            end
        
            append!(suggested_sims[:distance], dist)
        end
    end

    new_params = [[suggested_sims[name][i] for name in model_set.input_names] for i in 1:length(suggested_sims[:simplex_id])]
    unique_filter = unique(i -> new_params[i], 1:length(new_params))

    for input_param in model_set.input_names
        suggested_sims[input_param] = suggested_sims[input_param][unique_filter]
    end

    suggested_sims[:distance] = suggested_sims[:distance][unique_filter]
    suggested_sims[:simplex_id] = suggested_sims[:simplex_id][unique_filter]

    return suggested_sims
end

"""
    refine_model_set_failed_interpolation_diff_evol(model_set::StellarModelSet)

Suggest new simulations by refining pairs of models whose evolutionary tracks
are incompatible (different evolutionary points names or different number of evolutionary points).

For each simplex, all pairs of vertices are inspected with [`find_differen_evolution`]. 
For every incompatible where the evolutions is different, the midpoint of the pair's input parameters is proposed as a new model.

Duplicate parameter tuples are removed via [`find_exact_duplicates`].

# Returns
A `Dict` with keys:
- one entry per input parameter name (vectors of `Float64`),
- `:simplex_id` (vector of `Int`).
"""
function refine_model_set_failed_interpolation_diff_evol(model_set::StellarModelSet)#, file_name::String)

    models = model_set.models
    suggested_sims = Dict()
    for input_param in model_set.input_names
        suggested_sims[input_param] = zeros(Float64, 0)
    end
    suggested_sims[:simplex_id] = zeros(Int, 0)

    #create arrays to return
    for i in eachindex(model_set.simplex_interpolant.simplexes)
        simplex = model_set.simplex_interpolant.simplexes[i]
        #if !model_set.can_interpolate_simplex[i]   #IS IT OBLIOUS????
           
        models_ids_diff_ev = find_differen_evolution(models, simplex)
        if length(models_ids_diff_ev[:,1]) > 0
            
            for t in 1:length(models_ids_diff_ev[:,1])
                for s in 1:length(model_set.input_names)
                    mean_param_diff_evol = (parse(Float64,models[models_ids_diff_ev[t][1]].input_params[s])+parse(Float64,models[models_ids_diff_ev[t][2]].input_params[s]))/2
                    append!(suggested_sims[model_set.input_names[s]], mean_param_diff_evol) 
                end
                append!(suggested_sims[:simplex_id], simplex.id)
            end
        end

        #end
    end

    #filter evol params as well
    unique_indices = find_exact_duplicates(suggested_sims, model_set)
    
    for input_param in model_set.input_names
        suggested_sims[input_param] = suggested_sims[input_param][unique_indices]
    end
    suggested_sims[:simplex_id] = suggested_sims[:simplex_id][unique_indices]

    return suggested_sims
end

"""
    find_exact_duplicates(suggested_sims, model_set)

Return the indices of unique parameter tuples in `suggested_sims`.

# Returns
A `Vector{Int}` of indices into the arrays stored in `suggested_sims`.
"""
function find_exact_icates(suggested_sims, model_set)
    seen = Set{Tuple}()
    unique_indices = Int[]
    
    for i in 1:length(suggested_sims[:simplex_id])
        params = tuple([suggested_sims[name][i] for name in model_set.input_names]...)
        if !(params in seen)
            push!(seen, params)
            push!(unique_indices, i)
        end
    end
    return unique_indices
end

"""
    calculate_longest_edge(models, simplex)

Find the longest edge of `simplex` in the input parameter space.

Works in any dimension: iterates over all pairs of simplex vertices and computes
the Euclidean distance between their input parameter vectors.

# Returns
A tuple `(model_ids, max_distance)`:
- `model_ids::Vector{Int}` — indices of the two vertices forming the longest edge,
- `max_distance::Float64` — its length.
"""
function calculate_longest_edge(models, simplex)
    max_distance = -1
    

    model_ids = [0,0]
    for k in 1: length(simplex.point_indeces)
        for s in k+1: length(simplex.point_indeces)
            sum_sqr_calc = 0

            for m in 1:length(models[1].input_params)
                k_th_model = simplex.point_indeces[k]
                s_th_model = simplex.point_indeces[s]
                sum_sqr_calc = sum_sqr_calc + (parse(Float64,models[k_th_model].input_params[m])-parse(Float64,models[s_th_model].input_params[m]))^2
            end
            distance = sqrt(sum_sqr_calc)
            if distance > max_distance
                model_ids = [simplex.point_indeces[k], simplex.point_indeces[s]]
                max_distance = distance
            end
        end
    end
    return model_ids, max_distance
end


#Thhis function is for 3D case where we calculate the largest area insted of longest edge
"""
    calculate_max_area(models, simplex)

Find the triangle with the largest area among the four faces of a 3D piramid. 

# Returns
A tuple `(model_ids, area_max)`:
- `model_ids::NTuple{3,Int}` — indices of the three vertices of the largest face,
- `area_max::Float64` — its area.
"""
function calculate_max_area(models, simplex)
    
    points = simplex.points
    idexes = simplex.point_indeces
    A = points[:,1]
    index_A = idexes[1]
    B = points[:,2]
    index_B = idexes[2]
    C = points[:,3]
    index_C = idexes[3]
    D = points[:,4]
    index_D = idexes[4]
    distance = [(A,B,C), (A,B,D), (A,C,D), (B,C,D)]
    index_array = [(index_A,index_B,index_C), (index_A,index_B,index_D), (index_A,index_C,index_D),(index_B,index_C,index_D)]

    areas = [0.5 * norm(cross(b-a, c-a)) for (a,b,c) in distance]

    area_max = maximum(areas)
    idx = findfirst(x -> x == area_max, areas)
    model_ids = index_array[idx]


    return model_ids, area_max
end

"""
    find_differen_evolution(models, simplex)

Identify pairs of vertices in `simplex` whose evolutionary tracks are
incompatible.

Two models are considered incompatible if:
- they have a different number of evolutionary points, 
- they have the same number of evolutionary points, but their `EEP_names` differ at any position.

# Returns
A vector of `[i, j]` pairs of model indices for every Вг pair found in the simplex.
"""
function find_differen_evolution(models, simplex)
    model_ids = []
    for k in 1: length(simplex.point_indeces)
        for s in k+1: length(simplex.point_indeces)
            k_th_model = simplex.point_indeces[k]
            s_th_model = simplex.point_indeces[s]
            if (length(models[k_th_model].EEP_names) == length(models[s_th_model].EEP_names))
                for i in 1:length(models[k_th_model].EEP_names)
                    if models[k_th_model].EEP_names[i] != models[s_th_model].EEP_names[i]
                        push!(model_ids, [k_th_model, s_th_model])
                        break
                    end
                end
            else
                push!(model_ids, [k_th_model, s_th_model])
            end
        end
    end
    return model_ids
end


#function used for statistics and refinment
#returns df with the largest difference between distance between 2eeps on 2 tracs for 2 models, 
#as well returns laregs difference between 2 eeps on 2 curves
#and the number of 2 model for which these distances are calculated
"""
    length_between_EEPs(simplex, models, metric)

For each pair of vertices in `simplex`, compute:
- the largest of each segment difference in evolutionary point to evolutionary point distance along the two tracks (`difference`),
- the largest evolutionary point to evolutionary point distance between corresponding points across the two tracks, using `metric` (`distance_between_eeps`).

# Returns
A `DataFrame`:
- `difference::Float64`,
- `distance_between_eeps::Float64`,
- `model_pair::Vector{Int}` (indices of the two vertices into `models`).

Used by [`refine_model_set_bad_resolution`] for refinement diagnostics.
"""
function length_between_EEPs(simplex, models, metric)
    
    number_of_comparision = Integer(length(simplex.point_indeces)*(length(simplex.point_indeces)-1)/2)
    length_of_differences = length(models[simplex.point_indeces[1]].EEPs) -1
    array_of_difference = zeros(number_of_comparision) # here we keep difference of distances between 2 eeps for each curve between 2 curves 
    array_of_difference_point_to_point = zeros(number_of_comparision) #here we keep differences of distances between 2 points on 2 curves
    temp_array =  zeros(length_of_differences)
    temp_array2 =  zeros(length_of_differences+1) #+1 because we dont calculate difference between eeps on one curve, we calculate difference between curves
    temp_array_models =  Vector{Any}(undef, number_of_comparision)

    number = 0
    for k in 1: length(simplex.point_indeces)
        for s in k+1: length(simplex.point_indeces)
            number = number +1
            k_th_model = simplex.point_indeces[k]
            s_th_model = simplex.point_indeces[s]
            for m in 1:length(models[k_th_model].EEPs) -1
                EEP_k_index = models[k_th_model].EEPs[m]
                EEP_k1_index = models[k_th_model].EEPs[m+1]
                EEP_s_index = models[s_th_model].EEPs[m]
                EEP_s1_index = models[s_th_model].EEPs[m+1]
               
                #special check for brott  models
                if (EEP_k_index != 0) && (EEP_k1_index !=0) && (EEP_s_index != 0) && (EEP_s1_index != 0)
                    # Here we calculate difference between distances in 2 curves 
                    # curve1(EEP2-EEP1) - curve2(EEP2-EEP1)
                    k_th_model_dist = models[k_th_model].df.distance[EEP_k1_index] - models[k_th_model].df.distance[EEP_k_index]
                    s_th_model_dist = models[s_th_model].df.distance[EEP_s1_index] - models[s_th_model].df.distance[EEP_s_index]
                    temp_array[m] = abs(k_th_model_dist - s_th_model_dist ) # abs because we dont know which has longer dist between eeps
                    # Here we calcaulte distance between EEPs in 2 curves
                    #p1(Tk,Lk) (kth model), p2(Ts, Ls) (sth model)

                    temp_array2[m] = dist(models[k_th_model], models[s_th_model], EEP_k_index, EEP_s_index, metric)
                end

            end
            
            #As we have length(models[k_th_model].EEPs) -1 we need to calculate distance between 2 end points
            EEP_k_end = models[k_th_model].EEPs[end]
            EEP_s_end = models[s_th_model].EEPs[end]
            
            #Broat loader check
            if (EEP_k_end != 0) && (EEP_s_end != 0)
                temp_array2[end] = dist(models[k_th_model], models[s_th_model], EEP_k_end, EEP_s_end, metric)
            end


            temp_array_models[number] = [k_th_model, s_th_model]
            array_of_difference[number] = maximum(temp_array)
            array_of_difference_point_to_point[number] = maximum(temp_array2)
            temp_array = zeros(length_of_differences)

        end
    end
    df = DataFrame(
      difference = array_of_difference,   # biggest difference 
      distance_between_eeps = array_of_difference_point_to_point, # biggest distance between eeps
      model_pair = temp_array_models      #models numbers
    )
    return df
end

"""
    refine_model_set_bad_resolution(model_set::StellarModelSet)

Compute refinement diagnostics for every simplex where interpolation is allowed
(`can_interpolate_simplex[i] == true`).

For each refined simplex, calls [`length_between_EEPs`] and stores the
per-pair diagnostics into preallocated arrays.

# Returns
A `Dict` with keys:
- `:models` — `Vector{Vector{Int}}`, vertex pairs per refinement candidate,
- `:simplex_id` — `Vector{Int}`,
- `:difference` — `Vector{Float64}`,
- `:distance_between_eeps` — `Vector{Float64}`.
"""
function refine_model_set_bad_resolution(model_set::StellarModelSet)
    n_dimensions = length(model_set.input_names)
    count_eligible = sum(model_set.can_interpolate_simplex .== 1)
    max_number_of_refinments = Integer(n_dimensions*(n_dimensions+1)/2*count_eligible)

    suggested_sims = Dict(
        :models => Vector{Vector{Int64}}(undef, max_number_of_refinments),
        :simplex_id => Vector{Int}(undef, max_number_of_refinments),
        :difference => Vector{Float64}(undef, max_number_of_refinments),
        :distance_between_eeps => Vector{Float64}(undef, max_number_of_refinments)
    )

    idx = 1
    simplexes = model_set.simplex_interpolant.simplexes
    can_interpolate = model_set.can_interpolate_simplex
    models = model_set.models
    metric = model_set.metric

    suggested_sims_models = suggested_sims[:models]
    suggested_sims_simplex_id = suggested_sims[:simplex_id]
    suggested_sims_difference = suggested_sims[:difference]
    suggested_sims_distance_between_eeps = suggested_sims[:distance_between_eeps]
    for i in eachindex(simplexes)
        if can_interpolate[i] == 1
            simplex = simplexes[i]
            df = StarStats.length_between_EEPs(simplex, models, metric)
            
            idx_end = idx+length(df.difference)-1
            suggested_sims_models[idx:idx_end] = df.model_pair
            suggested_sims_simplex_id[idx:idx_end] .= simplex.id
            suggested_sims_difference[idx:idx_end] = df.difference
            suggested_sims_distance_between_eeps[idx:idx_end] = df.distance_between_eeps

            #suggested_sims[:models][idx:idx_end] = df.model_pair
            #suggested_sims[:simplex_id][idx:idx_end] .= simplex.id
            #suggested_sims[:difference][idx:idx_end] = df.difference
            #suggested_sims[:distance_between_eeps][idx:idx_end] = df.distance_between_eeps
            
            idx = idx_end+1
        end
    end
    return suggested_sims
end