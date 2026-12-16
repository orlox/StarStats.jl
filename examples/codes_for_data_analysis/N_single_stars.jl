
mutable struct SYNTPOP{}
    models::Vector{DataFrame}
    inputs::Vector{Vector{String}}
    input_names::Vector{Symbol}
end

function get_subfolders(path::String)
    items = readdir(path)
    subfolders = String[]
    for item in items
        item_path = joinpath(path, item)
        if isdir(item_path)
            push!(subfolders, item)
        end
    end
    return subfolders
end

function dataframe_loader(path)
    h =  DataFrame(CSV.File(path, delim=" ", ignorerepeated=true, skipto=7, header=6))
    
    for name in names(h)
        if name == "log_Teff"
       
            h[!, :logTeff] = copy(h.log_Teff)  # создаем колонку logTeff
        end
        if name == "log_L"
            h[!, :logL] = copy(h.log_L)  # создаем колонку logL
        end
    end
  
    return h

end

function find_nitrogen(df)

    x_0 = 12+ log10(df.surface_n14[1]/df.surface_h1[1]/14)
    idex_of_peak = 0
    for i in 2:length(df.surface_n14)
        x_i = 12+ log10(df.surface_n14[i]/df.surface_h1[i]/14)
        if((x_i - x_0)>1)
            idex_of_peak = i
            break
        end
    end
    if (idex_of_peak == 0)
        println("Nitrogen doesn't increase to an order of magnitude")
    end
    return idex_of_peak

end

function find_nitrogen_abondance_at_TAMS(df)
    TAMS_index = 0
    for s in 1:length(df.log_Teff)
        if(df.center_h1[s] < 1e-4)
            TAMS_index = s
            break
        end
        
    end
    x_0 = 12+ log10(df.surface_n14[TAMS_index]/df.surface_h1[TAMS_index]/14)
    return x_0
end


function find_he_mass_fraction_at_TAMS(df)
    TAMS_index = 0
    for s in 1:length(df.log_Teff)
        if(df.center_h1[s] < 1e-4)
            TAMS_index = s
            break
        end
        
    end
    x_0 = df.surface_he4[TAMS_index]
    return x_0
end

function construct_EEPs_vector_singles_star(df)
    h = df
    index_in_tables = []
    meaning_of_index_in_tables = []

    marker = 0
    for s in 1:length(h.log_Teff)
        if  h.log_LH[s] / h.log_L[s] > 0.99
            append!(index_in_tables,s)
            push!(meaning_of_index_in_tables, "ZAMS")
            marker = 1
            break
        end
        
    end
    if (marker ==0)
        println("This simulation is probably bad, no ZAMS")
    end

    index_nitroge = find_nitrogen(df)

    if index_nitroge !=0
        append!(index_in_tables,index_nitroge)
        push!(meaning_of_index_in_tables, "N14")
    end

    end_of_H_burning = 0
    for s in 1:length(h.log_Teff)
        if(h.center_h1[s] < 1e-4)
            append!(index_in_tables,s)
            push!(meaning_of_index_in_tables, "TAMS")
            end_of_H_burning = s
            break
        end
        
    end
    
    #N_TAMS = find_nitrogen_abondance_at_TAMS(df)
    #=
    println(end_of_H_burning)
    println(N_TAMS)

    if N_TAMS <= 5
        append!(index_in_tables,end_of_H_burning)
        push!(meaning_of_index_in_tables, "N1-5")
    elseif N_TAMS > 5 .&& N_TAMS <= 6
        append!(index_in_tables,end_of_H_burning)
        push!(meaning_of_index_in_tables, "N6")

    elseif N_TAMS > 6 .&& N_TAMS <= 7
        append!(index_in_tables,end_of_H_burning)
        push!(meaning_of_index_in_tables, "N7")

    elseif N_TAMS > 7 .&& N_TAMS <= 8
        append!(index_in_tables,end_of_H_burning)
        push!(meaning_of_index_in_tables, "N8")

    elseif N_TAMS > 8 .&& N_TAMS <= 9
        append!(index_in_tables,end_of_H_burning)
        push!(meaning_of_index_in_tables, "N9")

    else
        append!(index_in_tables,end_of_H_burning)
        push!(meaning_of_index_in_tables, "N10-inf")

    end

    =#
    RGBTip_EEP = 0
    TAMS = index_in_tables[length(index_in_tables)]

    for i in TAMS+1:length(h.log_Teff)
        if h.center_he4[i] < h.center_he4[TAMS] - 0.01
            RGBTip_EEP = i
            break
        end
    end
    
    if (RGBTip_EEP != 0)
        for i in RGBTip_EEP+1:length(h.log_Teff)
            if h.center_he4[i] < h.center_he4[RGBTip_EEP] - 0.03
                ZACHeB_EEP = i
                append!(index_in_tables,ZACHeB_EEP)
                push!(meaning_of_index_in_tables, "ZACHeB")
                break
            end
        end
    end
    for s in 1:length(h.log_Teff)
        if (h.center_he4[s] < 1e-4)
            
            append!(index_in_tables,s)
            push!(meaning_of_index_in_tables, "TACHeB")
            
           # end_of_He_burning  = s
            break
        end
    end

     #if (h.center_he4[end] <1e-6) .&& (h.center_c12[end] < 5e-3)
     #   append!(index_in_tables,length(h.center_he4))
     #   push!(meaning_of_index_in_tables, "CARB_DEPL")
    #end
   # if length(index_in_tables) !=0
   #     indexes, meaning_of_indexes = sort_vector(index_in_tables, meaning_of_index_in_tables)
   # else
   #     indexes=0
   #     meaning_of_indexes =0
   # end

    return index_in_tables, meaning_of_index_in_tables#indexes, meaning_of_indexes 

end

function bad_list_number(name,path)
    if isfile(path)        
        df = dataframe_loader(path)
        marker = 0
        for s in 1:length(df.log_Teff)
            if  df.log_LH[s] / df.log_L[s] > 0.99
                marker = 1
                break
            end
        end
        if (marker ==0)
            return "bad"
        else
            return name
        end
    end
end

function create_a_good_list(name_list,path)
    new_name_list = []
    for i in 1:length(name_list)
        name = name_list[i]
        path_new = path*"$(name_list[i])/LOGS/history.data"
        if isfile(path_new)
            name = bad_list_number(name,path_new)
            if name != "bad"
                push!(new_name_list,name)
            end
        end
    end
    return new_name_list
end



function compute_distance_and_EEPs_single!(df::DataFrame)

    ########## loading EEPS
    EEPs, EEPs_names = construct_EEPs_vector_singles_star(df)
    EEPs_int = convert(Vector{Int}, EEPs)
    EEPs_names = Symbol.(EEPs_names)
    ########## Calculationg distance
    distance = zeros(size(df,1))
    delta_log_Teff = 0
    delta_log_L = 0

    for i in 2:size(df,1)
        delta_log_Teff = df.logTeff[i]-df.logTeff[i-1]
        delta_log_L = df.logL[i]-df.logL[i-1]

        distance[i] = distance[i-1] + sqrt(delta_log_Teff^2 + delta_log_L^2)
    end
    df[!,:distance] = distance

    x = zeros(size(df,1))
    for j in 1:(length(EEPs)-1)
        start_EEP = EEPs_int[j]
        end_EEP = EEPs_int[j+1]
        
        if start_EEP==0 || end_EEP==0
            break
        end
        start_distance = df.distance[start_EEP]
        end_distance = df.distance[end_EEP]
        for i in start_EEP:end_EEP
            x[i] = (df.distance[i]-start_distance)/(end_distance-start_distance) + (j-1)
        end
    end
    for i in size(df,1):-1:1
        if x[i] > 0
            x[i:end] .= x[i]
            break
        end
    end
    df[!,:x] = x

    dtdx = zeros(size(df,1))
    for i in 2:size(df,1)
        if (df.x[i]-df.x[i-1])<=0
            continue
        end
        dtdx[i] = (df.star_age[i]-df.star_age[i-1])/(df.x[i]-df.x[i-1])
    end
    df[!,:dtdx] = dtdx

    return EEPs_int, EEPs_names         #this line added
end

function uniq_array(array)
    v = array[:v_rot]
    seen = Set{eltype(v)}()
    keep = falses(length(v))

    for (i, x) in enumerate(v)
        if !(x in seen)
            push!(seen, x)
            keep[i] = true
        end
    end

    return Dict(k => val[keep] for (k, val) in array)
end

function create_output_file(model_set,suggest_ref_failed,suggest_extra_ref )
    suggest_extra_ref = uniq_array(suggest_extra_ref)
    #suggest_ref_failed = uniq_array(suggest_ref_failed)
    println(suggest_extra_ref)
    param1 = model_set.input_names[1]
    param2 = model_set.input_names[2]

    open("../single_star_results/Brott_GAL_5_300/output.txt", "w") do file
        println(file,param1, " ", param2 )
        for i in 1:length(suggest_ref_failed[model_set.input_names[1]])
            a1 = suggest_ref_failed[model_set.input_names[1]][i]
            a2 = suggest_ref_failed[model_set.input_names[2]][i]
            arg_1 = round(a1, digits=4)
            arg_2 = round(a2, digits=4)
            println(file,arg_1, " ",arg_2)      # writes element + newline
        end
        a3 = -1000
        a4 = -1000
        for k in 1:length(suggest_extra_ref[param1])
            for m in 1:length(suggest_ref_failed[param1])
                if (abs(suggest_extra_ref[param1][k] - suggest_ref_failed[param1][m]) <1e-2) && (abs(suggest_extra_ref[param2][k] -suggest_ref_failed[param2][m]) < 1e-2) # check for same sim u;ations
                    a3 = -1000
                    a4 = -1000
                    break # if found same break    
                else
                    a3 = suggest_extra_ref[param1][k]
                    a4 = suggest_extra_ref[param2][k]
                    println(suggest_extra_ref[param1][k]," ", suggest_extra_ref[param2][k])
                    println(suggest_ref_failed[param1][m]," ", suggest_ref_failed[param2][m])
                  
                end
            end
            println(a3, a4)
            if (a3 != -1000) && (a4 !=-1000)
                arg_3 = round(a3, digits=4)
                arg_4 = round(a4, digits=4)
                println(file,arg_3, " ",arg_4) 
            end
        end
    end

end

function calculate_point_coords(model)
    point_array = Float64[]
    for k in 1:length(model.input_params)
        push!(point_array, parse(Float64,model.input_params[k]))
    end

    return point_array
end

function scalar_mult(point_1, point_2)
    mult = 0
    for i in 1:length(point_1)
        mult = mult+ point_1[i]*point_2[i]
    end
    return mult

end

function distance(point_1, point_2)
    dist = 0

    for i in 1:length(point_1)
        dist = dist+ (point_1[i] - point_2[i])^2
    end
    return sqrt(dist)

end

#THIS FUNCTION MAKES EQUATION OF LINE and CALCULATES DISY+TANCE FROM POINT TO LINES IN SIMPLEX
#RETURNS CLOSEST MODELS NUMBERS and PROJECTION TO THE VERTICE
function make_eq_of_line(model_set, indices, point_C)
    N = length(model_set.models[1].input_params)
    array_of_distances =  Vector{Float64}(undef,Integer(N*(N+1)/2))
    array_of_projections =  Vector{Float64}(undef,Integer(N*(N+1)/2))
    array_of_models =  Vector{Vector{Int64}}(undef,Integer(N*(N+1)/2))
    number = 0
    for i in 1:length(indices)
        for k in i+1: length(indices)
            number = number+1
            model_A = model_set.models[indices[i]]
            model_B = model_set.models[indices[k]]
            point_A = calculate_point_coords(model_A)
            point_B = calculate_point_coords(model_B)
            # P(t) = A +t*d, d = B-A

            d = point_B - point_A
            
            t0 = scalar_mult(point_C - point_A, d)/ scalar_mult(d, d)
            
            t0 = clamp(t0, 0, 1) #so that we use the closest edge, not line
            projection = point_A + t0.*d            
            array_of_distances[number] = distance(projection,point_C )
            array_of_projections[number] = t0
            array_of_models[number] = [indices[i], indices[k]]
        end
    end
    index_min = argmin(array_of_distances) #index of minumum distance
    return array_of_models[index_min],array_of_projections[index_min] #return models with minumum distance to point
end

#THIS FUNCTION CREATES NEW TABLES WITH INTERPOLATED DATA
#RETURNS A STRUCTURE WITH TABLE AND INITIAL PARAMS
function create_extropolation(model_set, q, logP, input_names)
    models = DataFrame[]              
    inputs = Vector{String}[]         
    si = model_set.simplex_interpolant

    for i in eachindex(q)
        for k in eachindex(logP)
            point = [q[i], logP[k]]
            coords, indices, simplex_id = StarStats.interpolation_info(point, si)

            if simplex_id == 0
                println("This point $point is not in any simplex")
                continue
            end

            index_A, index_B, index_C = indices[1], indices[2], indices[3]
            coord_A, coord_B, coord_C = coords[1], coords[2], coords[3]

            new_df = interpolate_three_tracks_eep(
                model_set.models[index_A].df,
                model_set.models[index_B].df,
                model_set.models[index_C].df,
                coord_A, coord_B, coord_C,
                model_set.models[index_A].EEPs,
                model_set.models[index_B].EEPs,
                model_set.models[index_C].EEPs)

            if new_df === nothing
                println("Skip point $point: EEP anchors incompatible")
                continue
            end

            push!(models, new_df)
            push!(inputs, [string(q[i]), string(logP[k])])
        end
    end

    return SYNTPOP(models, inputs, input_names)
end

using DataFrames, LinearAlgebra, Interpolations
function interpolate_three_tracks_eep(dfA, dfB, dfC, wA, wB, wC,
                                      anchorsA::Vector{Int},
                                      anchorsB::Vector{Int},
                                      anchorsC::Vector{Int};
                                      s_cols = [:log_Teff, :log_L],
                                      exclude_cols = [:model_number, :num_zones],
                                      n_points_per_segment = 100)

    anchorsA = sort!(unique!([1; anchorsA; nrow(dfA)]))
    anchorsB = sort!(unique!([1; anchorsB; nrow(dfB)]))
    anchorsC = sort!(unique!([1; anchorsC; nrow(dfC)]))
   #if length(anchorsA) != length(anchorsB) || length(anchorsA) != length(anchorsC)
   #     return nothing
   # end
    if length(anchorsA) < 2
        return nothing
    end


    if length(anchorsA) != length(anchorsB) || length(anchorsA) != length(anchorsC)
        return nothing
    end

    total = wA + wB + wC
    if abs(total - 1.0) > 1e-10
        wA, wB, wC = wA/total, wB/total, wC/total
    end

    n_seg = length(anchorsA) - 1

    all_cols = names(dfA)
    interp_cols = [col for col in all_cols
                   if eltype(dfA[!, col]) <: Number && !(col in exclude_cols)]

    result = DataFrame()
    for col in interp_cols
        result[!, col] = Float64[]
    end
    result[!, :segment]  = Int[]
    result[!, :s_local]  = Float64[]

    function compute_s_local(df)
        mat = Matrix(df[:, s_cols])
        if size(mat, 1) < 2
            return collect(range(0, 1, length=size(mat, 1)))
        end
        diffs  = diff(mat, dims=1)
        dists  = sqrt.(sum(diffs.^2, dims=2))[:, 1]
        cumlen = vcat(0.0, cumsum(dists))
        if cumlen[end] == 0
            return collect(range(0, 1, length=size(mat, 1)))
        end
        return cumlen ./ cumlen[end]
    end

    for j in 1:n_seg
        iA1, iA2 = anchorsA[j], anchorsA[j+1]
        iB1, iB2 = anchorsB[j], anchorsB[j+1]
        iC1, iC2 = anchorsC[j], anchorsC[j+1]

        subA = dfA[iA1:iA2, :]
        subB = dfB[iB1:iB2, :]
        subC = dfC[iC1:iC2, :]

        L = n_points_per_segment
        s_common = collect(range(0, 1, length=L))
        if j < n_seg
            s_common = s_common[1:end-1]
        end

        sA = compute_s_local(subA)
        sB = compute_s_local(subB)
        sC = compute_s_local(subC)

        for col in interp_cols
            itpA = linear_interpolation(sA, subA[!, col], extrapolation_bc=Flat())
            itpB = linear_interpolation(sB, subB[!, col], extrapolation_bc=Flat())
            itpC = linear_interpolation(sC, subC[!, col], extrapolation_bc=Flat())

            valsA = itpA(s_common)
            valsB = itpB(s_common)
            valsC = itpC(s_common)

            append!(result[!, col], wA .* valsA .+ wB .* valsB .+ wC .* valsC)
        end
        append!(result[!, :segment], fill(j, length(s_common)))
        append!(result[!, :s_local], s_common)
    end

    return result
end


function create_random_dots(q_range, logP_range, number_of_points)
    #q = LinRange(q_range[1],q_range[2], number_of_points)
    q = logrange(q_range[1],q_range[2], number_of_points)
    logP = LinRange(logP_range[1],logP_range[2],number_of_points)

    return q, logP
end


function create_random_dots_for_distr(q_range, logP_value, number_of_points)
    q = LinRange(q_range[1],q_range[2], number_of_points)
    logP = fill(logP_value,number_of_points)

    return q, logP
end

function plot_population_and_sims(model_set, population, path)
    fig = Figure()
    ax = Axis(fig[1,1], xlabel="logT", ylabel="logL")

    for i in 1:length(population.models)
        lines!(population.models[i].logTeff,population.models[i].logL, alpha = 0.8, color="purple")
    end

    for k in 1:length(model_set.models)
        lines!(model_set.models[k].df.logTeff,model_set.models[k].df.logL, alpha = 0.5, color="red")
    end

    ax.xreversed = true
    save(path, fig) 
    fig

end

function find_v_at_ZAMS(df)
    index = 0
    for s in 1:length(df.log_Teff)
        if  df.log_LH[s] / df.log_L[s] > 0.99
            index = s
            break
        end
    end
    if index != 0
        v_at_ZAMS = df.surf_avg_v_rot[index]
    else
        println("no ZAMS")
        v_at_ZAMS = 0
    end
    return v_at_ZAMS
end

function visualize_simplex_interpolant_v_rot(ax, model_set,  si::StarStats.SimplexInterpolant{N,P,LU,E,V}, suggest_ref_failed,suggest_extra_ref,df ) where {N,P,LU,E,V}
    if size(si.points)[1] != 2
        return
    end
    for i in eachindex(model_set.simplex_interpolant.simplexes)
        simplex = model_set.simplex_interpolant.simplexes[i]
        models = model_set.simplex_interpolant.simplexes[i].point_indeces
        model_1_v =find_v_at_ZAMS(model_set.models[models[1]].df)#model_set.models[models[1]].df.surf_avg_v_rot[1]
        model_2_v =find_v_at_ZAMS(model_set.models[models[2]].df)#model_set.models[models[2]].df.surf_avg_v_rot[1]
        model_3_v =find_v_at_ZAMS(model_set.models[models[3]].df)#model_set.models[models[3]].df.surf_avg_v_rot[1]
        model_1_m =model_set.models[models[1]].df.star_mass[1]
        model_2_m =model_set.models[models[2]].df.star_mass[1]
        model_3_m =model_set.models[models[3]].df.star_mass[1]
        if model_set.can_interpolate_simplex[i] == 1
            lines!(ax, [model_1_m,model_2_m,model_3_m,model_1_m],
                [model_1_v,model_2_v,model_3_v,model_1_v],
                linewidth=3, color = "green")
        else
        #if model_set.can_interpolate_simplex[i] != 1
            lines!(ax, [model_1_m,model_2_m,model_3_m,model_1_m],
                [model_1_v,model_2_v,model_3_v,model_1_v],
                linewidth=3, color = "black")
        end
    end

    
end


function construct_modelset_without_output(file_name,new_name_list)
    df = CSV.read(file_name, DataFrame; delim=" ", header=false)
    for i in 1:nrow(df)
        a1 = @sprintf("%.5f", df[i, 1])   # всегда 4 знака после запятой
        a2 = @sprintf("%.5f", df[i, 2])
        name = "000" * a1 * "_" * "000" * a2
        for k in 1:length(new_name_list)
            if name == new_name_list[k]
                new_name_list = filter(x -> x != name, new_name_list) 
                break
            end
        end
    end
    inputs = Matrix{String}(undef,2, length(new_name_list))
    input_values = Matrix{Float64}(undef, 2, length(new_name_list))

    for i in 1:length(new_name_list)
        name = new_name_list[i]
        mass_str, overshooting_str = split(name,"_")
        mass = parse(Float64, mass_str)
        overshooting = parse(Float64, overshooting_str)
        inputs[1,i] = mass_str
        inputs[2,i] = overshooting_str
        input_values[1,i] = mass
        input_values[2,i] = overshooting
    end

    path_constructor = x-> "../single_star_results/results_low_res/$(x[1])_$(x[2])/LOGS/history.data"
    model_set = StarStats.StellarModelSet(inputs, [:logM1, :O], path_constructor, dataframe_loader, compute_distance_and_EEPs_single!, metric);

    return model_set, new_name_list
end
##
###############ANALYSIS FROM HERE###################################

name_list = get_subfolders("../single_star_results/Brott_GAL_5_300/")

path_constructor = x-> "../single_star_results/Brott_GAL_5_300/$(x[1])_$(x[2])/LOGS/history.data"

path =  "../single_star_results/Brott_GAL_5_300/"

new_name_list = create_a_good_list(name_list,path)

inputs = Matrix{String}(undef,2, length(new_name_list))
input_values = Matrix{Float64}(undef, 2, length(new_name_list))
##
for i in 1:length(new_name_list)
    path = "../single_star_results/Brott_GAL_5_300/$(new_name_list[i])/LOGS/history.data"
    m = dataframe_loader(path)
    v_i_ZAMS = find_v_at_ZAMS(m)
    name = new_name_list[i]
    mass_str, omega_str = split(name,"_")
    mass = parse(Float64, mass_str)
    omega = parse(Float64, omega_str)
    inputs[1,i] = mass_str
    inputs[2,i] = omega_str
    input_values[1,i] = mass
    input_values[2,i] = omega #changed omega to v_i_ZAMS
end

metric = StarStats.EuclideanMetric()
##
model_set = StarStats.StellarModelSet(inputs, [:logM1, :v_rot], path_constructor, dataframe_loader, compute_distance_and_EEPs_single!, metric);
##
suggest_ref_failed = StarStats.refine_model_set_failed_interpolation(model_set)
##
df,evol_colors = array_of_colors(model_set)
##
suggest_extra_ref = suggested_refinment_after_IQR(model_set)
##
create_output_file(model_set,suggest_ref_failed,suggest_extra_ref )

##
fig = Figure()
ax = Axis(fig[1,1], xlabel="M", ylabel="v ZAMS")
visualize_simplex_interpolant(ax, model_set, model_set.simplex_interpolant, suggest_ref_failed,suggest_extra_ref,df )
#labels = ["different_evol","different_evol","different_evol","different_evol","different_evol","different_evol","different_evol","different_evol"]#,"different_evol","extra_refinment", "bad interpolation"]
my_colors = evol_colors
fig
##
a = model_set.models[2].df
fig = Figure()
ax = Axis(fig[1,1], xlabel="logT", ylabel="logL")
lines!(a.log_Teff,a.log_L)
scatter!()
ax.xreversed = true
fig
##

unique_colors = unique([c for triple in df.color_of_model for c in triple])
##
unique_pairs = unique([(c, n)
    for (cs, ns) in zip(df.color_of_model, df.point_name)
    for (c, n)  in zip(cs, ns)])


##
fig = Figure(size=(800, 600))
ax = Axis(fig[1, 1], 
    title="colors and names",
    xlabel="colors",
    ylabel="colors"
)


for i in 1:3
    scatter!(ax, [2i-1], [9], color=unique_pairs[i][1], markersize=40)
end


for i in 1:3
    text_str = join(string.(unique_pairs[i][2]), "\n")
    text!(ax, 2i-1, 8.9, text=text_str, fontsize=10, align=(:center, :top))
end

# Настройка осей
ax.xticks = (1:2:17, string.(1:2:17))
ax.yticks = ([9], ["9"])
limits!(ax, 0, 18, 7.5, 9.5)

fig
##
###############HERE WE FORM BAD FOLDERS WHERE THE EVOLUTION FAILED
bad_names = []
for i in 1:length(model_set.models)
    if model_set.models[i].EEP_names  == unique_pairs[3][2]
        push!(bad_names,string(model_set.models[i].input_params[1]*"_"*model_set.models[i].input_params[2]))
        println(model_set.models[i].input_params[1]*"_"*model_set.models[i].input_params[2])
    end
    
end
##
a = "0064.37500_0000.56250"
b = "0070.31250_0000.28120"
c = "0036.66667_0000.90000"
path_1 = "../single_star_results/Brott_GAL/0005.00000_0000.90000/LOGS/history.data"
df_1 = dataframe_loader(path_1)
EEPs = construct_EEPs_vector_singles_star(df_1)[1]
#EEPs_names = "EEPS names : "*construct_EEPs_vector_singles_star(df_1)[2][1]*"_"*construct_EEPs_vector_singles_star(df_1)[2][2]
fig = Figure()
ax = Axis(fig[1,1], xlabel="t", ylabel="omega/omega_crit")#, title =EEPs_names)
lines!(df_1.star_age,df_1.surf_avg_omega ./ df_1.surf_avg_omega_crit)
#scatter!(df_1.log_Teff[EEPs],df_1.logL[EEPs])
ax.xreversed = true
fig
##
src_dir = joinpath("..", "single_star_results", "rotation_Brott")
dst_dir = "../single_star_results/bad_names_copies*$(unique_pairs[5][2])"

mkpath(dst_dir)

for name in bad_names
    src = joinpath(src_dir, name)
    dst = joinpath(dst_dir, name)

    if !isdir(src)
        @warn "Источник не найден, пропускаю: $src"
        continue
    end

    # перезаписываем, если уже существует
    if ispath(dst)
        rm(dst; recursive=true, force=true)
    end

    cp(src, dst; force=true)
    println("Скопировано: $name")
end

println("\nГотово. Все папки в: ", abspath(dst_dir))
##
for i in 1:length(new_name_list)
    name = new_name_list[i]
    path =  "../single_star_results/results_low_res/$(name)/LOGS/history.data"
    println(isfile(path))
    println(path)
    if isfile(path)
        df = dataframe_loader(path)
        
        star_age = df.logTeff#df.star_age
        nitrogen =  df.logL#12 .+ log10.(df.surface_n14 ./ df.surface_h1 ./14)
        println(construct_EEPs_vector_singles_star(df))
      
        fig = Figure()
        ax = Axis(fig[1,1], xlabel="time", ylabel="X_n14")

        lines!(star_age, nitrogen)

        ax.xreversed = true
        pic_name = new_name_list[i]*".png"
        #save("../single_star_results/models_pics/$(pic_name)", fig) 
        fig
       
    end

   
end

##
path = "../single_star_results/new_rotation_results_C_depl/0100.00000_0000.30000/LOGS/history.data"
df = dataframe_loader(path)
fig = Figure()
 ax = Axis(fig[1,1], xlabel="time", ylabel="X_n14")

        lines!(df.star_age, 12 .+ log10.(df.surface_n14 ./ df.surface_h1 ./14))

fig

##

model_set_one, new_name_one = construct_modelset_without_output("../single_star_results/output_files/output_1.txt",new_name_list)
model_set_two, new_name_two = construct_modelset_without_output("../single_star_results/output_files/output_2.txt",new_name_list)
model_set_three, new_name_three = construct_modelset_without_output("../single_star_results/output_files/output_3.txt",new_name_list)
model_set_four, new_name_four = construct_modelset_without_output("../single_star_results/output_files/output_4.txt",new_name_list)
model_set_five, new_name_five = construct_modelset_without_output("../single_star_results/output_files/output_5.txt",new_name_list)
model_set_six, new_name_six = construct_modelset_without_output("../single_star_results/output_files/output_6.txt",new_name_list)
##
S = (2.45-1.3)*(5-0.01)
simplex_area_one = calculate_simplex_area(model_set_one)
simplex_area_two = calculate_simplex_area(model_set_two)
simplex_area_three = calculate_simplex_area(model_set_three)
simplex_area_four = calculate_simplex_area(model_set_four)
simplex_are_five = calculate_simplex_area(model_set_five)
simplex_are_six = calculate_simplex_area(model_set_six)
simplex_are_seven = calculate_simplex_area(model_set)

number_of_sims = log10.([length(new_name_one),length(new_name_two),length(new_name_three),length(new_name_four), length(new_name_five),length(new_name_six), length(new_name_list)])
area = [simplex_area_one[2],simplex_area_two[2],simplex_area_three[2],simplex_area_four[2], simplex_are_five[2], simplex_are_six[2], simplex_are_seven[2]]
area = area ./ S
##
area = log10.(area)
fig = Figure()
    ax = Axis(fig[1,1], xlabel="number of sims", ylabel="area")
    scatter!(number_of_sims, area)
    #save("../single_star_results/area_plot_log_six.png", fig) 

fig

##
function try_to_fit_polinom(model_set)
    x_to_fit = []
    y_to_fit = []
    for i in eachindex(model_set.simplex_interpolant.simplexes)
        simplex = model_set.simplex_interpolant.simplexes[i]
        if model_set.can_interpolate_simplex[i] != 1
            append!(x_to_fit, simplex.barycenter[1])
            append!(y_to_fit, simplex.barycenter[2])
        end
    end
    return x_to_fit, y_to_fit

end

x_to_fit, y_to_fit = try_to_fit_polinom(model_set)
x_to_fit = 10 .^(x_to_fit)

using Polynomials

p = fit(Float64.(x_to_fit), Float64.(y_to_fit), 3)

x = LinRange(1.3,maximum(x_to_fit),100)
y = p[0].+p[1].*x.+p[2].*x.^2 .+p[3].*x.^3

fig = Figure()
a = "$(@sprintf("%.2f",p[0]))$(@sprintf("%.2f",p[1]))x +$(@sprintf("%.4f",p[2]))x^2$(@sprintf("%.2f",p[3]))x^3"
    ax = Axis(fig[1,1], xlabel="M", ylabel="overshooting", title = a)
    lines!(x, y)
    scatter!(x_to_fit,y_to_fit)
    #save("../single_star_results/polinom_on_barycinters.png", fig) 

fig

##
#################### POPSYNTH HERE ############################

#q, logP = create_random_dots([1.3001,2.449001], [0.01001,4.49001], 100)
q, logP = create_random_dots_for_distr([1.3001,2.449001], 0.011, 10000)
imput_names = [:q, :logP]
population = create_extropolation(model_set, q, logP,imput_names)
##
plot_population_and_sims(model_set, population,"../single_star_results/pop_synth_results.png")

##
#Save everything as tables
for i in 1:length(population.models)
    
    p1 = round(parse(Float64,population.inputs[i][1]), digits=4)
    p2 = round(parse(Float64,population.inputs[i][2]), digits=4)
    mkpath("../single_star_results/popsynth/test2")
    CSV.write("../single_star_results/popsynth/test2/$(p1)_$(p2).csv", population.models[i])
end
##
###################New itteration of pop_synth ##############
logM, Omega =  create_random_dots([5,100], [0,600], 40)
input_names = [:logM1, :v_rot]
population = create_extropolation(model_set, logM, Omega ,input_names)

##
using CairoMakie

fig = Figure(
    resolution = (1300, 900),
    fontsize   = 24,
    font       = "TeX Gyre Heros",   # или "Arial", "DejaVu Sans"
    backgroundcolor = :white,
)

ax = Axis(
    fig[1, 1],
    xlabel = L"M  \ \ [M_{\odot}]",
    ylabel = L"$v_\mathrm{ZAMS}\ \ [\mathrm{km\,s^{-1}}]$",
    xscale = log10,
    xticks = ([5, 10, 15, 20, 30, 40, 50, 60, 70, 80, 100],
              ["5", "10", "15", "20", "30", "40", "50", "60", "70", "80", "100"]),
    xminorticks = IntervalsBetween(9),
    yminorticks = IntervalsBetween(5),

    xlabelsize   = 26,
    ylabelsize   = 26,
    xticklabelsize = 20,
    yticklabelsize = 20,

    xtickwidth  = 1.5,
    ytickwidth  = 1.5,
    xticksize   = 8,
    yticksize   = 8,
    xminorticksize = 4,
    yminorticksize = 4,
    xminortickwidth = 1,
    yminortickwidth = 1,

    spinewidth  = 1.5,
    xticklabelpad = 4,
    yticklabelpad = 4,
)

ax.xgridvisible = true
ax.ygridvisible = true
ax.xgridcolor   = (:gray, 0.25)
ax.ygridcolor   = (:gray, 0.25)
ax.xgridwidth   = 1
ax.ygridwidth   = 1

n  = length(population.models) + length(model_set.models)
xs = Vector{Float64}(undef, n)
ys = Vector{Float64}(undef, n)
ns = Vector{Float64}(undef, n)
hs = Vector{Float64}(undef, n)

for i in 1:length(population.models)
    m     = population.models[i]
    xs[i] = m.star_mass[1]
    ys[i] = find_v_at_ZAMS(m)
    ns[i] = find_nitrogen_abondance_at_TAMS(m)
    hs[i] = find_he_mass_fraction_at_TAMS(m)
end

for i in length(population.models)+1:n
    m     = model_set.models[i - length(population.models)].df
    xs[i] = m.star_mass[1]
    ys[i] = find_v_at_ZAMS(m)
    ns[i] = find_nitrogen_abondance_at_TAMS(m)
    hs[i] = find_he_mass_fraction_at_TAMS(m)
end

sc = scatter!(
    ax, xs, ys,
    color      = ns,
    colormap   = :turbo,
    colorrange = (6.5, 9.5),
    #colorrange =(0.25, 0.9),
    markersize = 22,
    strokewidth = 1,
    strokecolor = (:black, 0.35),
)

Colorbar(
    fig[1, 2], sc,
    ticks = 6.5:0.5:9.5,
    #ticks = 0.3:0.1:0.9,
    label = "Nitrogen abundance at TAMS",
    #label = "Helium mass fraction at TAMS",
    labelsize  = 22,
    ticklabelsize = 18,
    tickwidth = 1.5,
    ticksize  = 8,
    spinewidth = 1.5,
)


#lines!(he_03[:mass], he_03[:v_rot], color = :black, linewidth = 2)
#text!(ax, he_03[:mass][1], he_03[:v_rot][1], text = "0.3", fontsize = 30, color = :black)
#lines!(he_04[:mass], he_04[:v_rot], color = :black, linewidth = 2)
#text!(ax, he_04[:mass][1], he_04[:v_rot][1], text = "0.4", fontsize = 30, color = :black)
#lines!(he_05[:mass], he_05[:v_rot], color = :black, linewidth = 2)
#text!(ax, he_05[:mass][1], he_05[:v_rot][1], text = "0.5", fontsize = 30, color = :black)


#lines!(n_75[:mass], n_75[:v_rot], color = :black, linewidth = 2)
#text!(ax, n_75[:mass][1], n_75[:v_rot][1], text = "7.5", fontsize = 30, color = :black)
lines!(n_8[:mass], n_8[:v_rot], color = :black, linewidth = 2)
text!(ax, n_8[:mass][1], n_8[:v_rot][1], text = "8", fontsize = 30, color = :black)
lines!(n_85[:mass], n_85[:v_rot], color = :black, linewidth = 2)
text!(ax, n_85[:mass][1], n_85[:v_rot][1], text = "8.5", fontsize = 30, color = :black)

colgap!(fig.layout, 20)
rowgap!(fig.layout, 10)

save("../single_star_results/Brott_GAl/GAL_nitrogen.png",fig)
##

function find_line_of_eq_nitrogen(population, what_aboundance, n_ab)
    lines_of_eq_n = Dict()
    lines_of_eq_n[:index] = []
    lines_of_eq_n[:omega] = []
    lines_of_eq_n[:v_rot] = []
    lines_of_eq_n[:mass] = []
    for i in 1:length(population.inputs)-1
        if population.inputs[i][1] == population.inputs[i+1][1]
            m_i = population.models[i]
            m_i1 = population.models[i+1]
            if what_aboundance == "N"
                n_ab_i = find_nitrogen_abondance_at_TAMS(m_i)
                n_ab_i1 = find_nitrogen_abondance_at_TAMS(m_i1)
            elseif what_aboundance == "He"
                n_ab_i = find_he_mass_fraction_at_TAMS(m_i)
                n_ab_i1 = find_he_mass_fraction_at_TAMS(m_i1)
            end
            if (n_ab_i <=n_ab) .&& (n_ab_i1 >=n_ab)
                println(i," ",n_ab_i, " ", n_ab_i1 )
                append!(lines_of_eq_n[:index], [i,i+1])
                omega_i = m_i.surf_avg_omega[1] / m_i.surf_avg_omega_crit[1]
                omega_i1 =  m_i1.surf_avg_omega[1] / m_i1.surf_avg_omega_crit[1]
                mass_i = m_i.star_mass[1]
                mass_i1 =  m_i1.star_mass[1]
                v_rot_i = find_v_at_ZAMS(m_i)
                v_rot_i1 = find_v_at_ZAMS(m_i1)
                append!(lines_of_eq_n[:omega],(omega_i+omega_i1)/2 )
                append!(lines_of_eq_n[:v_rot], (v_rot_i+v_rot_i1)/2)
                append!(lines_of_eq_n[:mass],(mass_i+mass_i1)/2)
            end
        end
    end
    return lines_of_eq_n 
end
##

##
n_75 = find_line_of_eq_nitrogen(population,"N", 7.5)
n_8 = find_line_of_eq_nitrogen(population,"N", 8)
n_85 = find_line_of_eq_nitrogen(population,"N", 8.5)
n_9 = find_line_of_eq_nitrogen(population,"N", 9)
##
he_03 = find_line_of_eq_nitrogen(population,"He", 0.3)
he_04 = find_line_of_eq_nitrogen(population,"He", 0.4)
he_05 = find_line_of_eq_nitrogen(population,"He", 0.5)

##
##################TESTING INDIVIDUAL SIMULATIONS#######################
a = population.models[140]
b = population.models[160]
c = model_set.models[55].df
d = model_set.models[56].df
e = model_set.models[41].df

fig = Figure()
ax = Axis(fig[1,1], xlabel="logT", ylabel="logL")
lines!(new_df.log_Teff,new_df.logL)
lines!(c.log_Teff,c.logL)
lines!(d.log_Teff,d.logL)
lines!(e.log_Teff,e.logL)
ax.xreversed = true
fig
##
si = model_set.simplex_interpolant
point = [20,0.05]
coords, indices, simplex_id = StarStats.interpolation_info(point, si)
##

new_df = interpolate_three_tracks_eep(
                model_set.models[55].df,
                model_set.models[56].df,
                model_set.models[41].df,
                coords[1], coords[2], coords[3],
                model_set.models[55].EEPs,
                model_set.models[56].EEPs,
                model_set.models[41].EEPs)

##
path_100 = "../single_star_results/rotation_Brott/0100.00000_0000.60000/LOGS/history.data"
path_68 = "../single_star_results/rotation_Brott/0068.33333_0000.60000/LOGS/history.data"
path_5 = "../single_star_results/rotation_Brott/0005.00000_0000.60000/LOGS/history.data"
path_20 = "../single_star_results/rotation_Brott/0020.83330_0000.60000/LOGS/history.data"
df_100 = dataframe_loader(path_100)
df_68 = dataframe_loader(path_68)
df_5 = dataframe_loader(path_5)
df_20 = dataframe_loader(path_20)
fig = Figure()
ax = Axis(fig[1,1], xlabel="logT", ylabel="logL")
lines!(df_100.log_Teff, df_100.logL)
lines!(df_68.log_Teff, df_68.logL)
fig
##
fig = Figure()
ax = Axis(fig[1,1], xlabel="logT", ylabel="logL")
lines!(df_5.log_Teff, df_5.logL)
lines!(df_20.log_Teff, df_20.logL)
fig