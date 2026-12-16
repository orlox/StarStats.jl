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


function make_merged_tables(path_donor, path_accr, name1, name2, output_dir)
    df_donor = dataframe_loader(path_donor)
    df_accr  = dataframe_loader(path_accr)

    df_donor[!, :component] .= "donor"
    df_accr[!, :component]  .= "accr"
    
    merged = vcat(df_donor, df_accr)
    
    CSV.write(joinpath(output_dir, "history.data"), merged)
    
    return output_dir
end


function dataframe_loader(path)
    h =  DataFrame(CSV.File(path, delim=" ", ignorerepeated=true, skipto=7, header=6))
    for name in Base.names(h)
        if name == "log_Teff"
       
            h[!, :logTeff] = copy(h.log_Teff)  # создаем колонку logTeff
        end
        if name == "log_L"
            h[!, :logL] = copy(h.log_L)  # создаем колонку logL
        end
    end
  
    return h

end
function binary_dataframe_loader(path)
    return DataFrame(CSV.File(joinpath(path, "history.data")))
end

function calculate_grav_merger_time(df_donor, df_accr)
    
    c = 3*1e5
    G = 6.67*1e-20
    m1 = df_donor.star_mass[end]*1.98*1e30
    m2 = df_accr.star_mass[end]*1.98*1e30
    if length(df_donor.star_age) >length(df_accr.star_age)
        period = df_donor.period_days[end]*24*60*60
    else
        period = df_accr.period_days[end]*24*60*60
    end
    
    M = (m1*m2)^(3/5)/(m1+m2)^(1/5)

    t_merger = 5/256*(c^5)/(G^(5/3)*(2*pi)^(8/3))*(period^(8/3))/M^(5/3)
    t_merger = t_merger/ (365*24*60*60)
    
    
    return t_merger

end
function create_a_good_list(name_list_BH,path)
    new_name_list_BH = []
    marker_donor = 0
    marker_accr = 0
    for i in 1:length(name_list_BH)
        name = name_list_BH[i]
          
        path_all = path*"/$(name_list_BH[i])/LOGS"
        merged_df = binary_dataframe_loader(path_all)
        println(path_all)
        component_col = :component 
        df_donor = merged_df[merged_df[!, component_col] .== "donor", :]
        df_accr  = merged_df[merged_df[!, component_col] .== "accr", :]
        #path_new_donor = path*"/$(name_list_BH[i])/LOGS1/history.data"
        #df_donor = dataframe_loader(path_new_donor)
        #path_new_accr = path*"/$(name_list_BH[i])/LOGS2/history.data"
        #df_accr = dataframe_loader(path_new_accr)
        age_donor = df_donor.star_age[end]
        age_accr = df_accr.star_age[end]
        for s in 1:length(df_donor.log_Teff)
            if  df_donor.log_LH[s] / df_donor.log_L[s] > 0.99
                marker_donor = 1
                break
            end
        end
        for s in 1:length(df_accr.log_Teff)
            if  df_accr.log_LH[s] / df_accr.log_L[s] > 0.99
                marker_accr = 1
                break
            end
        end
        
        if (marker_donor == 1).&&(marker_accr == 1).&&(age_donor > 10^6).&&(age_accr >10^6)
            push!(new_name_list_BH,name)
        else

        end
    end
    return new_name_list_BH
end

function make_EEPs_order_BH(EEPs_int_donor, EEPs_names_donor,  EEPs_int_accr, EEPs_names_accr)
    full_vector_EEPS = Vector{Symbol}(undef, length(EEPs_names_donor)+length(EEPs_names_accr)) 
    full_vector_EEPS_int = Vector{Int}(undef, length(EEPs_names_donor)+length(EEPs_names_accr))
    
    EEPs_names_donor = [Symbol(string(s), "_donor") for s in EEPs_names_donor]
    EEPs_names_accr  = [Symbol(string(s), "_accr")  for s in EEPs_names_accr]
    for i in 1:length(EEPs_names_donor)
        full_vector_EEPS[i] = EEPs_names_donor[i]
        full_vector_EEPS_int[i] = EEPs_int_donor[i]
    end
    for k in 1:length(EEPs_names_accr)
        full_vector_EEPS[k+length(EEPs_names_donor)]  = EEPs_names_accr[k]
        full_vector_EEPS_int[k+length(EEPs_names_donor)]  = EEPs_int_accr[k]

    end

    n = length(full_vector_EEPS_int)
    for i in 1:n-1
        swapped = false
        for j in 1:n-i
            if full_vector_EEPS_int[j] > full_vector_EEPS_int[j+1]
                full_vector_EEPS_int[j], full_vector_EEPS_int[j+1] = full_vector_EEPS_int[j+1], full_vector_EEPS_int[j]  
                full_vector_EEPS[j], full_vector_EEPS[j+1] = full_vector_EEPS[j+1], full_vector_EEPS[j]  
                swapped = true
            end
        end
        if !swapped
            break
        end
    end 
    return full_vector_EEPS_int,full_vector_EEPS
end

function analise_indexes(left, right)
    new_left = []
    new_right = []
    
    if length(right) >1
        for i in 1:length(right)-1
            if (right[i] >left[i+1])
                new_right = right[1:i]
                new_left =  left[1:i]
                break
            else
                new_right = right
                new_left =  left
            end

        end
     else
            new_right = right
            new_left =  left
    end
    return new_left, new_right

end

#Merge indexes if they are too close on thermal timescale
function merge_indexes(df, left, right)
    new_left = []
    new_right = []
    time = []
    G = 6.6743e-11          # м³/(кг·с²)
    M_sun = 1.9885e30       # кг
    R_sun = 6.957e8         # м
    L_sun = 3.828e26        # Вт
    left, right = analise_indexes(left, right)
   # println("adjusted ", left, " ",right)
    if length(right) >1
        i = 1
        while i <= length(right)-1
            index = right[i]
            index_l = left[i]
            index1 = right[i+1]
            index1_l = left[i+1]
            M = df.star_mass[index]*M_sun
            R = 10^(df.log_R[index])*R_sun
            L = 10^(df.logL[index])*L_sun
            therma_timescale = G*(M)^2/(R*L)/(365*24*60*60)
            push!(time, therma_timescale)
            #println(df.star_age[index1] -df.star_age[index], " ",therma_timescale )
            if df.star_age[index1] -df.star_age[index] < 10*therma_timescale 
                push!(new_left,index_l)
                push!(new_right,index1)
                i += 2
            else
                push!(new_left,index_l)
                push!(new_right,index)
                i += 1
            end
        end
        push!(new_left,left[end])
        push!(new_right,right[end])
    else
        new_left = left
        new_right = right
    end
    return new_left, new_right,time

end

function split_arry(total_array)
    
    if iseven(length(total_array))
        left = total_array[1:2:end]
        right =  total_array[2:2:end]
    end
    return left, right
end

function construct_EEPs_vector_BH(h_donor)
    index_in_tables = []
    meaning_of_index_in_tables = []
    for s in 1:length(h_donor.log_Teff)
        if  h_donor.log_LH[s] / h_donor.log_L[s] > 0.99
            append!(index_in_tables,s)
            push!(meaning_of_index_in_tables, "ZAMS")
            break
        end
        
    end

    if (h_donor.center_he4[end] <1e-6) .&& (h_donor.center_c12[end] < 5e-3)
        append!(index_in_tables,length(h_donor.center_he4))
        push!(meaning_of_index_in_tables, "CARB_DEPL")
    end
    
    indexes, meaning_of_indexes = sort_vector(index_in_tables, meaning_of_index_in_tables)
    return modify_vector(indexes, meaning_of_indexes )

end
###ATTETION#######
####THIS FUNCTION DOESNT NEED DF IT NEEDS path!!!!

function compute_distance_and_EEPs_binaries_BH!(merged_df)
    #=
    component_col = :component   
    df_donor = merged_df[merged_df[!, component_col] .== "donor", :]
    df_accr  = merged_df[merged_df[!, component_col] .== "accr", :]
    ########## loading EEPS_1
    h_donor = df_donor
    df1_donor = DataFrame(
        time =  h_donor.star_age ,
        signal =h_donor.thermal_eq_difference
    )
    smoothed_data_donor = smooth_data(df1_donor.signal, 100)
    df_overflows_donor = identify_overflow(h_donor)
    left_donor = []
    right_donor = []
    df_overflows_donor = empty!(df_overflows_donor) 
    EEPs_donor, EEPs_names_donor = construct_EEPs_vector(left_donor, right_donor, df_overflows_donor, h_donor)
    EEPs_int_donor = convert(Vector{Int}, EEPs_donor)
    EEPs_names_donor = Symbol.(EEPs_names_donor)
    h_accr = df_accr
    df1_accr = DataFrame(
        time =  h_accr.star_age ,
        signal =h_accr.thermal_eq_difference
    )
    smoothed_data_accr = smooth_data(df1_accr.signal, 100)
    noise = find_noise_level(df1_accr.signal,smoothed_data_accr)
    df_overflows_accr = identify_overflow(h_accr)

    left_accr = []
    right_accr = []
    df_overflows_accr = empty!(df_overflows_accr) 
    EEPs_accr, EEPs_names_accr = construct_EEPs_vector(left_accr, right_accr, df_overflows_accr, h_accr)
    EEPs_int_accr = convert(Vector{Int}, EEPs_accr)
    EEPs_names_accr = Symbol.(EEPs_names_accr)

    ################

    ####EXTRA EEEP FOR GRAV WAVES HERE######
    time_merger = calculate_grav_merger_time(df_donor, df_accr)
   
    live_time = 13.8*10^9 
    if length(df_donor.star_age)>length(df_accr.star_age)
        Extra_EEP_index = length(df_donor.star_age)
    else
        Extra_EEP_index = length(df_accr.star_age)
    end
    
    if time_merger <= 10*live_time
        Extra_EEP_name = Symbol("Merged")
    else
        Extra_EEP_name = Symbol("Not_Merged")
    end
    
    EEPs_int, EEPs_names = make_EEPs_order_BH(EEPs_int_donor, EEPs_names_donor,  EEPs_int_accr, EEPs_names_accr)
    push!(EEPs_int, Extra_EEP_index)
    push!(EEPs_names, Extra_EEP_name)
    df = df_donor
    logP = log10(df.period_days[1])
    q = df_accr.star_mass[1]/df_donor.star_mass[1]
    
    if (logP > 2) .&& ( q < 0.4)
        println( q , " ", logP)
        println(EEPs_names)
        println(EEPs_int)
    end
    return EEPs_int, EEPs_names 
    =#

    component_col = :component   
    df_donor = merged_df[merged_df[!, component_col] .== "donor", :]
    df_accr  = merged_df[merged_df[!, component_col] .== "accr", :]
    
    EEPs_int_donor, EEPs_names_donor = construct_EEPs_vector_BH(df_donor)
    EEPs_int_accr, EEPs_names_accr = construct_EEPs_vector_BH(df_accr)
    ####EXTRA EEEP FOR GRAV WAVES HERE######
    time_merger = calculate_grav_merger_time(df_donor, df_accr)
   
    live_time = 13.8*10^9 
    if length(df_donor.star_age)>length(df_accr.star_age)
        Extra_EEP_index = length(df_donor.star_age)
    else
        Extra_EEP_index = length(df_accr.star_age)
    end
    Extra_EEP_name = Symbol("")
    if (EEPs_names_accr[end] == "CARB_DEPL") 
        if time_merger <= 10*live_time
            Extra_EEP_name = Symbol("Merged")
        else
            Extra_EEP_name = Symbol("Not_Merged")
        end
    else
        Extra_EEP_name = Symbol("Not_Merged")
    end
    
    EEPs_int, EEPs_names = make_EEPs_order_BH(EEPs_int_donor, EEPs_names_donor,  EEPs_int_accr, EEPs_names_accr)
    push!(EEPs_int, Extra_EEP_index)
    push!(EEPs_names, Extra_EEP_name)
    df = df_donor
    logP = log10(df.period_days[1])
    q = df_accr.star_mass[1]/df_donor.star_mass[1]
    if logP > 2 .&& logP <2.13 .&& q > 0.56 .&& q <0.58
        println(EEPs_names)
        println(EEPs_int)
    end
    println(EEPs_int, EEPs_names )
    return EEPs_int, EEPs_names 
    ########## Calculationg distance
    for i in 1:2
        if i ==1
            df = df_donor
            EEPs_int = EEPs_int_donor
            EEPs = EEPs_donor
        else
            df = df_accr
            EEPs_int = EEPs_int_accr
            EEPs = EEPs_accr
        end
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
    end
            #this line added
end


function create_output_file(model_set,merged_refinemnet )
    param1 = model_set.input_names[1]
    param2 = model_set.input_names[2]
    param3 = model_set.input_names[3]
    open("../BH/BH3D_with_ratio/output.txt", "w") do file
        println(file,param1, " ", param2, " ", param3 )
        for i in 1:length(merged_refinemnet[model_set.input_names[1]])
            a1 = merged_refinemnet[model_set.input_names[1]][i]
            a2 = merged_refinemnet[model_set.input_names[2]][i]
            a3 = merged_refinemnet[model_set.input_names[3]][i]
            arg_1 = round(a1, digits=4)
            arg_2 = round(a2, digits=4)
            arg_3 = round(a3, digits=4)
            if arg_3 < 1.2
                println(file,arg_1, " ",arg_2, " ", arg_3)      # writes element + newline
            end
        end
    end
    
end

function visualize_simplex_interpolant3D(ax::Axis3, model_set, si, suggest_ref_failed, suggest_extra_ref,merged_refinemnet, df)
    # Проверяем, что симплексы действительно трёхмерные
    ndims = size(si.points, 1)
    if ndims != 3
        error("Функция ожидает 3D-симплексы, а получила $ndims измерений")
    end

    # Рисуем каждый симплекс (тетраэдр) по его рёбрам
    for i in eachindex(model_set.simplex_interpolant.simplexes)
        simplex = model_set.simplex_interpolant.simplexes[i]
        pts = simplex.points   # матрица 3×4 (три координаты, 4 вершины)
        
        # Определяем цвет: зелёный (можно интерполировать) или чёрный
        models_indeces = model_set.simplex_interpolant.simplexes[i].point_indeces

        #if model_set.can_interpolate_simplex[i][1] == false  
         #   if (string(model_set.models[models_indeces[1]].EEP_names[end]) =="Merged") .||
         #       (string(model_set.models[models_indeces[2]].EEP_names[end]) =="Merged") .||
         #       (string(model_set.models[models_indeces[3]].EEP_names[end]) =="Merged") .||
         #       (string(model_set.models[models_indeces[4]].EEP_names[end]) =="Merged") 
                if model_set.can_interpolate_simplex[i][1] == true  
                    color = :green
                else
                    color = :black
                end
                
                # Рёбра тетраэдра: все возможные пары вершин (6 рёбер)
                edges = [(1,2), (1,3), (1,4), (2,3), (2,4), (3,4)]
                for (a,b) in edges
                    lines!(ax,
                        [pts[1,a], pts[1,b]],
                        [pts[2,a], pts[2,b]],
                        [pts[3,a], pts[3,b]],
                        color = color, linewidth = 2)
                end

            end
       # end
    #end

   
    if haskey(merged_refinemnet, model_set.input_names[1])
        xs = merged_refinemnet[model_set.input_names[1]]
        ys = merged_refinemnet[model_set.input_names[2]]
        zs = merged_refinemnet[model_set.input_names[3]]
        scatter!(ax, xs, ys, zs, color = :blue, markersize = 6)
    end
    #=
    if haskey(suggest_ref_failed, model_set.input_names[1])
        xs = suggest_ref_failed[model_set.input_names[1]]
        ys = suggest_ref_failed[model_set.input_names[2]]
        zs = suggest_ref_failed[model_set.input_names[3]]
        scatter!(ax, xs, ys, zs, color = :blue, markersize = 6)
    end
    if haskey(suggest_extra_ref, model_set.input_names[1])
        xs = suggest_extra_ref[model_set.input_names[1]]
        ys = suggest_extra_ref[model_set.input_names[2]]
        zs = suggest_extra_ref[model_set.input_names[3]]
        scatter!(ax, xs, ys, zs, color = :hotpink, markersize = 6)
    end
    =#
    
    for i in 1:length(df.simplex_id)
        for k in 1:length(df.submodel_id[1])
            #if df.marker_of_model[i][1] == df.marker_of_model[i][2] == df.marker_of_model[i][3] == df.marker_of_model[i][4]
            #    if string(df.point_name[i][1][end]) =="Merged"
                    coord1 = parse(Float64, model_set.models[df.submodel_id[i][k]].input_params[1])
                    coord2 = parse(Float64, model_set.models[df.submodel_id[i][k]].input_params[2])
                    coord3 = parse(Float64, model_set.models[df.submodel_id[i][k]].input_params[3])
                    color_model = df.color_of_model[i][k]
                    scatter!(coord1,coord2,coord3,color = color_model)
                #end
           #end
        end
    end
    

end

function create_df_of_colors_and_ids_3D(df, model_set)
    new_df = DataFrame(
        color = RGB{Float64}[],
        point_name = Any[],
        models_id= Any[]
    )

    for i in 1:length(df.marker_of_model)
        if df.simplex_id[i][1] < length(model_set.can_interpolate_simplex)
            if model_set.can_interpolate_simplex[df.simplex_id[i]][1] == true
                push!(new_df, (
                        df.color_of_model[i][1],
                        df.point_name[i],
                        df.submodel_id[i] 
                    ))
            end
        end

    end
    return new_df
end

function devide_edges(model_1,model_2)
    params_1 = parse.(Float64,model_set.models[model_1].input_params)
    params_2 = parse.(Float64,model_set.models[model_2].input_params)
    mean_params_12 = (params_1+params_2)/2

    return mean_params_12
end

function calculate_logest_distance_from_point(models_in_currrent_simplex, model)
    param_1 = parse.(Float64,model_set.models[model].input_params)
    distance_array = zeros(length(models_in_currrent_simplex))
    distance_array_models = Vector{Any}(undef,length(models_in_currrent_simplex))
    for i in 1:length(models_in_currrent_simplex)
        model_2 = models_in_currrent_simplex[i]
        param_2 = parse.(Float64,model_set.models[model_2].input_params)
        distance_12 = sqrt(sum(param_1 .- param_2).^2)
        distance_array[i] = distance_12
        distance_array_models[i] = [model,model_2]
    end
    idx = argmax(distance_array)
    model_a = distance_array_models[idx][1]
    model_b = distance_array_models[idx][2]
    params_1 = parse.(Float64,model_set.models[model_a].input_params)
    params_2 = parse.(Float64,model_set.models[model_b].input_params)
    mean_params_12 = (params_1+params_2)/2
    return mean_params_12
end

#this funcition will add resolution only to the regions where we want to resolve with a parameter (parameter_of_resolution) which need to be symbol
function new_resolution_scheme(model_set, parameter_of_resolution)
    suggested_sims = Dict()
    for input_param in model_set.input_names
        suggested_sims[input_param] = zeros(Float64, 0)
    end
    suggested_sims[:simplex_id] = zeros(Int, 0)

    #create arrays to return
    for i in eachindex(model_set.simplex_interpolant.simplexes)
        simplex = model_set.simplex_interpolant.simplexes[i]
        if model_set.can_interpolate_simplex[i][1] == false  
            models_in_currrent_simplex = model_set.simplex_interpolant.simplexes[i].point_indeces
            # we take models_in_currrent_simplex and take each model and check if it has the parameter parameter_of_resolution
            temporary_array_of_models = []
            for k in 1:length(models_in_currrent_simplex)
                #if sum of EEP_names == parameter_of_resolution > 0 then we have this EEP in this model
                if sum(model_set.models[models_in_currrent_simplex[k]].EEP_names .== parameter_of_resolution) > 0
                    push!(temporary_array_of_models, models_in_currrent_simplex[k])
                end
            end
            
            #case 1: only 1 model has the parameter_of_resolution, then we find the longest edge containing this point!
            if length(temporary_array_of_models) >0
                if length(temporary_array_of_models) == 1
                    append!(suggested_sims[:simplex_id], simplex.id)
                    mean_params = calculate_logest_distance_from_point(models_in_currrent_simplex, temporary_array_of_models[1])
                    for s in 1:length(model_set.input_names)
                        append!(suggested_sims[model_set.input_names[s]], mean_params[s])  
                    end
                #case 2 more then 1 models have parameter_of_resolution, then we devide in half the edges
                else
                    append!(suggested_sims[:simplex_id], simplex.id)
                    for l in 1:length(temporary_array_of_models)
                        model_1 = temporary_array_of_models[l]
                        for k in l+1:length(temporary_array_of_models)
                            model_2 = temporary_array_of_models[k]
                            mean_params = devide_edges(model_1,model_2)
                            for s in 1:length(model_set.input_names)
                                append!(suggested_sims[model_set.input_names[s]], mean_params[s])  
                            end
                        end
                    end
                end
            end
        end
    end

    new_params = [[suggested_sims[name][i] for name in model_set.input_names] for i in 1:length(suggested_sims[:simplex_id])]
    unique_filter = unique(i -> new_params[i], 1:length(new_params))

    for input_param in model_set.input_names
        suggested_sims[input_param] = suggested_sims[input_param][unique_filter]
    end
    suggested_sims[:simplex_id] = suggested_sims[:simplex_id][unique_filter]

    return suggested_sims

end

function create_random_point_in_simplex(coord_1,coord_2,coord_3,coord_4)
    a1 ,a2, a3, a4 = randexp(4)
    sum_a = a1+a2+a3+a4
    a1 = a1/sum_a
    a2 = a2/sum_a
    a3 = a3/sum_a
    a4 = a4/sum_a

    point_x = coord_1[1]*a1+coord_2[1]*a2+coord_3[1]*a3+coord_4[1]*a4
    point_y = coord_1[2]*a1+coord_2[2]*a2+coord_3[2]*a3+coord_4[2]*a4
    point_z = coord_1[3]*a1+coord_2[3]*a2+coord_3[3]*a3+coord_4[3]*a4
    return [point_x, point_y, point_z]
end

function new_resolution_scheme_random_point(model_set, parameter_of_resolution)
    suggested_sims = Dict()
    for input_param in model_set.input_names
        suggested_sims[input_param] = zeros(Float64, 0)
    end
    suggested_sims[:simplex_id] = zeros(Int, 0)

    #create arrays to return
    for i in eachindex(model_set.simplex_interpolant.simplexes)
        simplex = model_set.simplex_interpolant.simplexes[i]
        if model_set.can_interpolate_simplex[i][1] == false  
            models_in_currrent_simplex = model_set.simplex_interpolant.simplexes[i].point_indeces
            # we take models_in_currrent_simplex and take each model and check if it has the parameter parameter_of_resolution

            for k in 1:length(models_in_currrent_simplex)
                #if sum of EEP_names == parameter_of_resolution > 0 then we have this EEP in this model
                if sum(model_set.models[models_in_currrent_simplex[k]].EEP_names .== parameter_of_resolution) > 0
                    
                    coord_1 = parse.(Float64,model_set.models[models_in_currrent_simplex[1]].input_params)
                    coord_2 = parse.(Float64,model_set.models[models_in_currrent_simplex[2]].input_params)
                    coord_3 = parse.(Float64,model_set.models[models_in_currrent_simplex[3]].input_params)
                    coord_4 = parse.(Float64,model_set.models[models_in_currrent_simplex[4]].input_params)
                    point = create_random_point_in_simplex(coord_1,coord_2,coord_3,coord_4)
                    append!(suggested_sims[:simplex_id], simplex.id)
                    for s in 1:length(model_set.input_names)
                        append!(suggested_sims[model_set.input_names[s]], point[s]) 
                    end
                    break
                end
            end
            
            
        end
    end

    new_params = [[suggested_sims[name][i] for name in model_set.input_names] for i in 1:length(suggested_sims[:simplex_id])]
    unique_filter = unique(i -> new_params[i], 1:length(new_params))

    for input_param in model_set.input_names
        suggested_sims[input_param] = suggested_sims[input_param][unique_filter]
    end
    suggested_sims[:simplex_id] = suggested_sims[:simplex_id][unique_filter]

    return suggested_sims

end


function calculate_volume_of_simplexes_with_parameter(model_set, parameter_of_resolution,do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)

    good_volume = 0
    bad_volume = 0
    number_of_simulations = 0

    dim = length(model_set.input_names)
    for i in eachindex(model_set.simplex_interpolant.simplexes)
        simplex = model_set.simplex_interpolant.simplexes[i]
        models_in_simplex = model_set.simplex_interpolant.simplexes[i].point_indeces
        summa = 0 
        for k in 1:length(models_in_simplex)
    
            if sum(model_set.models[models_in_simplex[k]].EEP_names .== parameter_of_resolution) >0
                number_of_simulations = number_of_simulations +1
                points = simplex.points
                #Volume in Nd 1/N!(det(M))
                v1 = points[:, 1]
                M = hcat([points[:, j] - v1 for j in 2:dim+1]...) #matrix 
                volume = abs(det(M)) / factorial(dim)
                
                if volume > 0
                    if model_set.can_interpolate_simplex[i] == 1
                        good_volume += volume
                    else
                        bad_volume += volume
                    end
                end
                break
            end
        end

        if do_we_include_simplexes_with_3 == true
            summa = 0 
            for k in 1:length(models_in_simplex)
                summa = summa+ sum(model_set.models[models_in_simplex[k]].EEP_names .== parameter_of_resolution)
            end
            if summa == 3
                number_of_simulations = number_of_simulations +1
                points = simplex.points
                #Volume in Nd 1/N!(det(M))
                v1 = points[:, 1]
                M = hcat([points[:, j] - v1 for j in 2:dim+1]...) #matrix 
                volume = abs(det(M)) / factorial(dim)
                good_volume += volume
                bad_volume -= volume # we substruckt this volme from bad volume cause it was previously included there
            end
        end
        if do_we_include_simplexes_with_2 == true
            summa = 0 
            for k in 1:length(models_in_simplex)
                summa = summa+ sum(model_set.models[models_in_simplex[k]].EEP_names .== parameter_of_resolution)
            end
            if summa == 2
                println(summa)
                number_of_simulations = number_of_simulations +1
                points = simplex.points
                #Volume in Nd 1/N!(det(M))
                v1 = points[:, 1]
                M = hcat([points[:, j] - v1 for j in 2:dim+1]...) #matrix 
                volume = abs(det(M)) / factorial(dim)
                good_volume += volume
                bad_volume -= volume # we substruckt this volme from bad volume cause it was previously included there
            end
        end
        if do_we_include_simplexes_with_1 == true
            summa = 0 
            for k in 1:length(models_in_simplex)
                summa = summa+ sum(model_set.models[models_in_simplex[k]].EEP_names .== parameter_of_resolution)
            end
            if summa == 1
                number_of_simulations = number_of_simulations +1
                points = simplex.points
                #Volume in Nd 1/N!(det(M))
                v1 = points[:, 1]
                M = hcat([points[:, j] - v1 for j in 2:dim+1]...) #matrix 
                volume = abs(det(M)) / factorial(dim)
                good_volume += volume
                bad_volume -= volume # we substruckt this volme from bad volume cause it was previously included there
            end
        end

    end

    relative_volume_bad = bad_volume/(good_volume+bad_volume)
    relative_volume_good= good_volume/(good_volume+bad_volume)
    return ["good_volume", "bad_volume", "relative_good", "relative_bad", "n_simplexes"], [good_volume, bad_volume, relative_volume_good,relative_volume_bad, number_of_simulations]

end

function construct_modelset(name_list_BH1,resolution_parameter)
    
    param_names = [:M1, :M2, :logP]

    path_constructor = x-> "../BH/BH3D_new_refinment_criteria/$(x[1])_$(x[2])_$(x[3])/LOGS"
    inputs = Matrix{String}(undef,3, length(name_list_BH1))
    input_values = Matrix{Float64}(undef, 3, length(name_list_BH1))

    for i in 1:length(name_list_BH1)
        name = name_list_BH1[i]
        M1_str, M2_str, logP_str = split(name,"_")
        M1 = parse(Float64, M1_str)
        M2 = parse(Float64, M2_str)
        logP = parse(Float64, logP_str)
        inputs[1,i] = M1_str
        inputs[2,i] = M2_str
        inputs[3,i] = logP_str
        input_values[1,i] = M1
        input_values[2,i] = M2
        input_values[3,i] = logP
    end

    metric = StarStats.EuclideanMetric()
    model_set = StarStats.StellarModelSet(inputs, [:M1, :M2, :logP], path_constructor, binary_dataframe_loader, compute_distance_and_EEPs_binaries_BH!, metric);

    suggest_ref_failed = StarStats.refine_model_set_failed_interpolation(model_set)
    df,evol_colors = array_of_colors(model_set)
    suggest_extra_ref = suggested_refinment_after_IQR(model_set)
    merged_refinemnet = new_resolution_scheme_random_point(model_set, resolution_parameter)

    return model_set, suggest_ref_failed, df,evol_colors,suggest_extra_ref,  merged_refinemnet  

end


function find_simplexs_with_two_good(model_set)
    good_enough = Dict()
    good_enough[:models] = []
    good_enough[:simplex_id] = zeros(Int, 0)
    good_enough[:EEPs] = []

    for i in eachindex(model_set.simplex_interpolant.simplexes)
        if model_set.can_interpolate_simplex[i] == 0 
            simplex = model_set.simplex_interpolant.simplexes[i]#We do this only interpolation didn't work
            
            models_in_simplex = model_set.simplex_interpolant.simplexes[i].point_indeces
            EEPs_names = []
            for p in 1:length(models_in_simplex)
                push!(EEPs_names, model_set.models[models_in_simplex[p]].EEP_names) # make a set of EEPs
            end
            
            if length(unique(EEPs_names)) == 2
                
                if (sum(EEPs_names .== [unique(EEPs_names)[1]]) == 3 ) || (sum(EEPs_names .== [unique(EEPs_names)[2]]) == 3) #if 3 out of 4 models are working well -- make a table with them
                    append!(good_enough[:simplex_id], simplex.id)
                    append!(good_enough[:models],[models_in_simplex])
                    append!(good_enough[:EEPs], [EEPs_names])
                end
            end
        end
    end

    return good_enough
end

function calculate_th_slope(x1,x2,y1,y2)
    k = (y2-y1)/(x2-x1)
    b = y1-k*x1
    return k,b 
end


##THIS BLOCK IS FOR OLD REFINMENT CRITERIA
##
name_list_BH1 = get_subfolders("../BH/BH3D_with_ratio")
name_list_BH1 =  create_a_good_list(name_list_BH1,"../BH/BH3D_with_ratio")
##
refinment_1_namelist = get_subfolders("../BH/BH_with_ration_resolution_1")
refinment_1_namelist = create_a_good_list(refinment_1_namelist,"../BH/BH_with_ration_resolution_1")
##
refinment_2_namelist = get_subfolders("../BH/BH_with_ration_resolution_2")
refinment_2_namelist = create_a_good_list(refinment_2_namelist,"../BH/BH_with_ration_resolution_2")
##
refinment_3_namelist = get_subfolders("../BH/BH_with_ration_resolution_3")
refinment_3_namelist = create_a_good_list(refinment_3_namelist,"../BH/BH_with_ration_resolution_3")
##
name_list_BH1 = setdiff(name_list_BH1, refinment_1_namelist)
name_list_BH1 = setdiff(name_list_BH1, refinment_2_namelist)
name_list_BH1 = setdiff(name_list_BH1, refinment_3_namelist)
#name_list_BH1  = name_list_BH1[1:10:end]
##
name_list_BH1 = vcat(name_list_BH1, refinment_1_namelist) 
name_list_BH1 = vcat(name_list_BH1, refinment_2_namelist) 
##
name_list_BH1 = vcat(name_list_BH1, refinment_3_namelist)
##
name_list_BH = get_subfolders("../BH/BH3D_new_refinment_criteria")
name_list_BH =  create_a_good_list(name_list_BH,"../BH/BH3D_new_refinment_criteria")
##
refinment_namelist_new_1 = get_subfolders("../BH/resolve_new_criteria_1")
refinment_namelist_new_1 = create_a_good_list(refinment_namelist_new_1,"../BH/resolve_new_criteria_1")
##
refinment_namelist_new_2 = get_subfolders("../BH/resolve_new_criteria_2")
refinment_namelist_new_2 = create_a_good_list(refinment_namelist_new_2,"../BH/resolve_new_criteria_2")
##
refinment_namelist_new_3 = get_subfolders("../BH/resolve_new_criteria_3")
refinment_namelist_new_3 = create_a_good_list(refinment_namelist_new_3,"../BH/resolve_new_criteria_3")
##
name_list_BH = setdiff(name_list_BH, refinment_namelist_new_1)
#name_list_BH = setdiff(name_list_BH, refinment_namelist_new_2)
#name_list_BH = setdiff(name_list_BH, refinment_namelist_new_3)
##
name_list_BH = vcat(name_list_BH, refinment_namelist_new_1)
##
name_list_BH = vcat(name_list_BH, refinment_namelist_new_2)  
##
push!(name_list_BH1, "0020.00000_0000.99999_0003.00000")
push!(name_list_BH1, "0020.00000_0000.99999_0000.00000")
push!(name_list_BH1, "0020.00000_0000.20000_0003.00000")
push!(name_list_BH1, "0050.00000_0000.99999_0003.00000")
push!(name_list_BH1, "0050.00000_0000.20000_0003.00000")
push!(name_list_BH1, "0050.00000_0000.20000_0000.00000")

##
for i in 1:length(refinment_3_namelist)
    name1, name2, name3 = split(refinment_3_namelist[i],"_")
    path_donor = "../BH/BH_with_ration_resolution_3/$(name1)_$(name2)_$(name3)/LOGS1/history.data"
    path_accr = "../BH/BH_with_ration_resolution_3/$(name1)_$(name2)_$(name3)/LOGS2/history.data"
    output_dir = "../BH/BH_with_ration_resolution_3/$(name1)_$(name2)_$(name3)/LOGS"
    mkpath(output_dir)
    make_merged_tables(path_donor, path_accr, name1, name2, output_dir)
    
end

##

param_names = [:M1, :M2, :logP]

path_constructor = x-> "../BH/BH3D_with_ratio/$(x[1])_$(x[2])_$(x[3])/LOGS"

##
inputs = Matrix{String}(undef,3, length(name_list_BH1))
input_values = Matrix{Float64}(undef, 3, length(name_list_BH1))

for i in 1:length(name_list_BH1)
    name = name_list_BH1[i]
    M1_str, M2_str, logP_str = split(name,"_")
    M1 = parse(Float64, M1_str)
    M2 = parse(Float64, M2_str)
    logP = parse(Float64, logP_str)
    inputs[1,i] = M1_str
    inputs[2,i] = M2_str
    inputs[3,i] = logP_str
    input_values[1,i] = M1
    input_values[2,i] = M2
    input_values[3,i] = logP
end

metric = StarStats.EuclideanMetric()

##
model_set = StarStats.StellarModelSet(inputs, [:M1, :M2, :logP], path_constructor, binary_dataframe_loader, compute_distance_and_EEPs_binaries_BH!, metric);
##
suggest_ref_failed = StarStats.refine_model_set_failed_interpolation(model_set)
##
df,evol_colors = array_of_colors(model_set)
##
suggest_extra_ref = suggested_refinment_after_IQR(model_set)
##
merged_refinemnet_old = new_resolution_scheme(model_set, Symbol("Merged"))

##
merged_refinemnet = new_resolution_scheme_random_point(model_set,  Symbol("Merged"))
##
create_output_file(model_set,merged_refinemnet )
##

resolution_parameter =  Symbol("Merged")

model_set, suggest_ref_failed, df,evol_colors,suggest_extra_ref,  merged_refinemnet = construct_modelset(name_list_BH,resolution_parameter)
##

fig = Figure()
ax = Axis3(fig[1,1],
    xlabel = "M1",
    ylabel = "M2",
    zlabel = "logP",
    aspect = (1, 1, 1) 
)

visualize_simplex_interpolant3D(ax, model_set,
    model_set.simplex_interpolant,
    suggest_ref_failed,
    suggest_extra_ref,
    merged_refinemnet,
    df)
save("../BH/BH3D_new_refinment_criteria/where_is_the_point.png", fig)
#save("../BH/BH3D_with_ratio/3D_with_simple_EEPs_subset.html", fig)
#display(fig)
## This code checks if my point from new refinment actulaly lie in simplexes containing Merged
si = model_set.simplex_interpolant
for i in 1:length(merged_refinemnet[:M1])
    point = [merged_refinemnet[:M1][i], merged_refinemnet[:M2][i], merged_refinemnet[:logP][i]]
    coords, indices, simplex_id = StarStats.interpolation_info(point, si)
    line_in_the_table =  findfirst([x[1] == simplex_id for x in df.simplex_id])
    EEPS = df.point_name[line_in_the_table]
    
    sum_m = 0
    for k in 1:4
        sum_m = sum_m+ sum(EEPS[k].== Symbol("Merged"))
    end
    if sum_m == 0
        println(simplex_id)
    end
end

##
merged_zones = []
merged_zones_colors = []
for i in 1:length(df.simplex_id)
    if df.marker_of_model[i][1] == df.marker_of_model[i][2] == df.marker_of_model[i][3] == df.marker_of_model[i][4]
        if string(df.point_name[i][1][end]) =="Merged"
            println(df.point_name[i][1])
            push!(merged_zones,df.submodel_id[i])
            push!(merged_zones_colors,df.color_of_model[i][1])
           # println(df.submodel_id[i][k], df.submodel_id[i],model_set.models[index].input_params )
        end
    end
end
##
#Figure the surface
N_bars = 100
M2 = LinRange(0.2, 0.999, N_bars)
logP = LinRange(0.0, 3.0, N_bars)
si = model_set.simplex_interpolant

M1_values = LinRange(20, 50, 9)
color = RGB{Float64}(0, 0, 0)

# Предварительно вычисляем все матрицы цветов
all_matrices = []
for M1 in M1_values
    col_mat = Matrix{RGB{Float64}}(undef, length(logP), length(M2))
    
    for i in 1:length(M2)
        for k in 1:length(logP)
            point = [M1, M2[i], logP[k]]
            coords, indices, simplex_id = StarStats.interpolation_info(point, si)
            
            #extra check for skipped lines i the table
            line_in_the_table =  findfirst([x[1] == simplex_id for x in df.simplex_id])
            if (simplex_id != 0) .&& (simplex_id < length(model_set.can_interpolate_simplex))
                if model_set.can_interpolate_simplex[line_in_the_table] == true
                    color = df.color_of_model[line_in_the_table][1]
                else
                    color = RGB{Float64}(0, 0, 0)
                end
            elseif simplex_id == 0
                color = RGB{Float64}(1, 0, 0)
            end
            col_mat[i, k] = color
        end
    end
    push!(all_matrices, col_mat)
end


##

fig = Figure(size=(1200, 900))

for idx in 1:9
    i = div(idx - 1, 3) + 1
    j = (idx - 1) % 3 + 1
    
    ax = Axis(fig[i, j],
        title="M1 = $(round(M1_values[idx], digits=1))",
        xlabel = i == 3 ? "q" : "",
        ylabel = j == 1 ? "logP" : "",
        aspect = 1.0 
    )

    Makie.heatmap!(ax, M2, logP, all_matrices[idx])
    
    for x in M2
        vlines!(ax, x, color=:gray, linewidth=0.5, linestyle=:dash)
    end
    for y in logP
        hlines!(ax, y, color=:gray, linewidth=0.5, linestyle=:dash)
    end
end

fig

##

new_df =create_df_of_colors_and_ids_3D(df, model_set)
##
colors = []
names =[]
for color in unique(new_df.color)
    rows = new_df[new_df.color .== color, :]
    push!(colors, color)
    push!(names, rows.point_name[1][1] )
end 

##
fig = Figure(size=(800, 600))
ax = Axis(fig[1, 1], 
    title="colors and names",
    xlabel="colors",
    ylabel="colors"
)
for i in 1:3
    scatter!(ax, [2i-1], [9], color=colors[i], markersize=40)
end
for i in 1:3
    text_str = join(string.(names[i]), "\n")
    text!(ax, 2i-1, 8.9, text=text_str, fontsize=10, align=(:center, :top))
end
ax.xticks = (1:2:15, string.(1:2:15))
ax.yticks = ([9], ["9"])
limits!(ax, 0, 16, 7.5, 9.5)

fig
##
#ANALYSE INDIVIDUAL SIMULATIONS HERE
name = "0041.42857_0000.31428_0002.14286"
h_d = dataframe_loader("../BH/BH3D_with_ratio/$(name)/LOGS1/history.data")
h_a = dataframe_loader("../BH/BH3D_with_ratio/$(name)/LOGS2/history.data")
h_m = binary_dataframe_loader("../BH/BH3D_with_ratio/$(name)/LOGS")
##
compute_distance_and_EEPs_binaries_BH!(h_m)
##
println(calculate_grav_merger_time(h_a, h_d))
fig = Figure(size=(1200, 900))
ax = Axis(fig[1,1], xlabel="logT", ylabel="logL")

lines!(h_a.logTeff, h_a.logL)
ax.xreversed = true
display(fig)
fig

##

for k in 1:length(new_df.color)
    if new_df.color[k] == RGB{Float64}(0.6799999999999999, 0.61, 0.12000000000000002)
        component_col = :component 
        
        # Получаем ID моделей
        model_ids = new_df.models_id[k]
        
        # Создаем имя файла из ID моделей
        filename = "$(model_ids[1])_$(model_ids[2])_$(model_ids[3])_$(model_ids[4])_accr.png"
        
        model1 = model_set.models[model_ids[1]]
        df_donor1 = model1.df[model1.df[!, component_col] .== "accr", :]
        
        model2 = model_set.models[model_ids[2]]
        df_donor2 = model2.df[model2.df[!, component_col] .== "accr", :]
        
        model3 = model_set.models[model_ids[3]]
        df_donor3 = model3.df[model3.df[!, component_col] .== "accr", :]
        
        model4 = model_set.models[model_ids[4]]
        df_donor4 = model4.df[model4.df[!, component_col] .== "accr", :]
        
        if (parse(Float64,model1.input_params[3]) > 1) .||  (parse(Float64,model2.input_params[3]) > 1) .||  (parse(Float64,model3.input_params[3]) > 1) .||  (parse(Float64,model4.input_params[3]) > 1)
            fig = Figure(size = (800, 800))
            ax = Axis(fig[1,1], xlabel="logT", ylabel="logL", 
                    title = "$(model1.input_params[3])_$(model2.input_params[3])_$(model3.input_params[3])_$(model4.input_params[3])")
            
            lines!(df_donor1.logTeff, df_donor1.logL, 
                color = RGB{Float64}(0.6799999999999999, 0.61, 0.12000000000000002))
            lines!(df_donor2.logTeff, df_donor2.logL, 
                color = RGB{Float64}(0.6799999999999999, 0.61, 0.12000000000000002))
            lines!(df_donor3.logTeff, df_donor3.logL, 
                color = RGB{Float64}(0.6799999999999999, 0.61, 0.12000000000000002))
            lines!(df_donor4.logTeff, df_donor4.logL, 
                color = RGB{Float64}(0.6799999999999999, 0.61, 0.12000000000000002))
            
            ax.xreversed = true
            save("../BH/BH_3D_mergers/$filename", fig)
            fig
        end
    end
end

##
do_we_include_simplexes_with_3 = false
do_we_include_simplexes_with_2 = false
do_we_include_simplexes_with_1 = false
##
names_0, volumes_0= calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_1, volumes_1= calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_2, volumes_2 = calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_3, volumes_3= calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_diff_0, volumes_diff_0 = calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_diff_1, volumes_diff_1 = calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_diff_2, volumes_diff_2= calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_diff_3, volumes_diff_3 = calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
do_we_include_simplexes_with_3 = true
##
names_0_true, volumes_0_true= calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_1_true, volumes_1_true= calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_2_true, volumes_2_true = calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_3_true, volumes_3_true = calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_diff_0_true, volumes_diff_0_true = calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_diff_1_true, volumes_diff_1_true = calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_diff_2_true, volumes_diff_2_true= calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_diff_3_true, volumes_diff_3_true = calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
do_we_include_simplexes_with_2 = true
##
names_0_true_true, volumes_0_true_true= calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_1_true_true, volumes_1_true_true= calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_2_true_true, volumes_2_true_true = calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_3_true_true, volumes_3_true_true = calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_diff_0_true_true, volumes_diff_0_true_true = calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_diff_1_true_true, volumes_diff_1_true_true = calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_diff_2_true_true, volumes_diff_2_true_true= calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_diff_3_true_true, volumes_diff_3_true_true = calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
do_we_include_simplexes_with_1 = true
##
names_0_true_true_true, volumes_0_true_true_true= calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_1_true_true_true, volumes_1_true_true_true= calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_2_true_true_true, volumes_2_true_true_true = calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_3_true_true_true, volumes_3_true_true_true = calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_diff_0_true_true_true, volumes_diff_0_true_true_true = calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_diff_1_true_true_true, volumes_diff_1_true_true_true = calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_diff_2_true_true_true, volumes_diff_2_true_true_true= calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)
##
names_diff_3_true_true_true, volumes_diff_3_true_true_true = calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),do_we_include_simplexes_with_3,do_we_include_simplexes_with_2,do_we_include_simplexes_with_1)

##
array_of_bad_volume = [volumes_0[4], volumes_1[4],volumes_2[4],volumes_3[4]]
number_of_simplexes = [volumes_0[5], volumes_1[5],volumes_2[5],volumes_3[5]]
array_of_bad_volume_true = [volumes_0_true[4], volumes_1_true[4],volumes_2_true[4],volumes_3_true[4]]
number_of_simplexes_true = [volumes_0_true[5], volumes_1_true[5],volumes_2_true[5],volumes_3_true[5]]
array_of_bad_volume_true_true = [volumes_0_true_true[4], volumes_1_true_true[4],volumes_2_true_true[4],volumes_3_true_true[4]]
array_of_bad_volume_true_true_true = [volumes_0_true_true_true[4], volumes_1_true_true_true[4],volumes_2_true_true_true[4],volumes_3_true_true_true[4]]
len_0 = length(name_list_BH1)
len_1 = length(name_list_BH1)+length(refinment_1_namelist)
len_2 = length(name_list_BH1)+length(refinment_1_namelist)+length(refinment_2_namelist)
len_3 = length(name_list_BH1)+length(refinment_1_namelist)+length(refinment_2_namelist)+length(refinment_3_namelist)
number_of_simulations = [len_0,len_1,len_2,len_3]
##
array_of_bad_volume_diff = [volumes_diff_0[4],volumes_diff_1[4],volumes_diff_2[4],volumes_diff_3[4]]
number_of_simplexes_diff = [volumes_diff_0[5],volumes_diff_1[5],volumes_diff_2[5],volumes_diff_3[5]]
array_of_bad_volume_diff_true = [volumes_diff_0_true[4],volumes_diff_1_true[4],volumes_diff_2_true[4],volumes_diff_3_true[4]]
number_of_simplexes_diff_true = [volumes_diff_0_true[5],volumes_diff_1_true[5],volumes_diff_2_true[5],volumes_diff_3_true[5]]
array_of_bad_volume_diff_true_true = [volumes_diff_0_true_true[4],volumes_diff_1_true_true[4],volumes_diff_2_true_true[4],volumes_diff_3_true_true[4]]
array_of_bad_volume_diff_true_true_true = [volumes_diff_0_true_true_true[4],volumes_diff_1_true_true_true[4],volumes_diff_2_true_true_true[4],volumes_diff_3_true_true_true[4]]
len_0_diff = length(name_list_BH)
len_1_diff  = length(name_list_BH)+length(refinment_namelist_new_1)
len_2_diff  = length(name_list_BH)+length(refinment_namelist_new_1)+length(refinment_namelist_new_2)
len_3_diff  = length(name_list_BH)+length(refinment_namelist_new_1)+length(refinment_namelist_new_2)+length(refinment_namelist_new_3)
number_of_simulations_diff = [len_0_diff,len_1_diff,len_2_diff,len_3_diff]
##
red_4_k, red_4_b = calculate_th_slope(log10(number_of_simulations_diff[3]),log10(number_of_simulations_diff[4]),log10(array_of_bad_volume_diff[3]),log10(array_of_bad_volume_diff[4]))
red_4_k_true, red_4_b_true = calculate_th_slope(log10(number_of_simulations_diff[3]),log10(number_of_simulations_diff[4]),log10(array_of_bad_volume_diff_true[3]),log10(array_of_bad_volume_diff_true[4]))
red_4_k_true_true, red_4_b_true_true = calculate_th_slope(log10(number_of_simulations_diff[3]),log10(number_of_simulations_diff[4]),log10(array_of_bad_volume_diff_true_true[3]),log10(array_of_bad_volume_diff_true_true[4]))


##
x = LinRange(92,1475,100)
y = x 
y_red = red_4_k .* log10.(x) .+ red_4_b
y_red_true = red_4_k_true .* log10.(x) .+ red_4_b_true 
y_red_true_true  = red_4_k_true_true .* log10.(x) .+ red_4_b_true_true  
red_4_k = round(red_4_k, digits=2)
red_4_k_true = round(red_4_k_true, digits=2)
red_4_k_true_true = round(red_4_k_true_true, digits=2)

##
n_sims_4 = 10^((-2 -red_4_b)/red_4_k)
n_sims_3 = 10^((-2 -red_4_b_true)/red_4_k_true)
n_sims_2 = 10^((-2 -red_4_b_true_true)/red_4_k_true_true)
##
fig = Figure(size=(1200, 900),fontsize = 20)
ax = Axis(fig[1,1], xlabel="number of simulations", ylabel="bad relative volume", xlabelsize  = 28,ylabelsize  = 28,xticklabelsize=30,yticklabelsize=30)

lines!(log10.(number_of_simulations), log10.(array_of_bad_volume), color="green", linewidth = 5, label = "1st method")
lines!(log10.(number_of_simulations), log10.(array_of_bad_volume_true), linestyle = :dash, color="green", linewidth = 5,label = "1st good enough 3")
lines!(log10.(number_of_simulations), log10.(array_of_bad_volume_true_true), linestyle = :dot, color="green", linewidth = 5,label = "1st good enough 2")
lines!(log10.(number_of_simulations), log10.(array_of_bad_volume_true_true_true), linestyle = :dashdotdot, color="green", linewidth = 5,label = "1st good enough 1")
lines!(log10.(number_of_simulations_diff), log10.(array_of_bad_volume_diff),color="red", linewidth = 5, label ="2nd method")
lines!(log10.(number_of_simulations_diff), log10.(array_of_bad_volume_diff_true), linestyle = :dash,color="red", linewidth = 5,label ="2nd good enough 3")
lines!(log10.(number_of_simulations_diff), log10.(array_of_bad_volume_diff_true_true), linestyle = :dot,color="red", linewidth = 5,label ="2nd good enough 2")
lines!(log10.(number_of_simulations_diff), log10.(array_of_bad_volume_diff_true_true_true), linestyle = :dashdotdot,color="red", linewidth = 5,label ="2nd good enough 1")
lines!(log10.(x), log10.(y)* (-1/2) .+ 1.1,color="blue", linewidth = 5,label ="k = -0.5")
lines!(log10.(x),y_red ,color="red", linewidth = 10, alpha=0.5, label="k = $(red_4_k)")
lines!(log10.(x),y_red_true ,color="red",linestyle = :dash, linewidth = 10, alpha=0.5, label="k = $(red_4_k_true)")
lines!(log10.(x),y_red_true_true , color="red",linestyle = :dot,linewidth = 10, alpha=0.5, label="k = $(red_4_k_true_true)")
axislegend(ax, position = :rt, labelsize = 25, patchsize = (50, 20),framevisible = true)
save("../BH/compare_results_different_methods.png", fig)
fig

##
good_enough = find_simplexs_with_two_good(model_set)
calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"))
##
calculate_volume_of_simplexes_with_parameter(model_set, Symbol("Merged"),true)


##
function center(apex, A, B, C)
    apex = Float64.(collect(apex))
    A = Float64.(collect(A))
    B = Float64.(collect(B))
    C = Float64.(collect(C))
    return  (A.+B.+C)./3
end
##
D = parse.(Float64,model_set.models[good_enough[:models][1][1]].input_params)
A =  parse.(Float64,model_set.models[good_enough[:models][1][2]].input_params)
B =  parse.(Float64,model_set.models[good_enough[:models][1][3]].input_params)
C =  parse.(Float64,model_set.models[good_enough[:models][1][4]].input_params)
##
H = center(D, A, B, C)
##

coord_x =[A[1],B[1],C[1],D[1]]
coord_y = [A[2],B[2],C[2],D[2]]
coord_z = [A[3],B[3],C[3],D[3]]
fig = Figure()
    ax = Axis3(fig[1,1],
        xlabel = "M1",
        ylabel = "q",
        zlabel = "logP",
        aspect = (1, 1, 1) 
    )

    scatter!(ax, coord_x, coord_y, coord_z, color = :blue, markersize = 10)
    lines!(ax, [A[1],B[1]], [A[2],B[2]], [A[3],B[3]])
    lines!(ax, [A[1],C[1]], [A[2],C[2]], [A[3],C[3]])
    lines!(ax, [C[1],B[1]], [C[2],B[2]], [C[3],B[3]])
    lines!(ax, [A[1],D[1]], [A[2],D[2]], [A[3],D[3]])
    lines!(ax, [B[1],D[1]], [B[2],D[2]], [B[3],D[3]])
    lines!(ax, [C[1],D[1]], [C[2],D[2]], [C[3],D[3]])
    scatter!(ax, H[1],H[2],H[3], color = :red, markersize = 10)
    lines!(ax, [H[1],D[1]], [H[2],D[2]], [H[3],D[3]])
    scatter!(ax, sqrt((D[1]+H[1])^2)/2, sqrt((D[2]+H[2])^2)/2, sqrt((D[3]+H[3])^2)/2)

fig
##
function interpolate_three_tracks(dfA::DataFrame, dfB::DataFrame, dfC::DataFrame, dfD::DataFrame,
                                  wA::Real, wB::Real, wC::Real, wD::Real;
                                  s_cols = [:log_Teff, :log_L],
                                  exclude_cols = [:model_number, :num_zones])
    # notmalise along s
    function compute_s(df, cols)
        mat = Matrix(df[:, cols])
        diffs = diff(mat, dims=1)
        dists = sqrt.(sum(diffs.^2, dims=2))[:, 1]
        cumlen = vcat(0, cumsum(dists))
        return cumlen / cumlen[end]
    end
    
    # check weights (barycentr coords)
    if abs(wA + wB + wC + wD - 1.0) > 1e-10
        total = wA + wB + wC + wD
        wA, wB, wC, wD = wA/total, wB/total, wC/total, wD/total
    end
    
    sA = compute_s(dfA, s_cols)
    sB = compute_s(dfB, s_cols)
    sC = compute_s(dfC, s_cols)
    sD = compute_s(dfD, s_cols)
    n_points = min(length(dfA.logTeff),length(dfB.logTeff), length(dfC.logTeff), length(dfD.logTeff))
    s_common = range(0, 1, length=n_points)
    
    # delete colums like model_nmber
    all_cols = names(dfA)
    interp_cols = [col for col in all_cols 
                   if eltype(dfA[!, col]) <: Number && !(col in exclude_cols)]
    
    # dataframe creation
    result = DataFrame()
    result[!, :s] = s_common
    
    for col in interp_cols
        # interpolants for s
        itpA = linear_interpolation(sA, dfA[!, col], extrapolation_bc=Flat())
        itpB = linear_interpolation(sB, dfB[!, col], extrapolation_bc=Flat())
        itpC = linear_interpolation(sC, dfC[!, col], extrapolation_bc=Flat())
        itpD = linear_interpolation(sD, dfD[!, col], extrapolation_bc=Flat())
        
        # interpolated values
        valsA = itpA(s_common)
        valsB = itpB(s_common)
        valsC = itpC(s_common)
        valsD = itpD(s_common)
        
        # barycantric interpol
        result[!, col] = wA .* valsA .+ wB .* valsB .+ wC .* valsC +wD .* valsD
    end
    
    return result
end

point = [sqrt((D[1]+H[1])^2)/2, sqrt((D[2]+H[2])^2)/2, sqrt((D[3]+H[3])^2)/2]
coords, indeces, simplex_id  =  StarStats.interpolation_info(point,model_set.simplex_interpolant)

A_df = model_set.models[good_enough[:models][1][1]].df
B_df = model_set.models[good_enough[:models][1][2]].df
C_df = model_set.models[good_enough[:models][1][3]].df
D_df = model_set.models[good_enough[:models][1][4]].df
new_df_1 = interpolate_three_tracks(A_df, B_df, C_df, D_df ,coords[1], coords[2] ,coords[3], coords[4] ) 
##
#!/usr/bin/env julia
# process_history.jl

# ============ НАСТРОЙКИ — меняете здесь ============
const FOLDER   = raw"../single_star_results/new_rotation_results_C_depl/"   # ← ваша папка (raw"" чтобы не экранировать \)
const N_DIGITS = 8                              # знаков после запятой

# ====================================================
function truncate_number(s::AbstractString, digits::Int = N_DIGITS)
    isempty(s) && return s
    m = match(r"^([+-]?)(\d*)(\.\d*)?([eEdD][+-]?\d+)?$", s)
    m === nothing && return s

    sign      = something(m.captures[1], "")
    int_part  = something(m.captures[2], "")
    frac_part = something(m.captures[3], "")
    exp_part  = something(m.captures[4], "")

    if isempty(frac_part) || frac_part == "."
        return string(sign, int_part, exp_part)
    end
    frac_digits = frac_part[2:end]
    length(frac_digits) > digits && (frac_digits = frac_digits[1:digits])
    isempty(frac_digits) && return string(sign, int_part, exp_part)
    return string(sign, int_part, ".", frac_digits, exp_part)
end

# Возвращает (индекс_строки_заголовка, comma_sep::Bool)
function find_data_header(lines::Vector{String})
    for (i, line) in enumerate(lines)
        s = strip(line)
        isempty(s) && continue
        startswith(s, "#") && continue
        comma = occursin(",", s)
        toks = comma ? split(s, ",") : split(s)
        isempty(toks) && continue
        strip(toks[1]) == "model_number" && return (i, comma)
    end
    return (0, false)
end

function process_file(path::AbstractString; n_digits::Int = N_DIGITS)
    lines = readlines(path)
    isempty(lines) && return false

    header_idx, comma_sep = find_data_header(lines)
    header_idx == 0 && (@warn "нет строки 'model_number': $path"; return false)

    header_line = strip(lines[header_idx])
    columns = comma_sep ? strip.(split(header_line, ",")) : split(header_line)
    isempty(columns) && return false

    keep = [i for (i, c) in enumerate(columns) if !startswith(lowercase(c), "burn")]
    isempty(keep) && return false

    delim_str = comma_sep ? "," : " "

    # строка номеров колонок — только в пробельном формате MESA
    numbers_row_idx = 0
    if !comma_sep && header_idx > 1
        prev = strip(lines[header_idx - 1])
        if !isempty(prev)
            prev_toks = split(prev)
            if !isempty(prev_toks) && all(t -> all(isdigit, t), prev_toks)
                numbers_row_idx = header_idx - 1
            end
        end
    end

    out = String[]

    if numbers_row_idx > 0
        append!(out, lines[1:(numbers_row_idx - 1)])
        push!(out, join(string.(1:length(keep)), " "))
    else
        append!(out, lines[1:(header_idx - 1)])
    end

    push!(out, join(columns[keep], delim_str))

    for i in (header_idx + 1):length(lines)
        line = lines[i]
        s = strip(line)
        if isempty(s) || startswith(s, "#")
            push!(out, line)
            continue
        end
        vals = comma_sep ? split(line, ",") : split(line)
        new_vals = String[]
        for idx in keep
            if idx <= length(vals)
                push!(new_vals, truncate_number(strip(vals[idx]), n_digits))
            else
                push!(new_vals, "")
            end
        end
        push!(out, join(new_vals, delim_str))
    end

    new_content = join(out, "\n") * "\n"
    if new_content != join(lines, "\n") * "\n"
        write(path, new_content)
        return true
    end
    return false
end

function main(folder::AbstractString = FOLDER; n_digits::Int = N_DIGITS,
              match_fn = f -> f == "history.data")
    isdir(folder) || (println("Нет такой папки: $folder"); return)
    n_seen, n_changed = 0, 0
    for (root, _, files) in walkdir(folder)
        for f in files
            match_fn(f) || continue
            path = joinpath(root, f)
            n_seen += 1
            try
                if process_file(path; n_digits = n_digits)
                    n_changed += 1
                    println("✔ изменён: $path")
                else
                    println("· без изменений: $path")
                end
            catch e
                @error "Ошибка при обработке $path" exception = e
            end
        end
    end
    println("\nИтого: $n_seen найдено, $n_changed изменено.")
end

main()