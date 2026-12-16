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
        path_new_donor = path*"/$(name_list_BH[i])/LOGS1/history.data"
        df_donor = dataframe_loader(path_new_donor)
        path_new_accr = path*"/$(name_list_BH[i])/LOGS2/history.data"
        df_accr = dataframe_loader(path_new_accr)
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

function construct_EEPs_vector_BH(left, right, array_of_index_overflow, array_of_names_overflow , h_donor)
    index_in_tables = []
    meaning_of_index_in_tables = []
    new_table = DataFrame(
        index = index_in_tables,
        meaning_of_index = meaning_of_index_in_tables
    )
    index_in_tables = []
    meaning_of_index_in_tables = []

    for i in 1:length(left)
        append!(index_in_tables, left[i])
        push!(meaning_of_index_in_tables, "TE_brocken")
        append!(index_in_tables, right[i])
        push!(meaning_of_index_in_tables, "TE_regained")
    end

    for k in 1:Integer(length(array_of_index_overflow)/2)
        append!(index_in_tables, array_of_index_overflow[2*k-1])
        push!(meaning_of_index_in_tables,array_of_names_overflow[2*k-1])
        append!(index_in_tables, array_of_index_overflow[2*k])
        push!(meaning_of_index_in_tables, array_of_names_overflow[2*k])
    end

   # append!(index_in_tables,1 )
   # append!(meaning_of_index_in_tables, "ZAMS")
    append!(index_in_tables,length(h_donor.log_Teff))
    push!(meaning_of_index_in_tables, "End_simulation")

    
    #########Conditions below are taken from paper Dotter 2012
    for s in 1:length(h_donor.log_Teff)
        if  h_donor.log_LH[s] / h_donor.log_L[s] > 0.99
            append!(index_in_tables,s)
            push!(meaning_of_index_in_tables, "ZAMS")
            break
        end
        
    end
    
    end_of_H_burning = 0
    for s in 1:length(h_donor.log_Teff)
        if(h_donor.center_h1[s] < 1e-4)
            
            append!(index_in_tables,s)
            push!(meaning_of_index_in_tables, "TAMS")
            end_of_H_burning = s
            break
        end
        
    end

    RGBTip_EEP = 0
    TAMS = index_in_tables[length(index_in_tables)]

    for i in TAMS+1:length(h_donor.log_Teff)
        if h_donor.center_he4[i] < h_donor.center_he4[TAMS] - 0.01
            RGBTip_EEP = i
            break
        end
    end
    
    if (RGBTip_EEP != 0)
        for i in RGBTip_EEP+1:length(h_donor.log_Teff)
            if h_donor.center_he4[i] < h_donor.center_he4[RGBTip_EEP] - 0.03
                ZACHeB_EEP = i
                append!(index_in_tables,ZACHeB_EEP)
                push!(meaning_of_index_in_tables, "ZACHeB")
                break
            end
        end
    end
    for s in 1:length(h_donor.log_Teff)
        if (h_donor.center_he4[s] < 1e-4)
            
            append!(index_in_tables,s)
            push!(meaning_of_index_in_tables, "TACHeB")
            
           # end_of_He_burning  = s
            break
        end
    end
    indexes, meaning_of_indexes = sort_vector(index_in_tables, meaning_of_index_in_tables)
    return modify_vector(indexes, meaning_of_indexes )

end
###ATTETION#######
####THIS FUNCTION DOESNT NEED DF IT NEEDS path!!!!

function analise_overflows(overflow)
    array_of_index = []
    array_of_names = []
    uniq = unique(overflow.stage)
    for i in 1:length(uniq)
        df_index = overflow.index_overflow[overflow.stage .== uniq[i]]
        push!(array_of_index, minimum(df_index))
        push!(array_of_index, maximum(df_index))
        if uniq[i] == 0
            push!(array_of_names, "start_caseA")
            push!(array_of_names, "end_caseA")
        elseif uniq[i] == 1
            push!(array_of_names, "start_caseB")
            push!(array_of_names, "end_caseB")
        else
            push!(array_of_names, "start_caseC")
            push!(array_of_names, "end_caseC")
        end

    end
    return array_of_index, array_of_names
end



function compute_distance_and_EEPs_binaries_BH!(merged_df)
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
    index_max_donor, index_min_donor= find_peacs_indexes(df1_donor.time, log10.(smoothed_data_donor))
    left_donor_old, right_donor_old = find_edges_of_the_peak(index_max_donor, index_min_donor, log10.(smoothed_data_donor), df1_donor.time)
    total_array_donor  = all_checks(h_donor, df1_donor.time, log10.(smoothed_data_donor))
    if iseven(length(total_array_donor)) == false
        total_array_donor = sort(vcat([1],total_array_donor))
    else
        total_array_donor = sort(vcat([1],total_array_donor[1:length(total_array_donor)-1]))
    end
    left_donor, right_donor = split_arry(total_array_donor)
    df_overflows_donor = identify_overflow(h_donor)
    array_of_index_overflow_donor, array_of_names_overflow_donor = analise_overflows(df_overflows_donor)
    left_donor, right_donor, time_donor = merge_indexes(h_donor, left_donor, right_donor)
    left_donor_old, right_donor_old, time_donor_old = merge_indexes(h_donor, left_donor_old, right_donor_old)
    left_donor = []
    right_donor = []
    #df_overflows_donor = empty!(df_overflows_donor) 
    EEPs_donor, EEPs_names_donor = construct_EEPs_vector_BH(left_donor, right_donor, array_of_index_overflow_donor, array_of_names_overflow_donor , h_donor)
    EEPs_int_donor = convert(Vector{Int}, EEPs_donor)
    EEPs_names_donor = Symbol.(EEPs_names_donor)
   # println("total array", total_array_donor)
   # println("EEPs donor",EEPs_int_donor )
   # println("names donor", EEPs_names_donor)


   # fig = Figure()
   # ax = Axis(fig[1,1], xlabel="t", ylabel="lg mass transfer rate")
   # df = df_donor
   
   # lines!(df.star_age, df.lg_mtransfer_rate, color="blue")
   # scatter!(df.star_age[df_overflows_donor.index_overflow], df.lg_mtransfer_rate[df_overflows_donor.index_overflow], color = "red")
    #scatter!(df.star_age[left_donor], log10.(smoothed_data_donor[left_donor]), color = "red", alpha =0.5)
    #scatter!(df.star_age[right_donor], log10.(smoothed_data_donor[right_donor]), color = "red",alpha =0.5)
    #scatter!(df.star_age[left_donor_old], log10.(smoothed_data_donor[left_donor_old]), color = "blue", alpha =0.5)
    #scatter!(df.star_age[right_donor_old], log10.(smoothed_data_donor[right_donor_old]), color = "blue", alpha =0.5)
    #limits!(ax, nothing, nothing, -5, 10)
    #logP = log10(df.period_days[1])
    #q = df_accr.star_mass[1]/df_donor.star_mass[1]
    #save("../BH/overflow/$(q)_$(logP).png",fig)
    #fig
    #=
    fig = Figure()
    ax = Axis(fig[1,1], xlabel="mass transfer", ylabel="donor mass")
    df = df_donor
   
    lines!( df.star_mass,df.lg_mtransfer_rate, color="blue")
    limits!(ax, nothing, nothing, -10, 0)
    save("../BH/comparision_of_two_methodics/$(q)_$(logP)_mass.png",fig)
    fig
    =#
    #############
    h_accr = df_accr
    df1_accr = DataFrame(
        time =  h_accr.star_age ,
        signal =h_accr.thermal_eq_difference
    )
    smoothed_data_accr = smooth_data(df1_accr.signal, 100)
    noise = find_noise_level(df1_accr.signal,smoothed_data_accr)
    index_max_accr, index_min_accr= find_peacs_indexes(df1_accr.time, log10.(smoothed_data_accr))
    left_accr_old, right_accr_old = find_edges_of_the_peak(index_max_accr, index_min_accr, log10.(smoothed_data_accr), df1_accr.time)
    total_array_accr = all_checks(h_accr, df1_accr.time, log10.(smoothed_data_accr))
    if iseven(length(total_array_accr)) == false
        total_array_accr = sort(vcat([1],total_array_accr))
    else
        total_array_accr = sort(vcat([1],total_array_accr[1:length(total_array_accr)-1]))
    end
    left_accr, right_accr = split_arry(total_array_accr)
    #println("old ", left_accr, " ",right_accr )
    df_overflows_accr = identify_overflow(h_accr)
    array_of_index_overflow_accr, array_of_names_overflow_accr = analise_overflows(df_overflows_accr)
    left_accr, right_accr, time_accr = merge_indexes(h_accr, left_accr, right_accr)
    left_accr_old, right_accr_old, time_accr_old = merge_indexes(h_accr, left_accr_old, right_accr_old)
    #println("new ", left_accr, " ",right_accr)
    left_accr = []
    right_accr = []
    #df_overflows_accr = empty!(df_overflows_accr) 
    EEPs_accr, EEPs_names_accr = construct_EEPs_vector_BH(left_accr, right_accr, array_of_index_overflow_accr, array_of_names_overflow_accr, h_accr)
    EEPs_int_accr = convert(Vector{Int}, EEPs_accr)
    EEPs_names_accr = Symbol.(EEPs_names_accr)
    #println("total array", total_array_accr)
    #println("EEPs accr", EEPs_int_accr)
    #println("names accr", EEPs_names_accr)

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
    println( q , " ", logP)
    println(EEPs_names)
    println(EEPs_int)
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


function create_output_file(model_set,suggest_ref_failed )
    param1 = model_set.input_names[1]
    param2 = model_set.input_names[2]

    open("../BH/BH_pablo/output.txt", "w") do file
        println(file,param1, " ", param2 )
        for i in 1:length(suggest_ref_failed[model_set.input_names[1]])
            a1 = suggest_ref_failed[model_set.input_names[1]][i]
            a2 = suggest_ref_failed[model_set.input_names[2]][i]
            arg_1 = round(a1, digits=4)
            arg_2 = round(a2, digits=4)
            println(file,arg_1, " ",arg_2)      # writes element + newline
        end
    end

end

#THIS FUNCTION CREATES NEW TABLES WITH INTERPOLATED DATA
#RETURNS A STRUCTURE WITH TABLE AND INITIAL PARAMS
function create_extropolation(model_set, q, logP,input_names)
    total = length(q)*length(logP)
    models = Vector{DataFrame}(undef, total)
    inputs = Vector{Vector{String}}(undef, total)
    si = model_set.simplex_interpolant
    number = 0
    for i in eachindex(q)

        if (logP[1] != logP[2]) #THIS ONE CHECKS WHETHER WE WANT SAME LOGP or NOT
            for k in eachindex(logP)
                point = [q[i], logP[k]]
                coords, indices, simplex_id = StarStats.interpolation_info(point, si)
                if simplex_id != 0 
                    number = number+1
                    index_A = indices[1]
                    index_B = indices[2]
                    index_C = indices[3]
                    coord_A = coords[1]
                    coord_B = coords[2]
                    coord_C = coords[3]
                    new_df = interpolate_three_tracks(model_set.models[index_A].df,model_set.models[index_B].df,model_set.models[index_C].df,coord_A, coord_B, coord_C)
                    models[number] = new_df
                    inputs[number] = [string(q[i]), string(logP[k])]
                else
                    println("This point $point is not in any simplex")
                end
            end
        else #THIS BRANCH IS ONLY FOR ANALYSIS WITH SAME LOGP
            point = [q[i], logP[1]]
            coords, indices, simplex_id = StarStats.interpolation_info(point, si)
            if simplex_id != 0
                number = number+1
                index_A = indices[1]
                index_B = indices[2]
                index_C = indices[3]
                coord_A = coords[1]
                coord_B = coords[2]
                coord_C = coords[3]
                new_df = interpolate_three_tracks(model_set.models[index_A].df,model_set.models[index_B].df,model_set.models[index_C].df,coord_A, coord_B, coord_C)
                models[number] = new_df
                inputs[number] = [string(q[i]), string(logP[1])]
            else
                println("This point $point is not in any simplex")
            end
        end

    end
    if number < total
        resize!(models, number)
        resize!(inputs, number)
    end
    return SYNTPOP(models, inputs, input_names)
    
end

using DataFrames, LinearAlgebra, Interpolations

#This Function Actually interpolates and returns a table 

function interpolate_three_tracks(dfA::DataFrame, dfB::DataFrame, dfC::DataFrame, 
                                  wA::Real, wB::Real, wC::Real;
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
    if abs(wA + wB + wC - 1.0) > 1e-10
        total = wA + wB + wC
        wA, wB, wC = wA/total, wB/total, wC/total
    end
    
    sA = compute_s(dfA, s_cols)
    sB = compute_s(dfB, s_cols)
    sC = compute_s(dfC, s_cols)
    n_points = min(length(dfA.logTeff),length(dfB.logTeff), length(dfC.logTeff))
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
        
        # interpolated values
        valsA = itpA(s_common)
        valsB = itpB(s_common)
        valsC = itpC(s_common)
        
        # barycantric interpol
        result[!, col] = wA .* valsA .+ wB .* valsB .+ wC .* valsC
    end
    
    return result
end

#for population creation random dots creation
function create_random_dots(q_range, logP_range, number_of_points)
    q = LinRange(q_range[1],q_range[2], number_of_points)
    logP = LinRange(logP_range[1],logP_range[2],number_of_points)

    return q, logP
end

#This function plots the created popilation
function plot_population_and_sims(model_set, population, path, q_max, q_min, logP_max, logP_min)
    fig = Figure()
    ax = Axis(fig[1,1], xlabel="logT", ylabel="logL")

    for i in 1:length(population.models)
        lines!(population.models[i].logTeff,population.models[i].logL, alpha = 0.8, color="purple")
    end

    for k in 1:length(model_set.models)
        if (parse(Float64, model_set.models[k].input_params[1]) <q_max) .&& (parse(Float64, model_set.models[k].input_params[1]) > q_min) .&&
            (parse(Float64, model_set.models[k].input_params[2]) <logP_max) .&& (parse(Float64, model_set.models[k].input_params[2]) > logP_min)
            lines!(model_set.models[k].df.logTeff,model_set.models[k].df.logL, alpha = 0.5, color="red")
        end
    end

    ax.xreversed = true
    save(path, fig) 
    fig

end
#This function makes subset of q and p for current zone
function return_subset_q_logP(model_ids, model_set)
    q = []
    logP = []
    for i in 1:length(model_ids)
        push!(q, parse(Float64,model_set.models[model_ids[i][1]].input_params[1]))
        push!(q, parse(Float64,model_set.models[model_ids[i][2]].input_params[1]))
        push!(q, parse(Float64,model_set.models[model_ids[i][3]].input_params[1]))
        push!(logP, parse(Float64,model_set.models[model_ids[i][1]].input_params[2]))
        push!(logP, parse(Float64,model_set.models[model_ids[i][2]].input_params[2]))
        push!(logP, parse(Float64,model_set.models[model_ids[i][3]].input_params[2]))
    end
    min_q = minimum(q)
    max_q = maximum(q)
    min_logP = minimum(logP)
    max_logP = maximum(logP)
    return min_q, max_q, min_logP, max_logP
end


##This function compares two tracks. It uses and interpolated track and finds the closes x and y coordinates in mesa model, and then calculates the square distances
function compare_two_tracks(interp_track, mesa_model)
    point_distances = []
    T_interp = interp_track.logTeff
    L_interp = interp_track.logL
    T_mesa = mesa_model.logTeff
    L_mesa = mesa_model.logL
    T_range = max(maximum(T_interp), maximum(T_mesa)) - min(minimum(T_interp), minimum(T_mesa)) ##??
    L_range = max(maximum(L_interp), maximum(L_mesa)) - min(minimum(L_interp), minimum(L_mesa)) ###???
    println(length(T_interp), " ", length(T_mesa))
    min_length = min(length(T_interp),  length(T_mesa))
    for i in 1:min_length
        idx_int = i
        distances_2d = sqrt.((T_mesa .- T_interp[i]).^2 .+ (L_mesa .- L_interp[i]).^2)
        idx_mesa = argmin(distances_2d)
        push!(point_distances,(((T_interp[idx_int] - T_mesa[idx_mesa])/T_range)^(2) + ((L_interp[idx_int] - L_mesa[idx_mesa])/L_range)^2)^(1/2))
    end
    rmse = median(point_distances) # median cause there might be some issues with mean
    return rmse
end

function make_initial_condition_for_low_resolution_subset(name_list_BH)
    mass = []
    P = []
    new_name_list_BH = []
    for i in 1:length(name_list_BH)
        name = name_list_BH[i]
        mass_ratio_str, logP_str = split(name,"_")
    
        if i % 8 == 0 #we take each 8th element 
            push!(mass,mass_ratio_str)
            push!(P, logP_str)
        end
    end
    for i in 1:length(mass)
        push!(new_name_list_BH, "$(mass[i])_$(P[i])")
    end
    return new_name_list_BH
end

#this fucntion creates a df with colors and ids for models where interpolations is possible
function create_df_of_colors_and_ids(df)
    new_df = DataFrame(
        color = RGB{Float64}[],
        point_name = Any[],
        models_id= Any[]
    )

    for i in 1:length(df.marker_of_model)
        
        if df.color_of_model[i][1] ==  df.color_of_model[i][2] ==  df.color_of_model[i][3]
        push!(new_df, (
                df.color_of_model[i][1],
                df.point_name[i],
                df.submodel_id[i] 
            ))
        end

    end
    return new_df
end

##

name_list_BH = get_subfolders("../BH/BH_pablo")
name_list_BH =  create_a_good_list(name_list_BH,"../BH/BH_pablo")

##
#HEre we make a small subset !!!!USE ONLY IF YOU WANT TO START FROM LOW RESOLUTION!!!!!
name_list_BH = make_initial_condition_for_low_resolution_subset(name_list_BH)
push!(name_list_BH, "0000.20000_0003.00000")
push!(name_list_BH, "0000.20000_0000.14000")
push!(name_list_BH, "0001.00000_0003.00000")
##
name_list_BH = get_subfolders("../BH/low_res_increasing")
name_list_BH =  create_a_good_list(name_list_BH, "../BH/low_res_increasing")
##
#using FileSystem

for i in 1:length(name_list_BH)
  

    # Копировать папку "source" в "destination" (рекурсивно)
    cp("../BH/BH_pablo/$(name_list_BH[i])", "../BH/low_res_increasing/$(name_list_BH[i])", force=true)
end
##
## MEGING HERE (only once)

for i in 1:length(name_list_BH)
    name1, name2= split(name_list_BH[i],"_")
    path_donor = "../BH/BH_pablo/$(name1)_$(name2)/LOGS1/history.data"
    path_accr = "../BH/BH_pablo/$(name1)_$(name2)/LOGS2/history.data"
    output_dir = "../BH/BH_pablo/$(name1)_$(name2)/LOGS"
    if isdir(output_dir)
        make_merged_tables(path_donor, path_accr, name1, name2,output_dir)
    else
        mkdir(output_dir)
        make_merged_tables(path_donor, path_accr, name1, name2,output_dir)
    end
    
end

##
param_names = [:q, :logP]

path_constructor = x-> "../BH/BH_pablo/$(x[1])_$(x[2])/LOGS"

##
inputs = Matrix{String}(undef,2, length(name_list_BH))
input_values = Matrix{Float64}(undef, 2, length(name_list_BH))

for i in 1:length(name_list_BH)
    name = name_list_BH[i]
    mass_ratio_str, logP_str = split(name,"_")
    mass_ratio = parse(Float64, mass_ratio_str)
    logP = parse(Float64, logP_str)
    inputs[1,i] = mass_ratio_str
    inputs[2,i] = logP_str
    input_values[1,i] = mass_ratio
    input_values[2,i] = logP
end

metric = StarStats.EuclideanMetric()
##

#path =  "../BH/results/0001.00000_0001.02000/LOGS"

for i in 1:length(name_list_BH)
    name = name_list_BH[i]
    println(name_list_BH[i])
    mass_ratio_str, logP_str = split(name,"_")
    if (parse(Float64,mass_ratio_str)>0.9).&&(parse(Float64,logP_str)>1.5)
        path =  "../BH/BH_pablo/$(name_list_BH[i])/LOGS"
        println(name_list_BH[i])
        df = binary_dataframe_loader(path)
        a,b = compute_distance_and_EEPs_binaries_BH!(df)
    end
end
##
model_set = StarStats.StellarModelSet(inputs, [:q, :logP], path_constructor, binary_dataframe_loader, compute_distance_and_EEPs_binaries_BH!, metric);

##
suggest_ref_failed = StarStats.refine_model_set_failed_interpolation(model_set)
##
df,evol_colors = array_of_colors(model_set)
##
suggest_extra_ref = suggested_refinment_after_IQR(model_set)
##
create_output_file(model_set,suggest_ref_failed)
##
fig = Figure()
ax = Axis(fig[1,1], xlabel="q", ylabel="logP")
visualize_simplex_interpolant(ax, model_set, model_set.simplex_interpolant, suggest_ref_failed,suggest_extra_ref,df )
#abels = ["different_evol","different_evol","different_evol"]#,"different_evol","extra_refinment", "bad interpolation"]
my_colors = evol_colors
fig
##

#leg = Legend(fig[1, 2],
#    [PolyElement(color=color) for color in my_colors],
    #labels,
#    valign=:center,  # вертикальное выравнивание по центру
#    patchsize=(30, 20),
#    labelsize=12
#)
#save("../single_star_results/testing_simpl_six.png", fig)

fig = Figure()
ax = Axis(fig[1,1], xlabel="t", ylabel="th_eq")
path =  "../BH/results_diff_th_eq_criteria/0001.00000_0000.58000/LOGS1/history.data"
df = dataframe_loader(path)
lines!(df.star_age,df.thermal_eq_difference)
limits!(ax, nothing, nothing, 0, 10)

fig

#####################################################################
##THIS BLOCK IS USED FOR EEP ANALYSIS
##
using CairoMakie, FFTW

for i in 1:length(name_list_BH)
    path = "../BH/BH_pablo/$(name_list_BH[i])/LOGS"
    merged_df = binary_dataframe_loader(path)
    name = name_list_BH[i]
    
    mass_ratio_str, logP_str = split(name,"_")
    mass_ratio = parse(Float64, mass_ratio_str)
    logP = parse(Float64, logP_str)
    if (mass_ratio>0.7) .&& (logP < 0.8)
        println(name)
        df_donor = merged_df[merged_df[!, :component] .== "donor", :]
        
        time = df_donor.star_age
        signal = df_donor.thermal_eq_difference
        smoothed_data_donor = smooth_data(signal, 100)
        total_array = all_checks(df_donor, time, log10.(smoothed_data_donor))
        if iseven(length(total_array)) == false
            total_array = sort(vcat([1],total_array))
        else
            total_array = sort(vcat([1],total_array[1:length(total_array)-1]))
        end

        left_donor, right_donor = split_arry(total_array)
        df_overflows_donor = identify_overflow(df_donor)
        left_donor, right_donor, time_donor = merge_indexes(df_donor, left_donor, right_donor)
        EEPs_donor, EEPs_names_donor = construct_EEPs_vector(left_donor, right_donor, df_overflows_donor, df_donor)
        EEPs_int_donor = convert(Vector{Int}, EEPs_donor)
        EEPs_names_donor = Symbol.(EEPs_names_donor)
        fig = Figure()
        ax = Axis(fig[1,1], xlabel="t", ylabel="th_eq")
           lines!(time,log10.(smoothed_data_donor))
           scatter!(time[total_array],log10.(smoothed_data_donor[total_array]), color = "red",markersize = 3)
           limits!(ax, nothing, nothing, -5, 10)
           save("../BH/merging_corner/$(name).png",fig)
        fig
        fig = Figure()
            ax = Axis(fig[1,1], xlabel="t", ylabel="lg mass transfer rate")
            df = df_donor
            lines!(df.star_age, df.lg_mtransfer_rate, color="blue")
            scatter!(df.star_age[df_overflows_donor.index_overflow], df.lg_mtransfer_rate[df_overflows_donor.index_overflow], color = "red")
            save("../BH/merging_corner_overlow/$(name).png",fig)
        fig
    end
   
   
end
##

#####################################################################
# CHECK INTEPOLATION IN REGIONS 
#THIS BLOCK TAKES FULL REGION OF SAME COLOR AND MAKES INTERPOLATION THERE

new_df = DataFrame(
    color = RGB{Float64}[],
    point_name = Any[],
    models_id= Any[]
)

for i in 1:length(df.marker_of_model)
    
    if df.color_of_model[i][1] ==  df.color_of_model[i][2] ==  df.color_of_model[i][3]
       push!(new_df, (
            df.color_of_model[i][1],
            df.point_name[i],
            df.submodel_id[i] 
        ))
    end

end
##
for color in unique(new_df.color)
    # find rows witht he color
    rows = new_df[new_df.color .== color, :]
    
    println("Цвет: $color")
    println("  Номера моделей: $(rows.models_id)")
    println("---")
    q_min, q_max, logP_min, logP_max = return_subset_q_logP(rows.models_id, model_set)
    input_names = [:q, :logP]

    number_of_models =Integer(2*round((length(rows.color))^(1/2)))
    q, logP = create_random_dots([q_min,q_max], [logP_min, logP_max], number_of_models)
    
    population = create_extropolation(model_set, q, logP, input_names)
    plot_population_and_sims(model_set, population, "../BH/$(q_min)_$(q_max)_$(logP_min)_$(logP_max)_pop_synth_results.png", q_max, q_min, logP_max, logP_min)
end


#####################################################################
#This block analysis the individual track and compares to calcualted mesa tracks
#It first interpolates and then compares intepalation to real tracks in BH_checks_on_interpol
##
q_and_p = [0.4,2.5]
x_range = LinRange(0,10.0, 1000)
##
#LOAD ALL THE DATA

T =  interpolate_grid_quantity.(Ref(model_set),Ref(q_and_p),:logTeff, x_range)
L =  interpolate_grid_quantity.(Ref(model_set),Ref(q_and_p),:logL, x_range)


coords, indeces, simplex_id  =  StarStats.interpolation_info(q_and_p,model_set.simplex_interpolant)
index_A = indeces[1]
index_B = indeces[2]
index_C = indeces[3]

new_df_1 = interpolate_three_tracks(model_set.models[index_A].df,model_set.models[index_B].df,model_set.models[index_C].df,coords[1] ,coords[2] ,coords[3] ) 

name = "0000.40000_0002.50000"
path =  "../BH/BH_checks_on_interpol/$(name)/LOGS"
mesa_model = binary_dataframe_loader(path)

##

fig = Figure()
    ax = Axis(fig[1,1], xlabel="logT", ylabel="logL", title = "$(q_and_p)")
    lines!(new_df_1.logTeff,new_df_1.logL, color="yellow", alpha = 0.5,  linewidth=3)
    lines!(model_set.models[index_A].df.logTeff,model_set.models[index_A].df.logL, color="green")
    lines!(model_set.models[index_B].df.logTeff,model_set.models[index_B].df.logL, color="green")
    lines!(model_set.models[index_B].df.logTeff,model_set.models[index_B].df.logL, color="green")
    lines!(mesa_model.logTeff,mesa_model.logL, color="red")
    lines!(T,L, color="blue")
fig

#THIS BLOCK IS ABOUT COMPARING TRACKS INTERPOLATED WITH MESA MODELS
##
q_and_p_1 = [0.3,0.7]
coords, indeces, simplex_id  =  StarStats.interpolation_info(q_and_p_1,model_set.simplex_interpolant)
index_A = indeces[1]
index_B = indeces[2]
index_C = indeces[3]
interp_1 = interpolate_three_tracks(model_set.models[index_A].df,model_set.models[index_B].df,model_set.models[index_C].df,coords[1] ,coords[2] ,coords[3] ) 
q_and_p_2 = [0.8,0.7]
coords, indeces, simplex_id  =  StarStats.interpolation_info(q_and_p_2,model_set.simplex_interpolant)
index_A = indeces[1]
index_B = indeces[2]
index_C = indeces[3]
interp_2 = interpolate_three_tracks(model_set.models[index_A].df,model_set.models[index_B].df,model_set.models[index_C].df,coords[1] ,coords[2] ,coords[3] ) 
q_and_p_3 = [0.4,2.5]
coords, indeces, simplex_id  =  StarStats.interpolation_info(q_and_p_3,model_set.simplex_interpolant)
index_A = indeces[1]
index_B = indeces[2]
index_C = indeces[3]
interp_3 = interpolate_three_tracks(model_set.models[index_A].df,model_set.models[index_B].df,model_set.models[index_C].df,coords[1] ,coords[2] ,coords[3] ) 
q_and_p_4 = [0.8,2.5]
coords, indeces, simplex_id  =  StarStats.interpolation_info(q_and_p_4,model_set.simplex_interpolant)
index_A = indeces[1]
index_B = indeces[2]
index_C = indeces[3]
interp_4 = interpolate_three_tracks(model_set.models[index_A].df,model_set.models[index_B].df,model_set.models[index_C].df,coords[1] ,coords[2] ,coords[3] ) 

name = "0000.30000_0000.70000"
path =  "../BH/BH_checks_on_interpol/$(name)/LOGS"
mesa_1 =  binary_dataframe_loader(path)
name = "0000.80000_0000.70000"
path =  "../BH/BH_checks_on_interpol/$(name)/LOGS"
mesa_2 =  binary_dataframe_loader(path)
name = "0000.40000_0002.50000"
path =  "../BH/BH_checks_on_interpol/$(name)/LOGS"
mesa_3 = binary_dataframe_loader(path)
name = "0000.80000_0002.50000"
path =  "../BH/BH_checks_on_interpol/$(name)/LOGS"
mesa_4 = binary_dataframe_loader(path)

rmse_1 = compare_two_tracks(interp_1,mesa_1)
rmse_2 = compare_two_tracks(interp_2,mesa_2)
rmse_3 = compare_two_tracks(interp_3,mesa_3)
rmse_4 = compare_two_tracks(interp_4,mesa_4)

labels = ["$(q_and_p_1)", "$(q_and_p_2)", "$(q_and_p_3)", " $(q_and_p_4)"]
values = [rmse_1,rmse_2,rmse_3,rmse_4]

###HERE WE MAKE A BARPLOT
fig = Figure()
ax = Axis(fig[1, 1],
    xlabel = "initinal q and logP",
    ylabel = "median differense between 2 tracks",
    title = "comparision between mesa models and interpolated",
    xticks = (1:length(labels), labels)  
)

barplot!(ax, 1:length(values), values,
    color = :steelblue,
    strokecolor = :black,
    strokewidth = 1,
    gap = 0.3)

# Добавляем значения на столбцы
for i in 1:length(values)
    text!(ax, i, values[i] + 0.05,
        text = string(round(values[i], digits=4)),
        color = :black,
        fontsize = 14,
        align = (:center, :baseline))
end

fig
##
#IF YOU NEED TO MERGE TABLES FOR moremesa tracks
name = "0000.80000_0002.50000"
name1, name2= split(name,"_")
path_donor = "../BH/BH_checks_on_interpol/$(name)/LOGS1/history.data"
path_accr = "../BH/BH_checks_on_interpol/$(name)/LOGS2/history.data"
output_dir = "../BH/BH_checks_on_interpol/$(name)/LOGS"
if isdir(output_dir)
    make_merged_tables(path_donor, path_accr, name1, name2,output_dir)
end
##


##ANALISI OF BROWN DOTS
#MAKE A LIST OF ALL BROWN DOTS
list_brown = []
for i in 1:length(df.simplex_id)
    for k in 1:3
        if df.color_of_model[i][k] == RGB{Float64}(0.6799999999999999, 0.61, 0.12000000000000002)
            index = df.submodel_id[i][k]
            push!(list_brown,df.submodel_id[i][k] )
           # println(df.submodel_id[i][k], df.submodel_id[i],model_set.models[index].input_params )
        end
    end
end

list_brown = unique(list_brown)
##
list_brown = [130]
for i in 1:length(list_brown)
    component_col = :component 
    model = model_set.models[list_brown[i]]
    df_donor = model.df[model.df[!, component_col] .== "accr", :]
    EEPs = model_set.models[list_brown[i]].EEPs
    legenda = model_set.models[list_brown[i]].EEP_names
    EEPs_donor = []
    EEPs_donor_index = []
    for l in 1:length(EEPs)
        if occursin("accr", string(legenda[l]))
            push!(EEPs_donor,legenda[l])
            push!(EEPs_donor_index,EEPs[l])
        end
    end
    fig = Figure(size = (800, 800))
    ax = Axis(fig[1,1], xlabel="logT", ylabel="logL", title = "$(model.input_params[1])_$(model.input_params[2])")
    lines!(df_donor.logTeff,df_donor.logL, color="blue")
    scatter!(df_donor.logTeff[EEPs_donor_index],df_donor.logL[EEPs_donor_index] )
    
    colors = fill(:blue, length(EEPs_donor))  
    elements = [PolyElement(color=c) for c in colors]  
    labels = string.(EEPs_donor)  

    Legend(fig[1, 2],
        elements,  
        labels,   
        valign=:center,
        patchsize=(30, 20),
        labelsize=12
    )
    ax.xreversed = true
    save("../BH/brown_dots/$(model.input_params[1])_$(model.input_params[2])_accr.png",fig)
    fig
end

##
new_df = create_df_of_colors_and_ids(df)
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

# Рисуем цветные точки - все на высоте 9
for i in 1:8
    scatter!(ax, [2i-1], [9], color=colors[i], markersize=40)
end

# Добавляем подписи - текст на 8.9
for i in 1:8
    text_str = join(string.(names[i]), "\n")
    text!(ax, 2i-1, 8.9, text=text_str, fontsize=10, align=(:center, :top))
end

# Настройка осей
ax.xticks = (1:2:15, string.(1:2:15))
ax.yticks = ([9], ["9"])
limits!(ax, 0, 16, 7.5, 9.5)

fig

##
#HERE we will plot all plots for different color
for i in 1:length(colors)
    for k in 1:length(new_df.color)
        if new_df.color[k] == colors[i]
            component_col = :component 
            model1 = model_set.models[new_df.models_id[k][1]]
            df_donor1 = model1.df[model1.df[!, component_col] .== "accr", :]
            model2 = model_set.models[new_df.models_id[k][2]]
            df_donor2 = model2.df[model2.df[!, component_col] .== "accr", :]
            model3 = model_set.models[new_df.models_id[k][3]]
            df_donor3 = model3.df[model3.df[!, component_col] .== "accr", :]
            fig = Figure(size = (800, 800))
            ax = Axis(fig[1,1], xlabel="logT", ylabel="logL", title = "$(colors[i])")
            lines!(df_donor1.logTeff,df_donor1.logL, color=colors[i])
            lines!(df_donor2.logTeff,df_donor2.logL, color=colors[i])
            lines!(df_donor3.logTeff,df_donor3.logL, color=colors[i])
            #scatter!(df_donor1.logTeff[EEPs_donor_index],df_donor1.logL[EEPs_donor_index])
            
            
            ax.xreversed = true
            save("../BH/BH_study_colors_alone/$(colors[i])_accr.png",fig)
            fig
            break
        end
    end
end

##
