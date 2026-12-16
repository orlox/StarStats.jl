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
        println("CARB_DEPL")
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
    if logP > 2 .&& logP <2.13 .&& q > 0.56 .&& q <0.58
        println(EEPs_names)
        println(EEPs_int)
    end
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
for i in 1:4
    scatter!(ax, [2i-1], [9], color=colors[i], markersize=40)
end

# Добавляем подписи - текст на 8.9
for i in 1:4
    text_str = join(string.(names[i]), "\n")
    text!(ax, 2i-1, 8.9, text=text_str, fontsize=10, align=(:center, :top))
end

# Настройка осей
ax.xticks = (1:2:9, string.(1:2:9))
ax.yticks = ([9], ["9"])
limits!(ax, 0, 9, 7.5, 9.5)

fig

##
new_df = create_df_of_colors_and_ids(df)

##
for i in 1:length(df.simplex_id)
    for k in 1:3
        if df.color_of_model[i][k] == RGB{Float64}(0.7449999999999998, 0.4299999999999999, 0.97)
            println(model_set.models[df.submodel_id[i][k]].input_params)
            println(df.point_name[i][k])
        end
    end
end

