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


function visualize_simplex_interpolant3D(ax::Axis3, model_set, si, suggest_ref_failed, suggest_extra_ref, df)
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

    
    for i in 1:length(df.simplex_id)
        for k in 1:length(df.submodel_id[1])
            coord1 = parse(Float64, model_set.models[df.submodel_id[i][k]].input_params[1])
            coord2 = parse(Float64, model_set.models[df.submodel_id[i][k]].input_params[2])
            coord3 = parse(Float64, model_set.models[df.submodel_id[i][k]].input_params[3])
            color_model = df.color_of_model[i][k]
            scatter!(coord1,coord2,coord3,color = color_model)

        end
    end
    

end

function create_output_file(model_set,suggest_ref_failed,suggest_extra_ref )
    suggest_extra_ref = uniq_array(suggest_extra_ref)
    #suggest_ref_failed = uniq_array(suggest_ref_failed)
    println(suggest_extra_ref)
    param1 = model_set.input_names[1]
    param2 = model_set.input_names[2]
    param3 = model_set.input_names[3]

    open("../single_star_results/Brott_SMC_5_300_3D/output.txt", "w") do file
        println(file,param1, " ", param2," ", param3 )
        for i in 1:length(suggest_ref_failed[model_set.input_names[1]])
            a1 = suggest_ref_failed[model_set.input_names[1]][i]
            a2 = suggest_ref_failed[model_set.input_names[2]][i]
            a3 = suggest_ref_failed[model_set.input_names[3]][i]
            arg_1 = round(a1, digits=4)
            arg_2 = round(a2, digits=4)
            arg_3 = round(a3, digits=4)
            println(file,arg_1, " ",arg_2, " ",arg_3)      # writes element + newline
        end
        a4 = -1000
        a5 = -1000
        a6 = -1000
        for k in 1:length(suggest_extra_ref[param1])
            for m in 1:length(suggest_ref_failed[param1])
                if (abs(suggest_extra_ref[param1][k] - suggest_ref_failed[param1][m]) <1e-2) && (abs(suggest_extra_ref[param2][k] -suggest_ref_failed[param2][m]) < 1e-2) && (abs(suggest_extra_ref[param3][k] -suggest_ref_failed[param3][m]) < 1e-2)# check for same sim u;ations
                    a4 = -1000
                    a5 = -1000
                    a6 = -1000
                    break # if found same break    
                else
                    a4 = suggest_extra_ref[param1][k]
                    a5 = suggest_extra_ref[param2][k]
                    a6 = suggest_extra_ref[param3][k]
                    println(suggest_extra_ref[param1][k]," ", suggest_extra_ref[param2][k]," ", suggest_extra_ref[param3][k])
                    println(suggest_ref_failed[param1][m]," ", suggest_ref_failed[param2][m]," ", suggest_ref_failed[param3][m])
                  
                end
            end
            println(a4, a5, a6)
            if (a4 != -1000) && (a5 !=-1000) && (a6 !=-1000)
                arg_4 = round(a4, digits=4)
                arg_5 = round(a5, digits=4)
                arg_6 = round(a6, digits=4)
                println(file,arg_4, " ",arg_5," ",arg_6) 
            end
        end
    end

end
##
using CairoMakie
using LaTeXStrings
using MathTeXEngine
function basic_theme()
    return Theme(fonts=(regular=texfont(:text), bold=texfont(:bold),
                           italic=texfont(:italic), bold_italic=texfont(:bolditalic)),
                    fontsize=20, size=(1000, 750), linewidth=7,
                    Axis=(xlabelsize=40, ylabelsize=40, titlesize=40, xgridvisible=false, ygridvisible=false,
                    spinewidth=2.5, xminorticksvisible=true, yminorticksvisible=true, xtickalign=1, ytickalign=1,
                    xminortickalign=1, yminortickalign=1, xticksize=14, xtickwidth=2.5, yticksize=14,
                    ytickwidth=2.5, xminorticksize=7, xminortickwidth=2.5, yminorticksize=7, yminortickwidth=2.5,
                    xticklabelsize=25, yticklabelsize=25, xticksmirrored=true, yticksmirrored=true),
                    Legend=(patchsize=(40, 10), framevisible=false, patchlabelgap=20, rowgap=10, labelsize=20))
end
set_theme!(basic_theme())
##
name_list = get_subfolders("../single_star_results/Brott_SMC_5_300_3D/")

path_constructor = x-> "../single_star_results/Brott_SMC_5_300_3D/$(x[1])_$(x[2])_$(x[3])/LOGS/history.data"

path =  "../single_star_results/Brott_SMC_5_300_3D/"

new_name_list = create_a_good_list(name_list,path)

inputs = Matrix{String}(undef,3, length(new_name_list))
input_values = Matrix{Float64}(undef, 3, length(new_name_list))
##
for i in 1:length(new_name_list)
    name = new_name_list[i]
    mass_str, omega_str, overshooting_str = split(name,"_")
    mass = parse(Float64, mass_str)
    omega = parse(Float64, omega_str)
    overshooting = parse(Float64, overshooting_str)
    inputs[1,i] = mass_str
    inputs[2,i] = omega_str
    inputs[3,i] = overshooting_str
    input_values[1,i] = mass
    input_values[2,i] = omega #changed omega to v_i_ZAMS
    input_values[3,i] =overshooting
end

metric = StarStats.EuclideanMetric()
##
model_set = StarStats.StellarModelSet(inputs, [:logM1, :v_rot, :overshooting], path_constructor, dataframe_loader, compute_distance_and_EEPs_single!, metric);
##
suggest_ref_failed = StarStats.refine_model_set_failed_interpolation(model_set)
##
df,evol_colors = array_of_colors(model_set)
##
suggest_extra_ref = suggested_refinment_after_IQR(model_set)
##
fig = Figure()
ax = Axis3(fig[1,1],
    xlabel = "mass",
    ylabel = "omega",
    zlabel = "overshooting",
    aspect = (1, 1, 1) 
)

visualize_simplex_interpolant3D(ax, model_set,
    model_set.simplex_interpolant,
    suggest_ref_failed,
    suggest_extra_ref,
    df)
save("../single_star_results/Brott_SMC_5_300_3D/3D_plot_two.png", fig)
##
create_output_file(model_set,suggest_ref_failed,suggest_extra_ref )

##
N_bars = 100
M = LinRange(2.5, 100, N_bars)
omega = LinRange(0, 0.9, N_bars)
si = model_set.simplex_interpolant

overshooting = LinRange(0.11, 0.99999, 9)
color = RGB{Float64}(0, 0, 0)

all_matrices = []
for o in overshooting
    col_mat = Matrix{RGB{Float64}}(undef, length(omega), length(M))
    
    for i in 1:length(M)
        for k in 1:length(omega)
            point = [M[i], omega[k],o]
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
        title="overshooting = $(round(overshooting[idx], digits=1))",
        xlabel = i == 3 ? "mass" : "",
        ylabel = j == 1 ? L"\omega / \omega_{crit}" : "",
        aspect = 1.0 
    )

    Makie.heatmap!(ax, M, omega, all_matrices[idx])
    
    for x in M
        vlines!(ax, x, color=:gray, linewidth=0.5, linestyle=:dash)
    end
    for y in omega
        hlines!(ax, y, color=:gray, linewidth=0.5, linestyle=:dash)
    end
end
#fig
save("../single_star_results/old_template_brott/Brott_SMC_3D/plot_with_different_overshooting_same_EEPS.png", fig)
##
using CairoMakie

# 1. Данные (подогнаны под оригинал)
x_dash = [1.1, 4.9]
# Пунктирные красная и зеленая идут почти идеально вместе
y_dash_red = [1.1, -2.4]
y_dash_green = [1.14, -2.66] 

# Наклон ровно -0.5
y_dash_mag = [0.55, -1.35]

# Сплошные линии
x_solid = [1.1, 2.0, 3.0, 4.9]
# Красная и зеленая сливаются в конце (y = -2.4), но в середине немного расходятся
y_solid_red = [-0.05, -0.25, -0.80, -2.4]
y_solid_green = [-0.05, -0.22, -0.75, -2.39]

x_solid_mag = [1.1, 1.8, 2.4, 3.2, 4.0, 4.9]
y_solid_mag = [-0.05, -0.12, -0.22, -0.55, -0.85, -1.3]

# 2. Создание фигуры
fig = Figure(size = (1000, 700))

# 3. Ось графика
ax = Axis(fig[1, 1],
    xlabel = L"log_{10}N_{sims}",
    ylabel = L"log_{10}\,relative\,\, unresolved\,\, area",
    
   
    
    # Сетка
    xgridwidth = 1.2,
    ygridwidth = 1.2,
    xgridcolor = (:gray, 0.4),
    ygridcolor = (:gray, 0.4),
    
    # Границы осей
    limits = ((0.8, 5.3), (-2.6, 1.4))
)

# 4. Рисуем пунктирные линии (теперь они идут до конца графика)
#lines!(ax, x_dash, y_dash_red, color = :red, linestyle = :dash, linewidth = 3)
lines!(ax, x_dash, y_dash_green, color = :green, linestyle = :dash, linewidth = 5)
lines!(ax, x_dash_mag, y_dash_mag, color = :magenta, linestyle = :dash, linewidth = 5)

# 5. Рисуем сплошные линии
#lines!(ax, x_solid, y_solid_red, color = :red, linewidth = 3)
lines!(ax, x_solid, y_solid_green, color = :green, linewidth = 5)
lines!(ax, x_solid_mag, y_solid_mag, color = :magenta, linewidth = 5)

# 6. Легенда (цветные квадратики)
elements = [
    LineElement(color = :magenta, linestyle = :solid, linewidth = 4), # random dots
   # LineElement(color = :red,     linestyle = :solid, linewidth = 4), # middle of longest edge
    LineElement(color = :green,   linestyle = :solid, linewidth = 4), # diff evol
    LineElement(color = :magenta, linestyle = :dash,  linewidth = 4), # k = -0.51
    LineElement(color = :green,   linestyle = :dash,  linewidth = 4) # k = -0.94
    #LineElement(color = :red,     linestyle = :dash,  linewidth = 4)  # k = -0.93
]

labels = [
    "random dots",
    "bisection",
    L"\sim N^{-0.5}",
    L"\sim N^{-1}"
]

# Размещение легенды (справа) и настройка рамки
leg = Legend(fig[1, 2], elements, labels, 
    framevisible = true, 
    tellheight = false,
    patchsize = (35, 20)

)
# Делаем рамку вокруг легенды потолще (в Makie это можно сделать через настройку фона)
leg.backgroundcolor = :white 
leg.framecolor = :black
# К сожалению, толщина рамки легенды (framewidth) в Makie пока не настраивается напрямую, 
# но она по умолчанию достаточно заметная. Если нужно толще, используют обходные пути.

# 7. Сохранение
save("sim_pics/thick_plot.png", fig)
display(fig)