using Pkg
using DataFrames
using CSV
using Plots
using LinearAlgebra
using Interpolations
using Base.Filesystem
using CairoMakie
using Statistics


function identify_pics_caseA(h_donor)
    dTh_eq = diff(log10.(h_donor.thermal_eq_difference))
    dt = diff(h_donor.star_age)
    dTh_dt = dTh_eq  ./ dt
    max_dTh_dt = maximum(dTh_dt )

    fig = Figure()
    ax = Axis(fig[1, 1])
    lines!(ax,h_donor.star_age, log10.(h_donor.thermal_eq_difference))
    CairoMakie.ylims!(ax,-5,5)  
    hlines!(ax, Statistics.median(log10.(h_donor.thermal_eq_difference)))
    fig

    ########IF OUTFLOW ENDS BEFORE THE PEAK INTHERMAL_NONEQ => ONLY OUTFLOW WILL BE MARKED
    arr_0 = []
    for m in 1:length(h_donor.rl_relative_overflow_1)
         if (h_donor.rl_relative_overflow_1[m] >0) .&&
            (h_donor.center_h1[m] > 1e-12)
            append!(arr_0,m)
         end
    end

    arr_1 = []

    for i in 1:length(dTh_dt)-1
        #if (h_donor.rl_relative_overflow_1[i] >0) .&& (h_donor.center_h1[i] > 1e-12)
            
        #    CairoMakie.scatter!(ax,h_donor.star_age[i], log10.(h_donor.thermal_eq_difference[i]))
             #println(abs(dTh_dt[i] > abs(max_dTh_dt)/100000), " ",h_donor.rl_relative_overflow_1[i] >0, " ", h_donor.center_h1[i] > 1e-12)
             #println( h_donor.center_h1[i])
        #end

        if (abs(dTh_dt[i]) > (abs(max_dTh_dt)/10000)) .&&
            (h_donor.rl_relative_overflow_1[i] >0) .&&
            (h_donor.center_h1[i] > 1e-12)
          
            CairoMakie.scatter!(ax,h_donor.star_age[i], log10.(h_donor.thermal_eq_difference[i]))
            append!(arr_1,i)
        end
    end
   
    if length(arr_1) == 0
        return  arr_0[1], arr_0[end]
    else
        return arr_1[1], arr_1[end]
    end
    fig 
    #return arr[1], arr[end]
    
end



####SMOOTHS THE DATA
function smooth_data(data::Vector{Float64}, window_size::Int)
    """Сглаживает данные скользящим средним"""
    n = length(data)
    smoothed = similar(data)
    
    for i in 1:n
        start_idx = max(1, i - window_size ÷ 2)
        end_idx = min(n, i + window_size ÷ 2)
        smoothed[i] = mean(data[start_idx:end_idx])
    end

    return smoothed
end

################# FINDS THE INDEX OF THE MAXIMUM and 2 INDEXES OF mins AROUND
function find_peacs_indexes(time::Vector{Float64}, th_eq_smoothed::Vector{Float64})

    length_data = length(time)
    mediana = Statistics.median(th_eq_smoothed)
    
    if  length_data > 100
        length_of_window =  Integer(round(length_data /100))
    else
        length_of_window =  Integer(round(length_data /10))
    end
   # println(length_data, " ",length_of_window)
    #length_of_window = max(1, Integer(round(length_data / 100))) 
    number_of_windows = 100
    index_of_maximum = []
    for i in 1:Integer(number_of_windows)
        a = i*length_of_window
        b = (i+1)*length_of_window
        
        if (b > length_data)
            b = length_data
        else
            subset = th_eq_smoothed[a : b]
            max = maximum(subset)

            if (max == subset[end]) || (max < mediana)
                continue
            else
                index = findfirst(x -> x == max,th_eq_smoothed )
                append!(index_of_maximum, index)
            end
        end
    end


    min_in_data = [] # WE FIND WHERE THE DATA INTERCEPTS WITH LINE  mediana/2 

    for i in 1:length(th_eq_smoothed)-1
        if  (th_eq_smoothed[i] - mediana/2) >0  && (th_eq_smoothed[i+1] - mediana/2) <0
            append!(min_in_data, i)
        elseif (th_eq_smoothed[i] - mediana/2) <0  && (th_eq_smoothed[i+1] - mediana/2) >0
            append!(min_in_data, i)
        else
            continue
        end
    end

    max_in_data = [] # AND WE FIND MAXIMUM between the mins in data
    if (iseven(length(min_in_data)) == true )
        len = Integer(length(min_in_data)/2)
    else
        len = Integer((length(min_in_data)-1)/2)+1
    end
    
    for i in 1:len
        if (iseven(length(min_in_data)) == true )
            a = min_in_data[2*i-1]
            b = min_in_data[2*i]
            subset = th_eq_smoothed[a : b]
            max = maximum(subset)
            index = findfirst(x -> x == max,th_eq_smoothed )
            append!(max_in_data,index)
        else
            if 2*i-1 != length(min_in_data)
                a = min_in_data[2*i-1]
                b = min_in_data[2*i]
                subset = th_eq_smoothed[a : b]
                max = maximum(subset)
                index = findfirst(x -> x == max,th_eq_smoothed )
                append!(max_in_data,index)
            else
                max = th_eq_smoothed[end]
                index = findfirst(x -> x == max,th_eq_smoothed )
                append!(max_in_data,index)
                break
            end
        end

    end
    #if length(max_in_data) ==0
    #    max_val = maximum(th_eq_smoothed)
    #    append!(max_in_data,findfirst(x -> x == max_val,th_eq_smoothed ))
    #    append!(min_in_data, 1)
    #    append!(min_in_data, length(th_eq_smoothed))
    #end

    return max_in_data, min_in_data
end
#this function finds the interception with the plot and from these 2 points we will surch for the derivative
# START_Index is maximums in data
function find_interception_with_data_left_and_right(hight,start_index,th_eq_smoothed)

    index_left = 1  
    for i in 1:length(th_eq_smoothed[1:start_index])
        if start_index - (i+1) == 0
            #n("You are on the left edge there is no beggining of the peak")
            index_left = 1
            break
        elseif (th_eq_smoothed[start_index - i] > hight ) && (th_eq_smoothed[start_index - (i+1)] < hight)
            index_left = start_index - (i+1)
            break
        end
    end
    index_right = length(th_eq_smoothed)
    for i in start_index:length(th_eq_smoothed)
        if i - length(th_eq_smoothed) == 0
           # println("You are on the right edge there is no end of the peak")
            index_right = length(th_eq_smoothed)
            break
        elseif (th_eq_smoothed[i] > hight ) && (th_eq_smoothed[i+1] < hight)
            index_right = i+1
            break
        end
    end
    return  index_left, index_right
end       


function find_edges_of_the_peak(max_in_data, min_in_data, th_eq_smoothed, time)

    edges_left = []
    edges_right = []
    mins = []
    #minimum_in_data = minimum(th_eq_smoothed[th_eq_smoothed.>0])
    minimum_in_data = minimum(th_eq_smoothed)
    ######IN THIS BLOCK WE FIND EDGES ON 1/3 OF THE HIGHT OF THE PEAK
    ######WE DO THIS BECAUSE FROM THA POINT THE DERIVATIVE CAN BE USED AS A CRITERIA

    if (iseven(length(min_in_data)) == false)
        mins = min_in_data[1:end-1] 
        for i in 1:Integer(length(mins)/2)
            hight = minimum_in_data + (th_eq_smoothed[max_in_data[i]] - minimum_in_data)/ 3 #hight of pick / 10
            current_peak_index = max_in_data[i]
            left, right = find_interception_with_data_left_and_right(hight,current_peak_index,th_eq_smoothed)
            append!(edges_left,left)
            append!(edges_right, right)
        end

        hight = minimum_in_data + (th_eq_smoothed[max_in_data[end]] - minimum_in_data)/ 3 #hight of pick / 10
        current_peak_index = max_in_data[end]
        left, right = find_interception_with_data_left_and_right(hight,current_peak_index,th_eq_smoothed)
        append!(edges_left,left)
        append!(edges_right, right)

    else
        mins = min_in_data
        for i in 1:Integer(length(mins)/2)
            
            hight = minimum_in_data + (th_eq_smoothed[max_in_data[i]] - minimum_in_data)/ 3 #hight of pick / 10
            
            current_peak_index = max_in_data[i]
            left, right = find_interception_with_data_left_and_right(hight,current_peak_index,th_eq_smoothed)
            
            append!(edges_left,left)
            append!(edges_right, right)
        end

        
    end
    #############NEWXT WE CALCULATE WITH THE EDGES THE DERIVATIVE CRITERIA
    result_left = []
    result_right = []
    right_index_stop = 1
    for i in 1:length(edges_left)
        left_index_peak, right_index_peak = make_derivative_criteria(edges_left[i], edges_right[i], th_eq_smoothed, time,right_index_stop)
        append!(result_left, left_index_peak)
        append!(result_right, right_index_peak)
        right_index_stop = right_index_peak
    end

    result_left, result_right = filter_arrays(result_left, result_right )
    return result_left, result_right 
end

function make_derivative_criteria(left_index, right_index, th_eq_smoothed, time, right_index_stop)
    dTh_eq = diff(th_eq_smoothed)
    dt = diff(time)
    dTh_dt = dTh_eq  ./ dt 
    len_dt = length(dTh_dt)
    left_index_peak = left_index  

    if left_index == 1
       # println("This is the beggining of the peak")
        left_index_peak = 1
    else
        for i in 1:left_index-1 #we go to the left from the left point
            idx = left_index - i
            if idx < 1
                break
            end 
            if (abs(dTh_dt[left_index - i]) <= abs(dTh_dt[left_index]/50))
                if left_index - i < right_index_stop
                    left_index_peak= right_index_stop
                    break
                else
                    left_index_peak = left_index - i
                    break
                end
            end
        end   
    end

    right_index_peak = right_index   
    if right_index == length(th_eq_smoothed)
       # println("This is the end of the peak")
        right_index_peak = length(th_eq_smoothed)
    else
        for i in right_index: min(length(th_eq_smoothed)-1, len_dt)  # now we go to the right from the right point
            if (abs(dTh_dt[i]) <= abs(dTh_dt[right_index]/50))
                right_index_peak = i
                break
            end
        end
    end

    return  left_index_peak, right_index_peak
end

function filter_arrays(result_left, result_right )
    new_result_left = []
    new_result_right = []
    for i in 1:length(result_left)
        
        if result_left[i] != result_right[i]
            
            append!(new_result_left,  result_left[i])
            append!(new_result_right, result_right[i])
        end
    end

    return new_result_left, new_result_right
end



function find_noise_level(data, data_smoothed)

    noise_level = abs.(log10.(data) .- log10.(data_smoothed))

    return noise_level

end
  


############### NEW IDEA ####################
#### identify a window which length is therma_timescale = G*(M)^2/(R*L)/(365*24*60*60)
    

function calculate_timescale(h_donor, index)
    G = 6.6743e-11          
    M_sun = 1.9885e30      
    R_sun = 6.957e8         
    L_sun = 3.828e26       
    M = h_donor.star_mass[index]*M_sun
    R = 10^(h_donor.log_R[index])*R_sun
    L = 10^(h_donor.logL[index])*L_sun
    time = G*(M)^2/(R*L)/(365*24*60*60)

    return time
end

function okrestnost(index_of_non_eq, right_index)
    if sum(index_of_non_eq .== [right_index-6,right_index-5,right_index-4,right_index-3,right_index-2, right_index-1,right_index,
        right_index+1, right_index+2,right_index+3,right_index+4,right_index+5,right_index+6]) == 1
        return true
    else
        return false

    end

end

function index_of_current_th_time_left(current_th_time, time,index)
    # in case time > current_timscale index will be the closes to time - current_timscale
    # if  time < current_timscale index will be 1
    if time[index] - current_th_time > 0
        for i in 1:index 
            k = index - i+1
            if time[k] < time[index] - current_th_time 
                index_to_return = k
                break
            end
        end
    else
        index_to_return = 1 
    end
    return index_to_return
end


function index_of_current_th_time_right(current_th_time, time,index)
    # in case time > time[index]+current_timscale returns index
    # in case time[index]+current_timscale > time[end] returns time[end]
    if time[index] + current_th_time < time[end]
        for i in index:length(time) 
            if time[i] > time[index] + current_th_time 
                index_to_return = i
                break
            end
        end
    else
        index_to_return = length(time)
    end
    return index_to_return
end

function find_left_index(current_th_time, time,th_eq_smoothed,index, max_hight_in_data, hingth_number)
    # this function will return the left index if th_eq is brocken on the left edge
    # if it's not broken it will return 1e10 (just a big number)
    # ONLY if the end of equlibrium is on left edge it will return it's index (real index)
    left_index = index_of_current_th_time_left(current_th_time, time,index)
    marked_of_non_eq = 0
    index_of_non_eq  = 0

    k =index
    if left_index == 1
        marked_of_non_eq = 0
        index_of_non_eq  = 0
    else
        for i in left_index:index # the idea here is that we go left only util the time > time - current_th_time 
            # so that we go to the left from index
                current_hight = calculate_current_hight(th_eq_smoothed,k)
                if (current_hight < max_hight_in_data/hingth_number)
                    marked_of_non_eq =  1e10 
                
                else
                    marked_of_non_eq = 1
                    index_of_non_eq = k
                    break
                end
            k = k - 1
        end
        if okrestnost(index_of_non_eq, left_index) == true# this means that first time 
            #println(" we found the left edge it is $(index_of_non_eq) index")
        else
            marked_of_non_eq = 0
            index_of_non_eq  = 0
        end
    end
    return marked_of_non_eq, index_of_non_eq
 
end

function find_right_index(current_th_time, time,th_eq_smoothed,index, max_hight_in_data, hingth_number)
    # this function will return the left index if th_eq is brocken on the left edge
    # if it's not broken it will return 1e10 (just a big number)
    # ONLY if the end of equlibrium is on left edge it will return it's index (real index)
    right_index = index_of_current_th_time_right(current_th_time, time,index)
    marked_of_non_eq = 0
    index_of_non_eq  = 0
    for i in index:right_index # the idea here is that we go left only util the time > time - current_th_time 

        current_hight = calculate_current_hight(th_eq_smoothed,i)
        if (current_hight < max_hight_in_data/hingth_number)
            marked_of_non_eq =  1e10 
        else
            marked_of_non_eq = 1
            index_of_non_eq = i
            break
        end
    end
    #if index_of_non_eq == right_index # this means that first time 

    if okrestnost(index_of_non_eq, right_index) == true
       # println(" we found the right edge it is $(index_of_non_eq) index")
    else
        marked_of_non_eq = 0
        index_of_non_eq  = 0
    end
    return marked_of_non_eq, index_of_non_eq
 
end

function check_for_local_max(th_eq_smoothed, filtered_array)
    
    to_remove = Set{Int}()
    
  #  println("Input array: $filtered_array")
  #  println("Pairs to check:")
    
    # Проверяем пары (2,3), (4,5), (6,7), ...
    i = 2  # начинаем со второго элемента
    while i + 1 <= length(filtered_array)
        idx_start = filtered_array[i]     # четный индекс (2, 4, 6, ...)
        idx_end = filtered_array[i+1]     # следующий (3, 5, 7, ...)
        
        #println("Pair ($idx_start, $idx_end):")
        
        if has_local_max_in_range(th_eq_smoothed, idx_start, idx_end)
           # println("  Has local max - KEEP")
            i += 2  # переходим к следующей паре
        else
            #println(" No local max - expanding...")
            
            # Нет максимума - расширяем интервал вправо
            found = false
            j = i + 2  # следующий элемент после idx_end
            
            while j <= length(filtered_array)
                idx_new_end = filtered_array[j]
                #println("    Checking range [$idx_start, $idx_new_end]")
                
                if has_local_max_in_range(th_eq_smoothed, idx_start, idx_new_end)
                    #println("    Found max between $idx_start and $idx_new_end")
                    
                    # Удаляем промежуточные элементы (кроме idx_start и idx_new_end)
                    for k in (i+1):(j-1)
                       #println("      Remove: $(filtered_array[k])")
                        push!(to_remove, filtered_array[k])
                    end
                    
                    i = j + 1  # переходим к следующей паре
                    found = true
                    break
                end
                j += 1
            end
            
            if !found
               # println("  No max found anywhere - remove $idx_end")
                push!(to_remove, idx_end)
                i += 2
            end
        end
    end
    
    # filtration
    result = [idx for idx in filtered_array if !(idx in to_remove)]
    #println("Result: $result")
    return result
end

# find local max on the [start_idx, end_idx]
function has_local_max_in_range(arr, start_idx, end_idx)
    # if indexes are within the array
    if start_idx < 1 || end_idx > length(arr) || start_idx >= end_idx
        return false
    end
    
    # apply local max function
    for idx in start_idx:end_idx
        if is_local_max(arr, idx)
            return true
        end
    end
    
    return false
end

# find local maximum return true or flase
function is_local_max(arr, idx)
    if idx == 1
        return arr[idx] >= arr[idx+1]
    elseif idx == length(arr)
        return arr[idx] >= arr[idx-1]
    else
        return arr[idx] >= arr[idx-1] && arr[idx] >= arr[idx+1]
    end
end



function identify_pics_timescale_criteria(h_donor, time::Vector{Float64}, th_eq_smoothed::Vector{Float64},hingth_number)
    left_index_array = []
    right_index_array = []
    length_data = length(time)
    max_hight_in_data = calculate_hight(th_eq_smoothed)
    #the problem with 1st and end data point NEEDS attention
    i = 1
    while i < length_data -1
        #calculate timescale in the current point

        current_th_time =  10*calculate_timescale(h_donor,i)
        mark_l, left_index = find_left_index(current_th_time, time,th_eq_smoothed,i, max_hight_in_data,hingth_number)

    
        if (mark_l == 1) .&& (left_index !=1) 
            push!(left_index_array, left_index)
            # if left condition id satisfied we find the right condition satisfaction and run from there to the end of data
            p = i
            #for p in i:length_data-1 # we use i because it's to the right from left index
            while p < length_data-1
                current_th_time =  10*calculate_timescale(h_donor,p)
                mark_r,right_index =  find_right_index(current_th_time, time,th_eq_smoothed, p, max_hight_in_data,hingth_number)
                ## ТУТ ИНДЕКС НЕ ПЕРЕСКАКИВАЕТ, А ДОЛЖЕН!
                if mark_r == 1
                    push!(right_index_array, right_index)
                    #i = right_index+1
                    p = right_index + 1 
                    break
                else
                    p=p+1
                end   
            end
            i = p 
        else
            i = i+1
        end
    end

    new_left_index_arr = unique!(left_index_array)
    new_right_index_arr = unique!(right_index_array)
   # println(new_left_index_arr,new_right_index_arr)
   # check end arrays 
    total_array = sort(vcat(new_left_index_arr, new_right_index_arr))
   
        
   return total_array
end


### CHECK DATA FUNCTIONS


function recursive_filter(h_donor, time, total_array, th_eq_smoothed)
    # Базовый случай: если длина <= 5, возвращаем массив
    if length(total_array) <= 3
        return total_array
    end
    
    previous_array = copy(total_array)

    total_array = calculate_inclination(h_donor, time, total_array, th_eq_smoothed)
   # println("after deleting", total_array)
    
    total_array = check_for_local_max(th_eq_smoothed, total_array)
   # println("first filtration", total_array)

    #recursion
    if total_array != previous_array && length(total_array) > 5
        return recursive_filter(h_donor, time, total_array, th_eq_smoothed)
    else
        return total_array
    end
end

function calculate_hight(th_eq_smoothed)
    maximum_hight = maximum(th_eq_smoothed)
    minimum_hight = minimum(th_eq_smoothed)
    max_h = ((maximum_hight - minimum_hight)^(2))^(1/2)
    return max_h
end

function calculate_current_hight(th_eq_smoothed,index)
    hight = maximum(th_eq_smoothed[index])
    minimum_hight = minimum(th_eq_smoothed)
    h = ((hight - minimum_hight)^(2))^(1/2)
    return h
end
 
function delete_close_points(total_array)
    marker = []
    for i in 1:length(total_array)-1
        if total_array[i+1]-total_array[i] < 2
            push!(marker, total_array[i+1])
        end
    end
    filtered_array = setdiff(total_array,marker[1:length(marker)-1]) # end -1 because last elevemet we should take because if its 1 2 3 4 5 6 if should be 1 and 6
    return filtered_array
end


function calculate_inclination(h_donor,time, total_array, th_eq_smoothed)
    max_hight = calculate_hight(th_eq_smoothed)
    to_remove = Set{Int}()
    i = 2
    while i <= length(total_array) - 1
        idx1 = total_array[i]
        idx2 = total_array[i+1]
        
        delta_hight = abs(th_eq_smoothed[idx1] - th_eq_smoothed[idx2])
        mean_index_timescale = Int(ceil((idx1 + idx2) / 2))
        mean_timescale = 2.5 * calculate_timescale(h_donor, mean_index_timescale)
        time_diff = time[idx2] - time[idx1]
        index_diff = idx2 - idx1
        
        if delta_hight > max_hight / 75
            println("   REMOVE: delta_hight too large",idx1, idx2 )
            push!(to_remove, idx1, idx2)
        elseif time_diff < mean_timescale
            println("   REMOVE: time_diff < timescale", idx1, idx2)
            push!(to_remove, idx1, idx2)
        elseif index_diff < 35
           
            push!(to_remove, idx1, idx2)
        end
        
        i += 2  
    end
    
    
    result = [idx for idx in total_array if !(idx in to_remove)]
    return result
end

function skipped_max(total_array,th_eq_smoothed)
    a = false
    index_max = 0
    for idx in total_array[1]:total_array[2]
        if is_local_max(th_eq_smoothed, idx)  
            a = true
            index_max = idx
            break
        end
    end
    return a, index_max
end

function find_borders(total_array,index_max, th_eq_smoothed)
    max_hight = calculate_hight(th_eq_smoothed)/4
    add_to_total=[]
    for i in total_array[1]:index_max-1
        if (calculate_current_hight(th_eq_smoothed, i)<max_hight).&& 
            (calculate_current_hight(th_eq_smoothed, i+1)>max_hight)
            push!(add_to_total, i)
            break
        end
    end
    for i in index_max:total_array[2]-1
        if (calculate_current_hight(th_eq_smoothed,i)>max_hight).&&  
            (calculate_current_hight(th_eq_smoothed, i+1)<max_hight)
            push!(add_to_total, i+1)
            break
        end
    end
    total_array = sort(vcat(total_array, add_to_total))
    return total_array
end 


function all_checks(h_donor, time, th_eq_smoothed)
    hingth_number = 4
    total_array = identify_pics_timescale_criteria(h_donor, time, th_eq_smoothed,hingth_number)
    total_array = delete_close_points(total_array)
    if length(total_array)>=2
        skipped, index_skipeed = skipped_max(total_array,th_eq_smoothed)
        if skipped == true
            println("skipped max in index ", index_skipeed)
            total_array = find_borders(total_array,index_skipeed, th_eq_smoothed)
        end
    end
    total_array = recursive_filter(h_donor, time, total_array, th_eq_smoothed)

    if length(total_array)>=2
        skipped, index_skipeed = skipped_max(total_array,th_eq_smoothed)
        if skipped == true
            println("skipped max in index ", index_skipeed)
            total_array = find_borders(total_array,index_skipeed, th_eq_smoothed)
        end
    end
    
    #last check for skipped maximum!
    

    #IF THE MAIN peack is too high

    if length(total_array) < 2
        hingth_number = 10
        total_array = identify_pics_timescale_criteria(h_donor, time, th_eq_smoothed,hingth_number)
        total_array = delete_close_points(total_array)
        total_array = recursive_filter(h_donor, time, total_array, th_eq_smoothed)
        if length(total_array)>=2
        skipped, index_skipeed = skipped_max(total_array,th_eq_smoothed)
            if skipped == true
               # println("skipped max in index ", index_skipeed)
                total_array = find_borders(total_array,index_skipeed, th_eq_smoothed)
            end
        end
    end

    return total_array
end