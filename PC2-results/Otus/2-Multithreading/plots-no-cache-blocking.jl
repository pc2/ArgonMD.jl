using CairoMakie

num_cores = [
      1,
     24,
     48,
     96,
    192,
]

cpu_freq = [
    4.5,
    4.5,
    4.4,
    3.8,
    2.9,
]

Serial_12 = [
    563.936,
]

Multithreaded_01_walltime = [
    570.219,
    237.597,
    100.713,
     86.202,
     48.632,
]

Multithreaded_01_10x_walltime = [
    571.457,
     81.519,
     45.535,
     30.527,
     38.695,
]

Multithreaded_02_walltime = [
    564.408,
     46.376,
     23.664,
     12.367,
      7.520,
]

Multithreaded_03_walltime = [
    570.230,
     24.161,
     12.201,
      7.603,
      5.149,
]

Multithreaded_04_walltime = [
    564.781,
     23.763,
     12.180,
      7.764,
      4.885,
]

Multithreaded_05_walltime = [
    567.794,
     23.830,
     12.092,
      6.912,
      4.756,
]

Multithreaded_03_walltime_no_cache_blocking = [
    619.850,
     27.296,
     15.492,
     19.446,
     21.792,
]

Multithreaded_04_walltime_no_cache_blocking = [
    608.961,
     28.064,
     15.472,
     17.310,
     22.310,
]

Multithreaded_05_walltime_no_cache_blocking = [
    642.730,
     26.016,
     14.100,
     18.584,
     21.839,
]

set_theme!(fontsize = 24)
myred    = "#e41a1c"
myblue   = "#377eb8"
mypurple = "#7570b3"
myorange = "#ff7f00"
mygreen  = "#4daf4a"
#
# Walltime
#
f_walltime  = Figure(size = (1125, 600))
ax_walltime = Axis(f_walltime[1, 1],
                   xlabel = "number of CPU cores",
                   ylabel = "walltime [sec]",
                   xticks = (1:length(num_cores), string.(num_cores)),
                   yticks = ([  5 ,  10 ,  20 ,  100 ,  250 ,  500  ],
                             [ "5", "10", "20", "100", "250", "500" ]),
                   yscale = log10,
                  )
ylims!(ax_walltime, 3.0, 900)
ax_walltime.xgridcolor = (:gray, 0.08)
ax_walltime.ygridcolor = (:gray, 0.08)
scatterlines!(ax_walltime, 1:length(num_cores), Multithreaded_03_walltime,                   color = mypurple, linewidth = 3, markersize = 22, label = "Multithreaded_03")
scatterlines!(ax_walltime, 1:length(num_cores), Multithreaded_03_walltime_no_cache_blocking, color = mypurple, linewidth = 3, markersize = 22, label = "Multithreaded_06 (no cache blocking)", linestyle = :dot, marker = '▼')
scatterlines!(ax_walltime, 1:length(num_cores), Multithreaded_04_walltime,                   color = myorange, linewidth = 3, markersize = 22, label = "Multithreaded_04")
scatterlines!(ax_walltime, 1:length(num_cores), Multithreaded_04_walltime_no_cache_blocking, color = myorange, linewidth = 3, markersize = 22, label = "Multithreaded_07 (no cache blocking)", linestyle = :dot, marker = '▼')
scatterlines!(ax_walltime, 1:length(num_cores), Multithreaded_05_walltime,                   color = mygreen,  linewidth = 3, markersize = 22, label = "Multithreaded_05")
scatterlines!(ax_walltime, 1:length(num_cores), Multithreaded_05_walltime_no_cache_blocking, color = mygreen,  linewidth = 3, markersize = 22, label = "Multithreaded_08 (no cache blocking)", linestyle = :dot, marker = '▼')
axislegend(ax_walltime, position = :rt, patchsize = (50, 20))
save("Otus_walltime-vs-no_cache_blocking.png", f_walltime)
#
# Speedup
#
Multithreaded_03_speedup = Serial_12[1] ./ Multithreaded_03_walltime
Multithreaded_04_speedup = Serial_12[1] ./ Multithreaded_04_walltime
Multithreaded_05_speedup = Serial_12[1] ./ Multithreaded_05_walltime
Multithreaded_03_speedup_no_cache_blocking = Serial_12[1] ./ Multithreaded_03_walltime_no_cache_blocking
Multithreaded_04_speedup_no_cache_blocking = Serial_12[1] ./ Multithreaded_04_walltime_no_cache_blocking
Multithreaded_05_speedup_no_cache_blocking = Serial_12[1] ./ Multithreaded_05_walltime_no_cache_blocking
f_speedup  = Figure(size = (1125, 600))
ax_speedup = Axis(f_speedup[1, 1],
                  xlabel = "number of CPU cores",
                  ylabel = "speedup",
                  xticks = (1:length(num_cores), string.(num_cores)),
                  yticks = 0:20:120
                 )
ylims!(ax_speedup, -8, 130)
ax_speedup.xgridcolor = (:gray, 0.08)
ax_speedup.ygridcolor = (:gray, 0.08)
scatterlines!(ax_speedup, 1:length(num_cores), Multithreaded_03_speedup,                   color = mypurple, linewidth = 3, markersize = 22, label = "Multithreaded_03")
scatterlines!(ax_speedup, 1:length(num_cores), Multithreaded_03_speedup_no_cache_blocking, color = mypurple, linewidth = 3, markersize = 22, label = "Multithreaded_06 (no cache blocking)", linestyle = :dot, marker = '▼')
scatterlines!(ax_speedup, 1:length(num_cores), Multithreaded_04_speedup,                   color = myorange, linewidth = 3, markersize = 22, label = "Multithreaded_04")
scatterlines!(ax_speedup, 1:length(num_cores), Multithreaded_04_speedup_no_cache_blocking, color = myorange, linewidth = 3, markersize = 22, label = "Multithreaded_07 (no cache blocking)", linestyle = :dot, marker = '▼')
scatterlines!(ax_speedup, 1:length(num_cores), Multithreaded_05_speedup,                   color = mygreen,  linewidth = 3, markersize = 22, label = "Multithreaded_05")
scatterlines!(ax_speedup, 1:length(num_cores), Multithreaded_05_speedup_no_cache_blocking, color = mygreen,  linewidth = 3, markersize = 22, label = "Multithreaded_08 (no cache blocking)", linestyle = :dot, marker = '▼')
axislegend(ax_speedup, position = :lt, patchsize = (50, 20))
save("Otus_speedup-vs-no_cache_blocking.png", f_speedup)
