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
scatterlines!(ax_walltime, 1:length(num_cores), Multithreaded_01_walltime, color = myred,    linewidth = 3, markersize = 22, label = "Multithreaded_01")
scatterlines!(ax_walltime, 1:length(num_cores), Multithreaded_02_walltime, color = myblue,   linewidth = 3, markersize = 22, label = "Multithreaded_02")
scatterlines!(ax_walltime, 1:length(num_cores), Multithreaded_03_walltime, color = mypurple, linewidth = 3, markersize = 22, label = "Multithreaded_03")
scatterlines!(ax_walltime, 1:length(num_cores), Multithreaded_04_walltime, color = myorange, linewidth = 3, markersize = 22, label = "Multithreaded_04")
scatterlines!(ax_walltime, 1:length(num_cores), Multithreaded_05_walltime, color = mygreen,  linewidth = 3, markersize = 22, label = "Multithreaded_05")
axislegend(ax_walltime, position = :rt, patchsize = (50, 20))
save("Otus_walltime.png", f_walltime)
#
# Speedup
#
Multithreaded_01_speedup = Serial_12[1] ./ Multithreaded_01_walltime
Multithreaded_02_speedup = Serial_12[1] ./ Multithreaded_02_walltime
Multithreaded_03_speedup = Serial_12[1] ./ Multithreaded_03_walltime
Multithreaded_04_speedup = Serial_12[1] ./ Multithreaded_04_walltime
Multithreaded_05_speedup = Serial_12[1] ./ Multithreaded_05_walltime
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
scatterlines!(ax_speedup, 1:length(num_cores), Multithreaded_01_speedup, color = myred,    linewidth = 3, markersize = 22, label = "Multithreaded_01")
scatterlines!(ax_speedup, 1:length(num_cores), Multithreaded_02_speedup, color = myblue,   linewidth = 3, markersize = 22, label = "Multithreaded_02")
scatterlines!(ax_speedup, 1:length(num_cores), Multithreaded_03_speedup, color = mypurple, linewidth = 3, markersize = 22, label = "Multithreaded_03")
scatterlines!(ax_speedup, 1:length(num_cores), Multithreaded_04_speedup, color = myorange, linewidth = 3, markersize = 22, label = "Multithreaded_04")
scatterlines!(ax_speedup, 1:length(num_cores), Multithreaded_05_speedup, color = mygreen,  linewidth = 3, markersize = 22, label = "Multithreaded_05")
axislegend(ax_speedup, position = :lt, patchsize = (50, 20))
save("Otus_speedup.png", f_speedup)
#
# Parallel efficiency
#
Multithreaded_01_pe = 100.0 .* Serial_12[1] ./ Multithreaded_01_walltime ./ num_cores
Multithreaded_02_pe = 100.0 .* Serial_12[1] ./ Multithreaded_02_walltime ./ num_cores
Multithreaded_03_pe = 100.0 .* Serial_12[1] ./ Multithreaded_03_walltime ./ num_cores
Multithreaded_04_pe = 100.0 .* Serial_12[1] ./ Multithreaded_04_walltime ./ num_cores
Multithreaded_05_pe = 100.0 .* Serial_12[1] ./ Multithreaded_05_walltime ./ num_cores
Multithreaded_03_nr = 100.0 .* Serial_12[1] ./ Multithreaded_03_walltime ./ num_cores .* cpu_freq[1] ./ cpu_freq
Multithreaded_04_nr = 100.0 .* Serial_12[1] ./ Multithreaded_04_walltime ./ num_cores .* cpu_freq[1] ./ cpu_freq
Multithreaded_05_nr = 100.0 .* Serial_12[1] ./ Multithreaded_05_walltime ./ num_cores .* cpu_freq[1] ./ cpu_freq
f_pe  = Figure(size = (1125, 700))
ax_pe = Axis(f_pe[2, 1],
             xlabel = "number of CPU cores",
             ylabel = "parallel efficiency [%]",
             xticks = (1:length(num_cores[2:end]), string.(num_cores[2:end])),
             yticks = 0:20:100
            )
ylims!(ax_pe, -3, 108)
ax_pe.xgridcolor = (:gray, 0.08)
ax_pe.ygridcolor = (:gray, 0.08)
scatterlines!(ax_pe, 1:length(num_cores[2:end]), Multithreaded_01_pe[2:end], color = myred,    linewidth = 3, markersize = 22, label = "Multithreaded_01")
scatterlines!(ax_pe, 1:length(num_cores[2:end]), Multithreaded_02_pe[2:end], color = myblue,   linewidth = 3, markersize = 22, label = "Multithreaded_02")
scatterlines!(ax_pe, 1:length(num_cores[2:end]), Multithreaded_03_pe[2:end], color = mypurple, linewidth = 3, markersize = 22, label = "Multithreaded_03")
scatterlines!(ax_pe, 1:length(num_cores[2:end]), Multithreaded_03_nr[2:end], color = mypurple, linewidth = 3, markersize = 22, label = "Multithreaded_03 (normalized)", linestyle = :dot, marker = '▲')
scatterlines!(ax_pe, 1:length(num_cores[2:end]), Multithreaded_04_pe[2:end], color = myorange, linewidth = 3, markersize = 22, label = "Multithreaded_04")
scatterlines!(ax_pe, 1:length(num_cores[2:end]), Multithreaded_04_nr[2:end], color = myorange, linewidth = 3, markersize = 22, label = "Multithreaded_04 (normalized)", linestyle = :dot, marker = '▲')
scatterlines!(ax_pe, 1:length(num_cores[2:end]), Multithreaded_05_pe[2:end], color = mygreen,  linewidth = 3, markersize = 22, label = "Multithreaded_05")
scatterlines!(ax_pe, 1:length(num_cores[2:end]), Multithreaded_05_nr[2:end], color = mygreen,  linewidth = 3, markersize = 22, label = "Multithreaded_05 (normalized)", linestyle = :dot, marker = '▲')
Legend(f_pe[1, 1], ax_pe, orientation = :horizontal, patchsize = (60, 20), nbanks = 4)
save("Otus_pe.png", f_pe)
