using Printf
using CairoMakie

codes    = [
"Serial_01",
"Serial_02",
"Serial_03",
"Serial_04",
"Serial_05",
"Serial_06",
"Serial_08",
"Serial_10",
"Serial_11",
"Serial_12",
           ]
walltime_50000 = [
   3512.528,
    122.252,
     96.535,
     94.079,
     47.237,
     47.126,
     17.662,
     17.677,
      8.799,
      8.743,
           ]
walltime_100000 = [
   4170.034,
    188.777,
    113.429,
    110.643,
     55.478,
     55.301,
     22.169,
     21.178,
     10.526,
     10.297,
           ]

set_theme!(fontsize = 24)
myred    = "#e41a1c"
myorange = "#ff7f00"
myblack  = "#222222"
mypurple = "#984ea3"
myblue   = "#377eb8"
mygreen  = "#4daf4a"
#
# Walltime
#
f_walltime  = Figure(size = (1125, 600))
ax_walltime = Axis(f_walltime[1, 1],
                   xlabel = "",
                   ylabel = "Walltime [sec]",
                   xticks = (1:length(codes), codes),
                   yticks = ([ 10,   20,   50,   100,   200,   1000,   4000],
                             ["10", "20", "50", "100", "200", "1000", "4000"]),
                   xticklabelrotation = π/6,
                   yscale = log10,
                  )
ylims!(ax_walltime, 4, 5000)
ax_walltime.xgridcolor = (:gray, 0.08)
ax_walltime.ygridcolor = (:gray, 0.08)
scatterlines!(ax_walltime, 1:length(codes), walltime_50000,  color = myred,   linewidth = 3, markersize = 22, label = "50k atoms, 10 steps")
scatterlines!(ax_walltime, 1:length(codes), walltime_100000, color = mygreen, linewidth = 3, markersize = 22, label = "100k atoms, 3 steps")
axislegend(ax_walltime, position = :rt, patchsize = (50, 20))
save("Otus_walltime.png", f_walltime)
#
# Speedup
#
speedup_50000  = walltime_50000[1]  ./ walltime_50000
speedup_100000 = walltime_100000[1] ./ walltime_100000
f_speedup  = Figure(size = (1125, 600))
ax_speedup = Axis(f_speedup[1, 1],
                  xlabel = "",
                  ylabel = "Speedup",
                  xticks = (1:length(codes), codes),
                  yticks = 0:100:430,
                  xticklabelrotation = π/6,
                  )
ylims!(ax_speedup, -20, 430)
ax_speedup.xgridcolor = (:gray, 0.08)
ax_speedup.ygridcolor = (:gray, 0.08)
scatterlines!(ax_speedup, 1:length(codes), speedup_50000,  color = myred,   linewidth = 3, markersize = 22, label = "50k atoms, 10 steps")
scatterlines!(ax_speedup, 1:length(codes), speedup_100000, color = mygreen, linewidth = 3, markersize = 22, label = "100k atoms, 3 steps")
axislegend(ax_speedup, position = :lt, patchsize = (50, 20))
save("Otus_speedup.png", f_speedup)
