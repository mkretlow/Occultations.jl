# Package extension loaded with Makie (e.g. by `using CairoMakie` or `using GLMakie`):
# 3-D views of shape models (`meshview`) and of 3-D limb fits (`occview`, `occanimate`).
module OccultationsMakieExt

include("meshview.jl")             # module MeshViews: meshview
include("occview.jl")              # module OccViews: occview, occanimate

end # module
