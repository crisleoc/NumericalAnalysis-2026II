using Pkg

Pkg.activate(joinpath(@__DIR__, ".."))
Pkg.instantiate()

using PlutoSliderServer

notebooks_dir = joinpath(@__DIR__, "..", "notebooks")
output_dir = joinpath(@__DIR__, "..", "build")

PlutoSliderServer.export_directory(
    notebooks_dir;
    Export_output_dir = output_dir,
)
