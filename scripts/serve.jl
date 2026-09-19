using Pkg

Pkg.activate(joinpath(@__DIR__, ".."))
Pkg.instantiate()

using Pluto

port = parse(Int, get(ENV, "PLUTO_PORT", "1234"))

Pluto.run(
    host = "0.0.0.0",
    port = port,
    launch_browser = false,
    require_secret_for_access = false,
)
