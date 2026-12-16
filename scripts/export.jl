using Pkg

Pkg.activate(joinpath(@__DIR__, ".."))
Pkg.instantiate()

using PlutoSliderServer

notebooks_dir = joinpath(@__DIR__, "..", "notebooks")
output_dir = joinpath(@__DIR__, "..", "build")

PlutoSliderServer.export_directory(
    notebooks_dir;
    Export_output_dir=output_dir,
)

function html_escape(value)
    value = replace(value, "&" => "&amp;")
    value = replace(value, "<" => "&lt;")
    value = replace(value, ">" => "&gt;")
    replace(value, '"' => "&quot;")
end

notebooks = sort(filter(endswith(".jl"), readdir(notebooks_dir)))
descriptions = Dict(
    "hello.jl" => "Julia, Pluto y calculo numerico.",
    "punto-flotante.jl" => "Precision y errores de redondeo.",
    "metodos_no_lineales.jl" => "Métodos no lineales y encontrar raíces.",
    "runge_interpolacion_pluto.jl" => "Interpolación y fenómeno de Runge.",
    "opt_no_lineales.jl" => "Soluciones ecuaciones no lineales.",
)

cards = join([
    begin
        slug = replace(notebook, ".jl" => "")
        title = uppercasefirst(replace(slug, "-" => " "))
        description = get(descriptions, notebook, "Cuadernillo interactivo de Pluto.")
        """
        <article class="notebook-card">
            <div class="card-kicker">$(lpad(string(index), 2, '0'))</div>
            <h2>$(html_escape(title))</h2>
            <p>$(html_escape(description))</p>
            <a class="card-link" href="$(html_escape(slug)).html">Abrir <span aria-hidden="true">-&gt;</span></a>
        </article>
        """
    end for (index, notebook) in enumerate(notebooks)]
)

write(
    joinpath(output_dir, "index.html"),
    """<!doctype html>
<html lang="es">
<head>
    <meta charset="utf-8">
    <meta name="viewport" content="width=device-width, initial-scale=1">
    <meta name="description" content="Cuadernillos interactivos de Pluto.jl">
    <title>Cuadernillos Pluto</title>
    <style>
        :root { color-scheme: dark; --ink: #edf2ef; --muted: #9aa9a4; --paper: #111615; --card: #1b2220; --accent: #e28a5b; --line: #35403c; }
        * { box-sizing: border-box; }
        body { margin: 0; color: var(--ink); background: var(--paper); font-family: Georgia, "Times New Roman", serif; }
        main { width: min(960px, calc(100% - 40px)); margin: 0 auto; padding: 48px 0 64px; }
        .masthead { display: flex; justify-content: space-between; align-items: end; gap: 24px; padding-bottom: 32px; border-bottom: 1px solid var(--line); }
        .eyebrow, .card-kicker { color: var(--accent); font: 700 0.7rem/1.2 Arial, sans-serif; letter-spacing: 0.12em; text-transform: uppercase; }
        h1 { margin: 12px 0 0; font-size: clamp(2.4rem, 6vw, 4.5rem); line-height: 0.95; font-weight: 500; letter-spacing: 0; }
        .count { color: var(--muted); font: 0.8rem/1.4 Arial, sans-serif; text-align: right; white-space: nowrap; }
        .count strong { display: block; color: var(--ink); font: 2rem/1 Georgia, serif; }
        .library { padding-top: 32px; }
        .library h2 { margin: 0 0 16px; font-size: 1.4rem; font-weight: 500; }
        .notebook-grid { display: grid; grid-template-columns: repeat(auto-fit, minmax(240px, 1fr)); gap: 12px; }
        .notebook-card { display: flex; min-height: 190px; flex-direction: column; padding: 22px; background: var(--card); border: 1px solid var(--line); }
        .notebook-card h2 { margin: 28px 0 8px; font-size: 1.45rem; font-weight: 500; }
        .notebook-card p { flex: 1; margin: 0 0 20px; color: var(--muted); font: 0.9rem/1.45 Arial, sans-serif; }
        .card-link { color: var(--ink); font: 700 0.88rem Arial, sans-serif; text-decoration: none; }
        .card-link span { color: var(--accent); margin-left: 8px; }
        .card-link:hover { color: var(--accent); }
        footer { margin-top: 48px; color: var(--muted); font: 0.75rem Arial, sans-serif; }
        @media (max-width: 620px) { main { width: min(100% - 28px, 960px); padding-top: 32px; } .masthead { display: block; } .count { margin-top: 20px; text-align: left; } }
    </style>
</head>
<body>
    <main>
        <header class="masthead">
            <div>
                <div class="eyebrow">Pluto Web Workspace</div>
                <h1>Cuadernillos Pluto</h1>
            </div>
            <div class="count"><strong>$(length(notebooks))</strong>disponibles</div>
        </header>
        <section class="library" aria-labelledby="library-title">
            <div class="library-header">
                <h2 id="library-title">Cuadernillos</h2>
            </div>
            <div class="notebook-grid">
                $cards
            </div>
        </section>
        <footer>Construido con Julia y Pluto.jl</footer>
    </main>
</body>
</html>
"""
)
