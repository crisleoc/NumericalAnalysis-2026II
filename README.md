# Pluto Web Workspace

Entorno reproducible para crear, ejecutar y publicar cuadernillos de
[Pluto.jl](https://plutojl.org/) con Julia 1.11.

## Cuadernillos

- `hello.jl`: introduccion a Julia, la reactividad de Pluto y conceptos basicos de analisis numerico.
- `punto-flotante.jl`: estudio experimental sobre precision, redondeo y algoritmos de suma.

## Desarrollo local

### Con Julia instalada

Inicia Pluto con:

```bash
julia --project=. scripts/serve.jl
```

Abre `http://localhost:1234` y selecciona un cuadernillo. Si el puerto esta ocupado, usa otro:

```bash
PLUTO_PORT=1235 julia --project=. scripts/serve.jl
```

### Con Docker

```bash
docker compose up --build
```

Luego abre `http://localhost:1234`.

## Exportar el sitio

El siguiente comando ejecuta y exporta todos los cuadernillos, y genera tambien la pagina raiz:

```bash
julia --project=. scripts/export.jl
```

Los archivos HTML quedan en `build/`. Para previsualizarlos como un sitio estatico:

```bash
python3 -m http.server 8000 --directory build
```

Abre `http://localhost:8000`.

## GitHub Pages

El workflow `.github/workflows/deploy.yml` exporta los cuadernillos y publica `build/` en cada push a `main`.

1. En GitHub, abre **Settings > Pages**.
2. En **Source**, selecciona **GitHub Actions**.
3. Sube los cambios a `main`:

```bash
git add .
git commit -m "Update Pluto notebooks"
git push origin main
```

La URL publicada aparece en la ejecucion del workflow y en **Settings > Pages**. El directorio `build/` no se versiona porque se genera durante el despliegue.
