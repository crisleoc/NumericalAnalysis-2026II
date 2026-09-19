# Pluto notebooks

Entorno reproducible para desarrollar cuadernos [Pluto.jl](https://plutojl.org/) y publicarlos como HTML estático en GitHub Pages.

## Desarrollo local

Requiere Docker y Docker Compose:

```bash
docker compose up --build
```

Abre `http://localhost:1234` y selecciona un notebook dentro de `notebooks/`. Los cambios del workspace se reflejan en el contenedor.

Para exportar el sitio localmente:

```bash
docker compose run --rm pluto julia --project=. scripts/export.jl
```

El resultado queda en `build/`.

## Publicación

El workflow `.github/workflows/deploy.yml` exporta todos los notebooks de `notebooks/` y los publica en GitHub Pages en cada push a `main`.

En la configuración del repositorio, establece **Settings > Pages > Source** como **GitHub Actions**.

Después, sube los cambios a la rama `main`. El workflow se ejecutará automáticamente y la URL
publicada aparecerá en la ejecución del workflow y en **Settings > Pages**.

Para probar el HTML generado antes de subirlo:

```bash
julia --project=. scripts/export.jl
python3 -m http.server 8000 --directory build
```

Abre `http://localhost:8000`.
