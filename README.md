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

### Aplicacion Python

Desde la raiz del repositorio, crea el entorno e instala las dependencias:

```powershell
py -m venv project/.venv
.\project\.venv\Scripts\Activate.ps1
python -m pip install -r project/requirements.txt
```

Desde `project/`, inicia la aplicacion:

```powershell
Set-Location project
python -m streamlit run app.py
```

La aplicacion abre en `http://localhost:8501`.
En otra terminal, activa el mismo entorno, entra a `project/` y ejecuta las pruebas:

```powershell
.\project\.venv\Scripts\Activate.ps1
Set-Location project
python -m pytest
```

### Con Docker

```bash
docker compose up --build
```

El contenedor instala Julia y las dependencias Python. Pluto queda disponible en
`http://localhost:1234`. Para iniciar la aplicacion Python en otra terminal:

```bash
docker compose exec -w /workspace/project pluto python -m streamlit run app.py --server.address=0.0.0.0
```

Abre `http://localhost:8501`. Para ejecutar las pruebas Python:

```bash
docker compose exec -w /workspace/project pluto python -m pytest
```

Al abrir el repositorio en VS Code, tambien puedes usar **Reopen in Container**
para trabajar con ambos runtimes y las extensiones Julia y Python configuradas.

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

GitHub Pages publica los cuadernillos estáticos, pero no puede ejecutar la aplicación Streamlit. Para desplegar el proyecto Python en Streamlit Community Cloud, sigue las instrucciones de [project/README.md](./project/README.md#deploy-en-streamlit-community-cloud).
