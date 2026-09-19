FROM julia:1.11-bookworm

WORKDIR /workspace
COPY Project.toml .
COPY Manifest.toml .
COPY src ./src

RUN julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'

COPY . .

EXPOSE 1234
CMD ["julia", "--project=.", "scripts/serve.jl"]
