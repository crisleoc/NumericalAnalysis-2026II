FROM julia:1.11-bookworm

WORKDIR /workspace

RUN apt-get update \
    && apt-get install -y --no-install-recommends python3 python3-venv \
    && rm -rf /var/lib/apt/lists/*

ENV VIRTUAL_ENV=/opt/venv
RUN python3 -m venv "$VIRTUAL_ENV"
ENV PATH="$VIRTUAL_ENV/bin:$PATH"

COPY project/requirements.txt /tmp/project-requirements.txt
RUN python -m pip install --no-cache-dir -r /tmp/project-requirements.txt

COPY Project.toml .
COPY Manifest.toml .
COPY src ./src

RUN julia --project=. -e 'using Pkg; Pkg.instantiate(); Pkg.precompile()'

COPY . .

EXPOSE 1234 8501
CMD ["julia", "--project=.", "scripts/serve.jl"]
