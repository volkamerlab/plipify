# A container for plipify and projects/01, built from the same pixi.lock as a local
# `pixi install`, so the image holds the same PLIP, MUSCLE, reduce and Python versions.
#
# Build and run (from the repository root):
#
#   docker build -t plipify .
#   docker run --rm -p 8888:8888 -v "$PWD/projects:/app/projects" plipify
#
# then open the http://127.0.0.1:8888/lab?token=... URL it prints. Mounting ./projects keeps
# the ~11 GB of Mpro data and the notebook outputs on the host, out of the image.
#
# Follows https://pixi.prefix.dev/latest/deployment/container/: the build stage needs pixi,
# the final image does not, because the activation is baked into entrypoint.sh.
# NOTE: this file has not been built yet (see "A container" in projects/01/docs/technical-readme.md).

# The tag pins the pixi that reads the lock file; keep it at the version in use.
FROM ghcr.io/prefix-dev/pixi:0.76.2 AS build

WORKDIR /app
# pixi.lock pins every package; setup.py and plipify/ are needed because pixi.toml installs
# plipify itself as an editable dependency, which has to find the source at install time.
COPY pixi.toml pixi.lock setup.py setup.cfg versioneer.py MANIFEST.in README.md ./
COPY plipify/ plipify/
# --locked fails instead of re-solving if pixi.lock and pixi.toml disagree
RUN pixi install --locked

# One script that activates the environment, then runs whatever the container is given.
# This is what puts the environment's muscle and reduce first on PATH and sets
# PYTHONHASHSEED=0 ([activation.env] in pixi.toml), so interaction counts are reproducible.
RUN pixi shell-hook -s bash > /shell-hook \
    && printf '#!/bin/bash\n' > /app/entrypoint.sh \
    && cat /shell-hook >> /app/entrypoint.sh \
    && echo 'exec "$@"' >> /app/entrypoint.sh

FROM ubuntu:24.04 AS run

WORKDIR /app
# The environment's path must match the build stage, /app/.pixi/envs/default, because the
# activation script and the editable install of plipify both hold absolute paths.
COPY --from=build /app/.pixi/envs/default /app/.pixi/envs/default
COPY --from=build --chmod=0755 /app/entrypoint.sh /app/entrypoint.sh
COPY plipify/ plipify/
COPY projects/ projects/

EXPOSE 8888
ENTRYPOINT ["/app/entrypoint.sh"]
CMD ["jupyter", "lab", "--ip=0.0.0.0", "--port=8888", "--no-browser", "--allow-root", \
     "--ServerApp.root_dir=/app"]
