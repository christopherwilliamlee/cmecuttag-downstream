FROM mambaorg/micromamba:2.0.5
LABEL org.opencontainers.image.source="https://github.com/christopherwilliamlee/cmecuttag-downstream" \
      org.opencontainers.image.licenses="MIT"
COPY envs/environment.yml /tmp/environment.yml
USER root
RUN apt-get update && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/* \
    && micromamba create -y -n pipeline -f /tmp/environment.yml \
    && micromamba clean --all --yes
ENV PATH=/opt/conda/envs/pipeline/bin:$PATH
