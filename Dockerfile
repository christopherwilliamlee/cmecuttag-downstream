# mambaorg/micromamba:2.0.5
FROM mambaorg/micromamba@sha256:8d0d4cad074afe3ac93b58dce88bd2659153d3fa6de3a6968f501710e8d3c832
LABEL org.opencontainers.image.source="https://github.com/christopherwilliamlee/cmecuttag-downstream" \
      org.opencontainers.image.licenses="MIT"
COPY envs/environment.yml /tmp/environment.yml
USER root
RUN apt-get update && apt-get install -y --no-install-recommends procps \
    && rm -rf /var/lib/apt/lists/* \
    && micromamba create -y -n pipeline -f /tmp/environment.yml \
    && micromamba clean --all --yes
ENV PATH=/opt/conda/envs/pipeline/bin:$PATH
