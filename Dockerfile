FROM rocker/r-ver:4.2.3

LABEL org.opencontainers.image.title="TRACE-Omics API"
LABEL org.opencontainers.image.description="Research-only transcriptomic ML inference service"
LABEL org.opencontainers.image.version="0.1.0"

RUN apt-get update && apt-get install -y --no-install-recommends \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libsodium-dev \
    zlib1g-dev \
    curl \
    && rm -rf /var/lib/apt/lists/*

RUN Rscript -e "install.packages('remotes', repos='https://cloud.r-project.org')"

RUN Rscript -e "remotes::install_version('Rcpp', version='1.0.12', dependencies=NA, upgrade='never', repos='https://cloud.r-project.org')"

RUN Rscript -e "remotes::install_version('RcppEigen', version='0.3.4.0.0', dependencies=NA, upgrade='never', repos='https://cloud.r-project.org')"

RUN Rscript -e "remotes::install_version('ranger', version='0.16.0', dependencies=NA, upgrade='never', repos='https://cloud.r-project.org')"

RUN Rscript -e "remotes::install_version('digest', version='0.6.31', dependencies=NA, upgrade='never', repos='https://cloud.r-project.org')"

RUN Rscript -e "remotes::install_version('jsonlite', version='1.8.8', dependencies=NA, upgrade='never', repos='https://cloud.r-project.org')"

RUN Rscript -e "remotes::install_version('plumber', version='1.3.0', dependencies=NA, upgrade='never', repos='https://cloud.r-project.org')"

WORKDIR /app

COPY R/predict_trace.R R/predict_trace.R
COPY R/model_service.R R/model_service.R
COPY api/plumber.R api/plumber.R
COPY scripts/run_api.R scripts/run_api.R

RUN mkdir -p /app/prototype/private/models \
    && useradd --create-home --uid 10001 trace

ENV TRACE_OMICS_ROOT=/app
ENV TRACE_API_HOST=0.0.0.0
ENV TRACE_API_PORT=8002

USER trace

EXPOSE 8002

HEALTHCHECK --interval=30s --timeout=5s --start-period=20s --retries=3 \
    CMD curl --fail --silent http://127.0.0.1:8002/health || exit 1

CMD ["Rscript", "scripts/run_api.R"]

