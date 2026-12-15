# TRACE-Omics Deployment Guide

## Public synthetic inference

From the repository root:

    Rscript scripts/train_synthetic_model.R
    Rscript scripts/run_synthetic_api.R

Swagger documentation:

    http://127.0.0.1:8003/__docs__/

## API endpoints

| Method | Endpoint | Purpose |
|---|---|---|
| GET | /health | Service readiness |
| GET | /version | Software version |
| GET | /schema | Input requirements |
| GET | /models | Model metadata |
| POST | /predict | Prediction |

## Input contract

Prediction requests contain:

- model_id
- gene_ids
- sample_ids
- counts

The count matrix must contain exactly 4450 required
genes and between 1 and 32 samples.

Counts must be finite, non-negative integers.
Each sample must have a positive library total.

Gene and sample identifiers must be unique.
Missing required genes are not permitted.

## Prediction output

The API returns sample identifiers, case scores
and threshold-based research classes.

Synthetic predictions are not medical assessments.

## Automated verification

    Rscript scripts/verify_public.R
    Rscript scripts/verify_public_integration.R

## Research Docker deployment

Build the image:

    docker build -t trace-omics-api:0.1.0 .

Separately authorised research model artefacts must
be mounted read-only at:

    /app/prototype/private/models

Publish container port 8002 to host address 127.0.0.1.

## Security boundaries

- Non-root container execution.
- SHA-256 model integrity verification.
- Read-only research model mount.
- Localhost-only host network exposure.
- Restricted artefacts excluded from Git and Docker.
- Automated input validation and health monitoring.

## Verification evidence

| Environment | Result |
|---|---|
| Windows research inference | PASS |
| Linux Docker research inference | PASS |
| Windows synthetic inference | PASS |
| Research HTTP regression | 12/12 |
| Synthetic HTTP regression | 9/9 |
| Local automated verification | PASS |

## Outstanding work

GitHub-hosted CI and full dependency lockfile
restoration require further verification.

Production deployment would require authentication,
authorisation, transport security, rate limiting
and additional security testing.

TRACE-Omics is a research and software demonstration
framework, not a clinical diagnostic system.
