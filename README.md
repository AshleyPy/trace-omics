# TRACE-Omics

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25239515.svg)](https://doi.org/10.5281/zenodo.25239515)

### A reproducible machine learning framework for predictive reliability, generalisability and deployment

**Machine Learning · Medical AI · Data Engineering · MLOps · Distribution Shift · Reproducible Research**

TRACE-Omics is a modular machine learning framework designed to investigate the conditions under which predictive models generalise beyond their development environments. Originally developed through doctoral research in bioinformatics and computational biology at Stellenbosch University, the framework integrates scientific experimentation with practical ML systems engineering.

Rather than treating predictive accuracy as the sole measure of model quality, TRACE-Omics evaluates the reliability of the complete analytical pipeline, from data ingestion and preprocessing to model development, independent evaluation and deployment.

## Highlights

- Modular ML pipelines with configurable analytical components.
- Participant-aware and study-disjoint resampling.
- Automated input validation and data leakage detection.
- Training-specific preprocessing and feature selection.
- Distribution-shift simulation and robustness assessment.
- Discrimination, calibration and probability-error evaluation.
- Automated evaluation reports and offline monitoring alerts.
- Deterministic synthetic model training.
- SHA-256 model integrity verification.
- REST API inference using R and Plumber.
- Docker-based Linux deployment.
- Automated unit, regression and HTTP integration testing.
- GitHub Actions continuous integration configuration.

## System architecture

```mermaid
flowchart TD
    A[Data ingestion] --> B[Data contracts and validation]
    B --> C[Participant-aware partitioning]
    C --> D[Training-specific preprocessing]
    D --> E[Feature selection]
    E --> F[Model training]
    F --> G[Independent evaluation]
    G --> H[Performance and calibration reports]
    G --> I[Frozen model artefact]
    I --> J[Model integrity verification]
    J --> K[REST API]
    K --> L[Docker deployment]
    K --> M[HTTP regression testing]
    H --> N[Offline monitoring alerts]
```

## Technology stack

| Layer | Technologies |
|---|---|
| Programming | R, Python interoperability |
| Machine learning | mlr3, ranger, historical classifier implementations |
| Statistical evaluation | pROC, PRROC |
| Data processing | data.table, matrixStats |
| Model serving | Plumber, JSON |
| Containerisation | Docker, Linux |
| Model integrity | SHA-256 |
| Software verification | Automated R tests, HTTP regression tests |
| Continuous integration | GitHub Actions |
| Dependency management | Versioned dependency inventories and candidate renv lockfile |
| Version control | Git, GitHub |

## Quick start

The public demonstration pathway uses fully synthetic molecular data and does not require access to restricted research datasets or fitted research models.

### 1. Clone the repository

```bash
git clone https://github.com/AshleyPy/trace-omics.git
cd trace-omics
```

### 2. Prepare the environment

The verified development and inference environments use R 4.2.3.

See `deployment/` for the inference dependency inventory and `.github/workflows/ml-integration.yml` for public testing dependencies.

### 3. Run public verification

```bash
Rscript scripts/verify_public.R
```

### 4. Run synthetic robustness benchmarking

```bash
Rscript scripts/run_all_scenarios.R
```

### 5. Generate a synthetic inference model

```bash
Rscript scripts/train_synthetic_model.R
```

### 6. Execute automated model-serving verification

```bash
Rscript scripts/verify_public_integration.R
```

This command generates the demonstration model, starts the inference API, verifies readiness, executes HTTP regression tests and terminates the service.

## Distribution-shift assessment

TRACE-Omics includes three reproducible synthetic learning scenarios that illustrate how predictive performance can deteriorate when evaluation observations originate from different study environments.

| Scenario | Holdout AUROC | Mean LOSO AUROC | Worst LOSO AUROC |
|---|---:|---:|---:|
| Easy | 1.000 | 1.000 | 1.000 |
| Moderate | 0.845 | 0.564 | 0.431 |
| Shift | 0.821 | 0.571 | 0.436 |

LOSO: leave-one-study-out evaluation.

These demonstrations illustrate the potential discrepancy between represented-study holdout performance and study-disjoint evaluation. They are illustrative simulations, not clinical performance estimates or causal comparisons between resampling strategies.

The framework additionally generates calibration summaries, probability-error metrics, evaluation figures and offline monitoring alerts.

## Model serving

TRACE-Omics supports two separate inference pathways.

| Property | Synthetic demonstration | Original research prototype |
|---|---|---|
| Models | Synthetic_RF | Model A and Model B |
| Input features | 4,450 synthetic genes | 4,450 required genes |
| Selected predictors | 100 | 100 per model |
| Classifier | Random forest | Random forest |
| API port | 8003 | 8002 |
| Artefact access | Generated from public code | Authorised research access |
| Intended use | Software demonstration | Research only |

### Public synthetic API

```bash
Rscript scripts/train_synthetic_model.R
Rscript scripts/run_synthetic_api.R
```

Swagger documentation:

http://127.0.0.1:8003/__docs__/

Available endpoints:

| Method | Endpoint | Purpose |
|---|---|---|
| GET | `/health` | Service readiness |
| GET | `/version` | Software version and intended use |
| GET | `/schema` | Input data contract |
| GET | `/models` | Model metadata |
| POST | `/predict` | Probability-based inference |

The API validates input dimensions, gene identifiers, count values and model identifiers before executing inference.

### Containerised research inference

The research API has been verified within a Linux Docker container using the original frozen research models.

```bash
docker build -t trace-omics-api:0.1.0 .
```

Authorised research model artefacts are required to start this container. These artefacts are excluded from the image and attached through a read-only runtime mount.

The verified deployment uses non-root execution, SHA-256 model integrity checks, a container health check and localhost-only host network exposure.

## Verification evidence

| Verification activity | Recorded result |
|---|---|
| R source parsing | 95 scripts, zero failures in the local verification run |
| Public verification suites | 8/8 passed |
| Original research API | 12/12 HTTP checks passed |
| Synthetic API | 9/9 HTTP checks passed |
| Linux containerised research inference | 12/12 HTTP checks passed |
| Model A maximum absolute prediction error | 4.44 × 10⁻¹⁶ |
| Model B maximum absolute prediction error | 2.22 × 10⁻¹⁶ |
| Synthetic API maximum absolute prediction error | 3.33 × 10⁻¹⁶ |
| Repeated synthetic training | Identical SHA-256 model fingerprints in two local runs |

The recorded numerical acceptance tolerance was 10⁻¹⁰.

These results describe verified local executions. GitHub-hosted verification is reported separately through the continuous integration workflow.

## Scientific framework

TRACE-Omics organises its research methodology into five complementary experiments:

1. Factorial analytical benchmarking.
2. Matched sampling and sensitivity analysis.
3. Study-disjoint model development and evaluation.
4. Matched classifier evaluation.
5. Development-population composition and disease exclusion.

The experimental registry documents the analytical objectives, comparison structures and methodological dependencies of these investigations.

```bash
Rscript scripts/run_experiment.R --list
```

The registry and associated configuration contracts have been verified. Complete executable reconciliation of all historical experiments remains ongoing.

## Repository structure

```text
trace-omics/
├── R/                     # Reusable ML and inference components
├── api/                   # Research and synthetic REST APIs
├── config/                # Scientific configurations and registry
├── data/                  # Data contracts and templates
├── deployment/            # Inference dependency specifications
├── docs/                  # Scientific and technical documentation
├── legacy/                # Historical analytical implementations
├── scripts/               # Training, evaluation and verification
├── tests/                 # Automated software verification
├── .github/workflows/     # Continuous integration
├── Dockerfile
└── README.md
```

## Reproducibility and responsible use

TRACE-Omics separates public synthetic demonstrations from restricted research artefacts. Generated models, private molecular datasets and participant-level outputs are excluded from public version control.

The framework uses deterministic random-number generation, recorded dependencies, explicit evaluation boundaries and automated verification.

Full restoration of the candidate inference lockfile and complete reconciliation of historical research execution environments remain outstanding.

TRACE-Omics is a research and software demonstration framework. It is not a clinically validated diagnostic system or a certified medical device.

## Author

**Ashley Ehlers**

PhD Candidate — Bioinformatics and Computational Biology  
Stellenbosch University, South Africa

Research interests:

- Applied machine learning and medical AI
- Statistical learning and predictive generalisability
- Distribution shift and model reliability
- Reproducible computational systems
- ML engineering and deployment

TRACE-Omics reflects my interest in connecting statistical learning, scientific reasoning and software engineering to develop machine learning systems that are not only predictive, but also reproducible, reliable and maintainable.

## Citation and licence

Please refer to `CITATION.cff`, `LICENSE` and `LICENSE_NOTICE.md` for citation guidance and applicable licensing conditions.

Historical research documentation is retained in `docs/ORIGINAL_RESEARCH_README.md`.

---
