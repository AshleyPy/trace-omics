# Model Card: TRACE-Omics Synthetic RF

## Model identity

- Developer: Ashley Ehlers
- Model: Synthetic_RF
- Version: 0.1.0
- Algorithm: Random forest
- Implementation: R and ranger 0.16.0
- Random seed: 7832
- Data origin: Fully synthetic

## Intended use

Reproducible ML experimentation, software demonstration,
model-serving verification and educational use.

Not intended for clinical decision-making.

## Training and evaluation

- Total synthetic observations: 240
- Development observations: 192
- Holdout observations: 48
- Required genes: 4450
- Selected predictors: 100
- Classification threshold: 0.50
- Final random forest: 1000 trees

Feature screening and model fitting were restricted
to the development partition.

## Holdout performance

| Metric | Value |
|---|---:|
| AUROC | 0.998264 |
| AUPRC | 0.998299 |
| Balanced accuracy | 0.958333 |
| Sensitivity | 0.916667 |
| Specificity | 1.000000 |
| F1 score | 0.956522 |
| Brier score | 0.093946 |

## Software verification

- HTTP regression tests: 9/9 passed.
- Maximum absolute prediction error: 3.33e-16.
- Numerical tolerance: 1e-10.
- Gene-order invariance: passed.
- Batch-singleton invariance: passed.
- Invalid input rejection: passed.
- Identical SHA-256 fingerprints across two local training runs.

## Limitations

The reported performance reflects a simulated learning
problem with artificially generated predictive relationships.

Clinical performance, demographic fairness, external
population generalisability and prospective utility
have not been established.

## Reproduction

    Rscript scripts/train_synthetic_model.R
    Rscript scripts/verify_public_integration.R

Generated artefacts are excluded from public version control.

This model is not a clinically validated medical device.
