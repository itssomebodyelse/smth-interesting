# PrionScan

Two neural networks, trained from scratch, for prion-related protein data:

- **Model A, sequence detector.** Scores every residue of a protein for whether it lies in an amyloid-forming region and, separately, a prion-like region.
- **Model B, variant classifier.** Scores a missense substitution for whether it is pathogenic. It trains on variants from aggregation-related proteins and is tested on PRNP, which is held out entirely.

No pretrained protein language models and no published weights are used. The only comparisons are classical baselines (logistic regression, random forest) and simple biophysical scores.

> **Research and learning project.** These models are not validated for clinical, diagnostic or risk-assessment use. No output should be read as a statement about anyone's health.

## Status

Early stage. The spec is frozen; no model has been trained and there are no results yet. This section is updated as each task finishes.

| Phase | Content | State |
| --- | --- | --- |
| 0 | Setup, spec, data download | Spec done |
| 1 | Sequence detector | Not started |
| 2 | PRNP variant model | Not started |
| 3 | Tests, demo, write-up | Not started |

## Spec

[SPEC.md](SPEC.md) defines, before any result was seen, the exact question each model answers, its inputs and outputs, the splits, the five fixed seeds, the metrics (AUROC, AUPRC, MCC) and the success criteria. It is not changed after the first evaluation run.

The points that matter most:

- Model A is split by sequence cluster at 40% identity, so no near-duplicate sits on both sides of a split.
- Model B is split by gene, with PRNP as the test set.
- Each test set is evaluated once per model, after all decisions are final.
- Every number is reported as a mean and standard deviation over five seeds.

## Data

Raw data is not committed. Each source, with its download date, version and licence, is logged in `data/SOURCES.md`.

| Source | Used for |
| --- | --- |
| AmyPro | Amyloid and prion-like region labels (Model A) |
| WALTZ-DB | Verified aggregating hexapeptides (Model A) |
| UniProt (reviewed) | Negative sequences, wild-type sequences |
| ClinVar | Pathogenic and benign missense variants (Model B) |
| gnomAD | Common variants as weak probable-benign labels (Model B) |

Labels for negatives come from absence of annotation, not from experiments, so some are wrong. This limits precision and is reported in the results.

## Repository layout

```
configs/     experiment settings
data/        local data folders, ignored by git
notebooks/   exploration and figures
results/     tables and figures
src/         data loading, models, training, evaluation
tests/       unit tests
SPEC.md      frozen project spec
```

## Setup

The environment and a pinned `requirements.txt` are added in task 0.1. This section will then give the install and run commands.

## Limitations

- Training from scratch on a few thousand labelled regions limits capacity. A pretrained protein language model would very likely score higher.
- The PRNP test set is small, so confidence intervals will be wide.
- No structural information is used, so the models capture sequence propensity, not conformational conversion.

## Licence

To be added.
