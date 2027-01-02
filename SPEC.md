# PrionScan project spec

30-12-2026

## Scope

PrionScan trains two neural networks from scratch, with no pretrained protein language models and no transfer from published weights. Only classical models (logistic regression, random forest) and simple biophysical scores serve as baselines.

**Model A, the sequence detector,** scores every residue of a protein for whether it lies in an amyloid-forming region and, separately, in a prion-like region.

**Model B, the variant classifier,** scores an amino-acid substitution for whether it is pathogenic, trained across aggregation-related proteins and evaluated on PRNP held out entirely.

This spec is written before any result is seen. The splits, seeds, metrics and success thresholds below are fixed and may not be changed after the first evaluation run.

## Model A: sequence detector

**Question.** For each residue *i* of an amino-acid sequence, what is the probability that residue *i* lies within (a) an experimentally verified amyloid-forming region, and (b) a prion-like region?

**Input.** One amino-acid sequence of length *L*, as the 20 standard residues plus tokens for unknown and padding. Sequences are processed at full length where possible, with a 512-residue cap and sliding windows for anything longer. No structural, evolutionary or annotation features are given as input.

**Output.** Two vectors of length *L*, one per head: `p_amyloid[i]` and `p_prionlike[i]`, each in [0, 1]. A sequence-level score per head is the mean of the top 10% of residue scores, fixed now so it is not tuned after seeing results.

**Labels.** Positive residues for the amyloid head come from regions annotated as amyloid-forming in AmyPro and from verified aggregating hexapeptides in WALTZ-DB. Positive residues for the prion-like head come from published yeast prion domains, such as Sup35 NM and Ure2, and from Q/N-rich prionogenic regions reported in the literature. Negative residues come from reviewed UniProt proteins carrying no such annotation, sampled to match the positive set on length and overall amino-acid composition, so that length alone cannot separate the classes.

**Known label weakness.** The negative set is defined by absence of annotation, not by experimental evidence of non-aggregation, so an unknown fraction of negatives are false. This caps achievable precision and is reported rather than corrected.

## Model B: variant classifier

**Question.** Given a missense substitution in a protein, what is the probability that it is pathogenic?

**Input.** A window of 51 residues centred on the substituted position, encoded twice — wild type and mutant — plus four scalar features: change in hydrophobicity (Kyte-Doolittle), change in net charge, change in residue volume, and the fractional position along the protein. The representation fed to the classifier head is the difference between the two encoded windows, concatenated with those scalars.

**Output.** One probability in [0, 1] per variant.

**Training data.** ClinVar missense variants in a defined set of aggregation-related proteins: PRNP, APP, SNCA, SOD1, TTR, TARDBP, FUS, MAPT, GSN, B2M, APOA1 and LYZ. Pathogenic and likely pathogenic are labelled 1. Benign and likely benign are labelled 0. gnomAD variants above 0.1% allele frequency in these genes are added as probable benign, flagged in a `label_confidence` column as weak, and the full evaluation is reported both with and without them.

**Evaluation data.** All PRNP variants are removed from training and held out as the test set. The model therefore never sees a prion-protein variant during fitting, and the headline result is generalisation to PRNP from other amyloid diseases.

**Variants of uncertain significance.** Excluded from training and from all metrics. After the final model is fixed, VUS in PRNP are scored and the ranked list is reported as a deliverable, labelled explicitly as hypotheses with no clinical standing.

## Evaluation protocol (frozen)

**Splits.** Model A sequences are clustered at 40% identity with MMseqs2 (CD-HIT as fallback), and whole clusters are assigned to train, validation or test in a 70/15/15 ratio. No cluster appears in two splits, and a check script in the repo asserts this before every run. Model B is split by gene: PRNP is the test set, and the remaining genes are divided into train and validation by gene, not by variant, so no gene contributes to both.

**Seeds.** Fixed at 0, 1, 2, 3 and 4. Every reported number is the mean across these five seeds with its standard deviation. Data splits use seed 0 only and are generated once, written to disk and version-controlled, so every experiment sees identical splits.

**Test-set discipline.** The test set is evaluated exactly once per model, after all architecture, hyperparameter and threshold decisions are final. Model selection and early stopping use validation AUPRC alone. Any later change to the model requires reporting that the test set was reused.

**Metrics.** AUROC, AUPRC and MCC for both models. AUPRC is the primary metric because both tasks are class-imbalanced. The MCC decision threshold is chosen on validation and then frozen. Model A reports metrics at residue level and at sequence level, per head. Model B reports metrics with and without the weak gnomAD labels, and bootstrap 95% confidence intervals over 1000 resamples, because the PRNP test set is small.

**Baselines.** Model A: logistic regression and random forest on amino-acid composition and dipeptide frequencies, plus a simple Q/N content score for the prion-like head. Model B: BLOSUM62 substitution score, hydrophobicity change alone, and position-only logistic regression. Baselines use the same splits, seeds and metrics.

| Decision | Fixed value |
| --- | --- |
| Clustering identity | 40% |
| Split ratio (Model A) | 70 / 15 / 15 by cluster |
| Split rule (Model B) | By gene; PRNP held out as test |
| Seeds | 0, 1, 2, 3, 4 |
| Primary metric | AUPRC |
| Model selection | Validation AUPRC, early stopping |
| Test evaluations allowed | One per model |
| Confidence intervals | Bootstrap, 1000 resamples |

## Success criteria (agreed in advance)

**Model A succeeds** if its test AUPRC exceeds both the logistic-regression and the random-forest baseline on at least one head, with the five-seed ranges not overlapping. The prion-like head may fail this while the amyloid head passes; that is an acceptable outcome, since the prion-like training set is much smaller.

**Model B succeeds** if its PRNP test AUROC exceeds the BLOSUM62 and hydrophobicity baselines, with non-overlapping bootstrap confidence intervals.

**The project succeeds regardless of either**, if the evaluation is leak-free, the baselines are honest, every number is reproducible from a clean clone, and the write-up states plainly what did not work. A rigorous negative result is a better portfolio piece than an unexplained high score.

**Failure modes that invalidate a result,** to be checked before reporting: any cluster appearing in two splits, PRNP variants found in Model B's training data, the test set evaluated more than once, or metrics reported from a single seed.

## Limitations and scope statement

- Negatives in both models are defined by absence of annotation rather than by experimental evidence, so precision is bounded by label noise of unknown size.
- The PRNP test set holds a few hundred variants at most, and the pathogenic class far fewer, so confidence intervals will be wide.
- Amyloid-forming and prion-like are related but distinct properties, and the training sets for the two heads differ greatly in size and in how they were produced.
- No structural information is used, so the models cannot capture conformational conversion itself, only sequence propensity.
- Training from scratch on a few thousand labelled regions limits capacity; a pretrained protein language model would almost certainly score higher, and this is stated in the write-up.

**Scope statement for the repository and write-up:** these models are a learning and research exercise. They are not validated for clinical, diagnostic or risk-assessment use, and no output should be read as a statement about any person's health.

---

## Amendment, 02-01-2027

Made after inspecting the AmyPro data and before training anything or seeing any model result. The protocol above stands except where this section overrides it.

**1. Entries without an annotated region are excluded.** Of 125 AmyPro entries, 110 carry at least one region. The other 15 are proteins with experimental amyloid evidence but no stated coordinates; three of them are prion entries. Labelling their residues 0 would assert that a known amyloid protein contains no amyloidogenic residue, so they are dropped from the residue table rather than used as negatives. They remain in `results/amypro_entries_summary.csv` for the record.

**2. The amyloid-forming head keeps the original protocol.** Clusters at 40% identity, split 70/15/15 by cluster, drawn once with seed 0 and frozen to `data/processed/amypro_splits_seed0.csv`. The test set is evaluated once, at the end.

**3. The prion-like head is evaluated by leave-one-cluster-out cross-validation.** AmyPro yields only 14 independent prion proteins that carry a region, so a 70/15/15 split would leave roughly two proteins in the test set and no usable confidence interval. Instead each of the 14 clusters is held out in turn. Within a fold, the remaining clusters are split 85/15 into training and validation, by the fold index, and early stopping uses validation AUPRC as before. There is no separate test set for this head, and no cluster is ever held out twice. Every per-fold value is listed in the write-up, not only the mean.

**4. Seeds 0-4 are five weight initialisations on a fixed split.** The cluster assignment is drawn once and does not vary with the seed. The amyloid-forming head is trained five times on its frozen split; the prion-like head is trained five times within each of its 14 folds, which is 70 runs of a small network. Reported variance is variance from initialisation alone, and the write-up says so, since variance from the choice of split is not measured.

**5. No predicted labels enter training.** Prion-like positives come only from AmyPro's annotated regions. PLAAC and similar tools produce predictions, not ground truth, and training on them would make any comparison against them circular.

**6. PLAAC is added as a baseline for the prion-like head.** It is the standard tool for prion-like domain detection and, because item 5 keeps its predictions out of the training labels, the comparison is independent. The Q/N-content score and the composition-based logistic regression and random forest from the original protocol remain.

**7. Clustering coverage is recorded.** The original protocol fixed 40% identity but not coverage. MMseqs2 runs with `-c 0.8 --cov-mode 0`; CD-HIT, if used instead, runs with the matching `-aS 0.8`. Any change to these values requires a further dated amendment.

**8. Species imbalance is a stated limitation.** Ten of the 14 usable prion clusters are *Saccharomyces cerevisiae*. The prion-like head is therefore largely a detector of yeast prion domains, and no claim is made about how it generalises to other organisms.

**9. Splits are balanced on residues and positive residues, not on entry count.** The original protocol fixed 70/15/15 by cluster without naming the unit. Balancing whole clusters by entry count produced a validation set with 28.1% positive residues against 8.8% in the test set, because annotated coverage ranges from 3% of a protein's length to 62% and protein lengths differ eightfold. AUPRC is prevalence-dependent, so those two numbers would not have been comparable, and the MCC threshold frozen on validation would have been calibrated for the wrong base rate. Clusters are therefore assigned so that both total residues and positive residues reach 70/15/15; the realised split is 14.00%, 14.15% and 14.06% positive. The choice of unit follows from the metric rather than from the result: `--balance entries|residues|positives` remains in the code for robustness checks, and selecting among them by which gives the better score would be tuning the split and is not permitted.
