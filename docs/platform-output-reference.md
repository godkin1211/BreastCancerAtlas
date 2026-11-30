# Platform Output Reference

## Purpose

This document explains every major output currently produced by the breast cancer multi-omics platform, both in the researcher-facing dashboard and in the underlying API payloads.

It is intentionally implementation-backed. If a term sounds stronger than the current code path really is, this document follows the code, not older design sketches.

This document covers:

- what appears in the dashboard
- what the exported CSV files contain
- what the API returns for each analysis family
- what every important number, label, warning, and status means
- what should and should not be concluded from each output

Research use only. This platform provides exploratory analyses of retrospective breast cancer patient cohorts and breast cancer cell lines. It does not provide diagnosis, pathology reporting, treatment recommendation, or validated clinical actionability assessment, and it must not replace clinical judgment or guideline-directed biomarker testing.

## Trust Boundary

The platform does not treat every panel as equally trustworthy.

Current `trusted exploratory` panels:

- `Gene-Gene Correlation`
- `Gene-Pathway Correlation`
- `CCLE Drug Sensitivity`

Current `experimental` panels:

- `Survival Analysis`
- `Stage Association`
- `DGIdb Interaction Coverage`

`Trusted exploratory` does not mean clinically validated or causally established. It means these panels currently recover meaningful biology more consistently than the others under the current data and implementation.

## Common Concepts Shared By Multiple Outputs

### Query target

The platform has two Explorer workflows and one legacy programmatic target mode:

- `gene`
  - A single target gene.
  - The target variable is that gene's expression value.
  - Exposed in the `Search by single target` page.
- `signature`
  - Explicit programmatic correlation-API mode for two or more target genes.
  - The target variable is an `ssGSEA-like` rank-based signature score computed per sample or per cell line.
  - For protein-expression input, the combined target is mean protein abundance rather than ssGSEA-like scoring.
- molecular set (`POST /api/v1/analyze/gene-set`)
  - Exposed in the `Search by multiple targets` page.
  - Does not collapse the inputs into one score. It returns pairwise Spearman profile similarity, hierarchical groups, medoids, direct per-input similar-feature rankings, source-backed interactions restricted to input pairs, pathway over-representation, shared CCLE sensitivity associations, and multi-target drug annotations.
  - Requires at least two resolved, variable profiles in one selected patient dataset.
  - Under Similar Measured Features, shared upstream TFs / binding proteins bind near at least two query genes; shared downstream target genes have binding support from at least two query antigens. This uses all requested symbols and the expanded ChIP-Atlas Target Genes snapshot (source category “TFs and others”), independently of cohort/TP53/stage filters or the measured-similarity selector. Tables provide matching query symbols, experiment counts, directed source links, total matches, and up to 100 ranked rows. Binding does not prove functional regulation; absent evidence does not prove a gene is not a TF. No new network edges are inferred.

### Result Summary in the Explorer

Single- and multiple-target reports show a deterministic summary of the completed
query before the detailed panels. Three findings are highlighted, with additional
findings and numeric/source details available on expansion. Evidence links navigate
to the corresponding panels. Summary generation reuses returned evidence without
additional analysis or external model calls.

Multiple-target summaries additionally keep **Shared upstream TFs** and **Shared
downstream target genes** visible without opening More findings. Each card reports
the source-wide shared-match total (not just the capped returned row count), the
first-ranked directed binding example and its matched queries, and a link to the
corresponding detailed table. Downstream coverage distinguishes insufficient query
TFs from an evaluated set with no shared targets. Missing source data is unavailable,
not a zero result. These cards use all requested symbols, not only measured inputs,
and retain the ChIP-Atlas coverage and binding-versus-regulation limitations. They do
not change the cohort-specific similarity, enrichment or drug summary criteria.
JSON summary rule version 1.2 includes the two cards in `sharedTFFindings`, with
source rows and counts retained for audit.

The multiple-target **Survival analysis by query target** table reports every
requested symbol (including unavailable inputs with reasons), patient/event counts,
High/Low group sizes and events, HR with 95% CI, log-rank p and BH-FDR. Each query is
an independent median-split analysis; it is not a combined signature or multivariable
model. FDR covers only evaluable query targets in this completed cohort/endpoint,
not all precomputed genes and not the similar-feature annotation family. A summary
direction requires query-set FDR ≤ 0.05 and an estimable non-unit HR. The Result
Summary prognosis finding now uses this table. Query links preserve the completed
analysis context and automatically run a single-target result in a new tab.

HR is omitted if total events <50 or either group has <10 events, Cox convergence
fails/warns, or its estimate/interval is nonfinite; p-values and KM curves remain
available when estimable. Negative/nonfinite follow-up, nonfinite target values
and events other than 0/1 are excluded. The dataset label is provenance, never a
numeric Cox covariate. Findings remain unadjusted and exploratory.

Single-target association highlights require |r| >= 0.30 and FDR <= 0.05, honor
stricter display filters, and exclude sparse/outlier-driven rows. Pathway-score
associations are not described as ORA enrichment. Multi-target ORA requires at least
two overlapping inputs and FDR <= 0.05, preserving whole-set versus cluster scope.
Direct similarity and shared CCLE lower-AUC screens remain explicitly exploratory;
drug–gene annotations and exact Drugs@FDA name verification retain separate meanings.
Prognosis uses its actual annotation cohort, endpoint, FDR threshold, and guarded HR.

Missing data, failed analyses, and returned evidence that does not meet criteria
are distinct states. Returned top-row counts are not interpreted as database-wide
totals. JSON export includes `result_summary` with the rule version, query context,
selected source rows, thresholds, and limitations.

### `target_items`

The genes the user typed.

Examples:

- `["ERBB2"]`
- `["ESR1", "PGR", "FOXA1"]`

### `requested_items`

The normalized version of what the user asked for, usually uppercase gene symbols with whitespace removed.

### `resolved_items`

The subset of `requested_items` that actually exist in the relevant matrix.

Important:

- `resolved_items` can differ between the patient matrices and the CCLE matrix.
- If some genes are missing, the platform can still run as long as at least one gene resolves.
- If only one gene resolves, the analysis effectively becomes single-gene analysis.

### `missing_items`

Target genes requested by the user that were not present in the matrix used for that analysis.

Interpretation:

- This is a data-availability warning.
- It does not mean the gene is biologically absent in breast cancer.
- It means the current analysis matrix being queried does not contain that feature under its current symbol set.

### `scoring_mode`

How the target variable was constructed.

Current possible values:

- `gene_expression`
  - A single-gene expression vector was used directly.
- `protein_expression`
  - A single protein-abundance feature was used directly.
- `ssgsea_like_signature`
  - A multi-gene signature score was computed using a lightweight ssGSEA-like rank-based implementation.
- `mean_protein_expression_signature`
  - Mean protein abundance across the resolved input genes was used.

### `sample_count`

This always means the number of samples or cell lines available to a panel after all filters and alignment steps have been applied.

It is not always the same as row-level `n`.

### Row-level `n`

This is the pairwise valid count used for one specific feature-to-target association.

Examples:

- in gene-gene correlation, `n` is the number of patient samples where both the target and that gene had usable values
- in drug sensitivity, `n` is the number of CCLE lines where both the target score and that drug's AUC were usable

This is the number to trust when deciding whether an individual row is stable.

### `subtype`

The canonical subtype filter applied to the query.

Current canonical subtype labels:

- `All`
- `LumA`
- `LumB`
- `HER2`
- `Basal-like`
- `Normal`
- `Unassigned/Unknown`

Important:

- `Unassigned/Unknown` does not mean a biological subtype.
- It means the source sample or cell line could not be cleanly assigned to one of the canonical subtype groups.
- Patient subtype labels in this platform are harmonized transcriptomic cohort labels derived from dataset-provided molecular subtype fields. They are analysis labels, not pathology biomarker calls, and they should not be interpreted as ER, PR, or HER2 IHC/ISH status.
- When the same subtype labels are applied to CCLE, they are heuristic proxy labels derived from cell-line lineage metadata for exploratory filtering. They are not patient diagnoses, not validated pathology biomarker categories, and not direct equivalents of patient subtype assignments.
- `Normal` should be read as a transcriptomic normal-like class, not as normal tissue or absence of malignancy.

### `requested_patient_datasets`

The patient datasets the user asked for, usually some combination of:

- `TCGA`
- `METABRIC`

### `contributing_patient_datasets`

The patient datasets that actually contributed usable rows to the final analysis after filtering and feature availability checks.

These can differ from `requested_patient_datasets`.

### `data_sources`

The named data sources used by that response.

Examples:

- `TCGA`
- `METABRIC`
- `CCLE`
- `DGIdb`
- `PathwayCatalog`

### `warnings`

Human-readable guardrail messages returned by the backend.

These are not decorative.

They tell you when:

- the analysis is pooled and exploratory
- a dataset dropped out
- some target genes were missing
- subtype mapping is heuristic
- a displayed drug row has sparse support
- a survival or stage analysis is only weakly supported by the retained data

### `NA`

Displayed when a field is missing, omitted, not estimable, or intentionally withheld.

Examples:

- survival `hazard_ratio` is `NA` when low-event guardrails suppress Cox fitting
- a table field can be `NA` when that metric is not applicable for that row

## Common Statistical Terms

### `r`

Correlation coefficient.

Current range:

- near `1`: strong positive association
- near `0`: little or no linear or rank association
- near `-1`: strong negative association

Meaning depends on the panel:

- gene-gene: target score vs gene expression
- gene-pathway: target score vs pathway score
- gene-drug: target score vs drug AUC

### `p_value`

Nominal significance for one association test.

Interpretation:

- smaller means less compatible with the null hypothesis for that single test
- it is not corrected for multiple testing

### `fdr`

False discovery rate adjusted p-value using Benjamini-Hochberg correction.

Interpretation:

- this is the main multiple-testing-aware significance field
- for large feature scans, this is more important than raw `p_value`

### `direction`

Current possible values:

- `positive`
- `negative`
- `neutral`

Meaning:

- positive means `r > 0`
- negative means `r < 0`
- neutral is reserved for rows that are effectively zero or not directionally meaningful

### `consensus_tier`

This field appears on pooled patient gene and pathway rows when more than one patient dataset contributed to the block.

Current possible values:

- `strong`
- `moderate`
- `weak`
- `discordant`
- `single_dataset`

Meaning:

- `strong`
  - every tested contributing patient dataset supported the pooled row with matched sign and `FDR <= 0.05`
- `moderate`
  - at least one tested patient dataset supported the pooled row and no tested dataset showed the opposite sign
- `weak`
  - the pooled row remained testable, but support across contributing datasets was limited or only directionally suggestive
- `discordant`
  - at least one tested patient dataset showed the opposite sign relative to the pooled row
- `single_dataset`
  - only one patient dataset contributed, so cross-cohort consensus is not meaningful

`consensus_tier` is a conservative ranking aid for pooled patient views. It is not a formal meta-analysis category.

### `consensus_score`

This is the internal score used to rank pooled patient rows more conservatively.

It combines:

- the `consensus_tier`
- the fraction of tested datasets that gave supportive evidence
- the fraction of tested datasets that at least matched the pooled sign
- the average within-dataset absolute effect size
- the pooled absolute effect size as a smaller tie-breaker

Interpretation:

- larger means the row was ranked as more cross-cohort consistent
- it is not a p-value
- it is not an effect size
- it should not be cited as a biological measurement

### `consensus_support_fraction`

Fraction of tested patient datasets that supported the pooled row with:

- matching direction
- `FDR <= 0.05`

Examples:

- `1.0`
  - every tested patient dataset supported the pooled row
- `0.5`
  - half of the tested patient datasets supported it
- `0.0`
  - no tested patient dataset met the support rule

### `consensus_mean_abs_r`

Mean absolute within-dataset correlation magnitude across the tested patient datasets for that row.

This helps distinguish:

- rows that have the same sign but very weak within-cohort effects
- rows that have the same sign and also retain a meaningful within-cohort effect size

It is descriptive. It does not replace the actual per-dataset rows.

### `consensus_summary`

This appears at the `ResultBlock` level for pooled patient gene and pathway blocks.

It contains counts for:

- `strong`
- `moderate`
- `weak`
- `discordant`
- `single_dataset`
- `available`

Meaning:

- it summarizes the distribution of row-level consensus tiers inside that result block
- it is useful for quickly judging whether a pooled block is dominated by shared hits or by weak/discordant hits
- it does not replace row-level inspection

### `top_positive` and `top_negative`

Ranked subsets of the strongest positive and strongest negative rows in a result block.

Important:

- they are summaries, not the full result space
- `full_results` contains the complete tested list when the request asked for it

### `total_results`

Total number of rows tested in that result block, not just the number shown in the top tables.

## Dashboard Output, Section By Section

### 1. Readiness: `Current Biological Confidence`

This panel is not a result of the current query.

It is a static runtime summary of which output families are currently considered:

- strong enough to expose as main exploratory panels
- high-risk enough to stay explicitly labeled as experimental

Two tables are shown:

- `Trusted exploratory panels`
- `Experimental panels`

Each row contains:

- `Panel`
  - internal output family name
- `Reason`
  - why that panel is currently placed in that confidence tier

This panel is a product-level trust statement, not a p-value or a per-query quality score.

### 2. Summary ribbons

This is the first query-specific summary area after a correlation request succeeds.

Current fields:

- `Patient samples`
  - total retained patient samples after dataset, subtype, mutation, and target-alignment filtering
- `CCLE lines`
  - retained CCLE cell lines used for the drug correlation panel
- `Patient cohorts`
  - the patient datasets that actually contributed usable rows
- `Top positive gene`
  - the single strongest positive pooled patient gene-gene association currently visible

These are fast orientation outputs. They are not replacements for the detailed tables below.

### 3. Global warning panel

Shown whenever the backend returns one or more query-level warnings.

Typical reasons:

- pooled patient analysis is exploratory
- target resolution differs across data modalities
- some target genes are missing
- sparse CCLE support is present in displayed rows

If this panel is present, it should be read before interpreting the main tables.

### 3a. `Target Expression Overview`

This block appears immediately below the query summary and contains two Tukey
boxplots with every underlying observation overlaid as a point.

- `Patient samples`
  - uses the selected TCGA and/or METABRIC dataset in full
  - x-axis: canonical molecular subtype
  - y-axis: the searched gene expression value, protein abundance value, or multi-gene target score
  - one point: one patient sample
- `Breast cancer cell lines`
  - uses every retained CCLE breast cancer cell line with a usable target value
  - x-axis: heuristic CCLE subtype proxy
  - y-axis: the searched gene expression value or multi-gene target score
  - one point: one cell line; hover exposes its name

The box spans Q1–Q3, the center line is the median, and whiskers extend to the
most extreme values within 1.5 times the interquartile range. Points outside the
whiskers remain visible. The search subtype, phenotype subtype, stage selection,
and advanced alteration filters do not affect this overview; that independence
is intentional so users can always compare the target across all available
subtypes. CCLE subtype labels remain heuristic proxies and must not be interpreted
as patient diagnoses.

### 4. `Patient Dataset Support`

This section explains what each patient cohort looks like independently under the same query.

It contains:

- per-dataset summary cards
- a dataset breakdown table

#### Per-dataset summary cards

Each card contains:

- dataset name
- retained sample count
- `Target`
  - the resolved target genes used for that dataset
- `Gene`
  - strongest positive and strongest negative gene hit within that dataset
- `Pathway`
  - strongest positive and strongest negative pathway hit within that dataset

If a dataset cannot support the requested target, the card shows:

- `error`
  - why that dataset could not contribute

#### `Patient dataset breakdown`

Each row contains:

- `Dataset`
- `n`
  - retained sample count for that patient dataset
- `Subtype counts`
  - retained sample counts per canonical subtype

This section exists mainly so pooled patient results can be checked against individual cohorts.

### 5. `Co-expressed Genes`

This is the patient `gene-gene correlation` panel.

It asks:

- which patient genes are positively or negatively associated with the target gene or target signature score

The section contains:

- a header summary
- a confidence badge
- a mirror bar chart
- two top-hit tables
- a CSV download

#### Header summary

Current fields:

- `Strongest positive`
- `Strongest negative`

These are the top pooled patient gene hits by correlation direction.

#### Confidence badge

Possible labels:

- `high`
- `medium`
- `low`

Meaning:

- `high`
  - only reachable for strong single-cohort patient outputs with large sample support and very low top FDR
- `medium`
  - meaningful but still exploratory
- `low`
  - insufficient statistical strength, strong warnings, or too few usable rows

Current implementation detail:

- pooled patient panels are explicitly downgraded so they do not present as `high`

#### Confidence note

This is a short rendering of the first few machine reasons behind the confidence badge.

Typical tokens:

- `sample_count=...`
- `top_fdr=...`
- `pooled_multi_cohort`
- `warning_limited_interpretation`

#### Mirror bar chart

Left side:

- strongest negative correlations

Right side:

- strongest positive correlations

The bar length reflects the absolute magnitude of `r`, not p-value or FDR.

#### Gene result tables

Two tables are shown:

- `Negative genes`
- `Positive genes`

#### `Correlation Lists`: patient versus CCLE

The thresholded list view uses a `Positive correlation` / `Negative correlation`
button instead of placing positive and negative patient lists side by side. After
the direction is selected, two source-specific lists are shown in parallel:

- left: the selected TCGA or METABRIC patient cohort
- right: retained CCLE breast cancer cell lines under the independent heuristic CCLE subtype filter

Both sides use the requested Pearson or Spearman method and the same absolute
correlation threshold (default `|r| >= 0.3`). Each row reports `r`,
Benjamini-Hochberg FDR, and pairwise valid `n`. Patient replication/consensus
filtering does not apply to CCLE: the CCLE list is an independent in-vitro
association view, not evidence that a patient-cohort result replicated. The CCLE
column is unavailable for protein-target searches because no CCLE protein matrix
is currently loaded.

For a single-gene search, the positive patient and CCLE lists begin with the
searched gene's diagonal self-correlation reference (`r=1`). This row is labeled
`self`; p-value and FDR are shown as not applicable because it is an identity
reference, not an independently tested association. Multi-gene signatures do not
receive an artificial `r=1` input-gene row because a constituent gene is not
identical to the combined signature score.

Each row may contain:

- `Gene`
  - gene symbol of the tested feature
- `R`
  - correlation coefficient between the target score and that gene's expression
- `FDR`
  - Benjamini-Hochberg adjusted significance level
- `Replication`
  - pooled patient replication tag across contributing datasets
- `Consensus`
  - conservative pooled cross-cohort consensus badge derived from dataset-level support and sign agreement
- `DGIdb tier` or `DGIdb match`
  - whether that gene has any DGIdb-derived interaction annotation and, in some views, what tier it falls into

#### `Replication`

Possible values:

- `Replicated`
- `Partial`
- `Discordant`
- `Not replicated`
- `Single dataset`

Meaning:

- `Replicated`
  - the pooled hit is supported in every contributing patient dataset with the same direction and `FDR <= 0.05`
- `Partial`
  - supported in at least one contributing dataset, but not all
- `Discordant`
  - at least one contributing dataset shows the opposite direction
- `Not replicated`
  - the pooled row did not meet supportive criteria in any contributing dataset
- `Single dataset`
  - there was only one contributing patient dataset, so cross-dataset replication is not applicable

The small note beneath the badge shows either:

- which datasets supported the row
- or, if none supported it, which datasets at least tested it

#### `Consensus`

Possible values:

- `Strong`
- `Moderate`
- `Weak`
- `Discordant`
- `Single dataset`

The small note beneath the badge shows the current support fraction, for example:

- `100% support`
- `50% support`

This badge is more conservative than raw pooled ranking because it intentionally favors cross-cohort agreement over pooled effect size alone.

### 6. `Correlated Pathways`

This is the patient `gene-pathway correlation` panel.

It asks:

- which pathway scores track positively or negatively with the target gene or signature score across patients

The section contains:

- a header summary
- a confidence badge
- a volcano plot
- two pathway tables
- a CSV download

#### Volcano plot

Axes:

- x-axis: `Correlation coefficient`
- y-axis: `-log10(p-value)`

Interpretation:

- points farther right are more positively correlated
- points farther left are more negatively correlated
- points higher on the plot have smaller nominal p-values

Important:

- the y-axis uses raw `p_value`, not `FDR`
- a point high on the plot can still fail stringent multiple-testing correction

#### Pathway tables

Two tables are shown:

- `Negative pathways`
- `Positive pathways`

Each row may contain:

- `Pathway`
  - pathway or program name from the pathway catalog
- `R`
  - correlation between the target score and that pathway score
- `FDR`
  - multiple-testing adjusted significance
- `Replication`
  - same meaning as in the gene table
- `Consensus`
  - same conservative pooled cross-cohort consensus badge used in the gene table
- `DGIdb match`
  - whether any gene-level interaction annotation maps into that pathway summary layer

This panel is useful for program-level interpretation, but narrower mechanistic claims should remain conservative.

### 7. `Drug Sensitivity (CCLE; exploratory)`

This is the `expression-AUC association` panel using CCLE breast cancer cell lines.

It does not ask whether a drug directly targets the queried gene.

It asks:

- whether higher target expression or higher target signature score tends to occur in cell lines with higher or lower drug AUC

The section contains:

- a header summary
- a confidence badge
- a mirrored bar list
- an interpretation note
- two drug tables
- a CSV download

#### Core sign convention

This is the most important interpretive rule in this panel.

- `negative r`
  - higher expression is associated with lower AUC
  - usually interpreted as greater drug sensitivity
- `positive r`
  - higher expression is associated with higher AUC
  - usually interpreted as greater drug resistance or lower sensitivity

This is association, not causation.

Lower AUC with higher target score indicates an in vitro association with greater apparent sensitivity, and higher AUC with higher target score indicates an in vitro association with greater apparent resistance. These associations do not establish direct target engagement, causality, or patient-level treatment benefit.

#### Header summary

Current fields:

- `Most negative AUC correlation`
- `Most positive AUC correlation`

These are the top CCLE drug associations under the current request.

#### Drug bar lists

Left side:

- `Lower AUC when expression is high`

Right side:

- `Higher AUC when expression is high`

Bar length reflects absolute `r`.

#### Interpretation note

This is a fixed explanatory sentence telling the user how to read AUC directionality.

It exists because positive and negative directions in drug sensitivity are easy to misread.

#### Drug result tables

Two tables are shown:

- `More sensitive candidates`
- `More resistant candidates`

Each row contains:

- `Drug`
  - drug name
- `R`
  - correlation between target score and drug AUC
- `FDR`
  - Benjamini-Hochberg adjusted significance across tested drugs
- `n`
  - pairwise valid CCLE line count for that drug-target association
- `Support`
  - row-level sparsity warning if pairwise support is limited

#### `Support`

Current row-level outputs:

- `Stable`
  - no sparse-support warning was triggered
- `Sparse pairwise support (n<10); interpret this drug association cautiously.`
- `Very sparse pairwise support (n<5); treat this drug association as highly unstable.`

Important:

- `Stable` does not mean biologically validated
- it only means the row did not hit the current sparse-count guardrail
- this panel remains directional in vitro association only, not a treatment recommendation

#### CCLE-specific caution

Even when the panel looks strong:

- subtype alignment is heuristic
- results are in vitro
- the panel is still association-based
- displayed hits can be influenced by lineage structure and small retained subtype counts

### 8. `Survival Analysis`

This panel is currently experimental.

It asks:

- whether the target score separates retained patient samples into different survival curves under a median split

The section contains:

- a header summary
- a confidence badge
- a warning panel when needed
- Kaplan-Meier style curve output
- a compact event summary
- a dataset provenance table

#### Current analysis design

The current implementation uses:

- target scoring from gene expression or ssGSEA-like signature scoring
- a `median split` into `High` and `Low` groups
- `log-rank` testing
- optional Cox-model hazard ratio only when low-event guardrails allow it

This is not an adjusted multivariable survival model.

#### Header summary

Current field:

- `Log-rank p-value`

Interpretation:

- this tests whether the retained `High` and `Low` groups have different survival curves

#### Curve plot

Two curves are shown:

- `High`
  - samples above the median target threshold
- `Low`
  - samples at or below the median target threshold

Each curve is a sequence of:

- `time`
  - survival time coordinate
- `survival_probability`
  - estimated probability of remaining event-free up to that time

#### Summary ribbons

Current fields:

- `High group`
  - retained sample count and event count in the high-score group
- `Low group`
  - retained sample count and event count in the low-score group
- `Total events`
  - total number of observed events across both groups
- `Hazard ratio`
  - Cox-model hazard ratio when available, otherwise `NA`

#### `threshold`

The numeric target-score cutoff used for the median split.

Interpretation:

- samples above this threshold are assigned to `High`
- samples at or below it are assigned to `Low`

#### `hazard_ratio`

Hazard ratio for `High` vs `Low` from a simple Cox model on the median-split group indicator.

Interpretation:

- greater than `1`
  - higher event hazard in the `High` group
- less than `1`
  - lower event hazard in the `High` group

This is omitted when low-event guardrails are triggered.

#### `hazard_ratio_ci`

Two-element list in this order:

- lower 95 percent confidence limit
- upper 95 percent confidence limit

If the hazard ratio is omitted, both entries are `null`.

#### Low-event guardrail

If the retained survival split is too event-sparse, the platform keeps:

- Kaplan-Meier curves
- log-rank p-value

but omits:

- hazard ratio
- hazard ratio confidence interval

This is deliberate. It prevents the UI from implying a stable Cox estimate when the event counts are too small.

#### `Survival dataset provenance`

Each row contains:

- `Dataset`
- `n`
  - retained analyzable samples in that dataset
- `Events`
  - retained event count in that dataset
- `High/Low`
  - retained sample counts in each split group

This table should be inspected before comparing pooled survival output across cohorts.

### 9. `Stage Association`

This panel is currently experimental.

It asks:

- whether the target score differs across retained stage groups

The section contains:

- a header summary
- a confidence badge
- a warning panel when needed
- a grouped summary chart
- a stage-group summary table
- a stage provenance table

#### Current analysis design

The target score is compared across stage-defined groups.

The hypothesis test is:

- `Mann-Whitney U`
  - when exactly two retained stage groups remain
- `Kruskal-Wallis`
  - when three or more retained stage groups remain

This is a rank-based group-comparison analysis, not a regression model.

#### Header summary

Current field:

- `<hypothesis_test>: <p_value>`

This tells you which stage-comparison test was used and its p-value.

#### Stage group summary table

Each row contains:

- `Group`
  - stage label
- `n`
  - retained sample count in that stage group
- `Median`
  - median target score in that group
- `Q1`
  - first quartile of the target score
- `Q3`
  - third quartile of the target score

The underlying API also returns:

- `minimum`
- `maximum`
- `values`
  - the retained per-sample target scores for that group

The UI currently shows summary statistics rather than every raw value.

#### Canonical `overall_stage`

`overall_stage` is harmonized into:

- `Stage 0`
- `Stage I`
- `Stage II`
- `Stage III`
- `Stage IV`

This is the cleanest current stage feature.

#### Other stage features

Supported feature names:

- `t_stage`
- `n_stage`
- `m_stage`

These can be more cohort-specific and coarse.

Current special note:

- `n_stage` is explicitly described as a coarse nodal-status view and may not preserve full AJCC detail

#### Stage warnings

Typical warnings include:

- pooled multi-cohort exploratory analysis
- sparse retained stage groups
- omitted labels that could not be aligned or were too sparse
- coarse cohort-specific stage encoding

#### `Stage dataset provenance`

Each row contains:

- `Dataset`
- `n`
  - retained analyzable samples
- `Group counts`
  - retained sample counts per stage group within that dataset

This is the primary place to check whether one dataset is dominating the apparent stage signal.

### 10. `DGIdb Interaction Coverage`

This panel is currently experimental.

It is not a treatment recommendation engine.

It asks:

- whether a gene or pathway has any DGIdb-derived interaction support
- whether that support includes approved anti-neoplastic agents

The section contains:

- a summary sentence
- a warning panel when needed
- a gene-level interaction table
- a pathway-level interaction table

#### Gene-level interaction coverage

Each row contains:

- `Gene`
  - gene symbol
- `Any interaction`
  - whether at least one DGIdb-derived interaction record exists
- `Tier`
  - the most conservative tiered summary of the interaction set
- `Approved anti-neoplastic`
  - count of distinct approved anti-neoplastic drugs matched to that gene
- `Drugs`
  - a truncated list of matched drug names

The API also returns:

- `matched_drug_count`
- `approved_drugs`
- `interaction_types`

#### Pathway-level interaction coverage

Each row contains:

- `Pathway`
  - pathway name
- `Any interaction`
  - whether any mapped member gene has DGIdb-derived interaction support
- `Tier`
  - tier summary over all collected pathway-member interactions
- `Approved anti-neoplastic`
  - count of distinct approved anti-neoplastic drugs in that collected set
- `Drugs`
  - truncated list of matched drug names

The API also returns:

- `matched_genes`
- `matched_drug_count`

#### `interaction_tier`

Current possible values and meanings:

- `approved_antineoplastic`
  - at least one matched drug is both approved and anti-neoplastic
- `antineoplastic_interaction`
  - anti-neoplastic interaction support exists, but not in the approved anti-neoplastic bucket
- `approved_non_antineoplastic`
  - approved drug support exists, but not classified here as anti-neoplastic
- `immunotherapy_interaction`
  - immunotherapy-labeled interaction support exists
- `interaction_only`
  - interaction support exists, but without the stronger categories above
- `none`
  - no matched interaction records

Important:

- this is an annotation layer
- it is not breast-cancer-specific clinical actionability
- it is not evidence of efficacy in the selected subtype
- use DGIdb output as follow-up context for literature review, not as evidence of clinical benefit

## API Output Anatomy

Every major analysis response is structured so humans and AI agents can inspect the same core fields.

## Correlation response

Route:

- `POST /api/v1/analyze/correlation`

Top-level keys:

- `request`
- `cohort_definition`
- `data_sources`
- `method`
- `result`
- `statistics`
- `warnings`

## Target-expression overview response

Route:

- `POST /api/v1/analyze/target-expression-overview`

Top-level keys:

- `request`
- `scope`
  - fixed to `all_subtypes_unfiltered`
- `patient`
- `ccle`
- `method`
- `warnings`

Both `patient` and `ccle` panels report availability, observation type and count,
value-axis label, target resolution, point records, and an unavailable reason when
applicable. Each point contains `observation_id`, `observation_label`, `dataset`,
`subtype`, and `value`.

### `request`

Echo of the user request.

Typical fields:

- `datasets`
- `subtype`
- `ccle_subtype`
- `mutation_filters`
- `target_type`
- `target_items`
- `correlation_method`
- `apply_subtype_to_ccle`
  - legacy fallback used only when `ccle_subtype` is omitted
- `include_full_results`
- `top_n`

### `cohort_definition`

Describes what data actually entered the analysis.

Common fields:

- `patient_sample_count`
- `ccle_sample_count`
- `requested_patient_datasets`
- `contributing_patient_datasets`
- `patient_dataset_breakdown`
- `ccle_subtype_counts`
- `subtype`
- `patient_subtype`
- `ccle_subtype`
- `mutation_filters`

### `method`

Documents how the analysis was run.

Current fields include:

- `correlation`
  - `pearson` or `spearman`
- `target_scoring`
  - `gene_expression` or `ssgsea_like_signature`
- `multiple_testing`
  - currently `Benjamini-Hochberg`
- `pooled_patient_view`
  - explains that pooled patient results are concatenated exploratory views over intersected features

### `result`

Contains four major sub-blocks:

- `gene_gene`
  - patient cohort gene-to-gene result block
- `ccle_gene_gene`
  - CCLE breast cancer cell-line gene-to-gene result block
- `thresholded_targets`
  - positive and negative patient lists at the requested `r_threshold`
- `ccle_thresholded_targets`
  - positive and negative CCLE lists at the same `r_threshold`
- `gene_pathway`
- `gene_drug`
- `patient_dataset_support`

The first three are `ResultBlock` objects.

Each `ResultBlock` contains:

- `top_positive`
- `top_negative`
- `full_results`
- `total_results`
- `interpretation`
  - currently used mainly in the drug block
- `confidence`
- `consensus_summary`
  - block-level count summary for pooled patient gene/pathway consensus tiers

### `statistics`

Machine-readable secondary context.

Current fields include:

- `patient_target_resolution`
- `ccle_target_resolution`
- `patient_target_subtype_summary`
- `ccle_target_subtype_summary`
- `resolved_target_items`
- `missing_target_items`
- `gene_tests`
- `pathway_tests`
- `drug_tests`

#### `patient_target_subtype_summary`

Nested summary of mean target score by dataset and subtype.

Each subtype entry contains:

- `n`
- `mean_target_score`

This is a descriptive summary, not a formal subtype-difference test.

#### `ccle_target_subtype_summary`

Per-subtype summary of the retained CCLE target score.

Each subtype entry contains:

- `n`
- `mean_target_score`

Again, this is descriptive only.

## Drug-sensitivity-only response

Route:

- `POST /api/v1/analyze/drug-sensitivity`

This is the CCLE drug panel returned as its own dedicated API response rather than only as part of the full correlation dashboard.

Top-level keys:

- `request`
- `cohort_definition`
- `data_sources`
- `method`
- `result`
- `statistics`
- `warnings`

The meaning of the drug rows is the same as in the dashboard correlation response.

## Survival response

Route:

- `POST /api/v1/analyze/survival`

Top-level keys:

- `request`
- `cohort_definition`
- `data_sources`
- `method`
- `result`
- `warnings`

### Survival `method`

Current fields:

- `target_scoring`
- `survival_endpoint`
- `grouping`
  - currently `median split`
- `hypothesis_test`
  - currently `log-rank`

### Survival `result`

Current fields:

- `threshold`
- `high_group_n`
- `low_group_n`
- `high_group_events`
- `low_group_events`
- `event_count`
- `log_rank_p_value`
- `hazard_ratio`
- `hazard_ratio_ci`
- `curves`
- `confidence`

## Stage response

Route:

- `POST /api/v1/analyze/stage`

Top-level keys:

- `request`
- `cohort_definition`
- `data_sources`
- `method`
- `result`
- `warnings`

### Stage `method`

Current fields:

- `target_scoring`
- `stage_feature`
- `hypothesis_test`

### Stage `result`

Current fields:

- `groups`
- `p_value`
- `confidence`

## Druggability response

Route:

- `POST /api/v1/analyze/druggability`

Top-level keys:

- `request`
- `data_sources`
- `result`
- `warnings`

### Druggability `result`

Current fields:

- `genes`
- `pathways`
- `summary`

### `summary`

Current fields:

- `genes_with_any_interaction_count`
- `genes_with_approved_antineoplastic_count`
- `pathways_with_any_interaction_count`
- `pathways_with_approved_antineoplastic_count`

These are coverage counts, not significance statistics.

## Metadata Outputs

The platform also produces metadata outputs that are not analysis results but still appear in the product or are consumed by AI agents.

### Manifest

Route:

- `GET /api/v1/metadata/manifest`

Important fields:

- `platform_name`
- `runtime_mode`
- `runtime_profile`
- `canonical_subtypes`
- `clinical_guardrails`
- `datasets`
- `knowledge_layers`
- `analysis_capabilities`
- `panel_readiness`
- `semantic_catalog_dir`

Use this when you need to know:

- what datasets are loaded
- what subtype labels exist
- what survival endpoints and stage features are actually available
- which panels the current build classifies as trusted exploratory vs experimental

### Gene search

Route:

- `GET /api/v1/metadata/genes?q=...`

Fields:

- `items`
  - autocomplete gene-symbol matches
- `total`
  - number of returned matches

### Subtype metadata

Route:

- `GET /api/v1/metadata/subtypes`

Field:

- `canonical_subtypes`

### Mutation feature metadata

Route:

- `GET /api/v1/metadata/mutation-features`

Fields:

- TP53 source alteration status (`TP53`)
- normalized TP53 variant classes (`TP53_VARIANT_TYPE`), including nonsense, missense, frameshift, splice-site, and in-frame events
- consequence-based TP53 functional-effect groups (`TP53_FUNCTIONAL_EFFECT`)
- dataset-aware sample counts; variant-type and functional-effect counts may overlap when a sample has multiple TP53 events

The functional-effect groups are filtering aids derived from mutation consequences. They are not experimental functional assays, pathogenicity classifications, or clinical actionability calls. Non-TP53 mutation-filter fields are not accepted by the analysis API.

## CSV Exports

The main correlation dashboard allows CSV export for:

- co-expressed genes
- correlated pathways
- drug sensitivity

The exported rows come from the same result objects used in the tables.

Common columns may include:

- `name`
- `entity_type`
- `r`
- `p_value`
- `fdr`
- `n`
- `direction`
- `support_note`
- `is_druggable`
- `drugs`
- `interaction_tier`
- `replication_status`
- `replicated_in_datasets`
- `tested_in_datasets`
- `consensus_tier`
- `consensus_score`
- `consensus_support_fraction`
- `consensus_mean_abs_r`

Interpretation rule:

- exported CSVs are richer than the visible top tables
- fields that are not relevant for a given panel can be empty

## Result Bundle Export And Query-State Utilities

These are platform outputs, but they are mostly frontend workflows rather than standalone backend routes.

### `Download result bundle`

The dashboard can currently export a provenance-rich bundle for the active query.

Typical files include:

- `*_bundle.json`
  - export timestamp
  - API base
  - current query state
  - current runtime manifest
  - current correlation payload
  - currently loaded survival payload, if present
  - currently loaded stage payload, if present
  - currently loaded druggability payload, if present
- `*_request.json`
  - main correlation request echo
  - generated timestamp
  - correlation cohort definition
  - warnings
  - data sources
- optional CSV blocks
  - co-expressed genes
  - correlated pathways
  - CCLE drug associations

Interpretation:

- the bundle is intended to preserve analysis context outside the browser
- it is more complete than downloading a naked CSV alone
- it is assembled from current backend responses, not generated by its own dedicated backend endpoint

### Shareable query URL

The dashboard also persists the current query state into the browser URL.

Current encoded state includes:

- single-gene or multi-gene search page
- target gene or molecular-set text
- requested patient datasets
- subtype
- correlation method
- whether the subtype proxy should also be applied to the CCLE drug view
- selected survival endpoint
- selected stage feature
- whether experimental panels are expanded
- mutation filters

Interpretation:

- the shareable URL preserves query configuration
- it does not embed the full result payload
- reopening the link requires the analysis to be run again against the current backend

### Recent query history

The frontend stores successful query snapshots in browser-local history.

Current meaning:

- this is convenience state for the current browser, not a server-side audit log
- loading a recent query restores the filter state and target list
- it does not guarantee the old results are still identical if the runtime data assets changed later

## Confidence System Reference

Each analysis block can return:

- `level`
- `reasons`
- `sample_count`
- `top_fdr`

### `level`

Current possible values:

- `high`
- `medium`
- `low`

### `reasons`

Current reason tokens include:

- `sample_count=<n>`
  - retained analyzable count
- `top_fdr=<value>`
  - best adjusted significance seen in that block
- `no_result_rows`
  - the result block is empty
- `pooled_multi_cohort`
  - pooled multi-dataset patient analysis is involved
- `warning_limited_interpretation`
  - one or more warnings materially limit interpretation
- `ccle_in_vitro_association`
  - this is an in vitro association panel
- `log_rank_p=<value>`
  - survival log-rank significance
- `median_split_design`
  - survival panel currently uses a median split
- `stage_groups=<k>`
  - number of retained stage groups
- `p_value=<value>`
  - stage group-comparison p-value
- `cohort_specific_stage_encoding`
  - stage interpretation remains sensitive to dataset-specific encoding

These are compact machine-readable hints, not full prose conclusions.

## What The Platform Explicitly Does Not Mean

### Pooled patient hits do not automatically mean cross-cohort replication

Check:

- `Replication`
- `Patient Dataset Support`
- `contributing_patient_datasets`

### CCLE drug hits do not prove direct targeting

The CCLE panel is:

- target-score vs AUC association

It is not:

- direct target matching
- causal drug-response modeling
- subtype-adjusted pharmacogenomic inference

### DGIdb interaction coverage does not equal actionability

A gene can have:

- interaction support
- approved anti-neoplastic annotations

without that meaning:

- it is a breast-cancer therapeutic target in the selected context
- it is effective in the selected subtype
- it explains the correlation panel mechanistically

### Survival output is not an adjusted prognostic model

Current survival output is:

- median-split
- log-rank-based
- optionally simple Cox hazard ratio if event counts allow

It is not:

- a covariate-adjusted prognostic model
- a clinical-grade risk model

### Stage output is not a causal progression model

Current stage output is a nonparametric comparison of target-score distributions across retained stage groups.

It is useful descriptively, but it does not by itself establish directional disease progression biology.

## Practical Reading Order For Researchers

For most queries, the safest interpretation order is:

1. Read `warnings`.
2. Check `Patient Dataset Support`.
3. Interpret `Co-expressed Genes`.
4. Interpret `Correlated Pathways`.
5. Treat `CCLE Drug Sensitivity` as exploratory in vitro association.
6. Inspect `Survival`, `Stage`, and `DGIdb Interaction Coverage` only after reading their warnings and confidence labels.

## Bottom Line

The platform currently produces four kinds of outputs at the same time:

- primary biological association outputs
- provenance and support outputs
- confidence and warning outputs
- annotation and capability outputs

All four matter. The point of the current rebuild is not only to show ranked hits, but also to show how much trust those hits deserve under the current data and implementation.
