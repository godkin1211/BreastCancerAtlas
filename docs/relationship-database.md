# Relationship Database

`artifacts/relationships.duckdb` is a local DuckDB database for gene relationship lookup.

Build it with:

```bash
.venv/bin/python -m scripts.import_chip_atlas_targets
.venv/bin/python -m scripts.build_relationship_database
```

The database separates these concepts:

- patient subtype context: which genes are measured in each TCGA, METABRIC, or pooled subtype cohort
- pathway membership: source-level pathway-to-gene membership from `Full_Gene_List.csv`
- pathway activity context: subtype summaries of precomputed TCGA/METABRIC pathway score matrices
- STRING gene-gene evidence: source-level functional and physical protein association support mapped to gene symbols
- KnockTF TF-target evidence: source-level TF perturbation target support summarized by TF-target pair
- ChIP-Atlas binding evidence: positive ChIP binding support within hg38 TSS +/-5 kb windows for all antigens in the pinned Target Genes hg38 index (source class: TFs and others); no fixed breast-cancer panel restriction
- CCLE gene-drug activity: precomputed gene-expression versus PRISM Repurposing 20Q2 secondary-screen drug-AUC correlations across all retained breast cancer cell lines and heuristic molecular-subtype contexts
- RNA-RNA interaction evidence from RNAInter, ENCORI/starBase, and NPInter
- RNA-protein / protein-RNA interaction evidence from RNAInter, ENCORI/starBase, and NPInter
- protein-protein interaction evidence from STRING plus human IntAct experimental protein-protein rows
- OmniPath/CytoSig gene-by-cytokine consensus perturbation signatures
- DGIdb direct drug-interaction annotations are included in the API lookup response alongside relationship-database rows
- `therapeutic_strategy` in the API lookup response summarizes DGIdb interactions, CCLE drug sensitivity associations, and DepMap dependency evidence for frontend assembly

Important interpretation boundary:

- Pathway membership, STRING, KnockTF, and ChIP-Atlas are not breast-cancer-subtype-specific observations.
- ChIP-Atlas near-TSS binding is potential TF-target evidence; it does not establish activation, repression, or functional regulation. The source STRING column is excluded to avoid duplication.
- RNA-RNA, RNA-protein, protein-RNA, and IntAct protein-protein rows are source-level interaction evidence, not subtype-specific observations.
- The `_by_subtype` views only restrict rows to genes measured in the requested breast-cancer dataset/subtype context.
- Pathway activity summaries are cohort/subtype summaries of precomputed pathway score matrices.
- CCLE gene-drug activity is subtype-specific to the retained CCLE cell-line context, not patient tumors. The subtype labels are heuristic cell-line proxies.
- In CCLE activity rows, negative `r` means higher gene expression is associated with lower AUC and is interpreted as a sensitivity association. Positive `r` means higher expression is associated with higher AUC and is interpreted as a resistance association.
- CCLE activity rows require pairwise `n >= 3`. Use `support_tier`; `very_sparse` and `sparse` rows should be treated as exploratory.
- `therapeutic_strategy` is a convenience response block, not a treatment recommendation. It combines annotation support, in vitro drug-response association, and dependency evidence.
- CytoSig signature scores preserve the sign and magnitude of the composite response signature. They are generic human consensus evidence, not p-values, dose-response estimates, experiment-level observations, or breast-cancer-subtype-specific results.
- Patient expression and pathway correlations should still be computed per input gene and subtype at query time unless a capped top-k correlation cache is explicitly built later.

## Tables

- `patient_subtype_context`: `dataset`, `subtype`, `sample_count`, `gene_count`, `pathway_count`
- `patient_subtype_gene_presence`: gene-level availability and expression summaries per `dataset` and `subtype`
- `pathway_catalog`: pathway metadata from `Full_Gene_List.csv`
- `pathway_gene_membership`: one pathway-member gene row per source membership
- `patient_subtype_pathway_activity`: subtype-level summary statistics for pathway score matrices
- `ccle_cell_line_context`: retained CCLE breast cancer cell lines and heuristic subtype labels
- `ccle_subtype_context`: CCLE sample counts and coverage per subtype context
- `ccle_gene_presence`: gene-level CCLE expression availability and summary statistics per subtype context
- `ccle_drug_response_summary`: drug-level PRISM 20Q2 AUC availability and summary statistics per subtype context
- `ccle_gene_drug_activity`: one gene-drug correlation row per subtype context, including `r`, nominal `p_value`, gene-wise `fdr`, drug-wise/global FDR fields, pairwise `n`, and support tier
- `string_protein_info`: STRING protein IDs mapped to preferred gene names
- `string_gene_interactions`: one undirected gene pair per row, with STRING functional and physical scores
- `knocktf_tf_target_summary`: one TF-target pair per row, aggregated from `data/knockTF_data.csv`
- `chip_atlas_tf_target_summary`: one retained TF-target pair per row with source-average score, mean/max positive ChIP score, supporting/total experiment counts, TSS window, source URL, license, and download date
- `protein_gene_map`: TCGA protein feature mapping from `protein_zscores_TCGA.csv`
- `rna_rna_interactions`: one RNA/RNA gene-symbol pair aggregated from RNAInter, ENCORI/starBase, and NPInter
- `rna_protein_interactions`: one RNA/protein gene-symbol pair aggregated from RNAInter, ENCORI/starBase, and NPInter
- `intact_protein_interactions`: one human IntAct protein/protein gene-symbol pair, aggregated by pair
- `cytosig_cytokine_response`: non-zero CytoSig gene-by-cytokine signature scores, direction, provenance, context scope, and license metadata
- `relationship_metadata`: build manifest and row counts

## Views

- `gene_pathway_membership`: pathways that contain a query gene
- `gene_pathway_membership_by_subtype`: gene-to-pathway lookup restricted to measured genes and scored pathways in a dataset/subtype context
- `pathway_member_genes_by_subtype`: pathway-to-gene lookup restricted to measured genes and scored pathways in a dataset/subtype context
- `string_gene_neighbors`: directional STRING neighbor lookup
- `string_gene_neighbors_by_subtype`: directional STRING lookup restricted to measured genes in a dataset/subtype context
- `ccle_gene_drug_activity_by_gene`: drugs associated with a query gene's expression in a CCLE subtype context
- `ccle_gene_drug_activity_by_drug`: genes associated with a query drug's AUC in a CCLE subtype context
- `knocktf_regulators`: TFs that regulate a query target gene
- `knocktf_targets`: genes regulated by a query TF
- `knocktf_regulators_by_subtype`: regulator lookup restricted to measured genes in a dataset/subtype context
- `knocktf_targets_by_subtype`: target lookup restricted to measured genes in a dataset/subtype context
- `chip_atlas_regulators`: ChIP-Atlas TFs binding near a query target gene TSS
- `chip_atlas_targets`: genes with near-TSS binding evidence for a query TF
- `chip_atlas_regulators_by_subtype`: ChIP-Atlas regulator lookup restricted to measured genes in a dataset/subtype context
- `chip_atlas_targets_by_subtype`: ChIP-Atlas target lookup restricted to measured genes in a dataset/subtype context
- `rna_rna_neighbors`: directional RNA-RNA lookup for a query gene
- `rna_rna_interactions_by_subtype`: RNA-RNA lookup restricted to a measured patient RNA/gene context
- `rna_protein_interactions_by_subtype`: RNA/gene-to-protein lookup restricted to a measured patient RNA/gene context
- `protein_rna_interactions_by_subtype`: protein-to-RNA lookup restricted to the TCGA protein-expression context
- `protein_protein_neighbors`: directional protein-protein lookup combining STRING and IntAct evidence
- `protein_protein_interactions_by_subtype`: protein-protein lookup restricted to the TCGA protein-expression context

## Example Queries

Pathways containing `ESR1` in pooled LumA:

```sql
select pathway_name, source, member_count, mean_score, median_score
from gene_pathway_membership_by_subtype
where dataset = 'TCGA+METABRIC'
  and subtype = 'LumA'
  and query_gene = 'ESR1'
order by member_count asc, pathway_name
limit 20;
```

Measured member genes for a pathway in pooled LumA:

```sql
select member_gene, member_gene_valid_value_count, mean_score
from pathway_member_genes_by_subtype
where dataset = 'TCGA+METABRIC'
  and subtype = 'LumA'
  and pathway_name = 'ESR-mediated signaling'
order by member_gene
limit 20;
```

STRING neighbors for `ESR1` in pooled LumA:

```sql
select related_gene, combined_score, physical_combined_score, has_physical_support
from string_gene_neighbors_by_subtype
where dataset = 'TCGA+METABRIC'
  and subtype = 'LumA'
  and query_gene = 'ESR1'
order by combined_score desc nulls last, physical_combined_score desc nulls last
limit 20;
```

CCLE drugs whose AUC is negatively associated with `ERBB2` expression across all breast cancer cell lines:

```sql
select drug_name, r, p_value, fdr, n, support_tier, activity_interpretation
from ccle_gene_drug_activity_by_gene
where dataset = 'CCLE'
  and subtype = 'All'
  and query_gene = 'ERBB2'
  and direction = 'negative'
order by r asc
limit 20;
```

Genes whose expression is negatively associated with `neratinib` PRISM AUC across all breast cancer cell lines:

```sql
select gene_symbol, r, p_value, fdr_within_drug, n, support_tier
from ccle_gene_drug_activity_by_drug
where dataset = 'CCLE'
  and subtype = 'All'
  and query_drug = 'neratinib (PRISM:BRD-K85606544-001-09-1)'
order by r asc
limit 20;
```

TFs regulating `ERBB2` in pooled HER2:

```sql
select regulator_tf, evidence_count, experiment_count, best_corrected_p, best_rank
from knocktf_regulators_by_subtype
where dataset = 'TCGA+METABRIC'
  and subtype = 'HER2'
  and query_gene = 'ERBB2'
order by best_corrected_p asc nulls last, evidence_count desc
limit 20;
```

Targets regulated by `ESR1` in pooled LumA:

```sql
select regulated_gene, evidence_count, experiment_count, best_corrected_p, mean_log2fc
from knocktf_targets_by_subtype
where dataset = 'TCGA+METABRIC'
  and subtype = 'LumA'
  and query_gene = 'ESR1'
order by best_corrected_p asc nulls last, evidence_count desc
limit 20;
```

ChIP-Atlas targets with ESR1 binding near the TSS in pooled LumA:

```sql
select regulated_gene, supporting_experiment_count,
       mean_positive_binding_score, max_binding_score
from chip_atlas_targets_by_subtype
where dataset = 'TCGA+METABRIC'
  and subtype = 'LumA'
  and query_gene = 'ESR1'
order by supporting_experiment_count desc, max_binding_score desc
limit 20;
```
