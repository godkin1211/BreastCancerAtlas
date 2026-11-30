# Research data (not included in Git)

This directory is intentionally empty of research datasets in the source
repository. Only this guide and the non-patient gene-symbol seed configuration
`analysis_cache_targets.json` are tracked. Do not use `git add -f` to upload
clinical records, matrices, upstream downloads, or generated data.

## Runtime snapshot

The application needs a coherent set of files under `data/` and `artifacts/`.
The complete runtime inventory is
[deploy/runtime-files.json](../deploy/runtime-files.json); paths in that file
are relative to the repository root. Some inputs remain CSV/TSV even when the
cohort matrices are supplied as Parquet.

Provision an authorized snapshot through the project maintainers and retain its
provenance/checksum files. The public code repository does not grant permission
to redistribute upstream datasets or supply a download link for a complete
snapshot. See the [root README](../README.md) for configuration and validation.

## Source families and implementation

| Layer | Inputs used by the implementation | Relevant code |
| --- | --- | --- |
| Patient cohorts | TCGA and METABRIC expression, clinical endpoints, pathway scores, and TCGA proteomics | `app/services/data_loader.py`, `app/core/config.py` |
| Cell lines | CCLE expression, PRISM AUC and metadata, and separate DepMap dependency layers | `scripts/import_20260820_bundle.py` |
| Mutation filters | TP53 mutation events and harmonized consequences | `scripts/import_tp53_mutations.py` |
| Interaction and pathway evidence | Local STRING, IntAct, RNAInter, ENCORI, NPInter, KnockTF, DGIdb-derived, and pathway exports | `scripts/build_relationship_database.py` |
| Shared binding evidence | ChIP-Atlas hg38 Target Genes, near-TSS experimental binding | `scripts/import_chip_atlas_targets.py`, `scripts/expand_chip_atlas_targets.py`, `scripts/install_expanded_chip_atlas.py` |
| Cytokine signatures | Local OmniPath/CytoSig consensus signature matrix | `app/services/relationships.py` |
| Approval annotations | Drugs@FDA snapshot and normalized name/ingredient matching | `scripts/import_fda_drugsatfda.py` |

The static [dataset manifest](../semantic/dataset_manifest.json) describes the
software's source context. It is not evidence that a particular source snapshot
has been installed. The API builds its runtime manifest from the actual local
catalog. Paths and sample counts in generated manifests may be specific to the
local data environment, so these manifests are not committed.

## Reconstruction limits

- Raw local filenames and expected layouts are defined in
  [app/core/config.py](../app/core/config.py) and the import scripts. Arbitrary
  current exports from the same upstream providers are not drop-in replacements.
- The `20260820` importer expects the particular three-part source bundle and
  validates its inventory. Those ZIP archives are not supplied here.
- Importers do not retrieve every source automatically. Retain the original
  input files, exact source versions, download dates, access terms, and checksums.
- Some legacy exports lack exact upstream release or study/profile identifiers.
  A local export date does not fill that provenance gap. In particular, do not
  infer original pathway-scoring software or upstream cohort releases merely
  from the local precomputed matrices.
- The small cache seed file specifies symbols to prioritize; it cannot recreate
  a cohort or replace the missing expression and clinical matrices.
- All-feature survival precomputation requires the cohort inputs and uses the
  same analysis code as on-demand queries. Its SQLite results are rebuildable
  runtime outputs, not repository source files.

For a manuscript rerun, preserve the code commit, the complete data snapshot,
its checksums, query parameters, and exported evidence together. Source-only
tests use synthetic fixtures and do not verify manuscript cohort results.
