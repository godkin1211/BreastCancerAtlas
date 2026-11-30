from __future__ import annotations

from dataclasses import dataclass, field
import pandas as pd


@dataclass(slots=True)
class PatientDataset:
    name: str
    expression: pd.DataFrame
    pathways: pd.DataFrame
    clinical: pd.DataFrame
    proteomics: pd.DataFrame = field(default_factory=pd.DataFrame)
    protein_pathways: pd.DataFrame = field(default_factory=pd.DataFrame)


@dataclass(slots=True)
class CellLineCatalog:
    expression: pd.DataFrame
    drug_sensitivity: pd.DataFrame
    metadata: pd.DataFrame
    dependency_scores: pd.DataFrame = field(default_factory=pd.DataFrame)
    dependency_metadata: pd.DataFrame = field(default_factory=pd.DataFrame)


@dataclass(slots=True)
class RuntimeCatalog:
    patients: dict[str, PatientDataset]
    cell_lines: CellLineCatalog
    interactions: pd.DataFrame
    gene_catalog: pd.DataFrame
    pathway_catalog: pd.DataFrame
    pathway_gene_map: dict[str, list[str]]
    protein_gene_map: pd.DataFrame
    gene_to_drugs: dict[str, list[dict[str, str]]]
    dataset_manifest: dict
    drug_metadata: pd.DataFrame = field(default_factory=pd.DataFrame)
    fda_drug_approvals: pd.DataFrame = field(default_factory=pd.DataFrame)
    breast_cancer_drug_markers: set[str] = field(default_factory=set)
    mutation_features: list[str] = field(default_factory=list)
    mutation_catalog: list[dict] = field(default_factory=list)

    def dataset_names(self) -> list[str]:
        return sorted(self.patients.keys())
