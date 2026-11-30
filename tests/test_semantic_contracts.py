from __future__ import annotations

import json
import unittest
from pathlib import Path

from app.api.schemas import (
    BrowseSubtypeResponse,
    CorrelationResponse,
    CorrelationScatterResponse,
    DruggabilityResponse,
    DrugSensitivityResponse,
    RelationshipLookupResponse,
    StageResponse,
    SurvivalResponse,
    TargetExpressionOverviewResponse,
)


class SemanticContractTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.schema_dir = Path(__file__).resolve().parents[1] / "semantic" / "schema"

    def test_response_schema_required_fields_cover_pydantic_contracts(self) -> None:
        contracts = {
            "correlation_response": CorrelationResponse,
            "correlation_scatter_response": CorrelationScatterResponse,
            "target_expression_overview_response": TargetExpressionOverviewResponse,
            "drug_sensitivity_response": DrugSensitivityResponse,
            "survival_response": SurvivalResponse,
            "stage_response": StageResponse,
            "druggability_response": DruggabilityResponse,
            "relationship_lookup_response": RelationshipLookupResponse,
            "browse_subtype_response": BrowseSubtypeResponse,
        }

        for name, model in contracts.items():
            with self.subTest(schema=name):
                semantic = json.loads((self.schema_dir / f"{name}.json").read_text(encoding="utf-8"))
                pydantic_schema = model.model_json_schema()
                pydantic_required = set(pydantic_schema.get("required", []))
                pydantic_fields = set(pydantic_schema.get("properties", []))
                semantic_required = set(semantic.get("required", []))
                self.assertTrue(
                    pydantic_required.issubset(semantic_required),
                    sorted(pydantic_required - semantic_required),
                )
                self.assertTrue(
                    semantic_required.issubset(pydantic_fields),
                    sorted(semantic_required - pydantic_fields),
                )

    def test_static_manifest_lists_every_response_contract(self) -> None:
        manifest_path = self.schema_dir.parent / "dataset_manifest.json"
        manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
        listed = set(manifest["semantic_contracts"])
        response_schemas = {path.stem for path in self.schema_dir.glob("*_response.json")}
        self.assertTrue(response_schemas.issubset(listed), sorted(response_schemas - listed))


if __name__ == "__main__":
    unittest.main()
