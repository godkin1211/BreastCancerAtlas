from __future__ import annotations

from pathlib import Path
import unittest


class FrontendNetworkShapeTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.source = (
            Path(__file__).resolve().parents[1]
            / "frontend"
            / "src"
            / "ExplorerApp.jsx"
        ).read_text(encoding="utf-8")

    def test_network_renderer_has_distinct_molecule_shapes(self) -> None:
        renderer_start = self.source.index("function NetworkNodeShape")
        renderer_end = self.source.index("const INTERACTION_NETWORK_SPECS")
        renderer = self.source[renderer_start:renderer_end]
        for svg_shape in ("<circle", "<rect", "<polygon"):
            self.assertIn(svg_shape, renderer)
        for node_type in ("mrna", "mirna", "lncrna", "other-rna", "protein"):
            self.assertIn(node_type, renderer)

    def test_network_edges_propagate_source_molecule_categories(self) -> None:
        expected = [
            "row.query_category",
            "row.related_category",
            "row.rna_category",
            "targetNodeType",
            "relatedNodeType",
            "Molecule node shapes",
            "Protein / TF / RBP",
        ]
        for text in expected:
            self.assertIn(text, self.source)

    def test_protein_rna_edges_do_not_treat_tf_category_as_a_dna_mechanism(self) -> None:
        classifier_start = self.source.index("const RNA_PROTEIN_EDGE_STYLE")
        classifier_end = self.source.index("function interactionEdgeStyle")
        classifier = self.source[classifier_start:classifier_end]
        self.assertNotIn("TF-DNA regulatory", classifier)
        self.assertIn("PAR-?CLIP", classifier)
        self.assertIn("RBP-RNA binding", classifier)
        self.assertIn("CLIP/RIP-supported binding", classifier)
        self.assertIn("Other protein-RNA evidence", classifier)
        self.assertIn("Protein category", self.source)
        self.assertIn("Evidence class", self.source)
        self.assertIn("Evidence detail", self.source)
        self.assertIn("A source protein category of TF is not treated as TF–DNA regulation here.", self.source)

    def test_tf_regulatory_network_is_a_separate_block(self) -> None:
        expected = [
            "function TfRegulatoryNetwork",
            "TF–DNA / TF–mRNA Regulatory Network",
            "Separate from protein–RNA binding",
            "TF proteins → query mRNA",
            "Query TF protein → target mRNAs",
            "ChIP-Atlas near-TSS binding",
            "KnockTF perturbation response",
            "ChIP-Atlas + KnockTF",
            "relationships.chip_atlas_regulators",
            "relationships.chip_atlas_targets",
            "relationships.knocktf_regulators",
            "relationships.knocktf_targets",
            "related-to-target",
            "target-to-related",
            "markerEnd",
            "showEdgeLabels: false",
        ]
        for text in expected:
            self.assertIn(text, self.source)

    def test_shared_tf_tables_are_separate_from_measured_similarity_and_preserve_direction(self) -> None:
        start = self.source.index("function SharedTFEvidence")
        end = self.source.index("function GeneSetSimilarityWorkspace")
        component = self.source[start:end]
        for text in ["Shared upstream TFs", "Shared downstream target genes", "matched_queries",
                     "insufficient_query_tfs", "payload.available", "ChIP-Atlas data",
                     "two distinct queries", "not proven regulation", "Total shared matches"]:
            self.assertIn(text, component)
        self.assertIn("<SharedTFEvidence payload={result.geneSet.shared_tf_evidence} />", self.source)
        self.assertIn("shared_tf_binding_pairs", self.source)
        self.assertIn('id={`evidence-shared-tf-${direction}`} tabIndex={-1}', self.source)
        self.assertIn("target.startsWith('shared-tf-')", self.source)

    def test_multiple_target_network_uses_source_specific_component(self) -> None:
        expected = [
            "function GeneSetInputInteractionWorkspace",
            "Interaction evidence by source",
            "<SourceInteractionNetwork targets={targets}",
            "target_resolution?.requested_items",
        ]
        for text in expected:
            self.assertIn(text, self.source)
        self.assertNotIn('title="Distance Map"', self.source)
        self.assertNotIn("function GeneSetDistancePlot", self.source)
        self.assertNotIn('title="Shared RNA-binding proteins"', self.source)

    def test_similar_features_are_directly_selectable_by_input_target(self) -> None:
        expected = [
            "Direct similarity to the input targets",
            "Shared by {similarFeatureSearch.minimum_shared_target_count || 2}+ input targets",
            "Similar to {item.target}",
            "Every candidate is compared directly with each input target.",
            "unsupervised groups and prototypes do not affect this ranking.",
            "best_matching_target",
            "selected_target_rho",
            "supporting_targets",
        ]
        for text in expected:
            self.assertIn(text, self.source)
        self.assertNotIn("Consensus similarity to each group", self.source)


if __name__ == "__main__":
    unittest.main()
