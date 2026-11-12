# Design card: palisade (msa)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| muscle | 0.726 | 0.643 |
| famsa | 0.338 | 0.357 |
| mafft | 0.694 | 0.857 |
| clustalo | 0.417 | 0.500 |
| kalign | 0.423 | 0.429 |

mafft explains the largest share of this tool's components alone (0.857).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 2 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.125.

The reference tools score 0.083 to 0.357 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: muscle 0.083, famsa 0.321, mafft 0.333, clustalo 0.357, kalign 0.250. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| iterative_refinement | Default tree-based refinement realigns each proper internal subtree against its complement and unconditionally replaces the current alignment. | No method fits literally: bipartition_realignment/tree_edge_cut matches the partition, but its parent method requires keeping the result if the score improves, whereas replacement here is unconditional and no whole-alignment score comparison occurs. A method-level mismatch cannot be repaired with an unlisted variant. |
| iterative_refinement | For at least 16 input sequences by default, random bipartitions are realigned against fixed posterior scores and each nontrivial result unconditionally replaces the current alignment while time remains. | No method fits literally: bipartition_realignment/random_cut matches the partition choice but requires score-improvement acceptance, which is absent. Neither genetic_algorithm nor simulated_annealing describes these unconditional random profile realignments. |

Slots in which the mapping found no component: iterative_refinement, auxiliary_evidence.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 140 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 0f6b59f18406.
- Reference library: msa_sota_v1 (muscle, famsa, mafft, clustalo, kalign).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
