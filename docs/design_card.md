# Design card: mycelix (assembly)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| metamdbg | 0.364 | 0.667 |
| metaflye | 0.283 | 0.417 |
| metaspades | 0.575 | 0.750 |
| myloasm | 0.346 | 0.750 |
| megahit | 0.933 | 1.000 |

megahit explains the largest share of this tool's components alone (1.000).

## Outside the library

RUS is 0.000: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 2 unmapped items as explained gives RUS 0.000; counting them as unexplained gives 0.188.

The reference tools score 0.125 to 0.533 against each other; this tool is below that range. Leave-one-out RUS of each reference, scored against the other references: metamdbg 0.528, metaflye 0.429, metaspades 0.533, myloasm 0.398, megahit 0.125. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.000, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Every component is explained by at least one reference tool.

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| graph_model | Unitig-end adjacency uses matching pairs of endpoint hashes without full string verification and restricts candidate destinations to a prefix of oversized endpoint groups, potentially producing asymmetric links. | No family/method fits this candidate-restricting adjacency construction choice. It changes which links are considered, so scope rule 4 prevents treating the restriction solely as an index optimization; the numeric cap itself is not a component. The overall de Bruijn model is mapped separately, and this is not explicit overlap detection between reads. |
| graph_simplification | An absolute mean-coverage criterion independently deletes eligible unitigs, including unitigs outside the length range of the local-relative criterion. | No family/method fits absolute-coverage pruning of assembled unitigs. local_relative_coverage_pruning explicitly requires comparison with neighbors rather than a global threshold; solid_kmer_filtering concerns k-mer admission before or during graph construction. This records the independent absolute criterion in the shared pruning routine, not another instance of its mapped relative criterion or a separate numeric parameter. |

Slots in which the mapping found no component: sequence_overlap_detection, coverage_model, strain_and_variant_handling, consensus_and_polishing, scaffolding.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 176 anchors checked against the source.
- Mapper: gpt-6-astra, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 cc7de9fb3df4.
- Reference library: assembly_sota_v1 (metamdbg, metaflye, metaspades, myloasm, megahit).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
