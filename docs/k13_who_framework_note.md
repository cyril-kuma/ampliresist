# WHO-aligned PfK13 interpretation framework

This note sets out how ampliresist interprets *P. falciparum kelch13* (`PfK13`, `kelch13`, `PF3D7_1343700`) variants from DRAG1 amplicon data. It applies to any Pf-positive sample: blood, dried blood spots or mosquito extracts. It explains `assets/resources/k13_who_artemisinin_partial_resistance_markers.csv` in words, and can be cited in Methods or supplementary material.

## Sources and date checked

The framework is based on the WHO artemisinin partial-resistance Q&A and the WHO compendium of molecular markers for antimalarial drug resistance. Both were checked on 2026-06-26.

- WHO artemisinin partial-resistance guidance: https://www.who.int/news-room/questions-and-answers/item/artemisinin-resistance
- WHO compendium of molecular markers for antimalarial drug resistance: https://www.who.int/tools/compendium-of-molecular-markers-for-antimalarial-drug-resistance

## Interpretation principle

A non-synonymous *kelch13* variant is not automatically an artemisinin partial-resistance marker. Each detected *kelch13* amino-acid change is classified into one of four reporting categories:

1. `validated`: a WHO validated PfK13 marker of artemisinin partial resistance.
2. `candidate_or_associated`: a WHO candidate or associated PfK13 marker.
3. `unestablished`: a non-synonymous variant not currently classified by WHO as validated, candidate, or associated.
4. `not_interpretable`: a low-depth, mixed/heterozygous-pattern, low-complexity artefact, control-contaminated, or otherwise non-confident call.

Only confident sample calls in categories `validated` or `candidate_or_associated` should count towards the number of Pf-positive samples with a WHO-classified artemisinin partial-resistance marker. Positive controls (for example KH2, which carries C580Y) check that the assay works; they are never counted in field frequencies.

## WHO-classified PfK13 markers in the bundled catalogue

The bundled marker file lists the following WHO validated markers:

F446I, N458Y, C469Y, M476I, Y493H, R539T, I543T, P553L, R561H, P574L, C580Y, R622I, and A675V.

It lists the following candidate or associated markers:

P441L, G449A, C469F, A481V, R515K, P527H, N537I, N537D, G538V, and V568G.

Recheck the marker list against WHO before publishing results, because WHO classifications can change as new clinical, in vitro, and genetic evidence accumulates.

## Reporting language

Preferred wording:

"A specimen was classified as having a WHO-classified *kelch13* artemisinin partial-resistance marker only when a WHO validated or candidate/associated PfK13 amino-acid change was confidently called at the pre-specified coverage threshold and passed control and artefact review."

Avoid:

"All non-synonymous *kelch13* variants were counted as artemisinin resistance."

"These samples (or mosquitoes) carried artemisinin-resistant malaria."

"Absence of a *kelch13* marker proves artemisinin resistance is absent from the study sites."

## Quality-control requirements

*kelch13* calls must pass the same conservative rules as the rest of the marker panel. Do not count a sample call as a resistance marker if it is below the depth threshold, appears in the negative control, appears at a similar allele fraction in most samples of the run, or conflicts with the expected positive-control result.

Pilot data showed why. In one run the KH2 positive control gave a clean high-depth C580Y call, while every field sample and the negative control showed C580Y at about 50%. Read-level checks later traced that signal to DNA shared across the whole flowcell, not to the samples' own parasites. A signal shared by all samples and the negative control is run background, not a genotype.
