# Bonus: Biolink and Translator

## Final genes and saved queries

The six genes actually queried were selected before opening the Translator results. All six were higher in FSHD in the [primary Step 3 Track B table](../results/step3_de/track_b/primary/de_FSHD_vs_Control.csv.gz), which compares 30 FSHD biopsies with 9 controls using `~ batch + sex + condition` (inferred sex). Each was significant at adjusted p < 0.05 in all nine diagnosis fits and all six histology contrasts, including the site-adjusted tests. The table gives the primary estimates.

| Gene | Primary log2FC | Primary adjusted p | Why query this gene? |
|---|---:|---:|---|
| ZSCAN4 | +3.79877 | 0.00080645 | DUX4-responsive transcript, used to look for evidence on the DUX4 expression signature. |
| TNC | +3.11833 | 6.08958e-05 | Matrix gene associated with injury and repair, used to look for links between tissue remodeling and inflammatory responses. |
| SPP1 | +4.87884 | 9.33758e-05 | Macrophage-associated transcript, used to look for evidence on the inflammatory component of the biopsy signal. |
| COMP | +7.5198 | 1.47236e-09 | Extracellular matrix gene highlighted by Wang et al. (Figure 5), with a large increase in the primary fit. |
| POSTN | +2.52521 | 0.00235798 | Repair-associated matrix gene, used to look for evidence on tissue remodeling. |
| LOXL2 | +1.47653 | 0.0023368 | Collagen cross-linking enzyme, used to check whether the evidence concerns RNA abundance or enzyme activity. |

All six gene Smart Queries used “What chemicals may decrease the activity of a gene?” because the genes were higher in FSHD. The 13 queries were saved on 7 December 2026 in [FSHD_practical_Translator](https://ui.transltr.io/projects/3952). Counts were recorded once the interface showed “All Results Shown · 100% Loaded”.

The [FSHD disease Smart Query](https://ui.transltr.io/results?bD1GYWNpb3NjYXB1bG9odW1lcmFsIE11c2N1bGFyIER5c3Ryb3BoeSZpPU1PTkRPOjAwMDEzNDcmdD0w&q=c0f0fb3a-a619-4aef-994c-3435b076d5c3) returned **381 entities**.

| Gene | Gene Smart Query (entities) | Pathfinder to FSHD (result groups) |
|---|---:|---:|
| ZSCAN4 | [393](https://ui.transltr.io/results?bD1aU0NBTjQgKEh1bWFuKSZpPU5DQklHZW5lOjIwMTUxNiZ0PTI&q=04cf39c2-f920-43fb-8387-393c582ab7be) | [43](https://ui.transltr.io/results?bG9uZT1aU0NBTjQgKEh1bWFuKSZsdHdvPUZhY2lvc2NhcHVsb2h1bWVyYWwgTXVzY3VsYXIgRHlzdHJvcGh5JmlvbmU9TkNCSUdlbmU6MjAxNTE2Jml0d289TU9ORE86MDAwMTM0NyZ0PXA&q=38fa23a4-b71f-4d68-81ab-618290975653) |
| TNC | [495](https://ui.transltr.io/results?bD1UTkMgKEh1bWFuKSZpPU5DQklHZW5lOjMzNzEmdD0y&q=f5447db5-cf97-40e2-8525-078fdfdbb566) | [39](https://ui.transltr.io/results?bG9uZT1UTkMgKEh1bWFuKSZsdHdvPUZhY2lvc2NhcHVsb2h1bWVyYWwgTXVzY3VsYXIgRHlzdHJvcGh5JmlvbmU9TkNCSUdlbmU6MzM3MSZpdHdvPU1PTkRPOjAwMDEzNDcmdD1w&q=b13554c2-3a94-46c1-b441-feecbf3ce646) |
| SPP1 | [495](https://ui.transltr.io/results?bD1TUFAxIChIdW1hbikmaT1OQ0JJR2VuZTo2Njk2JnQ9Mg&q=ea6cb2e3-4b04-4687-8e27-ec6ff3831123) | [62](https://ui.transltr.io/results?bG9uZT1TUFAxIChIdW1hbikmbHR3bz1GYWNpb3NjYXB1bG9odW1lcmFsIE11c2N1bGFyIER5c3Ryb3BoeSZpb25lPU5DQklHZW5lOjY2OTYmaXR3bz1NT05ETzowMDAxMzQ3JnQ9cA&q=cb65bc07-6f48-4f24-a86d-4b2e84433c6f) |
| COMP | [497](https://ui.transltr.io/results?bD1DT01QIChIdW1hbikmaT1OQ0JJR2VuZToxMzExJnQ9Mg&q=e382785a-4d0d-4c65-9c6c-de92cfb100b6) | [44](https://ui.transltr.io/results?bG9uZT1DT01QIChIdW1hbikmbHR3bz1GYWNpb3NjYXB1bG9odW1lcmFsIE11c2N1bGFyIER5c3Ryb3BoeSZpb25lPU5DQklHZW5lOjEzMTEmaXR3bz1NT05ETzowMDAxMzQ3JnQ9cA&q=b77bcb62-61d0-4247-b276-4992b4956857) |
| POSTN | [495](https://ui.transltr.io/results?bD1QT1NUTiAoSHVtYW4pJmk9TkNCSUdlbmU6MTA2MzEmdD0y&q=644e3ddf-5ae4-41cc-b706-89ef3b899ff5) | [42](https://ui.transltr.io/results?bG9uZT1QT1NUTiAoSHVtYW4pJmx0d289RmFjaW9zY2FwdWxvaHVtZXJhbCBNdXNjdWxhciBEeXN0cm9waHkmaW9uZT1OQ0JJR2VuZToxMDYzMSZpdHdvPU1PTkRPOjAwMDEzNDcmdD1w&q=21ce8d15-7dbf-4bbd-9a92-3903a059cb6c) |
| LOXL2 | [495](https://ui.transltr.io/results?bD1MT1hMMiAoSHVtYW4pJmk9TkNCSUdlbmU6NDAxNyZ0PTI&q=905d4772-3db7-457c-913d-56ba46fcecd4) | [35](https://ui.transltr.io/results?bG9uZT1MT1hMMiAoSHVtYW4pJmx0d289RmFjaW9zY2FwdWxvaHVtZXJhbCBNdXNjdWxhciBEeXN0cm9waHkmaW9uZT1OQ0JJR2VuZTo0MDE3Jml0d289TU9ORE86MDAwMTM0NyZ0PXA&q=e4db68cf-a2aa-4bbf-988c-fb6f52daa471) |

Translator results are hypotheses for research. The direction of a gene Smart Query follows the measured RNA change in the biopsy. An edge in the knowledge graph requires checking the source and what it measured. Translator is a research tool and its results are not medical advice.

## Evidence audit of the six Pathfinders

I opened the first path in the highest-ranked group for each gene and checked its first, gene-specific edge and the cited study context. The sequences below show the order of traversal. Each edge has its own direction and evidence. The Smart Queries above remain in the query log.

| Gene and opened panel | First path | Displayed claim | Source | Evidence assessment |
|---|---|---|---|---|
| [ZSCAN4](https://ui.transltr.io/results/ed7de262/path/ce1f243e/evidence/2a7956a6?bG9uZT1aU0NBTjQgKEh1bWFuKSZsdHdvPUZhY2lvc2NhcHVsb2h1bWVyYWwgTXVzY3VsYXIgRHlzdHJvcGh5JmlvbmU9TkNCSUdlbmU6MjAxNTE2Jml0d289TU9ORE86MDAwMTM0NyZ0PXA=&q=38fa23a4-b71f-4d68-81ab-618290975653&pkey=1&ceids=2a7956a6%2C6a753bac%7C2a980374%2Cdcb1019e%2Ca8029872%7C262b83b8%2C46fd7863%2C12a5e9a1) | ZSCAN4 · DUX4-like protein 2 · DUX4C · DUX4 · FSHD | ZSCAN4 increases activity or abundance of DUX4-like protein 2 | Text Mining Targeted Association API ([PMC5936065](https://pmc.ncbi.nlm.nih.gov/articles/PMC5936065/)) | Direction and entity mismatch. The study varied DUX4-FL and measured ZSCAN4 as a target. It did not test ZSCAN4 as a regulator of DUX4-like protein 2. |
| [TNC](https://ui.transltr.io/results/51f6fd48/path/26e1eca9/evidence/14973e43?bG9uZT1UTkMgKEh1bWFuKSZsdHdvPUZhY2lvc2NhcHVsb2h1bWVyYWwgTXVzY3VsYXIgRHlzdHJvcGh5JmlvbmU9TkNCSUdlbmU6MzM3MSZpdHdvPU1PTkRPOjAwMDEzNDcmdD1w=&q=b13554c2-3a94-46c1-b441-feecbf3ce646&pkey=1) | TNC · GATA2 · SRSF9 · DUX4 · FSHD | TNC physically interacts with GATA2 | IntAct ([38884001](https://pubmed.ncbi.nlm.nih.gov/38884001/)) | The source maps protein associations using affinity enrichment and mass spectrometry in an adipocyte study. This assay can recover complexes. Direct binding and relevance to TNC induction in FSHD muscle remain unresolved. |
| [SPP1](https://ui.transltr.io/results/42ec2a49/path/4b983759/evidence/5ae1a990?bG9uZT1TUFAxIChIdW1hbikmbHR3bz1GYWNpb3NjYXB1bG9odW1lcmFsIE11c2N1bGFyIER5c3Ryb3BoeSZpb25lPU5DQklHZW5lOjY2OTYmaXR3bz1NT05ETzowMDAxMzQ3JnQ9cA=&q=cb65bc07-6f48-4f24-a86d-4b2e84433c6f&pkey=1&ceids=5ae1a990%2C7a85d5ab) | SPP1 · oxalic acid · HDAC2 · DUX4 · FSHD | Oxalic acid increases SPP1 expression | CTD ([37414240](https://pubmed.ncbi.nlm.nih.gov/37414240/), [24145091](https://pubmed.ncbi.nlm.nih.gov/24145091/)) | The citations concern calcium oxalate kidney-stone models. The displayed direction is oxalic acid to SPP1. Whether SPP1 reflects macrophage abundance or activation in the biopsies remains open. |
| [COMP](https://ui.transltr.io/results/91c4fc84/path/d4a5223e/evidence/e67144b8?bG9uZT1DT01QIChIdW1hbikmbHR3bz1GYWNpb3NjYXB1bG9odW1lcmFsIE11c2N1bGFyIER5c3Ryb3BoeSZpb25lPU5DQklHZW5lOjEzMTEmaXR3bz1NT05ETzowMDAxMzQ3JnQ9cA=&q=b77bcb62-61d0-4247-b276-4992b4956857&pkey=1) | COMP · OTX1 · Pol II cis-regulatory DNA binding · DUX4 · FSHD | COMP physically interacts with OTX1 | IntAct ([32296183](https://pubmed.ncbi.nlm.nih.gov/32296183/), [31515488](https://pubmed.ncbi.nlm.nih.gov/31515488/), [25416956](https://pubmed.ncbi.nlm.nih.gov/25416956/)) | The citations are interactome screens. The path joins OTX1 and DUX4 through a shared DNA-binding activity term. That join provides no regulatory direction and leaves COMP’s role in FSHD matrix remodelling unresolved. |
| [POSTN](https://ui.transltr.io/results/51f6fd48/path/9987a9ac/evidence/2cf975cd?bG9uZT1QT1NUTiAoSHVtYW4pJmx0d289RmFjaW9zY2FwdWxvaHVtZXJhbCBNdXNjdWxhciBEeXN0cm9waHkmaW9uZT1OQ0JJR2VuZToxMDYzMSZpdHdvPU1PTkRPOjAwMDEzNDcmdD1w=&q=21ce8d15-7dbf-4bbd-9a92-3903a059cb6c&pkey=1) | POSTN · YY1 · MYBBP1A · DUX4 · FSHD | YY1 downregulates POSTN expression | SIGNOR 3.0 ([21839814](https://pubmed.ncbi.nlm.nih.gov/21839814/)) | The paper supports YY1 repression of the human POSTN promoter in its experimental system. YY1 mediation and the source of higher POSTN RNA in FSHD muscle remain open. |
| [LOXL2](https://ui.transltr.io/results/5293bc5f/path/6bb53c73/evidence/1d28bc42?bG9uZT1MT1hMMiAoSHVtYW4pJmx0d289RmFjaW9zY2FwdWxvaHVtZXJhbCBNdXNjdWxhciBEeXN0cm9waHkmaW9uZT1OQ0JJR2VuZTo0MDE3Jml0d289TU9ORE86MDAwMTM0NyZ0PXA=&q=e4db68cf-a2aa-4bbf-988c-fb6f52daa471&pkey=1&ceids=262b83b8%2C46fd7863%2C12a5e9a1) | LOXL2 · PKM · DUX4C · DUX4 · FSHD | LOXL2 physically interacts with PKM | IntAct ([31911079](https://pubmed.ncbi.nlm.nih.gov/31911079/)) | The citation is from an alveolar rhabdomyosarcoma study of catalysis-independent LOXL2 functions. The interaction does not measure collagen cross-linking activity in FSHD muscle. |

**[Shared terminal statement](https://ui.transltr.io/results/ed7de262/path/ce1f243e/evidence/205175c8?bG9uZT1aU0NBTjQgKEh1bWFuKSZsdHdvPUZhY2lvc2NhcHVsb2h1bWVyYWwgTXVzY3VsYXIgRHlzdHJvcGh5JmlvbmU9TkNCSUdlbmU6MjAxNTE2Jml0d289TU9ORE86MDAwMTM0NyZ0PXA=&q=38fa23a4-b71f-4d68-81ab-618290975653&pkey=1&ceids=2a7956a6%2C6a753bac%7C2a980374%2Cdcb1019e%2Ca8029872%7C262b83b8%2C46fd7863%2C12a5e9a1).** DUX4 (`NCBIGene:100288687`, `biolink:Gene`) [`biolink:affects`](https://biolink.github.io/biolink-model/affects/) facioscapulohumeral muscular dystrophy (`MONDO:0001347`, `biolink:Disease`). The opened panel reported no separate qualifiers. Semantic Medline Database supplied a literature-inferred assertion citing PMIDs [22053214](https://pubmed.ncbi.nlm.nih.gov/22053214/), [22718021](https://pubmed.ncbi.nlm.nih.gov/22718021/), [25564732](https://pubmed.ncbi.nlm.nih.gov/25564732/) and [29899111](https://pubmed.ncbi.nlm.nih.gov/29899111/).

All six first paths reuse the same DUX4–FSHD terminal connection. That connection supplies no independent replication of the gene-specific edges. The ZSCAN4 citation fits a downstream DUX4 target, consistent with the biopsy interpretation. The other paths cite different tissues, model systems or shared annotations. The biopsy differences could reflect cell abundance, per-cell RNA, or both. Testing a mechanism requires a matched tissue and the appropriate endpoint, such as LOXL2 catalytic activity.

## Initial candidate screen

The initial screen nominated RUNX1 (View A) and SOX11 (View B). The [saved screening output](../results/bonus/translator/selection.txt) documents that exploratory stage. The final queries used the six genes listed above.

Fixed on 24 Nov 2026, before the selection script was run. Applied by `scripts/bonus_select_genes.py`, which writes to `results/bonus/translator/`. The reference lists are data: they sit in the git-ignored `data/raw/bonus_lists/`. Their sources, versions, retrieval method and SHA-256 are tracked in `bonus_lists/sources.tsv` and `bonus_lists/SHA256SUMS`, and `bonus_lists/README.md` explains how to get them again.

This is exploratory, for the bonus. No comparison of biopsies taken at a single time can show what causes DUX4 expression.

### Two views, both from `results/step3_de/track_b/`

**View A: FSHD differential expression that tracks the DUX4-target score.**

- Primary FSHD vs control, `~ batch + sex + condition`, n = 39 (`primary/de_FSHD_vs_Control.csv.gz`).
- Eligible genes meet all of the following:
  - padj < 0.05 and |log2FC| ≥ 1;
  - robust: same sign and ≥ 50% of |log2FC| in the five planned sensitivities and in Rochester-only (`robustness.csv.gz`, `robust_with_rochester`);
  - the same sign and padj < 0.05 in the score model, so the gene follows the DUX4-target score within FSHD.
- Rochester is in the gate because its effects do not depend on Cook's replacement. Of the 2,577 primary-significant genes, 2,436 keep their direction and at least half their effect with Cook's replacement, and 2,440 without it (`results/step3_de/track_b/summary.txt`).

**View B: regulatory genes associated with the DUX4-target score within FSHD.**

- Fitted on FSHD biopsies only, `~ batch + sex + score`, n = 30 (`score/de_score_slope.csv.gz`).
- Eligible genes meet all of the following:
  - padj < 0.05;
  - |log2FC across the G1→G4 score span| ≥ 1, where the span is frozen at 14.98423 (from the G1 median 0.35207 to the G4 median 15.33630);
  - robust (`score_robustness.csv.gz`, `robust_b`): same sign and ≥ 50% of the slope without sex, with all 34 FSHD biopsies, without 32-0006 and without 01-0025; and the same sign as G4 vs G1.
- The four genes used to build the score are excluded from selection. For any other gene, an association with the score measures co-expression with the DUX4-target signature. These cross-sectional biopsies cannot tell whether such a gene acts upstream of DUX4 or responds downstream. DUX4 itself induces MBD3L proteins, which relieve NuRD silencing.

### Exclusions, both views

- Not on chr1–22.
- Not protein-coding (GENCODE v24 `gene_type`).
- One of the 4 group biomarkers: LEUTX, KHDC1L, PRAMEF2, TRIM43.
- **Immediate early genes:** Tullai et al. 2007, NHLBI ESBL copy, 46 symbols, a screen derived from growth-factor-stimulated T98G cells. Matched in upper case, with CCN1 = CYR61 and CCN2 = CTGF (the GENCODE v24 names).
- **Composition genes:**
  - haemoglobins: HBA1, HBA2, HBB, HBD, HBE1, HBG1, HBG2, HBM, HBQ1, HBZ;
  - every `HLA-` symbol;
  - adipocyte genes: ADIPOQ, LEP, PLIN1, PLIN4, CIDEA, CIDEC, FABP4;
  - neutrophil genes: S100A8, S100A9, S100A12, FCGR3B, CXCR1, CXCR2, CSF3R, ELANE, MPO, CAMP, LTF;
  - features with a GENCODE immunoglobulin gene type are excluded by the protein-coding filter (`gene_type == "protein_coding"`).
- **View B pick only:** the 213 robust DUX4-induced genes of Yao et al. 2014, Supplementary Table S1. Each row is mapped to at most one count feature:
  - by Ensembl ID without version (136 rows);
  - otherwise by symbol, only if the symbol names exactly one feature not already assigned (6 rows, including DUXA and three PRAMEF genes). Ambiguous symbols are dropped, not chosen.

  Of the rest, 2 rows name a feature already assigned and 69 are absent from the 27,506 deposited features; whether those IDs exist elsewhere in GENCODE v24 was not checked. The mapping, with the count feature of each symbol match, is in `results/bonus/translator/yao2014_matching.csv`. These genes are flagged in the tables, not hidden.

### Functional filters

1. **Transcription factors:** Lambert et al. 2018, TF names v1.01, 1,639 symbols.
2. **Chromatin regulators:** EpiFactors v2.1, all entries except those whose only functions are RNA modification (with or without scaffold; 84 entries) or protein modification of non-histone proteins (4 entries). That leaves 713 of 801.
3. **Muscle regeneration:** GO:0043403, human annotations, descendants through `is_a` and `part_of` (QuickGO, 45 annotations).
4. **Known DUX4 regulators, reported in both views and never selected (enforced by the script):** SMCHD1, DNMT3B, LRIF1, CHD4, HDAC2, MTA2, MBD2, RBBP4, CHAF1A, CHAF1B, MBD3L2, MAPK14, MAPK11.

Symbols that match no gene in the annotation are counted and reported.

### Ranking, influence check, choice

- **Ranking** within each pool: padj, then |Wald statistic| (higher first), then gene ID.
- **Influence, view A:** refit the primary model without the biopsy that has the largest Cook's distance for the gene. If the gene loses its sign or more than 50% of its |log2FC|, skip it, log the skip, and take the next gene.
- **Influence, view B:** covered by its robustness checks.
- **View A gene:** the first gene that passes, taken from the regeneration pool (3), then the transcription-factor and chromatin pool (1 ∪ 2), then all eligible genes.
- **View B gene:** the first gene from the chromatin pool (2), then the transcription-factor pool (1). If none passes, report "none" and do not relax the rule.
- **Reported:**
  - the top 10 of every pool, with the reason for each skip;
  - the known DUX4 regulators in both views;
  - for the chosen genes: their results in every Track B fit (`selected_genes_across_fits.csv`) and their normalised counts per biopsy (`normalised_counts_selected.csv`, `counts_<gene>.png`, by group, colour = batch, shape = sex).

### Exploration: does the top move between runs?

This section is for looking, not choosing; it does not change the two designated genes. For each run, the script takes that run's own top 10: the gene filters above, plus padj < 0.05 and |log2FC| ≥ 1 measured in that run (for view B, across the score span), ranked by that run's padj.
- View A runs: primary, ladder_batch, site, all43, restore_32_0004, omit_32_0016, rochester and ladder_none.
- View B runs: score and its four checks.

The union of these top-10 lists, with each gene's rank in every run, is in `top10_by_run_A.csv` and `top10_by_run_B.csv`. Two columns say how far each gene gets in the rule:
- `passes_initial_filters`: statistics, gates and gene filters;
- `selectable_for_query`: also the pools, the Yao exclusion and the known-regulator exclusion. Genes that rise into the top after a correction are flagged for exploration.
