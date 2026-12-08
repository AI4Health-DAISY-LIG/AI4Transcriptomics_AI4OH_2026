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

I screened all 5,304 exported path variants in the 265 saved result groups on 8 December 2026. Variants can differ only in a predicate or phenotype annotation. I looked for adjacent nodes relevant to DUX4 response, interferon, macrophage state or matrix remodelling, then checked direction, experimental context and the strength of the link to FSHD in the selected panels. This was an exploratory screen. The node sequence shows how Translator traversed the graph.

| Gene and opened panel | Groups / path variants | Selected node sequence | Gene-specific edge and references | Assessment |
|---|---:|---|---|---|
| [ZSCAN4](https://ui.transltr.io/results/397516db/path/2177307a/evidence/f676a626?bG9uZT1aU0NBTjQgKEh1bWFuKSZsdHdvPUZhY2lvc2NhcHVsb2h1bWVyYWwgTXVzY3VsYXIgRHlzdHJvcGh5JmlvbmU9TkNCSUdlbmU6MjAxNTE2Jml0d289TU9ORE86MDAwMTM0NyZ0PXA=&q=38fa23a4-b71f-4d68-81ab-618290975653&pkey=1&ceids=0815f5d6%2Cf676a626) | 43 / 865 | ZSCAN4 · DUX4 · elevated creatine kinase · FSHD | DUX4 increases ZSCAN4 activity or abundance (Text Mining Targeted Association API, [PMC6736738](https://pmc.ncbi.nlm.nih.gov/articles/PMC6736738/)) | Chew et al. (2019) measured increased ZSCAN4 RNA after DUX4 induction with and without IFN-γ in human myoblasts. The creatine kinase link is a phenotype annotation. |
| [TNC](https://ui.transltr.io/results/6d09cd5c/path/941f6c2c/evidence/15ea7560?bG9uZT1UTkMgKEh1bWFuKSZsdHdvPUZhY2lvc2NhcHVsb2h1bWVyYWwgTXVzY3VsYXIgRHlzdHJvcGh5JmlvbmU9TkNCSUdlbmU6MzM3MSZpdHdvPU1PTkRPOjAwMDEzNDcmdD1w=&q=b13554c2-3a94-46c1-b441-feecbf3ce646&pkey=1&ceids=c4306418%2C15ea7560%7C670249ba%2C8f1b8ac2%2C205175c8) | 39 / 1,196 | TNC · SP1 · DUX4 · FSHD | SP1 upregulates TNC expression (SIGNOR 3.0, [15001984](https://pubmed.ncbi.nlm.nih.gov/15001984/)) | Jinnin et al. (2004) identified Sp1 as part of the TGF-β-driven TNC response in human dermal fibroblasts. The cited cancer papers do not establish SP1 inhibition of DUX4. The TNC paths contained no IFN-γ or STAT1 node. [SP1–DUX4 panel](https://ui.transltr.io/results/6d09cd5c/path/941f6c2c/evidence/2674a578?bG9uZT1UTkMgKEh1bWFuKSZsdHdvPUZhY2lvc2NhcHVsb2h1bWVyYWwgTXVzY3VsYXIgRHlzdHJvcGh5JmlvbmU9TkNCSUdlbmU6MzM3MSZpdHdvPU1PTkRPOjAwMDEzNDcmdD1w=&q=b13554c2-3a94-46c1-b441-feecbf3ce646&pkey=1&ceids=c4306418%2C15ea7560%7C670249ba%2C8f1b8ac2%2C205175c8). |
| [SPP1](https://ui.transltr.io/results/2134cd2e/path/1709b2e4/evidence/163c7b75?bG9uZT1TUFAxIChIdW1hbikmbHR3bz1GYWNpb3NjYXB1bG9odW1lcmFsIE11c2N1bGFyIER5c3Ryb3BoeSZpb25lPU5DQklHZW5lOjY2OTYmaXR3bz1NT05ETzowMDAxMzQ3JnQ9cA=&q=cb65bc07-6f48-4f24-a86d-4b2e84433c6f&pkey=1&ceids=163c7b75%2Cbedb707a%2C63e405d8) | 62 / 1,140 | SPP1 · macrophage · Chlamydia psittaci · conjunctivitis · FSHD | SPP1 interacts with macrophage (SemMedDB, [37131694](https://pubmed.ncbi.nlm.nih.gov/37131694/), [37418531](https://pubmed.ncbi.nlm.nih.gov/37418531/)) | The cited preprint and its journal version test Spp1-dependent macrophage–FAP signalling in mdx mice. The DUX4 mouse arm shows more galectin-3⁺ macrophages. The infection detour supplies no muscle link, and FSHD biopsy localisation remains open. |
| [COMP](https://ui.transltr.io/results/6d09cd5c/path/5399d5c0/evidence/1fc54bba?bG9uZT1DT01QIChIdW1hbikmbHR3bz1GYWNpb3NjYXB1bG9odW1lcmFsIE11c2N1bGFyIER5c3Ryb3BoeSZpb25lPU5DQklHZW5lOjEzMTEmaXR3bz1NT05ETzowMDAxMzQ3JnQ9cA=&q=b77bcb62-61d0-4247-b276-4992b4956857&pkey=1&ceids=1fc54bba%2C35cfe2a8%7C670249ba%2C8f1b8ac2%2C205175c8) | 44 / 650 | COMP · BMP2 · DUX4 · FSHD | COMP decreases or increases BMP2 activity or abundance (Text Mining Targeted Association API, [PMC4264159](https://pmc.ncbi.nlm.nih.gov/articles/PMC4264159/), [26465321](https://pubmed.ncbi.nlm.nih.gov/26465321/), [PMC7953708](https://pmc.ncbi.nlm.nih.gov/articles/PMC7953708/)) | The negative edge draws on mesenchymal or vascular context. The positive citation used engineered COMP-Ang1 rather than native COMP. Native COMP–BMP2 binding has separate support with context-dependent effects. DUX4→BMP2 comes from a distinct overexpression model. [Positive panel](https://ui.transltr.io/results/6d09cd5c/path/5399d5c0/evidence/35cfe2a8?bG9uZT1DT01QIChIdW1hbikmbHR3bz1GYWNpb3NjYXB1bG9odW1lcmFsIE11c2N1bGFyIER5c3Ryb3BoeSZpb25lPU5DQklHZW5lOjEzMTEmaXR3bz1NT05ETzowMDAxMzQ3JnQ9cA=&q=b77bcb62-61d0-4247-b276-4992b4956857&pkey=1&ceids=1fc54bba%2C35cfe2a8%7C670249ba%2C8f1b8ac2%2C205175c8), [DUX4–BMP2 panel](https://ui.transltr.io/results/6d09cd5c/path/5399d5c0/evidence/4876c1bb?bG9uZT1DT01QIChIdW1hbikmbHR3bz1GYWNpb3NjYXB1bG9odW1lcmFsIE11c2N1bGFyIER5c3Ryb3BoeSZpb25lPU5DQklHZW5lOjEzMTEmaXR3bz1NT05ETzowMDAxMzQ3JnQ9cA=&q=b77bcb62-61d0-4247-b276-4992b4956857&pkey=1&ceids=1fc54bba%2C35cfe2a8%7C670249ba%2C8f1b8ac2%2C205175c8). Primary context [21350216](https://pubmed.ncbi.nlm.nih.gov/21350216/), [23528838](https://pubmed.ncbi.nlm.nih.gov/23528838/). |
| [POSTN](https://ui.transltr.io/results/51f6fd48/path/664b29c0/evidence/4b857323?bG9uZT1QT1NUTiAoSHVtYW4pJmx0d289RmFjaW9zY2FwdWxvaHVtZXJhbCBNdXNjdWxhciBEeXN0cm9waHkmaW9uZT1OQ0JJR2VuZToxMDYzMSZpdHdvPU1PTkRPOjAwMDEzNDcmdD1w=&q=21ce8d15-7dbf-4bbd-9a92-3903a059cb6c&pkey=34) | 42 / 791 | POSTN · TGFBI · HNRNPA1L2 · DUX4 · FSHD | POSTN physically interacts with TGFBI (IntAct, [19478074](https://pubmed.ncbi.nlm.nih.gov/19478074/)) | A corneal study supports the periostin–TGFBI protein interaction. The next join is from an interactome screen. The chain leaves matrix deposition, periostin isoforms and any DUX4-dependent RNA processing in muscle unresolved. [TGFBI–HNRNPA1L2 panel](https://ui.transltr.io/results/51f6fd48/path/664b29c0/evidence/56f5781d?bG9uZT1QT1NUTiAoSHVtYW4pJmx0d289RmFjaW9zY2FwdWxvaHVtZXJhbCBNdXNjdWxhciBEeXN0cm9waHkmaW9uZT1OQ0JJR2VuZToxMDYzMSZpdHdvPU1PTkRPOjAwMDEzNDcmdD1w=&q=21ce8d15-7dbf-4bbd-9a92-3903a059cb6c&pkey=34). |
| [LOXL2](https://ui.transltr.io/results/6d09cd5c/path/bd1b9a42/evidence/3574b503?bG9uZT1MT1hMMiAoSHVtYW4pJmx0d289RmFjaW9zY2FwdWxvaHVtZXJhbCBNdXNjdWxhciBEeXN0cm9waHkmaW9uZT1OQ0JJR2VuZTo0MDE3Jml0d289TU9ORE86MDAwMTM0NyZ0PXA=&q=e4db68cf-a2aa-4bbf-988c-fb6f52daa471&pkey=5&ceids=8bfa96d0%2C63723d00%2C3574b503%7Cdc4e4262%2C16b6cf9a%7C670249ba%2C8f1b8ac2%2C205175c8) | 35 / 662 | LOXL2 · HIF1A · DUX4 · FSHD | HIF1A increases LOXL2 activity or abundance (Text Mining Targeted Association API, [28449718](https://pubmed.ncbi.nlm.nih.gov/28449718/), [PMC8262482](https://pmc.ncbi.nlm.nih.gov/articles/PMC8262482/), [PMC5735185](https://pmc.ncbi.nlm.nih.gov/articles/PMC5735185/)) | Heher et al. (2022) measured excess oxidative stress under hypoxia in patient-derived FSHD myotubes. Chen et al. (2024) found that LOXL2 RNA co-varied with ZSCAN4-group transcripts in FSHD myotubes. The HIF1α→LOXL2 perturbation evidence comes from liver cancer cells. HIF1α mediation and collagen cross-linking activity in FSHD muscle remain unresolved. [DUX4–HIF1A increase](https://ui.transltr.io/results/6d09cd5c/path/bd1b9a42/evidence/dc4e4262?bG9uZT1MT1hMMiAoSHVtYW4pJmx0d289RmFjaW9zY2FwdWxvaHVtZXJhbCBNdXNjdWxhciBEeXN0cm9waHkmaW9uZT1OQ0JJR2VuZTo0MDE3Jml0d289TU9ORE86MDAwMTM0NyZ0PXA=&q=e4db68cf-a2aa-4bbf-988c-fb6f52daa471&pkey=5&ceids=8bfa96d0%2C63723d00%2C3574b503%7Cdc4e4262%2C16b6cf9a%7C670249ba%2C8f1b8ac2%2C205175c8), [DUX4–HIF1A decrease](https://ui.transltr.io/results/6d09cd5c/path/bd1b9a42/evidence/16b6cf9a?bG9uZT1MT1hMMiAoSHVtYW4pJmx0d289RmFjaW9zY2FwdWxvaHVtZXJhbCBNdXNjdWxhciBEeXN0cm9waHkmaW9uZT1OQ0JJR2VuZTo0MDE3Jml0d289TU9ORE86MDAwMTM0NyZ0PXA=&q=e4db68cf-a2aa-4bbf-988c-fb6f52daa471&pkey=5&ceids=8bfa96d0%2C63723d00%2C3574b503%7Cdc4e4262%2C16b6cf9a%7C670249ba%2C8f1b8ac2%2C205175c8). Myogenic evidence [DUX4 and HIF1α](https://pmc.ncbi.nlm.nih.gov/articles/PMC7304480/), [Heher et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC8899416/), [Chen et al., Fig. 6](https://pubmed.ncbi.nlm.nih.gov/38777608/). |

**Formal Biolink statement.** TNC (`NCBIGene:3371`, `biolink:Gene`) “has upregulated expression caused by” SP1 (`NCBIGene:6667`, `biolink:Gene`). The displayed direction is increased TNC expression. The export links this predicate to [`biolink:causes`](https://biolink.github.io/biolink-model/causes/). SIGNOR 3.0 cites [Jinnin et al.](https://pubmed.ncbi.nlm.nih.gov/15001984/).

**Relation to the biopsy results.** The ZSCAN4 edge recovers a known downstream readout. The TNC edge concerns TGF-β stimulation of dermal fibroblasts. In a separate human myoblast experiment, a DUX4 pulse reduced production of IFN-γ-induced MHC class I and immunoproteasome proteins. The SPP1 citation identifies a macrophage–stromal hypothesis grounded in dystrophic muscle, with an FSHD mouse observation limited to macrophage abundance. The biopsy estimates cannot separate class abundance from per-cell RNA, or matrix RNA from protein deposition and cross-linking activity. The selected paths generate hypotheses. [Hamm et al. 2023](https://doi.org/10.1371/journal.pbio.3002317) · [Biopsy composition checks](step3_blood_inflammation.md).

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
