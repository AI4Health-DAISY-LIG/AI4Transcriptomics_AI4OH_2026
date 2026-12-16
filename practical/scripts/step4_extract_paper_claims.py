
from pathlib import Path
import hashlib

import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DOC = ROOT / "doc"
OUT = ROOT / "results" / "step4_comparison" / "paper_extraction"
CLAIMS = ROOT / "paper" / "paper_claims.csv"

ALPHA = 0.05
MIN_ABS_LFC = 2.0

DE_SHEET = "DE padj<0.05, LFC >=2"
FOUR_SHEET = "Four biomarkers statistics"
ALL_SHEET = "All biomarkers statistics"

TABLES = {
    4: ("Group 1 outliers vs Control", None),
    5: ("Group 1 vs Control", "G1_vs_Control"),
    6: ("Group 2 vs Control", "G2_vs_Control"),
    8: ("Group 3 vs Control", "G3_vs_Control"),
    10: ("Group 4 vs Control", "G4_vs_Control"),
}

FOUR_BIOMARKERS = {
    "ENSG00000213921.6",
    "ENSG00000256980.4",
    "ENSG00000120952.4",
    "ENSG00000144015.4",
}

CLAIM_COLUMNS = [
    "claim_id",
    "figure_or_table",
    "comparison",
    "my_contrast",
    "gene",
    "direction_in_paper",
    "value_in_paper",
    "notes",
]


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_published_sheet(path, sheet):
    raw = pd.read_excel(
        path,
        sheet_name=sheet,
        header=None,
        engine="openpyxl",
    )

    header_rows = [
        i for i in range(min(5, len(raw)))
        if {"log2FoldChange", "padj", "gene_name"}
        .issubset(set(raw.iloc[i].astype(str)))
    ]

    require(
        len(header_rows) == 1,
        f"Cannot identify a unique header: {path.name}, {sheet}",
    )

    header = header_rows[0]

    df = pd.read_excel(
        path,
        sheet_name=sheet,
        header=header,
        engine="openpyxl",
    )

    df = df.rename(columns={df.columns[0]: "gene_id"})
    df = df.dropna(how="all").copy()

    required = [
        "gene_id",
        "gene_name",
        "baseMean",
        "log2FoldChange",
        "pvalue",
        "padj",
    ]

    require(
        set(required).issubset(df.columns),
        f"Missing required columns: {path.name}, {sheet}",
    )

    df = df[required].copy()

    df["gene_id"] = df["gene_id"].astype(str).str.strip()

    require(
        df["gene_id"].str.fullmatch(
            r"ENSG\d+(?:\.\d+)?"
        ).all(),
        f"Invalid Ensembl identifier: {path.name}, {sheet}",
    )

    require(
        not df["gene_id"].duplicated().any(),
        f"Duplicate gene IDs: {path.name}, {sheet}",
    )

    for col in ["baseMean", "log2FoldChange", "pvalue", "padj"]:
        df[col] = pd.to_numeric(df[col], errors="raise")

    for col in ["pvalue", "padj"]:
        available = df[col].dropna()
        require(
            available.between(0, 1).all(),
            f"Invalid probability values: {path.name}, {sheet}",
        )

    df["gene_id_noversion"] = (
        df["gene_id"].str.split(".").str[0]
    )

    df["paper_significant"] = (
        df["padj"].notna()
        & (df["padj"] < ALPHA)
        & np.isfinite(df["log2FoldChange"])
        & (df["log2FoldChange"].abs() >= MIN_ABS_LFC)
    )

    df["direction"] = np.select(
        [
            df["log2FoldChange"] > 0,
            df["log2FoldChange"] < 0,
            df["log2FoldChange"] == 0,
        ],
        ["up", "down", "zero"],
        default="unavailable",
    )

    df["source_file"] = path.name
    df["source_sheet"] = sheet

    return df


def main():
    OUT.mkdir(parents=True, exist_ok=True)

    print("=" * 72)
    print("STEP 4: PUBLISHED SUPPLEMENTARY GENE EXTRACTION")
    print("=" * 72)

    de_frames = []
    four_frames = []
    panel_frames = []
    summaries = []
    manifests = []
    claims = []

    reference_panel = None

    for table, (comparison, contrast) in TABLES.items():

        path = DOC / f"Supplemental Table S{table}.xlsx"

        require(path.exists(), f"Missing source file: {path}")

        de = read_published_sheet(path, DE_SHEET)
        four = read_published_sheet(path, FOUR_SHEET)
        panel = read_published_sheet(path, ALL_SHEET)

        require(
            de["paper_significant"].all(),
            f"Unexpected DE threshold violation in S{table}",
        )

        require(
            set(four["gene_id"]) == FOUR_BIOMARKERS,
            f"Four-gene panel mismatch in S{table}",
        )

        require(
            len(panel) == 54,
            f"Expected 54 extended biomarkers in S{table}",
        )

        panel_ids = set(panel["gene_id"])

        require(
            FOUR_BIOMARKERS.issubset(panel_ids),
            f"Restricted biomarkers missing in S{table}",
        )

        if reference_panel is None:
            reference_panel = panel_ids
        else:
            require(
                panel_ids == reference_panel,
                f"Extended biomarker panel differs in S{table}",
            )

        significant_panel = panel.loc[
            panel["paper_significant"]
        ]

        require(
            set(significant_panel["gene_id"]).issubset(
                set(de["gene_id"])
            ),
            f"Significant biomarker absent from DE list in S{table}",
        )

        for frame in [de, four, panel]:
            frame["supplement"] = f"S{table}"
            frame["comparison"] = comparison
            frame["my_contrast"] = contrast

        de_frames.append(de)
        four_frames.append(four)
        panel_frames.append(panel)

        summaries.append({
            "supplement": f"S{table}",
            "comparison": comparison,
            "my_contrast": contrast,
            "published_de": len(de),
            "published_up": int((de["direction"] == "up").sum()),
            "published_down": int((de["direction"] == "down").sum()),
            "panel_size": len(panel),
            "panel_available_padj": int(panel["padj"].notna().sum()),
            "panel_missing_padj": int(panel["padj"].isna().sum()),
            "panel_significant": int(panel["paper_significant"].sum()),
            "panel_significant_up": int(
                (significant_panel["direction"] == "up").sum()
            ),
            "panel_significant_down": int(
                (significant_panel["direction"] == "down").sum()
            ),
            "four_significant": int(four["paper_significant"].sum()),
        })

        manifests.append({
            "supplement": f"S{table}",
            "filename": path.name,
            "size_bytes": path.stat().st_size,
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        })

        # S4 has no equivalent contrast in our existing analysis.
        if contrast is not None:

            selected = de.sort_values(
                ["padj", "gene_id"]
            )

            for i, row in enumerate(
                selected.itertuples(index=False), start=1
            ):
                notes = (
                    f"Published gene symbol={row.gene_name}; "
                    f"value is log2FC; "
                    f"published padj={row.padj:.12g}; "
                    f"padj<0.05; abs(log2FC)>=2; "
                    f"extended biomarker={row.gene_id in panel_ids}"
                )

                claims.append({
                    "claim_id": f"S{table}_{i:04d}",
                    "figure_or_table": f"Supplemental Table S{table}",
                    "comparison": comparison,
                    "my_contrast": contrast,
                    "gene": row.gene_id,
                    "direction_in_paper": row.direction,
                    "value_in_paper": row.log2FoldChange,
                    "notes": notes,
                })

        print(
            f"S{table}: {len(de)} DE genes; "
            f"{int(panel['paper_significant'].sum())}/54 "
            "significant biomarkers; PASS"
        )

    published_de = pd.concat(de_frames, ignore_index=True)
    published_four = pd.concat(four_frames, ignore_index=True)
    published_panel = pd.concat(panel_frames, ignore_index=True)

    summary = pd.DataFrame(summaries)
    manifest = pd.DataFrame(manifests)

    claims_df = pd.DataFrame(claims, columns=CLAIM_COLUMNS)

    require(
        not claims_df["claim_id"].duplicated().any(),
        "Duplicate claim identifiers",
    )

    require(
        not claims_df.duplicated(
            ["my_contrast", "gene"]
        ).any(),
        "Duplicate gene claims within a contrast",
    )

    require(
        claims_df["direction_in_paper"].isin(
            ["up", "down"]
        ).all(),
        "Invalid claim direction",
    )

    panel_reference = (
        published_panel.loc[
            published_panel["supplement"] == "S8",
            ["gene_id", "gene_id_noversion", "gene_name"]
        ]
        .sort_values("gene_id")
        .reset_index(drop=True)
    )

    require(
        len(panel_reference) == 54,
        "Reference panel size mismatch",
    )

    expected_claims = int(
        summary.loc[
            summary["my_contrast"].notna(),
            "published_de"
        ].sum()
    )

    require(
        len(claims_df) == expected_claims,
        "Unexpected claim count",
    )

    # Check before replacing the original empty template.
    if CLAIMS.exists():
        existing = pd.read_csv(CLAIMS)

        require(
            existing.columns.tolist() == CLAIM_COLUMNS,
            "Existing paper_claims.csv schema mismatch",
        )

        if not existing.empty:
            require(
                existing.to_csv(index=False)
                == pd.read_csv(
                    __import__("io").StringIO(
                        claims_df.to_csv(index=False)
                    )
                ).to_csv(index=False),
                "Existing nonempty claims differ; review before overwriting",
            )

    published_de.to_csv(
        OUT / "published_de_genes.csv", index=False
    )

    published_four.to_csv(
        OUT / "published_four_biomarkers.csv", index=False
    )

    published_panel.to_csv(
        OUT / "published_extended_biomarkers.csv", index=False
    )

    panel_reference.to_csv(
        OUT / "published_54_gene_panel.csv", index=False
    )

    summary.to_csv(
        OUT / "published_de_summary.csv", index=False
    )

    manifest.to_csv(
        OUT / "supplementary_source_manifest.csv", index=False
    )

    claims_df.to_csv(CLAIMS, index=False)

    report = "\n".join([
        "PUBLISHED SUPPLEMENTARY GENE EXTRACTION",
        "=" * 72,
        "",
        "Source: Wang et al. (2019), doi:10.1093/hmg/ddy364",
        "Supplementary tables: S4, S5, S6, S8, S10",
        "Published criteria: padj < 0.05 and abs(log2FC) >= 2",
        "",
        summary.to_string(index=False),
        "",
        f"Total published DE records: {len(published_de)}",
        f"Extended biomarker records: {len(published_panel)}",
        f"Restricted biomarker records: {len(published_four)}",
        f"Unique reference biomarkers: {len(panel_reference)}",
        f"Comparable gene-level claims: {len(claims_df)}",
        "",
        "METHODOLOGICAL DECISIONS",
        "- Original versioned Ensembl identifiers retained.",
        "- Published log2 fold changes preserved.",
        "- Missing adjusted p-values retained as missing.",
        "- S4 extracted but excluded from comparable claims.",
        "- All published significant genes in S5, S6, S8 and S10 included.",
        "- No selection based on agreement with our results.",
        "- No original supplementary workbook modified.",
        "- No expression sample columns exported.",
        "- No statistical model refitted.",
        "",
        "ALL ESSENTIAL EXTRACTION CHECKS PASSED",
    ])

    (OUT / "paper_extraction_report.txt").write_text(
        report, encoding="utf-8"
    )

    print()
    print(report)
    print()
    print("Output directory:", OUT)
    print("Paper claims:", CLAIMS)


if __name__ == "__main__":
    main()
