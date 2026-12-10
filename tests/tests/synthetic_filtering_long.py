"""
Tiny synthetic DIA-NN-like long-format report for the FILTERING_LONG tests.

Layout (fixed, no randomness in the values, so every expected result is exact):
    4 runs (files) x 8 precursors = 32 rows, every precursor measured in every run.
    precursor i belongs to protein P{i // 2 + 1}; precursors 2k and 2k+1 are the
    same peptide with charge 2 and 3 (e.g. "AAAPEPK2" / "AAAPEPK3").
    Precursor.Quantity = 2 ** (10 + i + 0.25 * j)   (i: precursor, j: run)
    -> after the module's log2 transformation the value is exactly 10 + i + 0.25 * j.
    All quality columns pass every default filter (q = 0.001, Proteotypic = 1,
    Ms1.Profile.Corr = 0.9, Mass.Evidence = 2, PEP = 0.001).

Tests plant failures with set_value(report, precursor, run, column, value), so
they know exactly which (precursor, run) entries a filter must remove.

The metadata maps the file names to sample names whose alphabetical order
differs from the run order in the report (columns are sorted by sample name).
"""
import os

import numpy as np
import pandas as pd

PEPTIDES = ["AAAPEPK", "CCCPEPR", "DDDPEPK", "EEEPEPR"]
PRECURSORS = [p + str(c) for p in PEPTIDES for c in (2, 3)]
PROTEINS = [f"P{i // 2 + 1}" for i in range(len(PRECURSORS))]
GENES = [f"GENE{i // 2 + 1}" for i in range(len(PRECURSORS))]

# run order in the report and the sample names the metadata gives them
RUN_SAMPLES = ["S_d", "S_b", "S_a", "S_c"]
FILES = [f"/data/raw/run_{k + 1}.raw" for k in range(len(RUN_SAMPLES))]

# mask codes written by FILTERING_LONG (index of the filter in the mask description of main())
CODE = {
    "not measured": 0, "measured and kept": 1, "Proteotypic": 2, "Q.Value": 3,
    "Global.Q.Value": 4, "GG.Q.Value": 5, "PG.Q.Value": 6, "Protein.Q.Value": 7,
    "Global.PG.Q.Value": 8, "Lib.Q.Value": 9, "Lib.PG.Q.Value": 10, "PEP": 11,
    "Ms1.Profile.Corr": 12, "Mass.Evidence": 13, "Ms1.Profile.Corr + Mass.Evidence": 14,
    "Zero": 15, "Precursor.Charge": 16,
}

# filters applied in later modules: always kept in the mask description of FILTERING_LONG
LATER_MODULE_FILTERS = ["sample missingness", "precursor missingness", "Min. XXX Peptides",
                        "Min. XXX Precursors", "Normalisation Factors", "Correction Missingness", "Imputed"]

QVALUE_COLUMNS = ["Q.Value", "Global.Q.Value", "GG.Q.Value", "PG.Q.Value", "Protein.Q.Value",
                  "Global.PG.Q.Value", "Lib.Q.Value", "Lib.PG.Q.Value"]


def expected_log2(i, j):
    """log2 value of precursor i in run j."""
    return 10 + i + 0.25 * j


def make_report():
    rows = []
    for j, f in enumerate(FILES):
        for i, prec in enumerate(PRECURSORS):
            quant = 2.0 ** expected_log2(i, j)
            row = {
                "File.Name": f, "Run": os.path.basename(f)[:-4],
                "Protein.Group": PROTEINS[i], "Protein.Ids": PROTEINS[i],
                "Protein.Names": PROTEINS[i] + "_HUMAN", "Genes": GENES[i],
                "Modified.Sequence": PEPTIDES[i // 2], "Stripped.Sequence": PEPTIDES[i // 2],
                "Precursor.Id": prec, "Precursor.Charge": 2 + i % 2,
                "Proteotypic": 1, "PEP": 0.001,
                "Precursor.Quantity": quant, "Precursor.Normalised": 2 * quant,
                "Ms1.Profile.Corr": 0.9, "Mass.Evidence": 2.0, "Channel": "",
            }
            row.update({col: 0.001 for col in QVALUE_COLUMNS})
            rows.append(row)
    return pd.DataFrame(rows)


def row_index(report, precursor, run):
    """Row label of (precursor index i, run index j)."""
    sel = (report["Precursor.Id"] == PRECURSORS[precursor]) & (report["File.Name"] == FILES[run])
    (idx,) = report.index[sel]
    return idx


def set_value(report, precursor, run, column, value):
    report.loc[row_index(report, precursor, run), column] = value
    return report


def make_metadata():
    return pd.DataFrame({
        "File.Name": FILES,
        "Sample.Name": RUN_SAMPLES,
        "Sample.Type": ["QC", "biological", "biological", "biological"],
        "MS.Batch": [1, 1, 2, 2],
        "Group": ["A", "B", "A", "B"],
    })


def default_parameters(**overrides):
    """FILTERING_LONG parameters as written by Initialize.py (example parameter file)."""
    params = {
        "input_origin": "diann",
        "input_values_column": "Precursor.Quantity",
        "input_filename_column": "File.Name",
        "ms_filter_columns": None, "ms_filter_operators": None,
        "ms_filter_values": None, "ms_filter_dtypes": None,
        "filter_proteotypic": 1,
        "filter_by_qvalue": 1, "qvalue_thresh": 0.01,
        "filter_by_global_qvalue": 1,
        "filter_by_gg_qvalue": 0, "filter_by_pg_qvalue": 0,
        "filter_by_global_pg_qvalue": 0, "filter_by_p_qvalue": 0,
        "filter_by_lib_qvalue": 1, "lib_qvalue_thresh": 0.01,
        "filter_by_lib_pg_qvalue": 0,
        "filter_by_PEP": 0, "pep_thresh": 0.05,
        "filter_by_MScorr": 0, "MScorr_thresh": 0.5,
        "filter_by_zero_values": 1,
        "filter_by_evidence": 0, "evidence_thresh": 1,
        "filter_by_MScorr_evidence_combined": 0, "MScorr_evidence_combined_thresh": 0.9,
        "filter_by_precursorcharge": 0, "preccharge_min": 2, "preccharge_max": 200,
        "alternative_protein_col": "Protein.Ids",
        "expand_precursor_name": 0,
        "precursor_suffix_col": None, "precursor_suffix_separator": "-",
        "precursor_suffix_exclude": None,
    }
    params.update(overrides)
    return params


def mask_description_like_main(values_col="Precursor.Quantity"):
    """Mask description exactly as main() builds it before filtering (index 'filter', float32)."""
    filters = ["not measured", "measured and kept", "Proteotypic", "Q.Value", "Global.Q.Value",
               "GG.Q.Value", "PG.Q.Value", "Protein.Q.Value", "Global.PG.Q.Value", "Lib.Q.Value",
               "Lib.PG.Q.Value", "PEP", "Ms1.Profile.Corr", "Mass.Evidence",
               "Ms1.Profile.Corr + Mass.Evidence", "Zero " + values_col, "Precursor.Charge",
               "sample missingness", "precursor missingness", "Min. XXX Peptides",
               "Min. XXX Precursors", "Normalisation Factors", "Correction Missingness", "Imputed"]
    df = pd.DataFrame({"filter": filters, "value": range(len(filters))})
    df = df.set_index("filter").astype("float32")
    df.loc["Imputed", "value"] = 0.99
    return df.sort_values(by="value")


def write_report_input(report, metadata, directory, name="report.tsv"):
    """Write report + metadata (+ empty seed id_mapping, as nextflow creates it) for run_module()."""
    os.makedirs(directory, exist_ok=True)
    paths = {
        "data": os.path.join(directory, name),
        "metadata": os.path.join(directory, "Metadata.tsv"),
        "id_mapping": os.path.join(directory, "id_mapping.tsv"),
    }
    if name.endswith(".parquet"):
        report.to_parquet(paths["data"], index=False)
    else:
        report.to_csv(paths["data"], sep="\t", index=False)
    metadata.to_csv(paths["metadata"], sep="\t", index=False)
    open(paths["id_mapping"], "w").close()
    return paths

