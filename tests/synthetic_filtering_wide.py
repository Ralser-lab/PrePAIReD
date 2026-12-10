"""
Tiny hand-made data set for the FILTERING_WIDE tests.

Every missing value is placed by hand, so the samples / precursors each filter
must remove are known exactly. 8 precursors x 6 samples (1 = measured, . = missing):

    precursor  protein peptide   S01 S02 S03 S04 S05 S06   missing
    PEPAK2     P1      PEPAK      1   1   1   1   1   .     16.7 %
    PEPAK3     P1      PEPAK      1   1   1   1   1   .     16.7 %
    PEPBK2     P1      PEPBK      1   .   .   1   1   .     50.0 %
    PEPCK2     P2      PEPCK      1   1   1   1   1   1      0.0 %
    PEPCK3     P2      PEPCK      1   1   .   1   1   .     33.3 %
    PEPDK2     P3      PEPDK      1   1   1   1   1   .     16.7 %
    PEPEK2     P4      PEPEK      .   .   .   .   .   1     83.3 %
    PEPFK2     P4      PEPFK      1   1   1   .   1   .     33.3 %
    missing (%)                  12.5 25 37.5 25 12.5 75

Per protein: P1 3 precursors / 2 peptides, P2 2 / 1, P3 1 / 1, P4 2 / 2.
PEPEK2 is only measured in S06: it disappears (all missing) when S06 is removed.

Metadata columns used by filter_samples_by_metadata:
    Corrupted (bool, True only for S03), Batch (1,1,1,2,2,2), Note (missing for S02)
id_mapping columns used by filter_precursors_by_metadata:
    Proteotypic (0 only for PEPDK2), Charge (2/3 from the precursor name), Genes (missing for PEPBK2)
"""
import numpy as np
import pandas as pd

from synthetic import Dataset

SAMPLES = [f"S{i:02d}" for i in range(1, 7)]
PRECURSORS = ["PEPAK2", "PEPAK3", "PEPBK2", "PEPCK2", "PEPCK3", "PEPDK2", "PEPEK2", "PEPFK2"]
PROTEINS = ["P1", "P1", "P1", "P2", "P2", "P3", "P4", "P4"]
PEPTIDES = ["PEPAK", "PEPAK", "PEPBK", "PEPCK", "PEPCK", "PEPDK", "PEPEK", "PEPFK"]

PATTERN = np.array([
    [1, 1, 1, 1, 1, 0],
    [1, 1, 1, 1, 1, 0],
    [1, 0, 0, 1, 1, 0],
    [1, 1, 1, 1, 1, 1],
    [1, 1, 0, 1, 1, 0],
    [1, 1, 1, 1, 1, 0],
    [0, 0, 0, 0, 0, 1],
    [1, 1, 1, 0, 1, 0],
], dtype=bool)

# mask codes as written by FILTERING_LONG in a real run (predefined entries for the wide filters)
MASK_DESCRIPTION_PIPELINE = pd.DataFrame(
    {"value": [0.0, 0.99, 1.0, 2.0, 17.0, 18.0, 19.0, 20.0, 21.0, 22.0]},
    index=pd.Index(["not measured", "Imputed", "measured and kept", "Proteotypic",
                    "sample missingness", "precursor missingness",
                    "Min. XXX Peptides", "Min. XXX Precursors",
                    "Normalisation Factors", "Correction Missingness"], name="filter"),
)


def make_filtering_dataset(seed=7):
    rng = np.random.default_rng(seed)
    values = rng.normal(15, 2, PATTERN.shape)
    data = pd.DataFrame(np.where(PATTERN, values, np.nan),
                        index=pd.Index(PRECURSORS, name="Precursor.Id"), columns=SAMPLES)
    mask = data.notna().astype(float)
    metadata = pd.DataFrame({
        "File.Name": [f"/data/raw/{s}.raw" for s in SAMPLES],
        "Sample.Name": SAMPLES,
        "Sample.Type": ["QC", "biological", "biological", "QC", "biological", "biological"],
        "Corrupted": [False, False, True, False, False, False],
        "Batch": [1, 1, 1, 2, 2, 2],
        "Note": ["ok", np.nan, "ok", "ok", "ok", "ok"],
    })
    id_mapping = pd.DataFrame({
        "Precursor.Id": PRECURSORS,
        "Protein.Group": PROTEINS,
        "Stripped.Sequence": PEPTIDES,
        "Peptide.Id": PEPTIDES,
        "Proteotypic": [1, 1, 1, 1, 1, 0, 1, 1],
        "Charge": [int(p[-1]) for p in PRECURSORS],
        "Genes": ["G1", "G1", np.nan, "G2", "G2", "G3", "G4", "G4"],
    })
    return Dataset(data, mask, MASK_DESCRIPTION_PIPELINE.copy(), metadata, id_mapping,
                   batch=np.array([1, 1, 1, 2, 2, 2]), sample_offsets=np.zeros(len(SAMPLES)))
