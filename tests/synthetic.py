"""
Small synthetic data sets for the tests.

The data are built in code (fixed seed) instead of being stored as files:
they stay small, the structure behind an expected result is visible in the
test, and *.tsv / data/ are excluded by .gitignore anyway.

Layout as in the pipeline (wide format, log2 values):
    data     precursors x samples, index name "Precursor.Id"
    mask     same shape, 1.0 = measured and kept, 0.0 = not measured
    metadata one row per sample: File.Name, Sample.Name, Sample.Type, MS.Batch, Group
    id_mapping  Precursor.Id, Protein.Group, Stripped.Sequence, Peptide.Id
"""
import os
from dataclasses import dataclass

import numpy as np
import pandas as pd

# Mask codes as written by FILTERING_LONG (module_helper)
MASK_DESCRIPTION = pd.DataFrame(
    {"value": [0.0, 0.99, 1.0, 21.0, 22.0]},
    index=pd.Index(["not measured", "Imputed", "measured and kept",
                    "Normalisation Factors", "Correction Missingness"], name="filter"),
)


@dataclass
class Dataset:
    data: pd.DataFrame
    mask: pd.DataFrame
    mask_description: pd.DataFrame
    metadata: pd.DataFrame
    id_mapping: pd.DataFrame
    batch: np.ndarray          # MS.Batch per sample (same order as data.columns)
    sample_offsets: np.ndarray  # loading offset added per sample (what normalisation removes)


def make_dataset(n_precursors=60, n_batches=3, per_batch=8, missing_rate=0.05,
                 batch_shift=0.8, offset_sd=0.3, noise_sd=0.3, seed=1):
    """
    Build a data set with known structure:
    value = precursor level + sample offset + batch effect (global and per precursor) + noise.
    Missing values are scattered at random (missing_rate), never a whole row.
    """
    rng = np.random.default_rng(seed)
    samples = [f"S{b + 1}_{i + 1:02d}" for b in range(n_batches) for i in range(per_batch)]
    batch = np.repeat(np.arange(1, n_batches + 1), per_batch)

    peptides = [f"PEPTIDE{i:03d}K" for i in range(n_precursors)]
    precursors = [p + "2" for p in peptides]
    proteins = [f"P{i // 3:05d}" for i in range(n_precursors)]

    level = rng.normal(14, 2, n_precursors)[:, None]
    offsets = rng.normal(0, offset_sd, len(samples))
    batch_global = batch_shift * (batch - (n_batches + 1) / 2)
    batch_feature = rng.normal(0, 0.3, (n_precursors, n_batches))[:, batch - 1]
    noise = rng.normal(0, noise_sd, (n_precursors, len(samples)))
    values = level + offsets + batch_global + batch_feature + noise

    data = pd.DataFrame(values, index=pd.Index(precursors, name="Precursor.Id"), columns=samples)
    if missing_rate > 0:
        data = data.mask(rng.random(data.shape) < missing_rate)

    mask = data.notna().astype(float)

    metadata = pd.DataFrame({
        "File.Name": [f"/data/raw/{s}.raw" for s in samples],
        "Sample.Name": samples,
        "Sample.Type": np.where(np.arange(len(samples)) % per_batch == 0, "QC", "biological"),
        "MS.Batch": batch,
        "Group": np.where(np.arange(len(samples)) % 2 == 0, "A", "B"),
    })
    id_mapping = pd.DataFrame({
        "Precursor.Id": precursors, "Protein.Group": proteins,
        "Stripped.Sequence": peptides, "Peptide.Id": peptides,
    })
    return Dataset(data, mask, MASK_DESCRIPTION.copy(), metadata, id_mapping, batch, offsets)


def write_step_input(ds, directory, counter="01"):
    """
    Write a data set as the output of a previous pipeline step:
    data_XX.tsv, data_XX_mask.tsv, data_XX_mask_description.tsv, Metadata.tsv, id_mapping.tsv.
    Returns a dict with the file paths.
    """
    os.makedirs(directory, exist_ok=True)
    paths = {
        "data": os.path.join(directory, f"data_{counter}.tsv"),
        "mask": os.path.join(directory, f"data_{counter}_mask.tsv"),
        "mask_description": os.path.join(directory, f"data_{counter}_mask_description.tsv"),
        "metadata": os.path.join(directory, "Metadata.tsv"),
        "id_mapping": os.path.join(directory, "id_mapping.tsv"),
    }
    ds.data.to_csv(paths["data"], sep="\t")
    ds.mask.to_csv(paths["mask"], sep="\t")
    ds.mask_description.to_csv(paths["mask_description"], sep="\t")
    ds.metadata.to_csv(paths["metadata"], sep="\t", index=False)
    ds.id_mapping.to_csv(paths["id_mapping"], sep="\t", index=False)
    return paths
