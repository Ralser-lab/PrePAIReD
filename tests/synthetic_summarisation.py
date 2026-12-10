"""
Synthetic data for the SUMMARISATION tests (Python unit + contract tests).

make_parallel_dataset(): every precursor of a protein is the protein profile
shifted by a precursor level ("parallel" precursors, a rank-1 structure in
log space):

    log2 value[p, s] = level[p] + profile[protein(p), s]

so the protein values of the summarisation methods are known exactly, e.g.
    sum              log2(sum_p 2^level[p]) + profile[s]
    gmean / aligned  mean_p level[p]        + profile[s]   (all precursors selected)
    median polish    median_p level[p]      + profile[s]
"""
import numpy as np
import pandas as pd

from synthetic import MASK_DESCRIPTION, Dataset


def make_parallel_dataset(precursors_per_protein=(3, 3, 2, 1), n_samples=6, seed=7):
    """
    Proteins P00000, P00001, ... with the given number of precursors each.
    Precursor ids "PEP<protein>_<k>2" (k = 0 most abundant), levels 12..20,
    profile per protein and sample in [-1, 1]. No missing values.
    id_mapping additionally has a "Genes" column (G<protein>) for tests of a
    non-default protein_col.
    """
    rng = np.random.default_rng(seed)
    samples = [f"S{i + 1:02d}" for i in range(n_samples)]
    precursors, proteins, peptides, levels, rows = [], [], [], [], []
    profiles = {}
    for i, n in enumerate(precursors_per_protein):
        protein = f"P{i:05d}"
        profiles[protein] = rng.uniform(-1, 1, n_samples)
        # distinct, decreasing levels: the first precursor is the most abundant
        protein_levels = np.sort(rng.uniform(12, 20, n))[::-1]
        for k, level in enumerate(protein_levels):
            peptide = f"PEP{i}X{k}K"
            precursors.append(peptide + "2")
            peptides.append(peptide)
            proteins.append(protein)
            levels.append(level)
            rows.append(level + profiles[protein])

    data = pd.DataFrame(np.vstack(rows), index=pd.Index(precursors, name="Precursor.Id"), columns=samples)
    mask = data.notna().astype(float)
    metadata = pd.DataFrame({
        "File.Name": [f"/data/raw/{s}.raw" for s in samples],
        "Sample.Name": samples,
        "Sample.Type": np.where(np.arange(n_samples) == 0, "QC", "biological"),
        "MS.Batch": 1,
        "Group": np.where(np.arange(n_samples) % 2 == 0, "A", "B"),
    })
    id_mapping = pd.DataFrame({
        "Precursor.Id": precursors, "Protein.Group": proteins,
        "Stripped.Sequence": peptides, "Peptide.Id": peptides,
        "Genes": ["G" + p for p in proteins],
    })
    ds = Dataset(data, mask, MASK_DESCRIPTION.copy(), metadata, id_mapping,
                 batch=np.ones(n_samples, dtype=int), sample_offsets=np.zeros(n_samples))
    ds.levels = pd.Series(levels, index=data.index)
    ds.profiles = pd.DataFrame(profiles, index=samples).T
    return ds


def expected_sum(ds, protein_col="Protein.Group"):
    """log2 of the sum of the linear intensities per protein (missing values skipped)."""
    proteins = ds.id_mapping.set_index("Precursor.Id").loc[ds.data.index, protein_col]
    linear = (2.0 ** ds.data).groupby(proteins.to_numpy()).sum(min_count=1)
    return np.log2(linear)
