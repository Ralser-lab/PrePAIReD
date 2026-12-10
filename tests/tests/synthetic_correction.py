"""
Extra synthetic data for the CORRECTION tests (builds on synthetic.make_dataset).

- add_covariate(): adds a continuous covariate ("Age") to the metadata and a
  known linear effect of it to some precursors (what adjust_confounders removes)
- batch_spread(): spread of the per-batch means (what batch correction reduces)
- mean_abs_corr(): mean |Pearson r| between a covariate and every feature
"""
import numpy as np
import pandas as pd

from synthetic import make_dataset


def add_covariate(ds, name="Age", slope=0.04, n_affected=None, seed=7, low=20, high=80):
    """
    Add a continuous covariate to ds.metadata (distinct values in [low, high]) and
    slope * (covariate - mean) to the first n_affected precursors (default: all).
    Modifies ds in place and returns the list of affected precursors.
    """
    rng = np.random.default_rng(seed)
    n_samples = ds.data.shape[1]
    values = rng.permutation(np.linspace(low, high, n_samples))
    ds.metadata[name] = values
    affected = list(ds.data.index[: (n_affected if n_affected is not None else len(ds.data))])
    effect = slope * (values - values.mean())
    ds.data.loc[affected] = ds.data.loc[affected] + effect[None, :]
    return affected


def correction_dataset(n_precursors=40, n_batches=3, per_batch=10, missing_rate=0.0,
                       batch_shift=1.5, seed=1, **kwargs):
    return make_dataset(n_precursors=n_precursors, n_batches=n_batches, per_batch=per_batch,
                        missing_rate=missing_rate, batch_shift=batch_shift, seed=seed, **kwargs)


def batch_spread(samples_x_features, batch):
    """Spread of the per-batch means, averaged over features."""
    means = samples_x_features.groupby(np.asarray(batch)).mean()
    return (means.max() - means.min()).mean()


def mean_abs_corr(samples_x_features, x):
    """Mean |Pearson r| of covariate x (one value per sample) with every feature."""
    x = pd.Series(np.asarray(x, dtype=float), index=samples_x_features.index)
    return samples_x_features.apply(lambda col: abs(col.corr(x))).mean()
