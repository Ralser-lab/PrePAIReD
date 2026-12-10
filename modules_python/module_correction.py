"""
Input: wide-format data
Output: Corrected wide-format data


- batchcorrection_combat: applies combat batch correction
- batchcorrection_harmony: applies harmony batch correction
- get_min_samples: calculates the minimum number of samples needed to calculate covariate association and apply correction by a rule of thumb (10*n_covariates)
- get_ids_for_correction: calculates association and p-value of IDs with covariates to obtain relevant IDs for covariate correction
- adjust_confounders: drift correction per id for a given set of confounders which are statistically significant correlated to the id
- adjust_confounders_batchwise: applies drift correction per batch for a set of covariates

General comments:
- No duplicated adjustment in Combat and via linear modeling
- Other rules of thumb for setting minimum number of samples needed to apply correction can be implemented

# TBD save of corr_dfs in adjust_confounders and adjust_confounders_batchwise missing
# TBD Detailed Module Overview
# Implemented for features as columns and samples as rows

"""
# %%

#general
import sys
import warnings
import pandas as pd
import numpy as np
import time
import os
from tqdm import tqdm

# harmony-pytorch processes samples in blocks of int(n_samples * 0.05) and loops
# forever if this is 0, i.e. for fewer than 20 samples
HARMONY_MIN_SAMPLES = 20

#statistics and modelling
# optional packages pycombat (CoAxLab), harmony and skmisc are imported inside
# the functions using them, so the module can be imported without them
from sklearn.preprocessing import StandardScaler
from scipy import stats
from sklearn import linear_model
from sklearn import metrics

import module_helper as helper

CORRECTION_METHODS = ["harmony", "combat", "adjust_confounders", "adjust_confounders_batchwise"]

def batchcorrect_harmony(
            data_df:pd.DataFrame, metadata_df:pd.DataFrame, 
            batch_key:list, seed, **kwargs): 

    """
    This function takes an expression matrix and associated metadata, 
    and performs batch correction using the Harmony algorithm based on the 
    specified batch variables.
    The function does not accept Na's.

    author: BZ, CD

    As implemented here: https://pypi.org/project/harmony-pytorch/

    Parameters
    ----------
        data_df (pd.DataFrame) : The data matrix (e.g., gene expression), with rows as samples and columns as features.
        metadata_df (pd.DataFrame) : Metadata for the samples, must align with `data_df` by index.
        batch_key (list) : List of column names in `metadata_df` that define batch groupings.
        seed (int) : Random seed for reproducibility.
        **kwargs: Additional keyword arguments passed to the `harmonize` function.
            If `n_clusters` is None or missing, max(2, min(100, n_samples // 30))
            is used (harmony's own default, but at least 2 clusters, as harmony's
            default gives 0 clusters for fewer than 30 samples).

    Raises:
    -------
        ValueError: if fewer than HARMONY_MIN_SAMPLES (20) samples are given, as
            harmony-pytorch does not terminate for such small data sets.

    Returns:
    -------
        Tuple[pd.DataFrame, list]: A tuple containing:
            - `data_processed_df` (pd.DataFrame): Batch-corrected data.
            - `log_list` (list of str): Log messages detailing the correction process.
    """
    log_string = ""
    log_string += time.strftime("%Y-%m-%d%t%H:%M:%S: "+"\tStart HARMONY batch correction\n")

    n_samples = data_df.shape[0]
    if n_samples < HARMONY_MIN_SAMPLES:
        raise ValueError(
            f"Harmony requires at least {HARMONY_MIN_SAMPLES} samples, "
            f"but only {n_samples} samples are given.")

    if kwargs.get("n_clusters") is None:
        kwargs["n_clusters"] = max(2, min(100, n_samples // 30))
        log_string += time.strftime("%Y-%m-%d%t%H:%M:%S") \
            + f"\tharmony_n_clusters not set, using default of {kwargs['n_clusters']} clusters.\n"

    from harmony import harmonize

    # Apply harmony algorithm
    data_arr = data_df.to_numpy()
    data_processed_arr = harmonize(
        data_arr, metadata_df, batch_key, random_state=seed,
        **kwargs)
    data_processed_df = pd.DataFrame(
        data_processed_arr, 
        index=data_df.index, columns=data_df.columns)

    log_string += time.strftime("%Y-%m-%d%t%H:%M:%S"\
                      +"\tFinished HARMONY batch correction\n")

    return data_processed_df, log_string

def batchcorrect_combat(
    data_df:pd.DataFrame, 
    metadata_df:pd.DataFrame, 
    batch_key:str,
    fitsamples_idx_list=None,
    cov_preserve_list=None,
    cov_adjust_list=None,
    cov_adjust_list_dtypes=None,
    ):
        
    """
    Apply ComBat batch correction by using the pyComBat package.
    See https://github.com/CoAxLab/pycombat for more information.
    
    This function supports optional selection of samples for model 
    fittingand allows specification of covariates to preserve or 
    adjust for during correction.

    author: BZ, CD

    Notes:
    -----
    - If the corrected data contains only NaNs, None is returned instead of the data and the error is written to the log.
    - Raises a ValueError if a batch has fewer than 2 samples among the samples used for fitting.
    - Ensure that the covariate columns in `cov_preserve_list` and `cov_adjust_list` exist in `metadata_df`.
    - Low variance in features or improper imputation can lead to failed correction with all NaN results.
    - Non-numeric covariates in `cov_preserve_list` and covariates of dtype "nominal" in
      `cov_adjust_list` are one-hot encoded (first level dropped).
    - Missing values are temporarily replaced by the feature median per batch (then over all
      samples) for fitting and transforming, and set back to NaN afterwards.
      The imputed medians carry no covariate effect. For features with many missing values
      the effect of covariates in `cov_adjust_list` is therefore only partly removed
      (attenuated towards 0), most strongly in batches with high missingness.
      Filter features by missingness beforehand (FILTERING_WIDE before CORRECTION and/or
      `check_feature_presence_batch` with `presence_batch_threshold`).
      Covariates in `cov_preserve_list` and the batch correction itself are not affected.

    Parameters
    ----------
    data_df : pd.DataFrame
        sample as rows, features as columns
    batch_key : str
        column level to correct by (e.g. "batch")
    fitsamples_idx_list : list, optional
        List of sample indices to use for fitting the combat class (e.g. QC-samples only), 
        Must be column names of profiles. 
        The default is None, fitting with all samples.
    cov_preserve_list : list
        list of column levels with covariates to be left untouched
    cov_adjust_list : list
        list of column levels with covariates to be corrected for
    cov_adjust_list_dtypes : list 
        list of dtypes for covariates

    Returns
    -------
    data_processed_df : pd.DataFrame or None
        Corrected feature matrix, same shape as `data_df` (None if all values became NaN).
    log_string : str
        Log messages, warnings and errors.
    """
    import pycombat #CoAxLab

    def _timestamp(msg):
        return time.strftime("%Y-%m-%d%t%H:%M:%S") + f"\t{msg}\n"

    def _encode(df, nominal_cols):
        """One-hot encode nominal columns; pycombat only uses numeric numpy arrays."""
        if len(nominal_cols) > 0:
            df = pd.concat([
                df.drop(columns=nominal_cols),
                pd.get_dummies(df[nominal_cols].astype(str), drop_first=True)
            ], axis=1)
        return df.to_numpy(dtype=float)

    log_string = _timestamp("Start ComBat batch correction.")

    # align metadata to data once; all arrays below share this sample order
    metadata_df = metadata_df.loc[data_df.index]
    batch_series = metadata_df[batch_key].astype(str)

    # temporary imputation: feature median per batch, then over all samples
    missing_values = data_df.isna()
    if missing_values.any().any():
        log_string += "###WARNING###: Missing values detected for ComBat. Feature median per batch is inserted temporarily."\
            + "\n\t\t\t\tThe imputed values will be removed after this step.\n"
        data_df = data_df.fillna(data_df.groupby(batch_series).transform("median"))
        data_df = data_df.fillna(data_df.median())

    Y = data_df.to_numpy()
    b = batch_series.to_numpy()

    # effects to preserve during batch correction (non-numeric columns one-hot encoded)
    X = None
    if cov_preserve_list is not None:
        x_df = metadata_df[cov_preserve_list]
        X = _encode(x_df, [
            c for c in cov_preserve_list if not pd.api.types.is_numeric_dtype(x_df[c])])

    # covariates to adjust for during batch correction (nominal columns one-hot encoded)
    C = None
    if cov_adjust_list is not None:
        C = _encode(metadata_df[cov_adjust_list], [
            c for c, dt in zip(cov_adjust_list, cov_adjust_list_dtypes) if dt == "nominal"])

    # fit on selected samples (default: all), transform all samples
    if fitsamples_idx_list is None:
        fit_mask = np.ones(len(Y), dtype=bool)
        log_string += _timestamp("Fit ComBat Class on all samples.")
    else:
        fit_mask = data_df.index.isin(fitsamples_idx_list)
        log_string += _timestamp("Fit ComBat Class on defined samples.")

    def _rows(A):
        return None if A is None else A[fit_mask]

    # ComBat needs at least 2 samples per batch in the samples used for fitting
    samples_per_batch = pd.Series(b[fit_mask]).value_counts()
    small_batches = samples_per_batch[samples_per_batch < 2]
    if len(small_batches) > 0:
        raise ValueError(
            "ComBat requires at least 2 samples per batch (in the samples used for fitting). "
            f"Batch(es) with fewer samples: {small_batches.to_dict()}.")

    combat_model = pycombat.Combat().fit(Y=Y[fit_mask], b=b[fit_mask], X=_rows(X), C=_rows(C))

    log_string += _timestamp("Transform data.")
    data_processed_df = pd.DataFrame(
        combat_model.transform(Y=Y, b=b, X=X, C=C),
        index=data_df.index,
        columns=data_df.columns)
    data_processed_df[missing_values] = np.nan

    # Check if output df consists of NA's exclusively
    if data_processed_df.isna().all().all():
        log_string += "###ERROR###: All values were transformed to NA by ComBat."\
                +"\n\t\t\t\tPlease filter the input data for features with high missingness or low variance.\n"
        return None, log_string

    log_string += _timestamp("Finished COMBAT batch correction successfully.")
    return data_processed_df, log_string
        
ADJUST_MODELS = ["ols", "ridge", "lasso", "elasticnet", "huber", "bayesian", "loess"]
ADJUST_DTYPES = ["continuous", "nominal", "ordinal"]


def check_adjust_parameters(adjust_cols, adjust_cols_dtypes, adjust_model, metadata_df):
    """
    Check covariates, datatypes and model for adjust_confounders(_batchwise) and
    cast the covariates in the metadata to their datatype
    (continuous: float, ordinal: int, nominal: str).

    Parameters
    ----------
    adjust_cols : list
        Metadata columns to correct for.
    adjust_cols_dtypes : list
        Datatype per column: "continuous", "nominal" or "ordinal".
    adjust_model : str
        Model name, one of ADJUST_MODELS.
    metadata_df : pd.DataFrame
        Metadata, samples as index.

    Returns
    -------
    metadata_df : pd.DataFrame
        Copy of the metadata with cast covariates.
    log_string : str
        "###ERROR###: ..." lines for every failed check, empty if all checks pass.
    """
    if adjust_cols is None or len(adjust_cols) == 0:
        return metadata_df, "###ERROR###: No correction variable defined in 'adjust_cols'.\n"
    if adjust_cols_dtypes is None or len(adjust_cols) != len(adjust_cols_dtypes):
        return metadata_df, "###ERROR###: Number of columns in 'adjust_cols' and number of datatypes in 'adjust_cols_dtypes' are different.\n"
    invalid_dtypes_list = [dt for dt in adjust_cols_dtypes if dt not in ADJUST_DTYPES]
    if len(invalid_dtypes_list) > 0:
        return metadata_df, f"###ERROR###: The following datatypes in 'adjust_cols_dtypes' are not valid: {invalid_dtypes_list}.\n"
    missing_cols_list = [var for var in adjust_cols if var not in metadata_df.columns]
    if len(missing_cols_list) > 0:
        return metadata_df, f"###ERROR###: Column(s) in 'adjust_cols' not found in metadata: {', '.join(map(str, missing_cols_list))}.\n"

    log_string = ""
    metadata_df = metadata_df.copy()
    for var in adjust_cols:
        n_na = int(metadata_df[var].isna().sum())
        if n_na > 0:
            log_string += f"###ERROR###: Column '{var}' contains {n_na} missing value(s).\n"
    if log_string:
        return metadata_df, log_string

    cast_types = {"continuous": float, "ordinal": int, "nominal": str}
    for var, dt in zip(adjust_cols, adjust_cols_dtypes):
        try:
            metadata_df[var] = metadata_df[var].astype(cast_types[dt])
        except (ValueError, TypeError):
            log_string += f"###ERROR###: Column '{var}' could not be cast to {dt}.\n"

    if adjust_model not in ADJUST_MODELS:
        log_string += f"###ERROR###: Model '{adjust_model}' not implemented, no correction applied."\
            + f"\n\t\t\t\tAllowed: {', '.join(ADJUST_MODELS)}.\n"

    return metadata_df, log_string


def drop_covariates_with_missing_values(adjust_cols, adjust_cols_dtypes, metadata_df):
    """
    Remove covariates with missing values in the metadata (used for adjust_confounders_batchwise).

    Parameters
    ----------
    adjust_cols : list
        Metadata columns to correct for.
    adjust_cols_dtypes : list
        Datatype per column.
    metadata_df : pd.DataFrame
        Metadata of the samples in the data, samples as index.

    Returns
    -------
    adjust_cols : list
        Columns without missing values.
    adjust_cols_dtypes : list
        Their datatypes.
    log_string : str
        One "###WARNING###: ..." line per removed column, empty if none was removed.

    Notes
    -----
    Invalid inputs (no columns, different lengths) are returned unchanged,
    they are reported by check_adjust_parameters.
    """
    if not adjust_cols or adjust_cols_dtypes is None or len(adjust_cols) != len(adjust_cols_dtypes):
        return adjust_cols, adjust_cols_dtypes, ""
    keep_cols_list, keep_dtypes_list, log_string = [], [], ""
    for var, dt in zip(adjust_cols, adjust_cols_dtypes):
        n_na = int(metadata_df[var].isna().sum()) if var in metadata_df.columns else 0
        if n_na > 0:
            log_string += f"###WARNING###: Column '{var}' contains {n_na} missing value(s), '{var}' is not used for the correction.\n"
        else:
            keep_cols_list.append(var)
            keep_dtypes_list.append(dt)
    return keep_cols_list, keep_dtypes_list, log_string


def check_loess_covariates(adjust_cols_list, adjust_cols_dtypes_list, metadata_df, min_unique=5):
    """
    LOESS needs a continuous covariate with enough distinct values, otherwise the
    local regression is singular and the fit fails for every feature
    (e.g. nominal covariates or ordinal covariates with few levels).

    author: CD

    Parameters
    ----------
    adjust_cols_list : list of str
        Covariates used for adjustment.
    adjust_cols_dtypes_list : list of str
        Data types of the covariates ('nominal', 'ordinal', 'continuous').
    metadata_df : pandas.DataFrame
        Metadata containing the covariates.
    min_unique : int, optional
        Minimum number of distinct values. The default is 5.

    Returns
    -------
    str
        Error message for the log, empty string if LOESS can be applied to all covariates.
    """
    log_string = ""
    for var, dt in zip(adjust_cols_list, adjust_cols_dtypes_list):
        n_unique = metadata_df[var].nunique()
        if dt != "continuous" or n_unique < min_unique:
            log_string += \
                f"###ERROR###: LOESS cannot be applied to covariate '{var}' ({dt}, {n_unique} distinct values)."\
                + f"\n\t\t\t\tLOESS requires a continuous covariate with at least {min_unique} distinct values."\
                + "\n\t\t\t\tPlease use a linear model (e.g. 'ols') for this covariate.\n"
    return log_string


def get_min_samples(m):
    """
    define minimum number of samples needed for fitting 
    rule of thumb: 10 times number of variables, 
    E.g. if fitting a model with 2 variables (InjectionIndex and NumberOfPrecursors simultaneously) 
    at least 20 samples are needed for fitting the model 
    and calculating the association of precursors with these two variables.
    
    #see #https://stats.stackexchange.com/questions/116132/regression-with-very-small-sample-size

    Parameters
    ----------
    m : int
        number of variables in the model.

    Returns
    -------
    int
        minimal number of samples needed to calculate association, statistical test or fit a model.

    """
    return(m * 10)

def get_ids_for_correction(
        data_df, metadata_df, adjust_cols_list, adjust_cols_dtypes_list,
        fitsamples_idx_list=None, alpha_significance=0.05):

    """
    Calculates association and p-value of IDs (e.g. precursors) with covariates
    to obtain relevant IDs for confounder correction.

    All features are tested at once (vectorized). Missing values are handled per
    feature: only samples that are measured for the feature AND annotated in the
    metadata are used. Results are identical to the scipy tests applied feature
    by feature.

    author: BZ, CD, Claude Opus 5.0 (For vectorization)

    Parameters:
    -----------
    data_df : pandas.DataFrame
        DataFrame containing the feature data (e.g., precursor intensities).
        Rows are samples, columns are features.

    metadata_df : pandas.DataFrame
        DataFrame containing metadata variables (e.g., age, sex, batch).
        Samples as index. Must include all columns listed in `adjust_cols_list`.
        Is not modified.

    adjust_cols_list : list of str
        List of metadata column names to consider for adjustment.

    adjust_cols_dtypes_list : list of str
        List of corresponding data types for each column in `adjust_cols_list`.
        Options: 'nominal', 'ordinal', or 'continuous'.

    fitsamples_idx_list : list-like, optional
        Optional list of sample indices used for the association tests.
        If None, all samples in `data_df` are used.

    alpha_significance : float, optional
        Significance threshold (e.g., 0.05). A covariate is used for adjustment
        of a feature if its p-value is below this threshold.

    Returns:
    --------
    corr_df : pandas.DataFrame
        One row per feature (sorted), three columns per covariate:
        - `<coef>_<covariate>`: association coefficient
          (`pointbiserialr_`, `spearmanr_`, `pearsonr_`; `anova_` columns stay NaN)
        - `pval_<covariate>`: p-value used for the decision
        - `comment_<covariate>`: status of the feature for this covariate
            - "adjusted": p-value < alpha_significance
            - "no association": p-value >= alpha_significance
            - "too few samples (n=.. < ..)": fewer than min. samples in total
            - "group 'X' too small (n=.. < ..)": smallest group below min. samples
            - "only one level": nominal covariate with a single level
            - "test not possible (e.g. constant values)": test returned NaN
            " (correlation and ANOVA disagree)" is appended to "adjusted" or
            "no association" if the p-value of the correlation leads to the
            opposite decision (nominal with 2 levels and ordinal covariates).
            adjust_confounders replaces "adjusted" by "not adjusted: <reason>" if
            the feature could not be corrected (too few fit samples, LOESS fit failed).
        Coefficient and p-value are NaN if the feature was not tested.

    log_string : str
        Empty at the moment. Features that are not corrected are documented in the
        comment columns of corr_df, a single warning is written by warn_not_corrected
        at the end of the correction.

    Notes:
    ------
    - Tests per data type (p-value used for the decision in brackets):
        - Nominal, 2 levels: point-biserial correlation + one-way ANOVA (ANOVA)
          Coding: first level in sorted order = 1, other level = 0.
        - Nominal, > 2 levels: one-way ANOVA (ANOVA), no coefficient
        - Ordinal: Spearman correlation + one-way ANOVA (ANOVA)
        - Continuous: Pearson correlation (Pearson)
    - Minimum number of samples (rule of thumb, see get_min_samples):
      10 * number of covariates in `adjust_cols_list`, required in total and,
      for nominal/ordinal covariates, in every group.
    - Groups are built from all levels of the covariate in `metadata_df`, also
      levels that do not occur in `fitsamples_idx_list`.
    - "adjusted" means a significant association. adjust_confounders can still
      skip the feature.
    """

    def _center_masked(V, M):
        """Center every column on the mean of its masked rows; unmasked rows -> 0."""
        with np.errstate(invalid="ignore", divide="ignore"):
            mean = np.where(M, V, 0.0).sum(axis=0) / M.sum(axis=0)
        return np.where(M, V - mean, 0.0)

    def _masked_pearson(X, Y, M):
        """Pearson r and two-sided p-value per column (= scipy.stats.pearsonr per column)."""
        dx = _center_masked(X, M)
        dy = _center_masked(Y, M)
        dof = M.sum(axis=0) - 2
        with np.errstate(invalid="ignore", divide="ignore"):
            r = (dx * dy).sum(axis=0) / np.sqrt((dx * dx).sum(axis=0) * (dy * dy).sum(axis=0))
            r = np.clip(r, -1.0, 1.0)
            t = r * np.sqrt(dof / (1.0 - r ** 2))
        return r, 2 * stats.t.sf(np.abs(t), dof)

    def _masked_rank_columns(Y, M):
        """Average ranks of every column, computed over its masked rows only."""
        return pd.DataFrame(np.where(M, Y, np.nan)).rank(axis=0).to_numpy()

    def _masked_rank_vector(x, M):
        """Average ranks of one covariate x, computed separately for every column of M
        (each feature has its own set of measured samples)."""
        levels, inv = np.unique(x, return_inverse=True)
        G = np.eye(len(levels))[inv]                 # samples x levels (one-hot)
        count = G.T @ M.astype(float)                # levels x features
        below = np.cumsum(count, axis=0) - count     # n samples with smaller value
        return (below + (count + 1) / 2)[inv, :]     # samples x features

    def _masked_anova(G, Y, M):
        """One-way ANOVA p-value per column (= scipy.stats.f_oneway per column),
        groups given by the one-hot matrix G (samples x groups)."""
        Mf = M.astype(float)
        Yc = _center_masked(Y, M)                    # grand mean 0 per feature
        n_g = G.T @ Mf                               # group sizes      (groups x features)
        s_g = G.T @ Yc                               # group sums
        q_g = G.T @ (Yc ** 2)                        # group sums of squares
        n = n_g.sum(axis=0)
        k = (n_g > 0).sum(axis=0)
        with np.errstate(invalid="ignore", divide="ignore"):
            ss_between = np.where(n_g > 0, s_g ** 2 / n_g, 0.0).sum(axis=0)
            ss_within = q_g.sum(axis=0) - ss_between
            F = (ss_between / (k - 1)) / (ss_within / (n - k))
        return stats.f.sf(F, k - 1, n - k)

    log_string = ""

    samples = data_df.index if fitsamples_idx_list is None else pd.Index(fitsamples_idx_list)
    features = data_df.columns.sort_values()
    Y = data_df.loc[samples, features].to_numpy(dtype=float)
    data_mask = ~np.isnan(Y)
    n_features = len(features)

    min_samples = get_min_samples(len(adjust_cols_list))
    corr_dict = {}

    for metadata_var, dt in zip(adjust_cols_list, adjust_cols_dtypes_list):
        meta = metadata_df.loc[samples, metadata_var]
        # samples measured for the feature AND annotated in metadata
        M = data_mask & meta.notna().to_numpy()[:, None]
        n_common = M.sum(axis=0)
        skip = n_common < min_samples
        skip_group = np.zeros(n_features, dtype=bool)

        r = np.full(n_features, np.nan)
        pval = np.full(n_features, np.nan)
        pval_corr = None

        if dt in ("nominal", "ordinal"):
            # groups as in the loop version: every level of the column in metadata_df
            levels = sorted(metadata_df[metadata_var].unique(), key=str)
            G = np.column_stack([(meta == lvl).to_numpy() for lvl in levels]).astype(float)
            n_group = (G.T @ M).astype(int)                    # levels x features
            skip_group = ~skip & (n_group < min_samples).any(axis=0)
            skip |= skip_group
            pval_anova = _masked_anova(G, Y, M)

        if dt == "nominal":
            if len(levels) == 2:
                coef_type_str = "pointbiserialr_"
                x = (meta == levels[0]).to_numpy(dtype=float)
                r, pval_corr = _masked_pearson(x[:, None], Y, M)
                pval = pval_anova
            elif len(levels) < 2:
                coef_type_str = "anova_"
                pval[:] = 1.0
            else:
                coef_type_str = "anova_"
                pval = pval_anova
        elif dt == "ordinal":
            coef_type_str = "spearmanr_"
            x = meta.to_numpy(dtype=float)
            r, pval_corr = _masked_pearson(
                _masked_rank_vector(x, M), _masked_rank_columns(Y, M), M)
            pval = pval_anova
        elif dt == "continuous":
            coef_type_str = "pearsonr_"
            x = meta.to_numpy(dtype=float)
            r, pval = _masked_pearson(x[:, None], Y, M)
        else:
            continue

        r = np.where(skip, np.nan, r)
        pval = np.where(skip, np.nan, pval)

        # features where correlation and ANOVA disagree on rejecting the null hypothesis
        # (documented in the comment column only)
        if pval_corr is not None:
            disagree = ~skip & (
                (pval <= alpha_significance) != (pval_corr <= alpha_significance))
        else:
            disagree = np.zeros(n_features, dtype=bool)

        corr_dict[coef_type_str + metadata_var] = r
        corr_dict["pval_" + metadata_var] = pval

        # status per feature: why this covariate is (not) used for correction
        # (same order of checks as in the loop version)
        only_one_level = dt == "nominal" and len(levels) < 2
        status_arr = np.select(
            [skip & ~skip_group,
             skip_group,
             np.full(n_features, only_one_level),
             np.isnan(pval),
             pval < alpha_significance],
            ["too few samples",
             "group too small",
             "only one level",
             "test not possible",
             "adjusted"],
            default="no association").astype(object)

        # comment column per covariate: status + details for skipped features
        comment_arr = status_arr.copy()
        for j in np.flatnonzero(status_arr == "too few samples"):
            comment_arr[j] = f"too few samples (n={n_common[j]} < {min_samples})"
        for j in np.flatnonzero(status_arr == "group too small"):
            g_min = n_group[:, j].argmin()
            comment_arr[j] = f"group '{levels[g_min]}' too small (n={n_group[g_min, j]} < {min_samples})"
        comment_arr[status_arr == "test not possible"] = "test not possible (e.g. constant values)"
        comment_arr[disagree] = comment_arr[disagree] + " (correlation and ANOVA disagree)"
        corr_dict["comment_" + metadata_var] = comment_arr

    corr_df = pd.DataFrame(corr_dict, index=features)
    return corr_df, log_string


def warn_not_corrected(corr_df, associations_fn="covariate_associations.tsv"):
    """
    Returns one warning if at least one feature was not corrected for at least
    one covariate (status in the comment columns of corr_df other than "adjusted",
    e.g. no significant association or too few samples).
    The warning gives the mean number of features that were not corrected over all
    fits, i.e. over all comment columns (one per covariate, and per batch for
    adjust_confounders_batchwise).
    Called once at the end of the adjust_confounders and adjust_confounders_batchwise
    correction, details per feature are given in the comment columns.

    author: CD

    Parameters
    ----------
    corr_df : pandas.DataFrame
        Association results with comment columns ("comment_<covariate>[_batch<batch>]").
    associations_fn : str, optional
        Name of the file corr_df is saved to.

    Returns
    -------
    str
        Warning for the log, empty string if every feature was corrected for every covariate.
    """
    comment_df = corr_df.filter(regex="^comment_")
    if comment_df.empty:
        return ""
    not_corrected_df = ~comment_df.apply(lambda col: col.astype(str).str.startswith("adjusted"))
    if not not_corrected_df.any().any():
        return ""
    # mean over all fits (comment columns) of the number of features not corrected
    n_features = len(corr_df)
    n_fits = comment_df.shape[1]
    mean_not_corrected = not_corrected_df.sum(axis=0).mean()
    log_string = f"###WARNING###: {mean_not_corrected:.1f}/{n_features} ({mean_not_corrected / n_features * 100:.2f}%) "\
        + f"precursors could not be corrected (mean over {n_fits} fit(s), e.g. no significant association,"\
        + " too few samples or failed LOESS fit)."\
        + f"\n\t\t\t\tPlease check the comment columns in {associations_fn}.\n"

    # LOESS: samples outside the covariate range of the fit samples are not corrected
    outside_range_series = comment_df.apply(
        lambda col: col.astype(str).str.contains("outside covariate range")).any(axis=1)
    if outside_range_series.any():
        log_string += \
            f"###WARNING###: LOESS: for {int(outside_range_series.sum())}/{n_features} precursors samples outside the covariate range"\
            + " of the fit samples were not corrected (in at least one fit)."\
            + f"\n\t\t\t\tPlease check the comment columns in {associations_fn}.\n"
    return log_string

def mask_removed_samples(masked_df, mask_description_df, input_samples, kept_samples, filter_name="Correction Missingness"):
    """
    Keep samples removed during correction in the mask and mark them: cells
    "measured and kept" of removed samples get the value of `filter_name`.

    Parameters
    ----------
    masked_df : pd.DataFrame
        Mask, precursors x samples.
    mask_description_df : pd.DataFrame
        Mask description, index `filter`, column `value`. `filter_name` is added
        (max value + 1) if not present.
    input_samples : list
        Samples of the data given to the module.
    kept_samples : list
        Samples of the corrected data.
    filter_name : str, optional
        Filter used for the removed samples. The default is "Correction Missingness".

    Returns
    -------
    masked_df, mask_description_df, removed_samples (list)
    """
    kept_set = set(kept_samples)
    removed_samples = [s for s in input_samples if s not in kept_set and s in masked_df.columns]
    if removed_samples:
        if filter_name not in mask_description_df.index:
            mask_description_df.loc[filter_name, "value"] = np.floor(mask_description_df["value"].max()) + 1
            mask_description_df = mask_description_df.astype("float32").sort_values("value")
        measured = masked_df[removed_samples] == mask_description_df.loc["measured and kept", "value"]
        masked_df[removed_samples] = masked_df[removed_samples].mask(measured, mask_description_df.loc[filter_name, "value"])
    return masked_df, mask_description_df, removed_samples


def adjust_confounders(
                data_df, metadata_df, model_string, adjust_cols_list,
                adjust_cols_dtypes_list, random_state, fitsamples_idx_list=None,
                alpha_significance=0.05, alphas_models=[-3,3,7], corr_df=None,
                log_label=None
            ):
        
    """
    Adjusts features in a data matrix by removing the influence of confounding variables 
    from the metadata using a specified regression model. It performs feature-wise analysis 
    and correction based on statistically significant associations between metadata variables 
    and data features.

    author: BZ, CD

    Parameters:
    -----------
    data_df : pandas.DataFrame
        DataFrame containing the feature data (e.g., gene expression).
        Rows are samples, columns are features.

    metadata_df : pandas.DataFrame
        DataFrame containing metadata variables (e.g., age, sex, batch).
        Must include all columns listed in `adjust_cols_list`.

    model_string : str
        Specifies which regression model to use for adjustment. Options:
        - 'ols': Ordinary Least Squares (basic linear regression)
            - Assumes independent variables; can overfit
        - 'ridge': Ridge Regression
            - Adds L2 penalty to reduce multicollinearity
        - 'lasso': Lasso Regression
            - Adds L1 penalty; performs variable selection
        - 'elasticnet': ElasticNet Regression
            - Combines L1 and L2 penalties; balances ridge and lasso
        - 'huber': Huber Regressor
            - Robust to outliers
        - 'bayesian': Bayesian Ridge Regression
            - Incorporates prior distributions; regularizes automatically
        - 'logistic': Logistic Regression
            - Classification-based model (not recommended for continuous feature adjustment)
        - 'loess': Local polynomial regression (non-parametric, robust to non-linearity)

    adjust_cols_list : list of str
        List of metadata column names to consider for adjustment.

    adjust_cols_dtypes_list : list of str
        List of corresponding data types for each column in `adjust_cols_list`.
        Options: 'nominal', 'ordinal', or 'continuous'.

    random_state : int
        Random state for reproducibility in models that require it (e.g., LassoCV, ElasticNetCV).

    fitsamples_idx_list : list-like, optional
        Optional list of sample indices to use for model fitting.
        If None, all samples in `data_df` are used.

    alpha_significance : float, optional
        Significance threshold (e.g., 0.05) for determining if a metadata variable is associated 
        with a feature and should be used for adjustment.

    alphas_models : list-like, optional
        List of alpha values for models with regularization (e.g., RidgeCV, LassoCV, ElasticNetCV).
    
    corr_df : pandas.DataFrame, optional
        DataFrame summarizing the association statistics between metadata and features.
        Includes correlation coefficients and p-values for each tested variable.
        If no significant association was found, NaN is reported for r and p-value.

    log_label : str, optional
        Added to the start/finish messages in the log, e.g. "MS.Batch 'B1'" for the
        batchwise adjustment.

    Returns:
    --------
    data_processed_df : pandas.DataFrame
        The adjusted feature matrix with confounding effects removed.

    log_string : str
        String summarizing the adjustment process, warnings, and errors encountered.

    corr_df : pandas.DataFrame
        DataFrame summarizing the association statistics between metadata and features.
        Includes correlation coefficients and p-values for each tested variable.
        If no significant association was found, NaN is reported for r and p-value.

    Notes:
    ------
    - Features significantly associated with metadata variables (based on `alpha_significance`) 
      are adjusted using the selected regression method.
    - Categorical metadata variables are one-hot encoded for regression modeling.
    - Model fitting is performed using standardized (z-scored) metadata.
    - Incomplete or mismatched sample indices between `data_df` and `metadata_df` are logged and dropped.
    - Uses ANOVA and correlation metrics (point-biserial, Spearman, Pearson) for assessing association:
        - Nominal variables: ANOVA and point-biserial
        - Ordinal variables: ANOVA and Spearman
        - Continuous variables: Pearson
    
    Warnings:
    ---------
    - Skips features if metadata groups contain fewer than 5 samples.
    - Disagreement between ANOVA and correlation test significance is reported.

    """
    metadata_df = metadata_df.copy()
    data_processed_df = data_df.copy()

    # what is corrected, e.g. "covariate(s) Age, Sex in MS.Batch 'B1'"
    adjustment_str = f"covariate(s) {', '.join(adjust_cols_list)}" + (f" in {log_label}" if log_label else "")

    log_string = ""
    log_string += time.strftime("%Y-%m-%d%t%H:%M:%S") + f"\tStart adjustment for {adjustment_str}.\n"

    #calculate the association and p-value for all IDs if not provided as function argument
    if corr_df is None:
        corr_df, log_str = get_ids_for_correction(data_df=data_processed_df,
                                                  metadata_df=metadata_df,
                                                  adjust_cols_list=adjust_cols_list,
                                                  adjust_cols_dtypes_list=adjust_cols_dtypes_list,
                                                  fitsamples_idx_list=fitsamples_idx_list,
                                                  alpha_significance=alpha_significance)
        log_string += log_str

    def _comment_cols(var):
        """Comment column(s) of a covariate: "comment_<var>", or "comment_<var>_batch<batch>"
        if corr_df was computed batchwise before (adjust_covariates_over_same_ids_per_batch)."""
        return [c for c in corr_df.columns
                if c == "comment_" + var or c.startswith("comment_" + var + "_batch")]

    def _comment_not_adjusted(idx, metadata_vars, reason):
        """Associated feature could not be corrected: document it in the comment columns.
        (summarized in the log by warn_not_corrected, comment no longer starts with "adjusted")"""
        for var in metadata_vars:
            for comment_col in _comment_cols(var):
                corr_df.loc[idx, comment_col] = f"not adjusted: {reason}"

    # iterate over features
    for idx in data_df.columns:
        metadata_vars = [] # collect variables that show significant associations with feature
        for metadata_var, dt in zip(adjust_cols_list,adjust_cols_dtypes_list):
            if corr_df.loc[idx, "pval_"+ metadata_var] < alpha_significance:
                metadata_vars.append(metadata_var)
        if len(metadata_vars)==0:
            continue
        
        min_samples = get_min_samples(m=len(metadata_vars))
    
        
        #transfer categorical covariates for model fitting
        idx_catgorical_list = [
            i for i, d in enumerate(
                adjust_cols_dtypes_list) if d == "nominal"]
        col_cat_list = [adjust_cols_list[i] for i in idx_catgorical_list]
        col_cat_list =  [c for c in col_cat_list if c in metadata_vars]
        if len(col_cat_list)> 0:

            C_cat=pd.get_dummies(
                metadata_df[col_cat_list].astype(str),
                prefix=col_cat_list,
                prefix_sep="__",
                drop_first=True)
            C=C_cat.join(metadata_df[metadata_vars].drop(col_cat_list,axis=1))
                    
        else:
            C=metadata_df[metadata_vars]

        #order profiles and C in the same manner, remove samples with missing values
        common_samples=list(data_processed_df[idx].dropna().index.intersection(C.index, sort=False))

        C=C.loc[common_samples]
        #data_df_sel=data_processed_df.loc[common_samples]

        # C_f -> independent variables for adjustment fit
        if fitsamples_idx_list is not None:
            C_f=C.loc[C.index.isin(fitsamples_idx_list)]
        else:
            C_f=C
        #define indices for fit
        sample_index=C_f.index
        
        if len(sample_index) < min_samples:
            _comment_not_adjusted(
                idx, metadata_vars, f"too few fit samples (n={len(sample_index)} < {min_samples})")
            continue
        
        #create a linear model with significantly associated/correlated metadata variables
        
        # z-scale independent variables
        # transformer will be fitted on defined samples only and applied 
        # to all data
        scaler=StandardScaler()
        scaler.fit(C_f)
        C_fz=scaler.transform(C_f)
        C_z=scaler.transform(C)

        if model_string=="ols":
            estimator=linear_model.LinearRegression()
        elif model_string=="ridge":
            estimator=linear_model.RidgeCV(
                alphas=alphas_models)           
        elif model_string=="lasso":
            estimator=linear_model.LassoCV(
                alphas=alphas_models, random_state=random_state)
        elif model_string=="elasticnet":
            estimator=linear_model.ElasticNetCV(
                alphas=alphas_models, random_state=random_state)
        elif model_string=="huber":
            estimator=linear_model.HuberRegressor()
        elif model_string=="bayesian":
            estimator=linear_model.BayesianRidge()
        elif model_string=="logistic":
            estimator=linear_model.LogisticRegression()
        # elif model_string=="GLM":
        #     pass

        median_abundance=data_processed_df.loc[common_samples, idx].median()
        if model_string in ["ols", "ridge", "lasso", "elasticnet", "huber", "bayesian"]:
            estimator.fit(C_fz, data_processed_df.loc[sample_index, idx])
            corr_df.loc[idx,"R2"] = estimator.score(C_fz,data_processed_df.loc[sample_index, idx])
            coefs = estimator.coef_
            n = estimator.intercept_  
            
            # apply correction
            for d in range(len(coefs)):
                data_processed_df.loc[common_samples, idx]=data_processed_df.loc[common_samples, idx] - coefs[d] * C_z[:,d]
            data_processed_df.loc[common_samples, idx] = data_processed_df.loc[common_samples, idx] - n + median_abundance

        elif model_string=="loess":
            from skmisc import loess
            estimator=loess.loess(C_fz, data_processed_df.loc[sample_index, idx])
            try:
                estimator.fit()
                # LOESS cannot extrapolate: correct only samples within the
                # covariate range of the fit samples, the others stay unchanged
                inside_range_arr = (
                    (C_z >= C_fz.min(axis=0)) & (C_z <= C_fz.max(axis=0))).all(axis=1)
                samples_inside_list = [
                    s for s, inside in zip(common_samples, inside_range_arr) if inside]
                pred_values=estimator.predict(C_z[inside_range_arr]).values
                pred_values_f=estimator.predict(C_fz).values
                # R2 on fit samples: measured values vs. LOESS prediction (as estimator.score for linear models)
                corr_df.loc[idx,"R2_"+";".join(metadata_vars)] = metrics.r2_score(
                    data_processed_df.loc[sample_index, idx], pred_values_f)
                data_processed_df.loc[samples_inside_list, idx] = \
                    data_processed_df.loc[samples_inside_list, idx] - pred_values + median_abundance

                # document samples that were not corrected in the comment column
                # (summarized in the log by warn_not_corrected)
                n_outside = int((~inside_range_arr).sum())
                if n_outside > 0:
                    for comment_col in _comment_cols(metadata_vars[0]):
                        corr_df.loc[idx, comment_col] = \
                            f"{corr_df.loc[idx, comment_col]} ({n_outside} sample(s) outside covariate range of fit samples not corrected)"
            except ValueError:
                # e.g. covariate with too few distinct values in the fit samples
                _comment_not_adjusted(idx, metadata_vars, "LOESS fit failed")
                continue

    log_string += time.strftime("%Y-%m-%d%t%H:%M:%S") + f"\tAdjustment finished for {adjustment_str}.\n"
    
    return data_processed_df, log_string, corr_df

def adjust_confounders_batchwise(
    data_df,
    metadata_df, 
    model_string, batch_level, random_state, 
    covariates, covariates_dtypes_list,
    alpha_significance=0.05, alphas_models=[-3,3,7],
    fitsamples_idx_list=None, correct_one_by_one=True, 
    correct_over_same_ids_per_batch=False):

    """
    Applies "adjust_confounders" function to batches of data, either 
    for all defined covariates at once or for every covariate
    separately. 

    author: BZ, CD

    Parameters
    ----------
    data_df : pandas.DataFrame
        DataFrame containing the input feature data.
        Rows are samples; columns are features (e.g., gene expression).

    metadata_df : pandas.DataFrame
        DataFrame containing sample-level metadata.
        Must include columns specified in `covariates` and the batch identifier column.

    model_string : str
        The regression model used for confounder adjustment. Options:
        - 'ols': Ordinary Least Squares
        - 'ridge': Ridge Regression (L2 regularization)
        - 'lasso': Lasso Regression (L1 regularization)
        - 'elasticnet': ElasticNet Regression (L1 + L2)
        - 'huber': Huber Regressor (robust to outliers)
        - 'bayesian': Bayesian Ridge Regression
        - 'logistic': Logistic Regression (classification, not recommended for continuous data)
        - 'loess': LOESS (non-parametric, local smoothing)

    batch_level : list of str
        A list containing the column name(s) in `metadata_df` representing batch identifiers.

    random_state : int
        Random seed for reproducibility in models that involve randomness (e.g., LassoCV).

    covariates : list of str
        Metadata column names to be used as confounders for adjustment.

    covariates_dtypes_list : list of str
        List indicating the data type of each covariate. Options:
        - 'nominal'
        - 'ordinal'
        - 'continuous'

    alpha_significance : float, optional (default=0.05)
        Threshold for statistical significance. Covariates with p-values below this 
        threshold are considered for adjustment.

    alphas_models : list-like, optional (default=[-3, 3, 7])
        Range (as powers of 10) for regularization strength in models like Ridge, 
        Lasso, or ElasticNet. Passed to `np.logspace()`.

    fitsamples_idx_list : list-like, optional
        Subset of sample indices to use for model fitting. If None, all samples 
        are used for fitting.

    correct_one_by_one : bool, optional (default=True)
        If True, corrects for each covariate independently. 
        If False, corrects for all covariates simultaneously.
        
    correct_over_same_ids_per_batch : bool, optional (default=True)
        If True, corrects all IDs which are associated with the covariate in any batch.
        If False, correct only IDs which are associated with the covariate per batch.

    Returns
    -------
    data_processed_df : pandas.DataFrame
        The adjusted feature matrix after removing confounding effects.

    log_string : str
        Log of the adjustment process, including messages, warnings, or errors.

    corr_df : pandas.DataFrame
        DataFrame summarizing associations between covariates and features 
        (e.g., R², p-values, correlations) before/after adjustment.
    """

    data_processed_df = data_df.copy()
    log_string = ""
    #select samples used to fit the model
    if fitsamples_idx_list is None:
        fitsamples_idx_list = list(data_df.index)
    # set for fast lookup; the sample order is always taken from idx_batch_list (reproducible)
    fitsamples_set = set(fitsamples_idx_list)

    corr_dfs=list()
    processed_df_list=list()
    
    #get batches
    batch_levels = sorted(metadata_df[batch_level[0]].unique())

    #batches without samples for model fitting are not corrected (samples passed on unchanged)
    batches_without_fitsamples = [
        batch for batch in batch_levels
        if not any(s in fitsamples_set for s in metadata_df.index[metadata_df[batch_level[0]]==batch])]
    if len(batches_without_fitsamples) > 0:
        log_string += \
            f"###WARNING###: No samples for model fitting in batch(es) of '{batch_level[0]}': {', '.join(map(str, batches_without_fitsamples))}."\
            + "\n\t\t\t\tSamples of these batches are not corrected. Adjust 'adjust_fitsamples_meta_column' and 'adjust_fitsamples_meta_level' to include them.\n"

    if correct_one_by_one: #correct for one covariate at a time
        for covariate, covariate_dtype in zip(covariates, covariates_dtypes_list):
            processed_batch_df_list = list()
            corr_dfs_covariate_list = list()
            #identify associated ids per batch
            if correct_over_same_ids_per_batch:
                corr_dfs_association = list()
                for batch in batch_levels:
                    #subset fitsamples to fitsamples in given batch
                    idx_batch_list = list(metadata_df[metadata_df[batch_level[0]]==batch].index)
                    fitsamples_idx_batch_list = [s for s in idx_batch_list if s in fitsamples_set]
                    corr_df_batch, log_str = get_ids_for_correction(data_df = data_processed_df,
                                                                    metadata_df = metadata_df,
                                                                    adjust_cols_list = [covariate],
                                                                    adjust_cols_dtypes_list = [covariate_dtype],
                                                                    fitsamples_idx_list = fitsamples_idx_batch_list,
                                                                    alpha_significance = alpha_significance)
                    corr_df_batch.columns = [col + "_batch"+str(batch) for col in corr_df_batch.columns]
                    corr_dfs_association.append(corr_df_batch)
                corr_df_covariate = pd.concat(corr_dfs_association,axis=1)
                #take min over corr_dfs to include all precursors significantly associated with covariates at any batch
                corr_df_covariate["pval_" + covariate] = corr_df_covariate[list(filter(lambda x: "pval_" + covariate in x, corr_df_covariate.columns))].min(axis=1)
            else:
                corr_df_covariate = None
            #batchwise correction
            for batch in tqdm(batch_levels):
                idx_batch_list = list(metadata_df[metadata_df[batch_level[0]]==batch].index)
                fitsamples_idx_batch_list = [s for s in idx_batch_list if s in fitsamples_set]
                if correct_over_same_ids_per_batch:
                    # columns of this batch only: exact suffix (substring match would also select "_batch10" for batch "1")
                    corr_df_batch = corr_df_covariate[list(filter(lambda x: x.endswith("_batch"+str(batch)), corr_df_covariate.columns)) + ["pval_" + covariate]]
                else:
                    corr_df_batch = None
                data_processed_batch_df, log_string_batch, corr_df_batch =  adjust_confounders(data_df = data_processed_df.loc[idx_batch_list],
                                                                                               metadata_df = metadata_df.loc[idx_batch_list],
                                                                                               model_string = model_string,
                                                                                               adjust_cols_list = [covariate],
                                                                                               adjust_cols_dtypes_list = [covariate_dtype],
                                                                                               random_state = random_state,
                                                                                               fitsamples_idx_list = fitsamples_idx_batch_list,
                                                                                               alpha_significance = alpha_significance,
                                                                                               alphas_models = np.logspace(*alphas_models),
                                                                                               corr_df = corr_df_batch,
                                                                                               log_label = f"{batch_level[0]} '{batch}'")
                log_string += log_string_batch
                if correct_over_same_ids_per_batch:
                    corr_df_batch.rename(columns={"R2":"R2_batch"+str(batch)},inplace=True)
                    corr_dfs_covariate_list.append(corr_df_batch.drop("pval_" + covariate,axis=1))
                else:
                    corr_df_batch.columns = [col + "_batch"+str(batch) for col in corr_df_batch.columns]
                    corr_dfs_covariate_list.append(corr_df_batch)
                processed_batch_df_list.append(data_processed_batch_df)
            #combine corrected data over batches, keep input sample order (as in the mask)
            data_processed_df = pd.concat(processed_batch_df_list,axis=0).loc[data_df.index]
            
            corr_df_covariate = pd.concat(corr_dfs_covariate_list,axis=1)
            if correct_over_same_ids_per_batch:
                #take min over corr_dfs to include all precursors significantly associated with covariates at any batch
                corr_df_covariate["pval_" + covariate] = corr_df_covariate[list(filter(lambda x: "pval_" + covariate in x, corr_df_covariate.columns))].min(axis=1)
            #combine_corr_dfs
            corr_dfs.append(corr_df_covariate)
        corr_df = pd.concat(corr_dfs,axis=1)
    else: #correct for all covariates at once
        #identify associated ids per batch
        if correct_over_same_ids_per_batch:
            #create a list with corr_df for every batch
            corr_dfs_association = list()
            for batch in batch_levels:
                #subset fitsamples to fitsamples in given batch
                idx_batch_list = list(metadata_df[metadata_df[batch_level[0]]==batch].index)
                fitsamples_idx_batch_list = [s for s in idx_batch_list if s in fitsamples_set]
                corr_df_batch, log_str = get_ids_for_correction(data_df = data_processed_df,
                                                                metadata_df = metadata_df,
                                                                adjust_cols_list = covariates,
                                                                adjust_cols_dtypes_list = covariates_dtypes_list,
                                                                fitsamples_idx_list = fitsamples_idx_batch_list,
                                                                alpha_significance = alpha_significance)
                corr_df_batch.columns = [col + "_batch"+str(batch) for col in corr_df_batch.columns]
                corr_dfs_association.append(corr_df_batch)
            #concatenate all corr_dfs over batches
            corr_pre_df = pd.concat(corr_dfs_association,axis=1)
            #take min per precursor (axis=1) over batches, per covariate, to include all precursors significantly associated with a covariate in any batch
            #TO BE CHECKED
            pval_cols = ["pval_" + covariate for covariate in covariates]
            for covariate in covariates:
                corr_pre_df["pval_" + covariate] = corr_pre_df[["pval_" + covariate + "_batch" + str(batch) for batch in batch_levels]].min(axis=1)
        else:
            corr_pre_df = None
        #batchwise correction
        for batch in tqdm(batch_levels):
            #subset fitsamples to fitsamples in given batch
            idx_batch_list = list(metadata_df[metadata_df[batch_level[0]]==batch].index)
            fitsamples_idx_batch_list = [s for s in idx_batch_list if s in fitsamples_set]

            if correct_over_same_ids_per_batch:
                #columns of this batch (exact suffix) + combined p-values; copy, as adjust_confounders writes R2 and comments into corr_df (as in the one-by-one path)
                corr_df_in = corr_pre_df[list(filter(lambda x: x.endswith("_batch"+str(batch)), corr_pre_df.columns)) + pval_cols].copy()
            else:
                corr_df_in = None

            #call correction
            (
                data_processed_batch_df, log_string_batch,
                corr_df_batch
            ) =  adjust_confounders(
                data_df = data_processed_df.loc[idx_batch_list],
                metadata_df = metadata_df.loc[idx_batch_list],
                model_string = model_string,
                adjust_cols_list = covariates,
                adjust_cols_dtypes_list = covariates_dtypes_list,
                random_state = random_state,
                fitsamples_idx_list = fitsamples_idx_batch_list,
                alpha_significance = alpha_significance,
                alphas_models = np.logspace(*alphas_models),
                corr_df = corr_df_in,
                log_label = f"{batch_level[0]} '{batch}'"
                )

            log_string += log_string_batch
            processed_df_list.append(data_processed_batch_df)

            #save corr_df_batch to list
            if correct_over_same_ids_per_batch:
                corr_df_batch = corr_df_batch.rename(columns={"R2":"R2_batch"+str(batch)}).drop(columns=pval_cols)
            else:
                corr_df_batch.columns = [col + "_batch"+str(batch) for col in corr_df_batch.columns]
            corr_dfs.append(corr_df_batch)

        # #concatenate all corrected profiles, keep input sample order (as in the mask)
        data_processed_df=pd.concat(processed_df_list,axis=0).loc[data_df.index]

        #concatenate all corr_dfs over batches
        corr_df = pd.concat(corr_dfs,axis=1)

        if correct_over_same_ids_per_batch:
            #add combined p-values (per-batch columns, comments and R2 are already in corr_df)
            corr_df[pval_cols] = corr_pre_df[pval_cols]

    # one warning if any feature was not corrected for any covariate in any batch
    log_string += warn_not_corrected(corr_df)
    log_string += time.strftime("%Y-%m-%d%t%H:%M:%S") + "\tBatchwise Adjustment finished!\n"
    
    return data_processed_df, log_string, corr_df    

#%%

if __name__ == "__main__":

    warnings.filterwarnings("ignore")
    module = "CORRECTION"
    #set parameters
    if len(sys.argv) <= 1:
        #if script called within python
        ## counter
        ## workdir
        ## data
        ## metadata
        ## log file
        skip_parser = True
        (
            data_df_fp, param_fp, out_dir_fp, meta_df_fp, log_file, 
            idmap_fp, counter, outname) = helper.skip_parser_init(module)
    else:
        #if script called from terminal
        skip_parser = False
        data_df_fp = None
        param_fp = None
        out_dir_fp = None
        meta_df_fp = None
        log_file = None
        idmap_fp = None
        counter = None
        outname = None
    exit_module = not skip_parser
    
    (
        data_df, parameters_dict, id_mapping_df, 
        seed, log_string, metadata_df, masked_df, 
        mask_description_df, out_dir_fp, outname, log_file, counter
        ) = helper.init_module(
            module = module, 
            get_metadata=True, 
            get_id_mapping=True, 
            get_mask=True, 
            return_data_fp_only=False,
            skip_parser=skip_parser,
            data_df_fp=data_df_fp,
            param_fp=param_fp,
            out_dir_fp=out_dir_fp,
            meta_df_fp=meta_df_fp,
            log_file=log_file,
            idmap_fp=idmap_fp,
            counter=counter,
            outname=outname)

    # Check if loading was successful, else pass error to log and exit   
    helper.logger(log_file,log_string)
    if metadata_df is None:
        helper.logger(log_file,"###ERROR###: Metadata loading failed.\n")
        if exit_module:
            sys.exit("###ERROR###: Metadata loading failed.")
    if "###WARNING###" in log_string:
        helper.logger(log_file, f"###ERROR###: Metadata does not contain the column '{parameters_dict['metadata_filename_column']}' defined by 'metadata_filename_column'.\n")
        if exit_module:
            sys.exit(f"###ERROR###: Metadata does not contain the column '{parameters_dict['metadata_filename_column']}' defined by 'metadata_filename_column'.")

    # reset log string
    log_string = ""
    # set index in metadata
    metadata_df.set_index(parameters_dict["metadata_sample_column"], inplace=True, drop=False)
    # samples given to the module (removed samples are marked in the mask before saving)
    input_samples_list = list(data_df.columns)
    # missing method parameter: handled as unknown method (warning, data passed on)
    parameters_dict.setdefault("correct_method", None)
   
    # -------------------------------------------------------------------------#
    # Check Compatibility of feature data and meta data                        #
    # -------------------------------------------------------------------------#
    
    # check if batchcolumns in metafile
    if parameters_dict["correct_method"] in ["harmony", "combat", "adjust_confounders_batchwise"]:
        log_string_batchcol = ""

        for batch_col in parameters_dict["batch_cols_meta"]:
            if batch_col not in metadata_df.columns:
                log_string_batchcol += f"###ERROR###: Batch column '{batch_col}' not found in metadata.\n"
        if "###ERROR" in log_string_batchcol:
            log_string += log_string_batchcol
            helper.logger(log_file, log_string)
            if exit_module:
                sys.exit(1)

    # check if data and meta file consist of same samples
    # only keep intersect on index
    common_idx_list = list(
        data_df.columns[data_df.columns.isin(metadata_df.index)])
    
    data_df = data_df.loc[:, common_idx_list]
    metadata_df = metadata_df.loc[common_idx_list]
    
    # Warn user that some samples do not have a batch annotation and drop them
    if parameters_dict["correct_method"] in [
        "harmony", "combat", "adjust_confounders_batchwise"]:

        for batch_col in parameters_dict["batch_cols_meta"]:
            samples_na_list = list(metadata_df.index[metadata_df[batch_col].isna()])

            if len(samples_na_list) > 0:
                helper.logger(log_file,
                    f"###WARNING###: {len(samples_na_list)} sample(s) without value in batch column '{batch_col}' will be dropped:"
                    + "\n\t\t\t\t" + ", ".join(map(str, samples_na_list)) + "\n")
                # data_df: precursors as rows, samples as columns (not transposed yet)
                data_df = data_df.drop(columns=samples_na_list)
                metadata_df = metadata_df.drop(index=samples_na_list)

    # Exit module if there is only one level in a batch column of the meta file
    # (not needed for adjust_confounders_batchwise, one batch is a valid case there)
    if parameters_dict["correct_method"] in ["harmony", "combat"]:
        for batch_col in parameters_dict["batch_cols_meta"]:
            if metadata_df[batch_col].nunique() < 2:
                helper.logger(log_file,
                        f"###ERROR###: Batch column '{batch_col}' has only one level ({', '.join(map(str, metadata_df[batch_col].dropna().unique()))})."\
                        + "\n\t\t\t\tMultiple levels are required to perform batch correction.\n")
                if exit_module:
                    sys.exit(1)

    # Add check if some precursors are not present in every batch 
    if parameters_dict["correct_method"] in ["combat", "harmony"]:
        if parameters_dict["check_feature_presence_batch"]:
            batch_presence_th = parameters_dict["presence_batch_threshold"]
            
            flag_presence_batch = False
            log_str_presence = ""

            presence_dfs = {batch: {} for batch in parameters_dict["batch_cols_meta"]}
            missing_precursors_batch = set()
            
            
            # Check if presence is below th in any batch
            for batch in parameters_dict["batch_cols_meta"]:
                presence_batch_df = (
                    data_df.T
                    .notna()
                    .groupby(metadata_df[batch])
                    .mean()
                )
                if (presence_batch_df<batch_presence_th).sum(axis=1).sum() > 0:
                    log_str_presence += \
                        f"###ERROR###: Not every precursor has a presence of >= {batch_presence_th*100:.0f}% in every level of batch column '{batch}'."\
                        + "\n\t\t\t\tNumber of precursors below threshold per batch:\n"
                    for batch_level in presence_batch_df.index:
                        n_missing_batch_level = (
                            presence_batch_df<batch_presence_th).sum(axis=1).loc[batch_level]
                        log_str_presence += f"\t\t\t\t{batch} {batch_level}: {n_missing_batch_level}\n"
                        presence_dfs[batch][batch_level] = list(
                            data_df.index[(presence_batch_df<batch_presence_th).loc[batch_level]==True]
                            )
                        missing_precursors_batch = missing_precursors_batch.union(set(presence_dfs[batch][batch_level]))
                    
                    flag_presence_batch = True
            missing_precursors_batch = list(missing_precursors_batch)


            if flag_presence_batch:
                helper.logger(log_file, log_str_presence)
            else:
                helper.logger(log_file, time.strftime("%Y-%m-%d%t%H:%M:%S") + f"\tAll precursors have a presence of >= {batch_presence_th*100:.0f}% in all batches.\n")



            if flag_presence_batch:
                presence_doc_df = (
                    pd.DataFrame(
                        [
                            (precursor, f"{batch}_{batch_level}")
                            for batch, levels in presence_dfs.items()
                            for batch_level, precursors in levels.items()
                            for precursor in precursors
                        ],
                        columns=["Precursor.Id", "include_correction_batch"],
                    )
                    .groupby("Precursor.Id", as_index=True)
                    .agg({"include_correction_batch":lambda x: ", ".join(sorted(set(x)))})
                )
                
                # manipulate id-mapping by adding missingngess in batch
                id_mapping_df["include_correction"] = \
                    ~id_mapping_df["Precursor.Id"].isin(missing_precursors_batch)
                id_mapping_df["include_correction_batch"] = \
                    id_mapping_df["Precursor.Id"].map(presence_doc_df["include_correction_batch"])

                id_mapping_df.to_csv(
                    os.path.join(out_dir_fp, "id_mapping.tsv"), index=False, sep="\t")
                sys.exit("###ERROR###: Precursor presence in some batches below threshold.")
    
    # transpose data
    data_df = data_df.T
    # reset list of fit samples
    fitsamples_idx_list = None
    
    # -------------------------------------------------------------------------#
    # Perform Correction                                                 #
    # -------------------------------------------------------------------------#
    
    try:
        # adjust_confounders_batchwise: covariates with missing values are not used
        log_string_na = ""
        if parameters_dict["correct_method"] == "adjust_confounders_batchwise":
            parameters_dict["adjust_cols"], parameters_dict["adjust_cols_dtypes"], log_string_na = \
                drop_covariates_with_missing_values(
                    parameters_dict["adjust_cols"], parameters_dict["adjust_cols_dtypes"], metadata_df)
            log_string += log_string_na

        if parameters_dict["correct_method"] == "harmony":

            # harmony does not terminate for fewer than HARMONY_MIN_SAMPLES samples
            if data_df.shape[0] < HARMONY_MIN_SAMPLES:
                log_string += \
                        f"###ERROR###: Harmony requires at least {HARMONY_MIN_SAMPLES} samples, "\
                        +f"but only {data_df.shape[0]} samples are given.\n"
                helper.logger(log_file,log_string)
                if exit_module:
                    sys.exit(1)

            # translate harmony parameter from dict
            harmony_kwargs_dict = {
                    "_".join(k.split("_")[1:]):v for k,v in parameters_dict.items()
                    if k.startswith("harmony")}
    
            data_processed_df, log_string_harmony = batchcorrect_harmony(
                data_df, metadata_df, 
                parameters_dict["batch_cols_meta"],
                seed=seed, 
                **harmony_kwargs_dict
            )
            log_string += log_string_harmony
    
        elif parameters_dict["correct_method"] == "combat":
    
            # Check if only one batch col is defined!
            if len(parameters_dict["batch_cols_meta"]) > 1:
                info_batch_str = \
                        "###ERROR###: ComBat is only implemented for one batch column."\
                        +f"\n\t\t\t\t{len(parameters_dict['batch_cols_meta'])} columns are provided in 'batch_cols_meta': {parameters_dict['batch_cols_meta']}.\n"
                log_string += info_batch_str
                helper.logger(log_file,log_string)
                if exit_module:
                    sys.exit(1)
    
            # translate combat parameter from dict 
            combat_kwargs_dict = {
                    "_".join(k.split("_")[1:]):v for k,v in parameters_dict.items()
                    if k.startswith("combat")}
            if combat_kwargs_dict["fitsamples_meta_column"] is not None and combat_kwargs_dict["fitsamples_meta_level"] is not None:
                fit_col = combat_kwargs_dict["fitsamples_meta_column"]
                fit_level = combat_kwargs_dict["fitsamples_meta_level"]
                
                fitsamples_idx_list = list(metadata_df[metadata_df[fit_col]==fit_level].index)
                info_fitsamples_str = \
                        time.strftime("%Y-%m-%d%t%H:%M:%S") \
                        +f"\tCOMBAT will be fitted on {len(fitsamples_idx_list)} samples."\
                        +f"\n\t\t\t\tLevel {fit_level} in meta column {fit_col} will be used to fit COMBAT Model."  + "\n"
                log_string += info_fitsamples_str
    
                # Check whether the same batch levels are defined in samples
                # fitting combat and the ones and the rest of the dataset
    
                levels_fitsamples = set(
                    metadata_df.loc[
                        fitsamples_idx_list, parameters_dict["batch_cols_meta"][0]])
                levels_data = set(
                    metadata_df[parameters_dict["batch_cols_meta"][0]])
                if len(levels_data) != len(levels_fitsamples):
                    info_fitsamples_str = \
                        f"###WARNING###: Uneven numbers of batch levels in whole dataset (n={len(levels_data)}) and samples selected to fit ComBat model (n={len(levels_fitsamples)})."\
                        +f"\n\t\t\t\tLevel(s) {list(levels_data-levels_fitsamples)} do not appear in samples to fit model, these samples will be discarded.\n"
                    log_string += info_fitsamples_str
                # Remove samples of batch levels do not appear in fit samples
                metadata_df = metadata_df[
                    ~metadata_df[parameters_dict["batch_cols_meta"][0]].isin(
                        list(levels_data-levels_fitsamples))]
                data_df = data_df.loc[metadata_df.index]


            if parameters_dict["combat_cols_adjust_dtypes"] is None:
                parameters_dict["combat_cols_adjust_dtypes"] = []

            # ComBat needs at least 2 samples per batch (in the samples used for fitting)
            fit_idx = data_df.index if fitsamples_idx_list is None else \
                data_df.index[data_df.index.isin(fitsamples_idx_list)]
            samples_per_batch = metadata_df.loc[fit_idx, parameters_dict["batch_cols_meta"][0]].astype(str).value_counts()
            small_batches = samples_per_batch[samples_per_batch < 2]
            if len(small_batches) > 0:
                log_string += \
                        "###ERROR###: ComBat requires at least 2 samples per batch (in the samples used for fitting)."\
                        +f"\n\t\t\t\tBatch(es) with fewer samples in '{parameters_dict['batch_cols_meta'][0]}': {small_batches.to_dict()}.\n"
                helper.logger(log_file,log_string)
                if exit_module:
                    sys.exit(1)

            data_processed_df, log_string_combat = batchcorrect_combat(
                data_df = data_df,
                metadata_df = metadata_df,
                batch_key = parameters_dict["batch_cols_meta"][0],
                fitsamples_idx_list=fitsamples_idx_list,
                cov_preserve_list = parameters_dict["combat_cols_preserve_meta"],
                cov_adjust_list = parameters_dict["combat_cols_adjust_meta"],
                cov_adjust_list_dtypes = parameters_dict["combat_cols_adjust_dtypes"]
            )
            log_string += log_string_combat
            if data_processed_df is None:
                helper.logger(log_file, log_string)
                if exit_module:
                    sys.exit(1)

        elif parameters_dict["correct_method"] == "adjust_confounders":

            # check covariates, datatypes and model, cast covariates
            metadata_df, log_string_check = check_adjust_parameters(
                parameters_dict["adjust_cols"], parameters_dict["adjust_cols_dtypes"],
                parameters_dict["adjust_model"], metadata_df)
            log_string += log_string_check
            if "###ERROR###" in log_string_check:
                helper.logger(log_file, log_string)
                if exit_module:
                    sys.exit(1)

            #if adjustment model is LOESS, switch adjust_covariates_onebyone on because LOESS correction cannot deal with several variables
            if parameters_dict["adjust_model"] == "loess" and not parameters_dict["adjust_covariates_onebyone"]:
                parameters_dict["adjust_covariates_onebyone"] = 1
                log_string += "###WARNING###: 'adjust_covariates_onebyone' set to 1 for 'adjust_model' LOESS."\
                    + "\n\t\t\t\tLOESS cannot be applied to correct for several variables at once.\n"

            # LOESS needs continuous covariates with enough distinct values
            # (error is handled by the ERROR check below)
            if parameters_dict["adjust_model"] == "loess":
                log_string += check_loess_covariates(
                    parameters_dict["adjust_cols"], parameters_dict["adjust_cols_dtypes"], metadata_df)

            if parameters_dict["adjust_fitsamples_meta_column"] is not None and parameters_dict["adjust_fitsamples_meta_level"] is not None:
                
                fit_col = parameters_dict["adjust_fitsamples_meta_column"]
                fit_level = parameters_dict["adjust_fitsamples_meta_level"]
                fitsamples_idx_list = list(metadata_df[metadata_df[fit_col]==fit_level].index)
                info_fitsamples_str = \
                        time.strftime("%Y-%m-%d%t%H:%M:%S") \
                        +f"\tAdjustment models will be fitted on {len(fitsamples_idx_list)} samples."\
                        +f"\n\t\t\t\tLevel {fit_level} in meta column {fit_col} will be used to adjust samples."  + "\n"
                log_string += info_fitsamples_str
    
                # Check whether the same levels are defined in samples #DO WE NEEDED? Does not work for continuous variables anyway #???
                """
                levels_fitsamples = set(
                    metadata_df.loc[
                        fitsamples_idx_list, parameters_dict["adjust_cols"][0]])
                levels_data = set(
                    metadata_df[parameters_dict["adjust_cols"][0]])
                if len(levels_data) != len(levels_fitsamples):
                    info_fitsamples_str = \
                        time.strftime("%Y-%m-%d%t%H:%M:%S: ") \
                        +f"###WARNING###: Uneven numbers of batch levels in whole dataset (n={len(levels_data)}) and samples selected to fit adjustment model (n={len(levels_fitsamples)}).\n"\
                        +f"Level(s) {list(levels_data-levels_fitsamples)} do not appear in samples to fit model and samples will be discarded"  + "\n"
                    log_string += info_fitsamples_str
                # Remove samples of batch levels do not appear in fit samples
                metadata_df = metadata_df[
                    ~metadata_df[parameters_dict["adjust_cols"][0]].isin(
                        list(levels_data-levels_fitsamples))]
                data_df = data_df.loc[metadata_df.index]
                """
                
            if "ERROR" in log_string:
                # Exit module because of error
                helper.logger(log_file,log_string)
                if exit_module:
                    sys.exit(1)
            
            else:
                if parameters_dict["adjust_covariates_onebyone"]:   
                    data_processed_df = data_df
                    corr_df, log_str = get_ids_for_correction(data_df=data_processed_df,
                                                                metadata_df=metadata_df,
                                                                adjust_cols_list=parameters_dict["adjust_cols"],
                                                                adjust_cols_dtypes_list=parameters_dict["adjust_cols_dtypes"],
                                                                fitsamples_idx_list=fitsamples_idx_list,
                                                                alpha_significance=parameters_dict["adjust_alpha"])
                    log_string += log_str
                    for c in range(len(parameters_dict["adjust_cols"])):
                        data_processed_df, log_string_adjust, corr_df = adjust_confounders(
                            data_df = data_processed_df,
                            metadata_df = metadata_df,
                            model_string = parameters_dict['adjust_model'],
                            adjust_cols_list = [parameters_dict["adjust_cols"][c]],
                            adjust_cols_dtypes_list = [parameters_dict["adjust_cols_dtypes"][c]],
                            random_state = seed,
                            fitsamples_idx_list = fitsamples_idx_list,
                            alpha_significance = parameters_dict["adjust_alpha"],
                            alphas_models = np.logspace(*parameters_dict["adjust_alphas_models"]),
                            corr_df = corr_df)
                        log_string += log_string_adjust
                        
                else:
                    data_processed_df, log_string_adjust, corr_df = adjust_confounders(
                        data_df = data_df,
                        metadata_df = metadata_df,
                        model_string = parameters_dict['adjust_model'],
                        adjust_cols_list = parameters_dict["adjust_cols"],
                        adjust_cols_dtypes_list = parameters_dict["adjust_cols_dtypes"],
                        random_state = seed,
                        fitsamples_idx_list = fitsamples_idx_list,
                        alpha_significance = parameters_dict["adjust_alpha"],
                        alphas_models = np.logspace(*parameters_dict["adjust_alphas_models"]),
                        corr_df = None)

                # one warning (after all covariates) if any feature was not corrected for any covariate
                log_string += warn_not_corrected(corr_df)

                #save dataframe with correlation coefficients, association pvalues and comments
                corr_df.to_csv(os.path.join(out_dir_fp,"covariate_associations.tsv"), sep="\t")
    
        elif parameters_dict["correct_method"] == "adjust_confounders_batchwise" and log_string_na and not parameters_dict["adjust_cols"]:
            data_processed_df = data_df
            log_string += "###WARNING###: No covariate without missing values left, no correction applied.\n"

        elif parameters_dict["correct_method"] == "adjust_confounders_batchwise":

            # check covariates, datatypes and model, cast covariates
            metadata_df, log_string_check = check_adjust_parameters(
                parameters_dict["adjust_cols"], parameters_dict["adjust_cols_dtypes"],
                parameters_dict["adjust_model"], metadata_df)
            log_string += log_string_check
            if "###ERROR###" in log_string_check:
                helper.logger(log_file, log_string)
                if exit_module:
                    sys.exit(1)
            
            #if adjustment model is LOESS, switch adjust_covariates_onebyone on because LOESS correction cannot deal with several variables
            if parameters_dict["adjust_model"] == "loess" and not parameters_dict["adjust_covariates_onebyone"]:
                parameters_dict["adjust_covariates_onebyone"] = 1
                log_string += "###WARNING###: 'adjust_covariates_onebyone' set to 1 for 'adjust_model' LOESS."\
                    + "\n\t\t\t\tLOESS cannot be applied to correct for several variables at once.\n"

            # LOESS needs continuous covariates with enough distinct values
            if parameters_dict["adjust_model"] == "loess":
                log_string_loess = check_loess_covariates(
                    parameters_dict["adjust_cols"], parameters_dict["adjust_cols_dtypes"], metadata_df)
                if log_string_loess:
                    log_string += log_string_loess
                    helper.logger(log_file, log_string)
                    if exit_module:
                        sys.exit(1)


            fitsamples_idx_list = None
            if parameters_dict["adjust_fitsamples_meta_column"] is not None and parameters_dict["adjust_fitsamples_meta_level"] is not None:
                
                fit_col = parameters_dict["adjust_fitsamples_meta_column"]
                fit_level = parameters_dict["adjust_fitsamples_meta_level"]
                #check if fit_col is in metadata_df
                if fit_col not in metadata_df.columns:
                    log_string += \
                    f"###ERROR###: Column '{fit_col}' as defined by 'adjust_fitsamples_meta_column' not found in metadata.\n"
                    helper.logger(log_file,log_string)
                    if exit_module:
                        sys.exit(1)
                # check if fit_value is in metadata_df[fit_col]
                # compare as string: metadata columns may be numeric, the parameter is a string
                is_fit_series = metadata_df[fit_col].astype(str) == str(fit_level)
                if not is_fit_series.any():
                    log_string += \
                    f"###ERROR###: Value '{fit_level}' as defined by 'adjust_fitsamples_meta_level' not found in column '{fit_col}' in metadata.\n"
                    helper.logger(log_file,log_string)
                    if exit_module:
                        sys.exit(1)
                fitsamples_idx_list = list(metadata_df.index[is_fit_series])
                info_fitsamples_str = \
                        time.strftime("%Y-%m-%d%t%H:%M:%S") \
                        +f"\tCorrection model will be fitted on {len(fitsamples_idx_list)} samples."\
                        +f"\n\t\t\t\tLevel {fit_level} in meta column {fit_col} will be used to fit {parameters_dict['adjust_model']} Model for covariate correction."  + "\n"
                log_string += info_fitsamples_str
            
            data_processed_df, log_string_batchwise, corr_df = adjust_confounders_batchwise(
                data_df=data_df,
                metadata_df=metadata_df,
                model_string=parameters_dict["adjust_model"],
                batch_level=parameters_dict["batch_cols_meta"],
                random_state=seed,
                covariates=parameters_dict["adjust_cols"],
                covariates_dtypes_list=parameters_dict["adjust_cols_dtypes"],
                alpha_significance=parameters_dict["adjust_alpha"],
                alphas_models=parameters_dict["adjust_alphas_models"],
                fitsamples_idx_list=fitsamples_idx_list,
                correct_one_by_one=parameters_dict["adjust_covariates_onebyone"],
                correct_over_same_ids_per_batch=parameters_dict["adjust_covariates_over_same_ids_per_batch"])
            log_string += log_string_batchwise

             #save dataframe with correlation coefficients, association pvalues and comments
            corr_df.to_csv(os.path.join(out_dir_fp,"covariate_associations.tsv"),sep="\t")
            
        else:
            data_processed_df = data_df
            log_string += f"###WARNING###: Unknown correction method '{parameters_dict['correct_method']}', no correction applied."\
                + f" Allowed: {', '.join(CORRECTION_METHODS)} (limma and combat_r run in R).\n"
    except Exception as e:
                e_type, e_obj, e_tb = sys.exc_info()
                script_name = os.path.split(e_tb.tb_frame.f_code.co_filename)[1]
                helper.logger(log_file, f"###ERROR###: Module {script_name} ran into an error at line {e_tb.tb_lineno}: {e}\n")
                if exit_module:
                    sys.exit("Correction exited with an error.")

    data_processed_df = data_processed_df.T

    # samples removed in this module stay in the mask, marked as "Correction Missingness"
    masked_df, mask_description_df, removed_samples_list = mask_removed_samples(
        masked_df, mask_description_df,
        input_samples=input_samples_list, kept_samples=list(data_processed_df.columns))
    if removed_samples_list:
        log_string += f"###WARNING###: {len(removed_samples_list)} sample(s) removed during correction, marked as 'Correction Missingness' in the mask:"\
            + "\n\t\t\t\t" + ", ".join(map(str, removed_samples_list)) + "\n"

    helper.close_module(data_processed_df=data_processed_df, 
                        masked_df=masked_df, 
                        mask_description_df=mask_description_df, 
                        log_file=log_file, module_output=log_string,
                        out_dir_fp=out_dir_fp, outname=outname, mask=True, exit_module=exit_module)
