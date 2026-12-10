"""
Input: wide-format data
Output: imputed wide-format data

Missingness estimation functions
    - assign_missingness: determines whether no precursor per protein is measured
    - detection_probability_curve: Fits logistic regression to precursor detection probability and calculates a decision boundary for missingness classification
    - intensity_dependent_missingness_estimation: models Completeness over precursor intensity to classify precursor missingness into missing at random or not at random.
Imputation functions
    - graphbased_imputation: Graph-based approach to impute missing precursors.
    - knn_imputation: k-nearest neighbours imputation on peptide or protein matrix.
    - minval_imputation: minimum value imputation on peptide or protein matrix.
    - meanval_imputation: mean value imputation on peptide or protein matrix.
    - medianval_imputation: median value imputation on peptide or protein matrix.
    - bpca_fill: Bayesian PCA imputation on peptide or protein matrix, errors are ommited by skipping IDs with less than 2 values.
    - _bpca_fill_core: Bayesian PCA imputation by unifey
Additional helper and logging functions
    - _nanmedian_lastaxis: vectorised median along the last axis ignoring NaNs
    - _weighted_nanmedian_lastaxis: vectorised weighted median along the last axis, ignoring NaNs and zero weights
    - getIndexes: returns a list of positions where element exists in the dataframe
    - check_imputation_table_on_completeness: controls imputation_table on completeness for defined levels and values.
    - obtain_missingness_for_log: obtains list of tuples with positions of missing values and numbers of total and missing values in the given data_df.
    - update_mask: given a list of position tuples (locs) updates mask_df by adding mask_value.

"""


#general
import pandas as pd
import numpy as np
import re
import sys
import time
import os
import itertools
import warnings
from collections import Counter

#statistics and modelling
from sklearn.impute import KNNImputer
import statsmodels.api as sm
from scipy.optimize import curve_fit
from sklearn.preprocessing import SplineTransformer

#own scripts
import module_helper as helper

# imputation methods of this module ("no_imputation": missing values of this missingness type are not imputed)
IMPUTATION_METHODS = ["knn","knn-ML","minval","minval-noise","meanval","meanval-noise","medianval","medianval-noise",
                      "bpca","graphbased","no_imputation"]


########################################################################
# Missingness estimation functions
########################################################################

def assign_missingness(data_df,id_mapping_df,missingness_type="ProtAbsence",mask_df=None,precursor_col="Precursor.Id",protein_col="Protein.Group",on_filter_mask=True):
    """
    Determines whether no precursor of the proteins is measured and if so sets its value to zero.
    author: BZ
    

    Parameters
    ----------
    data_df : pd.DataFrame
        rows equal precursor ids, columns correspond to samples and values in the dataframe to intensities (e.g. Precursor.Quantity from DIA-NN output).
    id_mapping_df : pd.DataFrame
        dataframe mapping protein origin to precursors.
    missingness_type : str
        name of the missingness_type in missingness_types_df to use in returned missingness mask. The default is "ProtAbsence".
    mask_df : pd.DataFrame.
        dataframe with precursors as rows and runs as columns, with values explaining why precursors were filtered. The default is None, generating the mask with the DIA-NN output file.
    precursor_col : string, optional
        name of the column in id_mapping_df containing precursor ids mapping to data_df and mask_df. The default is "Precursor.Id".
    protein_col : string, optional
        name of the column in id_mapping_df containing protein ids. The Default is "Protein.Group".
    on_filter_mask : bool, optional
        flag specifying whether to treat previously filtered precursors as present. The default is True. 

    Returns
    -------
    mask_df : pd.DataFrame.
        dataframe with precursors as rows and runs as columns, with values corresponding to missingness as specified in missingness_types_df.

    """
    
    #remember previous sorting
    #orig_data_indices = data_df.index
    #orig_mask_indices = mask_df.index
    #copy original data for index operations
    mask_mi_df = mask_df.copy()
    data_mi_df = data_df.copy()
    data_mi_df.replace(np.nan,0,inplace=True)
    #make sure all measured values are above zero
    data_mi_df = data_mi_df.abs()
    #create multiindex for grouping
    data_mi_df.index = pd.MultiIndex.from_frame(id_mapping_df.set_index(precursor_col,drop=False).loc[data_mi_df.index,[precursor_col,protein_col]])
    mask_mi_df.index = pd.MultiIndex.from_frame(id_mapping_df.set_index(precursor_col,drop=False).loc[mask_mi_df.index,[precursor_col,protein_col]])
    #sort profiles by protein_col
    data_mi_df.sort_index(axis=0,level=protein_col,inplace=True)
    #create mask defining missing (False) or present (True) on protein-level
    if on_filter_mask: #filtered precursors count as presence of a protein
        missingness_mask_df = (mask_mi_df>=1).groupby(level=protein_col).sum()>0
        missingness_mask_df = missingness_mask_df.loc[data_mi_df.index.get_level_values(protein_col).unique(),data_mi_df.columns]
    else: #only consider precursors present after filtering
        missingness_mask_df = data_mi_df.groupby(level=protein_col).sum()>0
    
    #replace all missing values with -1
    missingness_df = data_mi_df.replace(0,-1)
    #multiply values with mask, resulting in 0 for values without any precursor from a given protein, -1 for values missing (likely) at random and >0 for measured values
    missingness_df = missingness_df.mul(missingness_mask_df,axis=0,level=protein_col)
    
    #revert labels such that False equals measured or missing and True equals missing without any precursor of given protein
    missingness_df = missingness_df==0
    
    #replace True with missingness label and False with zero
    missingness_df.replace(False,"",inplace=True)
    missingness_df.replace(True,missingness_type,inplace=True)
    return(missingness_df)
    

def detection_probability_curve(data_df, axis=1, boundary=0.5, detection_proportion_cap=1, method="logit-linear", n_knots=3):
    """
    Fits logistic regression to precursor detection probability and calculates a decision 
    boundary for missingness classification. Adapted from Li and Smyth, https://academic.oup.com/bioinformatics/article/39/5/btad200/7126416

    author: SB, BZ

    Parameters
    ----------
    data_df : pd.DataFrame
        rows equal precursor ids, columns correspond to samples and values in the dataframe to intensities (e.g. Precursor.Quantity from DIA-NN output).    
    axis : int
        1 for data_df precursors as rows, 0 for data_df with precursors as columns. The default is 1.
    boundary : float, optional
        Decision probability boundary for classification (default 0.5).
    detection_probability_cap : float
        A value 0 < detection_probability_cap <= 1 imposing a cap on the detection proportion for all precursors
    method : str
        A string specifying the method to fit the average precursor abundance to completeness. The deault is logit-linear.
    n_knots : int
        Number of knots used for data splines if method == logit-linear-splines. The default is 3.

    Returns
    -------
    decision_boundary : float
        Calculated abundance threshold for LA/HA classification.
    result : statsmodels.GLMResults
        Logistic regression model fit results.
    """
    
    def func1_logitlinear(x,b0,b1):
        return b0 + b1 * x
    
    def func2_logitlinear_df(X,b):
        return np.sum(X*b,axis=1)
    
    def func3_capped_logitlinear(x,b0,b1):
        return detection_proportion_cap*np.exp(b0+b1*x)/(1+np.exp(b0+b1*x))

    def func4_logitlinear_biascorrected(X,b0,b1):
        return b0 + b1*X['Avg Log2 Abundance'] - (0.5*(b1**2)*X['Var Log2 Abundance'])
    
    #compute means, variances and missingness
    means = data_df.mean(axis=axis) 
    variances = data_df.var(axis=axis,ddof=1) 
    missingness = data_df.isnull().mean(axis=axis)
    
    #dataframe containing results
    res_df = pd.DataFrame({
        'Avg Log2 Abundance': means,
        'Var Log2 Abundance': variances,
        'Completeness': 1 - missingness,
        'Logit Completeness': np.log((1 - missingness)/missingness)
    }).replace([-np.inf,np.inf],np.nan).dropna(subset=["Avg Log2 Abundance","Completeness"])
    #sort res_df by abundance
    res_df.sort_values(by="Avg Log2 Abundance",inplace=True)
    
    if method=="logit-linear":
        #Linear model with binomial distribution for logit completeness
        X = sm.add_constant(res_df['Avg Log2 Abundance'])
        model = sm.GLM(res_df['Completeness'], X, family=sm.families.Binomial())
        result = model.fit()
        intercept, coef = result.params
        res_df["Completeness pred"] = 1/(1+np.exp(-func1_logitlinear(res_df["Avg Log2 Abundance"],intercept,coef)))
        #decision_boundary = (np.log(boundary / (1 - boundary)) - intercept) / coef 
    elif method=="logit-linear-fit":
        popt, pcov = curve_fit(func1_logitlinear,res_df.dropna(subset='Logit Completeness')['Avg Log2 Abundance'],res_df.dropna(subset='Logit Completeness')['Logit Completeness'],method="trf",loss="cauchy")
        res_df["Completeness pred"] = 1/(1+np.exp(-func1_logitlinear(res_df['Avg Log2 Abundance'],*popt)))
        #decision_boundary =  (np.log(boundary / (1 - boundary)) - popt[0]) / popt[1]
    elif method=="logit-linear-splines":
        indices = res_df.dropna(subset=["Avg Log2 Abundance","Completeness","Logit Completeness"]).index
        X = sm.add_constant(res_df.loc[indices,'Avg Log2 Abundance'])
        #model = make_pipeline(SplineTransformer(n_knots=n_knots, degree=1), sm.GLM(family=sm.families.Binomial()))
        spline = SplineTransformer(n_knots=n_knots, degree=1)
        splines = spline.fit_transform(res_df.loc[indices,'Avg Log2 Abundance'].to_numpy().reshape(-1,1),res_df.loc[indices,"Logit Completeness"])
        X = sm.add_constant(splines)
        model = sm.GLM(res_df.loc[indices,'Completeness'], X, family=sm.families.Binomial())
        result = model.fit()
        popt = result.params
        res_df.loc[indices,"Completeness pred"] = 1/(1+np.exp(-func2_logitlinear_df(X=X,b=popt.to_numpy().reshape(1,-1))))
    elif method=="logit-linear-capped":
        popt, pcov = curve_fit(func3_capped_logitlinear,res_df['Avg Log2 Abundance'],res_df['Completeness'],bounds=([-np.inf,0],[np.inf,1]))
        res_df["Completeness pred"] = func3_capped_logitlinear(res_df['Avg Log2 Abundance'],*popt)
    elif method=="logit-linear-biascorrected":
        indices = res_df.dropna().index
        popt, pcov = curve_fit(func4_logitlinear_biascorrected,res_df.loc[indices],res_df.loc[indices,'Logit Completeness'])
        #res_df.loc[indices,"Completeness pred"] = 1/(1+np.exp(-func4_logitlinear_biascorrected(res_df.loc[indices],*popt)))
        #fit too fuzzy, therefore logit-linear fit on predicted values
        logit_completeness = func4_logitlinear_biascorrected(res_df.dropna(),*popt)
        popt, pcov = curve_fit(func1_logitlinear,res_df.loc[indices,"Avg Log2 Abundance"],logit_completeness)
        res_df.loc[indices,"Completeness pred"] = 1/(1+np.exp(-func1_logitlinear(res_df.loc[indices,"Avg Log2 Abundance"],*popt)))
    elif method=="response-binned-splines": #from SB
        # Spline the response variable (Detection Probability) using pd.qcut()
        res_df['response_bin'] = pd.qcut(res_df['Completeness'], q=100, duplicates='drop')
        # Compute mean abundance and mean detection probability per bin
        grouped = res_df.groupby('response_bin').agg(abundance_mean=('Avg Log2 Abundance', 'median'),detection_mean=('Completeness', 'median')).dropna()
        # Prepare data for GLM
        X = sm.add_constant(grouped['abundance_mean'])
        y = grouped['detection_mean']
        # Fit binomial GLM (using proportions directly with freq_weights)
        model = sm.GLM(y, X, family=sm.families.Binomial())
        result = model.fit()
        # Decision boundary calculation
        intercept, coef = result.params
        res_df["Completeness pred"] = 1/(1+np.exp(-func1_logitlinear(res_df["Avg Log2 Abundance"],intercept,coef)))
    elif method=="logit-linear-capped-two-sides":
        #include asymptotic cap on lower completeness and/or weighting by thresholding lower completeness values
        pass #TODO 
        
    decision_boundary = res_df.loc[(res_df["Completeness pred"].dropna()>=boundary).idxmax(),"Avg Log2 Abundance"]
    
    return round(decision_boundary, 2), res_df


def intensity_dependent_missingness_estimation(data_df, axis=1, boundary=0.5, detection_proportion_cap=1, method="logit-linear", n_knots=3):
    """
    Integrated pipeline for preprocessing data, classifying precursors, and performing 
    mixed imputation (minimum and KNN).

    author: SB, BZ

    Parameters
    ----------
    data_df : pd.DataFrame
        rows equal precursor ids, columns correspond to samples and values in the dataframe to intensities (e.g. Precursor.Quantity from DIA-NN output).    
    axis : int
        1 for data_df precursors as rows, 0 for data_df with precursors as columns. The default is 1.
    boundary : float, optional
        Decision probability boundary for classification, i. e. Completeness threshold to obtain abundance boundary. The default is 0.5.
    detection_probability_cap : float
        A value 0 < detection_probability_cap <= 1 imposing a cap on the detection proportion for all precursors
    method : str
        A string specifying the method to fit the average precursor abundance to completeness. The deault is logit-linear.
    n_knots : int
        Number of knots used for data splines if method == logit-linear-splines. The default is 3.


    Returns
    -------
    la_mask df : pd.DataFrame
        Dataframe specifying missingness for every precursor in every sample.
    regression_df : pd.DataFrame
        Dataframe with average precursor abundance, variance, completeness and predicted completeness by fit function.
        
    """
    
    # Fit Logistic Regression
    decision_boundary, regression_df = detection_probability_curve(data_df, axis=axis, boundary=boundary, detection_proportion_cap=detection_proportion_cap, method=method, n_knots=n_knots)
    
    ha_int = 2
    la_int = 3
    
    #initialize mask distinguishing HA from LA, preserving measured values as zeros
    missingness_mask_df = data_df.isnull()
    missingness_mask_df = missingness_mask_df.replace({False: 0, True: 1})
    #classify missingness type for every precursor as HA if below decision_boundary and LA if below decision_boundary
    has = (data_df.mean(axis=axis) >= decision_boundary)
    has = has[has].index
    las = (data_df.mean(axis=axis) < decision_boundary)
    las = las[las].index
    missingness_mask_df.loc[has] = missingness_mask_df.loc[has] * ha_int
    missingness_mask_df.loc[las] = missingness_mask_df.loc[las] * la_int
    #reset values which are missing but missingness could not be classified back to zero
    missingness_mask_df.replace(1,0,inplace=True)
    #missingness_mask_df.replace(0,np.nan,inplace=True)
    #numbers to strings
    missingness_mask_df.replace({np.nan:"", 0:"", ha_int:"HA", la_int:"LA"},inplace=True)
    #missingness_mask_df.replace([0,np.nan],"",inplace=True)
    #missingness_mask_df.replace(ha_int,"HA",inplace=True)
    #missingness_mask_df.replace(la_int,"LA",inplace=True)
    
    return missingness_mask_df, regression_df, decision_boundary


########################################################################
# Imputation functions
########################################################################

def graphbased_imputation(data_df,id_mapping_df,protein_col="Protein.Group",precursor_col="Precursor.Id",impute_modifications=True,fixed_modifications=("UniMod:4",),min_precursor_estimates=3,min_ratio_observations=1,weighting=False,consistency_weighting=False,mad_floor=0.1,max_chunk_elements=5*10**6):
    """
    Graph-based approach to impute missing precursors. This approach assumes that the ratio of any two precursors from a given protein solely relies on physico-chemical properties and digestion and therefore is equal in all samples/runs.
    Conceptually creates for every protein group a complete directed, weighted graph with precursors as nodes and the median log-ratio of any two precursors (nodes) over all samples/fractions as edge weights between nodes.
    These log-ratios are then added to the log-intensities of present precursors in a sample, the median over these estimates is used as log-intensity of the missing precursor.
    Implemented with vectorised numpy operations in log-space (no explicit graph); data_df is expected to be log-transformed.
    This approach may not impute all missing precursors, as advantage it uses global information over all samples about precursor ratios, but imputes missing values only from precursor intensities within a sample times global ratios.
    
    author: BZ, Claude Opus 5.5
    
    Parameters
    ----------
    data_df : pd.DataFrame
        rows equal precursor ids, columns correspond to samples and values in the dataframe to intensities.
    id_mapping_df : pd.DataFrame
        dataframe mapping protein origin to precursors.
    protein_col : string, optional
        name of the column in id_mapping_df containing protein ids. The Default is "Protein.Group".
    precursor_col : string, optional
        name of the column in id_mapping_df containing precursor ids mapping to data_df and mask_df. The default is "Precursor.Id".
    impute_modifications : bool, optional
        switch to True to also impute precursors with modifications. In fractionation experiments the ratio between modified precursors is not necessarily equal over fractions(=samples).
        If False, all precursors of peptides carrying a variable modification are excluded, i.e. all modification forms and charge states of that peptide including the unmodified ones.
        Peptides are identified by the bare sequence derived from the precursor id (modifications in round or square brackets and the charge removed, see _bare_sequence). The default is True.
    fixed_modifications : tuple of strings, optional
        modifications (as "UniMod:<id>" in precursor ids) treated as fixed, i.e. not considered as modifications when impute_modifications is False. The default is ("UniMod:4",) (carbamidomethylation).
    min_precursor_estimates : int, optional
        minimum number of estimates required to impute a missing precursor value in a sample, i.e. the number of other precursors of the same protein group that are present in that sample and have a known ratio (co-observed in at least one sample) to the missing precursor. The default is 3.
    min_ratio_observations : int, optional
        minimum number of samples/fractions in which two precursors have to be observed together to use their ratio (edge) for imputation.
        ratios with less support are ignored, i.e. do not give an estimate and do not count towards min_precursor_estimates. The default is 1.
    weighting : bool, optional
        If True calculates the weighted median between estimated imputed values for a precursor weighted on how often the ratio between two precursors was used to calculate edge weights. The default is False.
    consistency_weighting : bool, optional
        If True calculates the weighted median between estimated imputed values for a precursor (independent of weighting) with weights reflecting the precision of the ratio:
        number of observations of the ratio / max(MAD of the log-ratios over samples, mad_floor)^2. Inconsistent ratios (e.g. interferences, proteoforms) get less weight. The default is False.
    mad_floor : float, optional
        Lower bound for the MAD of log-ratios in consistency_weighting, prevents infinite weights for ratios with MAD of 0 (e.g. observed in a single sample). Must be > 0. The default is 0.1.
    max_chunk_elements : int, optional
        maximum number of elements of the intermediate arrays (target precursors x precursors x samples) per protein group chunk, limits memory use for protein groups with many precursors. The default is 5*10**6.

    Returns
    -------
    data_df : pd.DataFrame
        rows equal precursor ids, columns correspond to samples and values in the dataframe to log-intensities with imputed values.

    """
    if consistency_weighting and not mad_floor>0:
        raise ValueError("mad_floor must be > 0 if consistency_weighting is True")
    #all calculations in log-space: ratios become differences, so the edge weight from q to p is the negative of the edge weight from p to q
    #intensities are read from the original data only, imputed values do not feed into other imputations
    data_arr=data_df.to_numpy(dtype=float)
    imputed_arr=data_arr.copy()
    #precursor-protein mapping restricted to precursors in data_df
    mapping_df=id_mapping_df[id_mapping_df[precursor_col].isin(data_df.index)].reset_index(drop=True)
    #exclude precursors with modification sites
    if impute_modifications==False:
        #precursors carrying at least one variable (non-fixed) modification
        var_mod_mask=mapping_df[precursor_col].apply(lambda prec: any(mod not in fixed_modifications for mod in re.findall(r"UniMod:\d+",prec)))
        #exclude all precursors of peptides with variable modifications within a protein group (all modification forms and charge states, incl. unmodified)
        bare_sequences=mapping_df[precursor_col].map(_bare_sequence)
        var_mod_peptide_mask=var_mod_mask.groupby([mapping_df[protein_col],bare_sequences],dropna=False).transform("any").astype(bool)
        mapping_df=mapping_df[~var_mod_peptide_mask]
    #for every protein group
    for pg,precs in mapping_df.groupby(protein_col)[precursor_col]:
        rows=data_df.index.get_indexer(pd.unique(precs))
        if len(rows)<2:
            continue
        #log-intensities of the protein group's precursors (rows) over samples/fractions with at least one precursor intensity (columns)
        cols=np.flatnonzero(~np.all(np.isnan(data_arr[rows]),axis=0))
        L=data_arr[np.ix_(rows,cols)]
        missing=np.isnan(L)
        #a missing value can only be imputed if at least min_precursor_estimates other precursors are present in that sample (upper bound of the number of estimates)
        candidates=missing & ((~missing).sum(axis=0)>=min_precursor_estimates)[None,:]
        #precursors and samples with candidate missing values to impute, skip protein group if there are none
        targets=np.flatnonzero(candidates.any(axis=1))
        if len(targets)==0:
            continue
        eval_cols=np.flatnonzero(candidates.any(axis=0))
        n_precs,n_samples=L.shape
        #process target precursors in chunks to limit memory for protein groups with many precursors
        chunk_size=max(1,int(max_chunk_elements//(n_precs*n_samples)))
        for start in range(0,len(targets),chunk_size):
            t=targets[start:start+chunk_size]
            with warnings.catch_warnings():
                warnings.simplefilter("ignore",category=RuntimeWarning) #all-NaN slices
                #log-ratios of target precursors p to every precursor q in every sample: diff[i,q,s]=L[p_i,s]-L[q,s]
                diff=L[t][:,None,:]-L[None,:,:]
                #number of samples/fractions in which both precursors were observed (support of the ratio)
                ratio_counts=np.sum(~np.isnan(diff),axis=2)
                #edge weights: median log-ratio over all samples/fractions, R[i,q], only for ratios with sufficient support
                R=_nanmedian_lastaxis(diff)
                R[ratio_counts<min_ratio_observations]=np.nan
                #estimates of target precursor p_i in sample s from precursor q, only in samples with candidates: est[i,s,q]=L[q,s]+R[i,q]
                est=L[:,eval_cols].T[None,:,:]+R[:,None,:]
                n_estimates=np.sum(~np.isnan(est),axis=2)
                if weighting or consistency_weighting:
                    if consistency_weighting:
                        #consistency of the ratio over samples: median absolute deviation of the log-ratios (as helper.mad), floored at mad_floor
                        ratio_mads=_nanmedian_lastaxis(np.abs(diff-R[:,:,None]))
                        ratio_weights=ratio_counts/np.maximum(ratio_mads,mad_floor)**2
                    else:
                        #ratio_weights tell how often the ratio between two given precursors was used to calculate the edge weight
                        ratio_weights=ratio_counts
                    estimate=_weighted_nanmedian_lastaxis(est,np.broadcast_to(ratio_weights[:,None,:],est.shape))
                else:
                    estimate=_nanmedian_lastaxis(est)
            #impute only missing values with at least min_precursor_estimates estimates
            fill=candidates[np.ix_(t,eval_cols)] & (n_estimates>=min_precursor_estimates)
            block=imputed_arr[np.ix_(rows[t],cols[eval_cols])]
            block[fill]=estimate[fill]
            imputed_arr[np.ix_(rows[t],cols[eval_cols])]=block
    return(pd.DataFrame(imputed_arr,index=data_df.index,columns=data_df.columns))



def _bare_sequence(precursor_id):
    """
    Peptide sequence of a precursor id without modifications and charge, e.g. "(UniMod:1)SDKPDM(UniMod:35)AEIEK3" -> "SDKPDMAEIEK".
    Removes modifications in round or square brackets (e.g. "(UniMod:35)", "[+15.9949]"), then every character that is not an upper-case letter
    (charge state, terminal markers like "_" or ".").
    """
    return re.sub(r"[^A-Z]","",re.sub(r"\([^)]*\)|\[[^\]]*\]","",str(precursor_id)))


def knn_imputation(data_df,k=5,weights="distance",metric="nan_euclidean",transposed=True):
    """
    k-nearest neighbours imputation on peptide or protein profiles.

    author: BZ
    
    Parameters
    ----------
    data_df : pd.DataFrame
        rows equal precursor ids, columns correspond to samples and values in the dataframe to intensities.
    k : int, optional
        number of neighbours to take into account for kNN Imputation. The default is 5.
    weights : str, optional
        Weight function used in prediction as passed to KNNImputer. The default is distance.
    metric : str, optional
        Distance metric for searching neighbors as passed to KNNImputer. The default is "nan_euclidean".
    transposed : bool, optional
        If True, tranposes the data matrix prior to imputation and impute as described by Troyanskaja et al.https://doi.org/10.1093/bioinformatics/17.6.520 , else imputes missing values of a protein based on values of k neighbouring samples

    Returns
    -------
    data_df : pd.DataFrame
        rows equal precursor ids, columns correspond to samples and values in the dataframe to intensities.


    """
    #knn imputation
    imputer = KNNImputer(n_neighbors=k,weights=weights,keep_empty_features=True, metric=metric)
    indices=data_df.index
    columns=data_df.columns
    if transposed:
        imputed_values = imputer.fit_transform(data_df)
        data_df = pd.DataFrame(index=indices,columns=columns,data=imputed_values)
    else:
        imputed_values = imputer.fit_transform(data_df.T)
        data_df = pd.DataFrame(index=columns,columns=indices,data=imputed_values).T
    return(data_df)
   

# def minval_imputation(data_df,axis=1,add_noise=True):
#     """
#     minimum value imputation on peptide or protein profiles. Each missing value is imputed by the minimum of the row, if add_noise=True divided by the square root of 2 times a random number between 0.75 and 1.25.
    
#     author: BZ
    
#     Parameters
#     ----------
#     data_df : pd.DataFrame
#         rows equal precursor ids, columns correspond to samples and values in the dataframe to intensities.
#     axis : int
#         1 for data_df precursors as rows, 0 for data_df with precursors as columns. The default is 1.
#     add_noise : bool, optional
#         divides the minimum value by the square root of 2 (1.41) and multiplies it by a random uniform value between 0.75 and 1.25, thus selecting a value slightly below the minimum. The default is True.
#     Returns
#     -------
#     data_df : pd.DataFrame
#         rows equal precursor ids, columns correspond to samples and values in the dataframe to intensities.
#     """
    
#     #impute by minimum value per ID divided by sqrt(2) times random number between 0.75 and 1.25
#     if add_noise:
#         if axis==1:
#             for row in data_df.index:
#                 mn, sd = data_df.loc[row].min(), data_df.loc[row].std()
#                 data_df.loc[row]=data_df.loc[row].apply(lambda x: data_df.loc[row].min()/np.sqrt(2)*np.random.uniform(0.75,1.25) if pd.isna(x) else x)
#         elif axis==0:
#             for col in data_df.columns:
#                 data_df[col]=data_df[col].apply(lambda x: data_df[col].min()/np.sqrt(2)*np.random.uniform(0.75,1.25) if pd.isna(x) else x)
#     else:
#         #simple minimum value imputation
#         if axis==1:
#             for row in data_df.index:
#                 data_df.loc[row] = data_df.loc[row].fillna(data_df.loc[row].min())
#                 #data_df.fillna(data_df.min(axis=axis),axis=axis,inplace=True) #NotImplementedError for axis=1
#         else:
#             data_df.fillna(data_df.min(axis=axis),axis=axis,inplace=True)
#     return(data_df)

def minval_imputation(data_df, axis = 1, add_noise = True, shift = 0.15, width = 0.3):
    """
    Minimum value imputation on peptide or protein profiles.
 
    Each missing value is imputed from its precursor's minimum. If add_noise=True, the missing entry of precursor i in sample j is drawn from
 
        N(min_i + shift * sd_j, (width * sd_j)^2)
 
    where min_i is the minimum observed value of precursor i and sd_j is the standard deviation (ddof=1) of the observed values of sample j. 
    With add_noise=False, min_i is used.
 
    author: BZ, OL
 
    Parameters
    ----------
    data_df : pd.DataFrame
        Intensity matrix (should be log-transformed when add_noise=True). Layout is set by `axis`.
    axis : int
        1 for precursors as rows and samples as columns, 0 for precursors as columns and samples as rows. The default is 1.
    add_noise : bool, optional
        Draw imputed values from a shifted Gaussian instead of using the plain precursor minimum. The default is True.
    shift : float, optional
        Shift of the Gaussian mean with respect to the precursor minimum, in units of the sample standard deviation. Sign denotes the direction i.e. a value < 0 causes a downshift. The default is 0.15.
    width : float, optional
        Standard deviation of the Gaussian as a fraction of the sample standard deviation. The default is 0.3.
 
    Returns
    -------
    data_df : pd.DataFrame
        Imputed dataframe in the same layout as the input (modified in place).
    """
    
    if axis not in (0, 1):
        raise ValueError(f"axis must be 0 or 1, got {axis}")
 
    mask = data_df.isna().to_numpy()
    if not mask.any():
        return data_df
 
    def _broadcast(stat, along_rows):
        v = stat.to_numpy(dtype=float)
        return np.broadcast_to(v[:, None] if along_rows else v[None, :], data_df.shape)
 
    mins = data_df.min(axis=axis)                   # per precursor
    sample_sd = data_df.std(axis=1 - axis, ddof=1)  # per sample
    values = data_df.to_numpy(dtype=float, copy=True)
 
    if add_noise:
        sd = _broadcast(sample_sd, along_rows = (axis == 0))
        mu = _broadcast(mins, along_rows=(axis == 1)) + shift * sd
        values[mask] = np.random.normal(loc = mu[mask], scale = width * sd[mask])
    else:
        values[mask] = _broadcast(mins, along_rows = (axis == 1))[mask]
 
    data_df.loc[:, :] = values
    return data_df

def meanval_imputation(data_df,axis=1,add_noise=True):
    """
    mean value imputation on peptide or protein profiles. Each missing value is imputed by the mean of the row, if add_noise=True with a value between mean - standard deviation and mean + standard deviation.
    
    author: BZ, OL
    
    Parameters
    ----------
    data_df : pd.DataFrame
        rows equal precursor ids, columns correspond to samples and values in the dataframe to intensities.
    axis : int
        1 for data_df precursors as rows, 0 for data_df with precursors as columns. The default is 1.
    add_noise : bool, optional
        adds to the mean value a random normal value between -standard deviation and +standard deviation, thus selecting a value around the mean. The default is True.

    Returns
    -------
    data_df : pd.DataFrame
        rows equal precursor ids, columns correspond to samples and values in the dataframe to intensities.

    """
    #impute by mean value per ID
    if add_noise:
        if axis==1:
            for row in data_df.index:
                data_df.loc[row]=data_df.loc[row].apply(lambda x: data_df.loc[row].mean() + np.random.uniform(-data_df.loc[row].std(),data_df.loc[row].std()) if pd.isna(x) else x)
        elif axis==0:
            for col in data_df.columns:
                data_df[col]=data_df[col].apply(lambda x: data_df[col].mean() + np.random.uniform(-data_df[col].std(),data_df[col].std()) if pd.isna(x) else x)
    else:
        #simple mean value imputation
        if axis==1:
            for row in data_df.index:
                data_df.loc[row] = data_df.loc[row].fillna(data_df.loc[row].mean())
                #data_df.fillna(data_df.mean(axis=axis),axis=axis,inplace=True) #NotImplementedError for axis=1
        else:
            data_df.fillna(data_df.mean(axis=axis),axis=axis,inplace=True)
    return(data_df)


def medianval_imputation(data_df,axis=1,add_noise=True):
    """
    median value imputation on peptide or protein profiles. Each missing value is imputed by the median of the row, if add_noise=True with a value between median - MAD and median + MAD.
    
    author: BZ, OL
    
    Parameters
    ----------
    data_df : pd.DataFrame
        rows equal precursor ids, columns correspond to samples and values in the dataframe to intensities.
    axis : int
        1 for data_df precursors as rows, 0 for data_df with precursors as columns. The default is 1.
    add_noise : bool, optional
        adds to the median value a random normal value between -MAD and +MAD, thus selecting a value around the median. The default is True.

    Returns
    -------
    data_df : pd.DataFrame
        rows equal precursor ids, columns correspond to samples and values in the dataframe to intensities.

    """
    #impute by median value per ID
    if add_noise:
        if axis==1:
            for row in data_df.index:
                data_df.loc[row]=data_df.loc[row].apply(lambda x: data_df.loc[row].median() + np.random.uniform(-helper.mad(data_df.loc[row]),helper.mad(data_df.loc[row])) if pd.isna(x) else x)
        elif axis==0:
            for col in data_df.columns:
                data_df[col]=data_df[col].apply(lambda x: data_df[col].median() + np.random.uniform(-helper.mad(data_df[col]),helper.mad(data_df[col])) if pd.isna(x) else x)
    else:
        #simple median value imputation
        if axis==1:
            for row in data_df.index:
                data_df.loc[row] = data_df.loc[row].fillna(data_df.loc[row].median())
                #data_df.fillna(data_df.median(axis=axis),axis=axis,inplace=True) #NotImplementedError for axis=1
        else:
            data_df.fillna(data_df.median(axis=axis),axis=axis,inplace=True)
    return(data_df)


def bpca_n_components(n_samples, n_ids, n_components = None):
    """
    Number of components for bpca_fill.

    Parameters
    ----------
    n_samples : int
        number of samples (rows of the matrix given to bpca_fill).
    n_ids : int
        number of ids imputed by bpca_fill (columns with at least 2 distinct observed values).
    n_components : int or None, optional
        requested number of components (parameter nPCs_impute). None uses all possible components. The default is None.

    Returns
    -------
    q : int
        number of components, between 1 and q_max = min(n_ids - 1, n_samples - 2).
    warning_str : str
        "###WARNING###: ..." line if n_components is outside 1 to q_max and was capped, empty otherwise.
    """
    q_max = max(1, min(n_ids - 1, n_samples - 2))
    if n_components is None:
        return q_max, ""
    q = min(max(int(n_components), 1), q_max)
    if q != int(n_components):
        return q, f"###WARNING###: nPCs_impute = {n_components} is outside the possible range 1 to {q_max}"\
            + f" (number of ids - 1, number of samples - 2), {q} principal components used.\n"
    return q, ""


def bpca_fill(dX, max_iter = 200, n_components = None):
    """
    Bayesian PCA imputation on peptide or protein profiles as described by Oba et al. https://doi.org/10.1093/bioinformatics/btg287
    downloaded from https://github.com/unifey/bPCAfill, 18.03.2024 17:08, credit to unifey
    Only ids (columns) with at least 2 distinct observed values are imputed. The algorithm standardises every column by its standard deviation;
    a column with fewer than 2 distinct observed values has a standard deviation of NaN or 0, stays unimputed and spreads NaN to the
    imputations of all other columns. Such columns are therefore excluded and returned unchanged (missing values stay NaN).
    The number of components is n_components, or all possible components min(number of ids - 1, number of samples - 2) if
    n_components is None (see bpca_n_components); the run time grows strongly with the number of components.
    The number of components used and a possible warning are stored in dX_filled.attrs["n_components"] and
    dX_filled.attrs["n_components_warning"].
    Bug fixes in _bpca_fill_core (before: result equal to mean imputation) were made with Claude Opus 5.5, see _bpca_fill_core.

    author: BZ, Claude Opus 5.5
    
    Parameters
    ----------
    dX : pd.DataFrame
        rows equal samples, columns ids (precursors or proteins).
    max_iter : int, optional
        maximum number of iterations. The default is 200.
    n_components : int or None, optional
        number of components (capped to 1 to min(number of ids - 1, number of samples - 2)).
        None uses all possible components. The default is None.

    Returns
    -------
    dX_filled : pd.DataFrame
        rows equal samples, columns ids (precursors or proteins).
    """
    #exclude columns with fewer than 2 distinct observed values (standard deviation NaN or 0)
    eligible = dX.nunique(axis=0) >= 2
    if (~eligible).any():
        warnings.warn(str(int((~eligible).sum())) + " of " + str(dX.shape[1]) + " ids with fewer than 2 distinct observed values are excluded from bpca_fill and stay unimputed.")
    #at least 2 eligible columns needed (q = number of columns - 1 components)
    if eligible.sum() < 2:
        dX_filled = dX.copy()
        dX_filled.attrs.update(n_components=0, n_components_warning="")
        return dX_filled
    q, warning_str = bpca_n_components(n_samples=dX.shape[0], n_ids=int(eligible.sum()), n_components=n_components)
    if warning_str:
        warnings.warn(warning_str.strip())
    dX_filled = dX.copy()
    dX_filled.loc[:,eligible] = _bpca_fill_core(dX.loc[:,eligible], max_iter=max_iter, n_components=q).to_numpy()
    dX_filled.attrs.update(n_components=q, n_components_warning=warning_str)
    return dX_filled


def _bpca_fill_core(dX, max_iter = 200, n_components = None):
    """
    Bayesian PCA imputation as downloaded from https://github.com/unifey/bPCAfill (see bpca_fill), without checks of the input.
    dX: rows equal samples, columns ids; every column needs at least 2 distinct observed values.

    Modified with Claude Opus 5.5 (compared against the original algorithm of Oba et al. and pcaMethods::bpca):
    - complete rows (gnomiss) are the rows without any missing value (before: all rows with at least one observed value,
      which together with the sys.maxsize placeholder collapsed the model and returned mean imputation)
    - convergence is checked every 10 steps (stepsize = 10 as in BPCAfill.m and pcaMethods::bpca)
    - number of components q = min(d-1, N-2) instead of d-1 (with q >= rank of the data, i.e. more ids than
      samples, the initial noise precision degenerates and the result equals mean imputation, also in pcaMethods::bpca);
      n_components (None = all possible components) can set a smaller q, which reduces the run time
    """
    y = dX.copy() # Just following the conventions used in the original paper by Oba et al. (2003)
    cols = y.columns #.tolist()
    indices = y.index

    #--- Normalize `y` and convert to matrix format 
    means = y.mean(); sd = y.std(); y = (y-means)/sd
    y = np.matrix(y).astype(float) 

    #--- Initialization for Bayesian PCA imputation
    # number of components: at most N-2 (N samples centred have rank <= N-1; with q >= rank the components explain
    # all variance, the initial noise precision tau degenerates and the result equals mean imputation)
    N,d = y.shape; q = max(1, min(d-1, N-2) if n_components is None else min(d-1, N-2, n_components))
    yest = np.copy(y); yest[np.isnan(yest)] = 0 

    missidx = {} # dictionary that contains NaN positions (row,col) of dX; {row : list of NaN col in row}
    bad = np.where(np.isnan(y))
    badrows = bad[0]; badcols = bad[1]
    for row in badrows: missidx[row] = []
    for link in range(len(badrows)): missidx[badrows[link]].append(badcols[link])

    nomissidx = {} # dictionary of indices complement to missidx
    good = np.where(~np.isnan(y))
    goodrows = good[0]; goodcols = good[1]
    for row in goodrows: nomissidx[row] = []
    for link in range(len(goodrows)): nomissidx[goodrows[link]].append(goodcols[link])

    ##--- Removing redundancies in row entries in `badrows` and `goodrows`
    gmiss = list(set(badrows)) # There are NaN(s) in these rows
    gnomiss = [row for row in range(N) if row not in missidx] # complete rows without any NaN (as in BPCA_initmodel.m of Oba et al.)

    covy = np.cov(yest.T) # covariance matrix of dX
    U, S, V = np.linalg.svd(np.matrix(covy)) # Singular Value Decomposition of the covariance matrix
    U = (U.T[0:q]).T;         S = S[0:q]*np.eye(q);           V = (V.T[0:q]).T

    mu = np.nanmean(np.copy(y), 0)
    W = U*np.sqrt(S)
    taumax = 1e20; taumin = 1e-20
    tau = 1/ (np.trace(covy)-np.trace(S));    tau = np.amax([np.amin([tau,taumax]),taumin])

    galpha0 = 1e-10;    balpha0 = 1;    alpha = (2*galpha0 + d)/(tau*np.diag(W.T*W)+2*galpha0/balpha0)
    gmu0  = 0.001;    btau0 = 1;    gtau0 = 1e-10;    SigW = np.eye(q)

    #--- End of bPCA initialization
    
    ### Outcome: N, d, q, yest, missidx, nomissidx, gmiss, gnomiss, 
    ###          mu, W, tau, galpha0, balpha0, alpha, gmu0, btau0, gtau0, SigW

    #--- Iteration

    ##--- Initialize `tau_old` and fill NaNs in `y` with `sys.maxsize`
    ##    (placeholder only: complete rows (gnomiss) have no NaN, and in rows with NaN (gmiss) only the
    ##    observed positions are used, the missing ones are overwritten by the estimate before use)
    tau_old = 1000
    y = np.nan_to_num(y, nan = sys.maxsize)

    for epoch in range(max_iter):

        #--- Begin BPCA_dostep(): batch 1 step of Bayesian PCA EM algorithm
        Rx = np.eye(q)+tau*W.T*W+SigW;            Rxinv = np.linalg.inv(Rx)
        idx = gnomiss; n = len(idx)                  
        dy = y[idx,:] - np.tile(mu,(n,1));      x = tau * Rxinv * W.T * dy.T

        Td = dy.T*x.T;                            trS = np.sum(np.multiply(dy,dy))
        for n in range(len(gmiss)):
            i = gmiss[n]
            dyo = np.copy(y)[i,nomissidx[i]] - mu[nomissidx[i]]
            Wm = W[missidx[i],:];                                  Wo = W[nomissidx[i],:]
            Rxinv = np.linalg.inv( Rx - tau*Wm.T*Wm );             ex = tau * Wo.T * np.matrix(dyo).T;   x = Rxinv * ex
            dym = Wm * x;                                          dy = np.copy(y)[i,:]
            dy[nomissidx[i]] = dyo
            dy[missidx[i]] = dym.T
            yest[i,:] = dy + mu
            Td = Td + np.matrix(dy).T*x.T;                            Td[missidx[i],:] = Td[missidx[i],:] + Wm * Rxinv
            trS = trS + dy*np.matrix(dy).T +  len(missidx[i])/tau + np.trace( Wm * Rxinv * Wm.T )

        Td = Td/N;                trS = trS/N;

        ###--- Update outcome: (N, d, q,) yest(updated in n-loop above), (missidx, nomissidx, gmiss, gnomiss,)
        ###                 (mu,) W, tau, (galpha0, balpha0,) alpha, (gmu0, btau0, gtau0,) SigW

        Rxinv = np.linalg.inv(Rx); 
        Dw = Rxinv + tau*Td.T*W*Rxinv + np.diag(alpha)/N;    Dwinv = np.linalg.inv(Dw);

        W = Td * Dwinv;
        tau = (d+2*gtau0/N)/(trS-np.trace(Td.T*W)  + (mu*np.matrix(mu).T*gmu0+2*gtau0/btau0)/N)[0,0];
        SigW = Dwinv*(d/N);
        alpha = (2*galpha0 + d)/ (tau*np.diag(W.T*W)+np.diag(SigW)+2*galpha0/balpha0)

        # convergence check every 10 steps (stepsize = 10 as in BPCAfill.m of Oba et al. and pcaMethods::bpca);
        # checking every step stops too early on a plateau
        if (epoch + 1) % 10 == 0:
            dtau = np.log10(tau) - np.log10(tau_old)
            if np.abs(dtau) < 1e-4:  break;
            # Update `tau_old`
            tau_old = tau

    #--- Create imputed dataframe `dX_filled`
    
    dXb = pd.DataFrame(yest)
    dXb.columns = cols
    dXb.index = indices
    dXb = (dXb*sd)+means

    dXo = dX.copy()
    missing = dXo.isna()
    dXo[missing] = 0
    dXb[~missing] = 0

    dX_filled = dXo + dXb
    
    return dX_filled


########################################################################
# Additional helper and logging functions
########################################################################

def _nanmedian_lastaxis(values):
    """
    Vectorised median along the last axis ignoring NaNs, same result as np.nanmedian(values,axis=-1) but faster.
    Sorts values (NaNs are sorted to the end) and averages the two middle valid values. Returns NaN if no valid values are given.

    author: BZ, Claude Opus 5.5

    Parameters
    ----------
    values : np.array
        values for which the median should be calculated along the last axis.

    Returns
    -------
    np.array with the medians, shape of values without the last axis.

    """
    sorted_values=np.sort(values,axis=-1)
    n_valid=np.sum(~np.isnan(values),axis=-1)
    lower_idx=np.maximum((n_valid-1)//2,0)[...,None]
    upper_idx=(n_valid//2)[...,None]
    upper_idx=np.minimum(upper_idx,values.shape[-1]-1)
    result=(np.take_along_axis(sorted_values,lower_idx,axis=-1)[...,0]+np.take_along_axis(sorted_values,upper_idx,axis=-1)[...,0])/2
    return(np.where(n_valid>0,result,np.nan))


def _weighted_nanmedian_lastaxis(values,weights):
    """
    Vectorised weighted median along the last axis, ignoring NaNs and zero weights.
    Same definition as helper.weighted_nanmedian: for an odd number of values the first sorted value with cumulative weight > 0.5,
    for an even number the mean of the lower (first cumulative weight >= 0.5 from the left) and upper (from the right) weighted median.
    Returns NaN if no valid values are given.

    author: BZ, Claude Opus 5.5

    Parameters
    ----------
    values : np.array
        values for which the weighted median should be calculated along the last axis.
    weights : np.array
        weights for values, same shape as values.

    Returns
    -------
    np.array with the weighted medians, shape of values without the last axis.

    """
    valid=~np.isnan(values) & (weights>0)
    n_valid=valid.sum(axis=-1)
    #sort valid values, invalid values are moved to the end with zero weight
    sort_values=np.where(valid,values,np.inf)
    sort_weights=np.where(valid,weights,0).astype(float)
    order=np.argsort(sort_values,axis=-1,kind="stable")
    sort_values=np.take_along_axis(sort_values,order,axis=-1)
    sort_weights=np.take_along_axis(sort_weights,order,axis=-1)
    with np.errstate(invalid="ignore",divide="ignore"):
        sort_weights=sort_weights/sort_weights.sum(axis=-1,keepdims=True)
    cum_left=np.cumsum(sort_weights,axis=-1)
    cum_right=np.cumsum(sort_weights[...,::-1],axis=-1)[...,::-1]
    last=np.maximum(n_valid-1,0)
    #tolerance for cumulative weights of exactly 0.5 (ties), which are otherwise decided by floating point rounding
    tol=1e-9
    odd_idx=np.minimum(np.sum(cum_left<=0.5+tol,axis=-1),last)
    lower_idx=np.minimum(np.sum(cum_left<0.5-tol,axis=-1),last)
    upper_idx=np.minimum(np.maximum(np.sum(cum_right>=0.5-tol,axis=-1)-1,0),last)
    take=lambda idx: np.take_along_axis(sort_values,idx[...,None],axis=-1)[...,0]
    result=np.where(n_valid%2==1,take(odd_idx),(take(lower_idx)+take(upper_idx))/2)
    return(np.where(n_valid>0,result,np.nan))



def getIndexes(dfObj, value):
    """
    Returns a list of positions where element exists in the dataframe.
    copied from https://www.geeksforgeeks.org/find-location-of-an-element-in-pandas-dataframe-in-python/ , access 10.02.2023, 11:44
    
    Parameters
    ----------
    dfObj : pd.DataFrame
        dataframe in which positions for given value are searched.
    value : str, int or float
        element which positions are of interest.

    Returns
    -------
    listOfPos : list
        All positions where dfObj.loc[listOfPos]==value.

    """
    # Empty list
    listOfPos = []
    # isin() method will return a dataframe with
    # boolean values, True at the positions   
    # where element exists
    result = dfObj.isin([value])
    # any() method will return
    # a boolean series
    seriesObj = result.any()
    # Get list of column names where
    # element exists
    columnNames = list(seriesObj[seriesObj == True].index)
    # Iterate over the list of columns and
    # extract the row index where element exists
    for col in columnNames:
        rows = list(result[col][result[col] == True].index)
        for row in rows:
            listOfPos.append((row, col))
    # This list contains a list tuples with
    # the index of element in the dataframe
    return listOfPos


def check_imputation_table_on_completeness(impu_table_df,metadata_df,data_df=None,metadata_sample_column="Sample.Name"):
    if data_df is not None:
        samples = data_df.columns
    else:
        samples = metadata_df[metadata_sample_column]
    sample_hierarchies = impu_table_df.columns[:impu_table_df.columns.tolist().index("precursor_hierarchy_values")] 
    #generate list with dictionaries through hierarchies from metadata
    all_sample_hierarchy_values_dicts_list = list()
    sample_hierarchies_stack = np.copy(sample_hierarchies)
    while len(sample_hierarchies_stack)>1:
        sample_hierarchy = sample_hierarchies_stack[0]
        lower_sample_hierarchy = sample_hierarchies_stack[1]
        sample_hierarchies_stack = sample_hierarchies_stack[1:]
        sample_hierarchy_values = metadata_df[metadata_df[metadata_sample_column].isin(samples)][sample_hierarchy].unique()
        sample_hierarchy_values = np.sort(sample_hierarchy_values)
        sample_hierarchy_value_dict = dict()
        for sample_hierarchy_value in sample_hierarchy_values:
            lower_sample_hierarchy_values = metadata_df.loc[(metadata_df[metadata_sample_column].isin(samples)) & (metadata_df[sample_hierarchy]==sample_hierarchy_value)][lower_sample_hierarchy].unique()
            lower_sample_hierarchy_values = np.sort(lower_sample_hierarchy_values)
            sample_hierarchy_value_dict[sample_hierarchy_value] = lower_sample_hierarchy_values
        all_sample_hierarchy_values_dicts_list.append(sample_hierarchy_value_dict)
    all_sample_hierarchy_values_dicts_list = [{"":list(all_sample_hierarchy_values_dicts_list[0].keys())}] + all_sample_hierarchy_values_dicts_list
    #compare list with dictionaries through hierarchies with values in imputation table
    for h,sample_hierarchy in enumerate(sample_hierarchies):
        if h == 0:
            upper_hierarchy = sample_hierarchy
        #lower_hierarchy #TODO
        


def obtain_missingness_for_log(data_df):
    """
    Obtains list of tuples with positions of missing values and numbers of total and missing values in the given data_df.

    Parameters
    ----------
    data_df : pd.DataFrame
        Dataframe to identify missing values in.

    Returns
    -------
    total_num_values : int
        number of values in data_df
    num_missing_values : int
        number of missing values in data_df
    missing_val_locs : list
        list of tuples with positions of missing values in data_df

    """
    total_num_values = data_df.shape[0] * data_df.shape[1]
    num_missing_values = pd.isna(data_df).sum().sum()
    #remember which values were missing prior imputation
    missing_val_locs = getIndexes(data_df.isna(),True)
    return([total_num_values,num_missing_values,missing_val_locs])


def update_mask(mask_df, locs, mask_value):
    """
    Given a list of position tuples (locs) updates mask_df by adding mask_value.

    Parameters
    ----------
    mask_df : pd.DataFrame
        Dataframe with locs being a subset of its positions.
    locs : list
        list of tuples, every tuple is a index and a column in mask_df.
    mask_value : float, int or str
        A value that can be added to the values in mask_df, if mask_df contains only numeric values, mask_value must be numeric.

    Returns
    -------
    mask_df : pd.DataFrame

    """
    for precursor,column in locs:
        mask_df.loc[precursor,column] += mask_value
    return mask_df

    
#%%
if __name__ == "__main__":

    module = "IMPUTATION"
    #set parameters
    if len(sys.argv) <= 1:
        #if script called within python
        ## counter
        ## workdir
        ## data
        ## metadata
        ## log file
        skip_parser = True
        data_df_fp, param_fp, out_dir_fp, meta_df_fp, log_file, idmap_fp, counter, outname = helper.skip_parser_init(module)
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
    
    data_df, parameters_dict, id_mapping_df, seed, log, metadata_df, mask_df, mask_description_df, out_dir_fp, outname, log_file, counter = helper.init_module(module = module, 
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
    helper.logger(log_file,log)
    if metadata_df is None:
        helper.logger(log_file,"###ERROR###: Metadata loading failed.\n")
        if exit_module:
            sys.exit("###ERROR###: Metadata loading failed.")
    if "###WARNING###" in log:
        helper.logger(log_file,"###ERROR###: Metadata does not contain specified metadata_filename_column " + parameters_dict["metadata_filename_column"]+"\n")
        if exit_module:
            sys.exit("###ERROR###: Metadata does not contain specified metadata_filename_column " + parameters_dict["metadata_filename_column"])

    mask_df = mask_df.astype(float)
    
    # Define filepath of imputation procedures table #May be passed from wrapper? #TODO
    imputation_table_fp = os.path.join("imputation_procedures.tsv")
    
    # Log parameters
    #log = time.strftime("%Y-%m-%d%t%H:%M:%S")+"\t"+"Imputation\n"
    #log += "\nParameters\n------------\n"
    #log += "\t" + pd.DataFrame(parameters_dict.items(),columns=["Parameter","Value"]).to_string(index=False).replace("\n","\n\t") 
    #log += "\n------------\n"  
    #helper.logger(log_file, module_output=log)
    #log = ""
    parameters_dict["axis"] = 1
    if parameters_dict["simple_imputation"]:
        parameters_dict["eval_missingness_on_protein_presence"]=0
        parameters_dict["eval_missingness_by_detection_threshold"]=0
        parameters_dict["hierarchical_imputation"]=0 
        parameters_dict["remember_missingness_type_in_mask"]=0
        parameters_dict["level_for_intensity_dependent_missingness_estimation"]=0
        parameters_dict["save_intermediate_output_for_QA"]=0
        parameters_dict["impute_over_whole_dataset"]=1
    
    # replace zeros with NA
    if parameters_dict["replace_zeros_with_nan"]:
        data_df.replace(0,np.nan,inplace=True)
    
    # only proceed if any value is missing
    if data_df.isnull().values.any():
        #create impu_table template
        if parameters_dict["hierarchical_imputation"]:
            if os.path.exists(imputation_table_fp) and not parameters_dict["overwrite_imputation_procedures"]:
                # load imputation table
                impu_table_df = pd.read_csv(imputation_table_fp,sep="\t")
                log = time.strftime("%Y-%m-%d%t%H:%M:%S")+"\tImputation table read from "+imputation_table_fp+".\n"
                # check imputation table on completeness such that every lower hierarchy is defined for every upper hierarchy
                #check_imputation_table_on_completeness() #TODO
            else:
                # if none existent, create table with imputation methods
                sample_hierarchies = parameters_dict["imputation_sample_hierarchies"].split(";")
                if "knn_k" not in parameters_dict.keys():
                    parameters_dict["knn_k"]=np.nan
                #precursor_hierarchy_values = [float(x) for x in parameters_dict["missingness_imputation_thresholds"].split(";")]
                impu_table_df = helper.create_imputation_table(metadata_df=metadata_df,
                                                        sample_hierarchies=sample_hierarchies,
                                                        missingness_thresholds=parameters_dict["missingness_imputation_thresholds"],
                                                        data_df=data_df,
                                                        metadata_sample_column=parameters_dict["metadata_sample_column"],
                                                        default_impu_method_ProtAbsence=parameters_dict["imputation_method_ProtAbsence"],
                                                        default_impu_method_HA=parameters_dict["imputation_method_HA"],
                                                        default_impu_method_LA=parameters_dict["imputation_method_LA"],
                                                        default_impu_method_ProtAbsenceHA=parameters_dict["imputation_method_ProtAbsenceHA"],
                                                        default_impu_method_ProtAbsenceLA=parameters_dict["imputation_method_ProtAbsenceLA"],
                                                        default_knn_k=parameters_dict["knn_k"])
                impu_table_df.to_csv(imputation_table_fp,sep="\t",index=False)
                
                log = time.strftime("%Y-%m-%d%t%H:%M:%S")+"\tImputation table created and saved in "+imputation_table_fp+".\n"
            helper.logger(log_file, module_output=log)

            '''
            #extract missingness types 
            missingness_types_all = impu_table_df["missingness_type"].drop_duplicates().tolist()
            if parameters_dict["remember_missingness_type_in_mask"]:
                missingness_types_df = pd.DataFrame(columns=["filter","value"])
                missingness_types_df["filter"] = missingness_types_all
                missingness_types_df["value"] = [x/10 for x in range(1,(len(missingness_types_all)+1))]
                mask_description_df = pd.concat([mask_description_df,missingness_types_df.set_index("filter")],axis=0)
            '''
            
        # Process data
        try:
            log = ""
            # create a mask to store missingness type (thus imputation approach neccessary), 0 equals no imputation applied
            if parameters_dict["eval_missingness_on_protein_presence"]:
                #check that parameters_dict["missingness_type_protein_absence"] is in missingness types
                if parameters_dict["hierarchical_imputation"]:
                    if parameters_dict["missingness_type_protein_absence"] not in impu_table_df["missingness_type"].drop_duplicates().tolist():
                        log += "###WARNING###: Missingness evaluation on protein presence as defined by missingness_type_protein_absence in the parameters does not match any entry in imputation_table['missingness_type'].\n\t\t\t\tMissingness evaluation on protein presence skipped.\n"
                        parameters_dict["eval_missingness_on_protein_presence"] = 0
            if parameters_dict["eval_missingness_on_protein_presence"]:
                # remember in mask missingness type (protein present vs. protein not present or HA vs. HA/LA)
                protmissing_mask_df = assign_missingness(data_df=data_df,
                                                        id_mapping_df=id_mapping_df,
                                                        missingness_type=parameters_dict["missingness_type_protein_absence"],
                                                        mask_df=mask_df,
                                                        precursor_col=parameters_dict["precursor_col"],
                                                        protein_col=parameters_dict["protein_col"],
                                                        on_filter_mask=parameters_dict["define_protein_missingness_on_filter_mask"])
                #Logging
                protmissing_counter = Counter(protmissing_mask_df.to_numpy().flatten())
                log += time.strftime("%Y-%m-%d%t%H:%M:%S") + "\tDefined missingness if no precursor of a protein was measured as " + parameters_dict["missingness_type_protein_absence"] + "\n"
                log += "\t\t\t\t" +  str(np.round(protmissing_counter[parameters_dict["missingness_type_protein_absence"]]/sum(protmissing_counter.values())*100,2)) + "% of values are defined as missing due to protein absence.\n"
            else:
                protmissing_mask_df = pd.DataFrame(index=data_df.index,columns=data_df.columns,data="")
                protmissing_mask_df[pd.isna(data_df)] = "simple"
            helper.logger(log_file, module_output=log)
            if parameters_dict["eval_missingness_by_detection_threshold"]:
                
                #in pandas version 2.2.2
                #C:\Users\boris\AppData\Local\Temp\ipykernel_18288\907775755.py:233: FutureWarning: Downcasting behavior in `replace` is deprecated and will be removed in a future version. To retain the old behavior, explicitly call `result.infer_objects(copy=False)`. To opt-in to the future behavior, set `pd.set_option('future.no_silent_downcasting', True)`
                #  missingness_mask_df.replace({False: 0, True: 1},inplace=True)
                
                
                #identify hierarchy to evaluate missingness, evaluate missingness, store in one matrix
                if parameters_dict["level_for_intensity_dependent_missingness_estimation"] is not None:
                    levels = metadata_df[parameters_dict["level_for_intensity_dependent_missingness_estimation"]].unique()
                    ha_la_mask_df = pd.DataFrame()
                    regression_df = pd.DataFrame()
                    decision_boundary_df = pd.DataFrame(index=levels,columns=["decision_boundary","num_samples"])
                    decision_boundary_df.index.name = parameters_dict["level_for_intensity_dependent_missingness_estimation"]
                    # Logging
                    log =  time.strftime("%Y-%m-%d%t%H:%M:%S") + "\tIntensity dependent missingness estimated per " + parameters_dict["level_for_intensity_dependent_missingness_estimation"] + ". In total " + str(len(levels)) + " levels found in data.\n"
                    helper.logger(log_file, module_output=log)
                    for level in levels:
                        samples_in_level = list(set(data_df.columns) & set(metadata_df[metadata_df[parameters_dict["level_for_intensity_dependent_missingness_estimation"]]== level][parameters_dict["metadata_sample_column"]]))
                        if samples_in_level:
                            ha_la_mask_df_level, regression_df_level, decision_boundary_level = intensity_dependent_missingness_estimation(data_df[samples_in_level],  
                                                                                                                                              axis=parameters_dict["axis"], 
                                                                                                                                              boundary=parameters_dict["intensity_dependent_missingness_decision_boundary"], 
                                                                                                                                              detection_proportion_cap=parameters_dict["intensity_dependent_missingness_detection_proportion_cap"], 
                                                                                                                                              method=parameters_dict["intensity_dependent_missingness_fit_method"], 
                                                                                                                                              n_knots=parameters_dict["intensity_dependent_missingness_n_knots"])
                            #combine mask and regression_df with current level
                            ha_la_mask_df = pd.concat([ha_la_mask_df, ha_la_mask_df_level],axis=1)
                            regression_df_level.columns = [x+"_"+str(level) for x in regression_df_level.columns]
                            regression_df = regression_df.join(regression_df_level,how="outer")
                            decision_boundary_df.loc[level,"decision_boundary"] = decision_boundary_level
                            decision_boundary_df.loc[level,"num_samples"] = len(samples_in_level)
                            # Logging of decision_boundary_dataframe
                        else:
                            log = "###WARNING###: "+str(parameters_dict["level_for_intensity_dependent_missingness_estimation"])+":"+str(level)+" skipped for intensity dependent missingness assignment as no sample in the data (anymore).\n"
                    log += "\t\t\t\t" + decision_boundary_df.to_string(index=False).replace("\n","\n\t\t\t\t")+"\n"
                    helper.logger(log_file, log)
                    if parameters_dict["save_intermediate_output_for_QA"]:
                        decision_boundary_df.to_csv(os.path.join(out_dir_fp, "intensity_dependent_missingness_estimation_decision_boundaries.tsv"),sep="\t")
                else:
                    # Logging
                    log =  time.strftime("%Y-%m-%d%t%H:%M:%S") + "\tIntensity dependent missingness estimated over the entire dataset.\n"
                    helper.logger(log_file, module_output=log)
                    ha_la_mask_df, regression_df, decision_boundary = intensity_dependent_missingness_estimation(data_df, 
                                                                                                                    axis=parameters_dict["axis"], 
                                                                                                                    boundary=parameters_dict["intensity_dependent_missingness_decision_boundary"], 
                                                                                                                    detection_proportion_cap=parameters_dict["intensity_dependent_missingness_detection_proportion_cap"], 
                                                                                                                    method=parameters_dict["intensity_dependent_missingness_fit_method"], 
                                                                                                                    n_knots=parameters_dict["intensity_dependent_missingness_n_knots"])
                    #Logging decision boundary
                    log =  time.strftime("%Y-%m-%d%t%H:%M:%S") + "\tDecision boundary for intensity dependent missingness estimation: " + str(np.round(decision_boundary,2)) + "\n"
                    helper.logger(log_file, module_output=log)
                if parameters_dict["save_intermediate_output_for_QA"]:
                    regression_df.to_csv(os.path.join(out_dir_fp, "intensity_dependent_missingness_estimation_plot_data.tsv"),sep="\t")
            else:
                ha_la_mask_df = pd.DataFrame(index=data_df.index,columns=data_df.columns,data="")
                ha_la_mask_df[pd.isna(data_df)] = "simple"
            # combine masks if any distinguishment of missingness
            if parameters_dict["eval_missingness_on_protein_presence"] + parameters_dict["eval_missingness_by_detection_threshold"] > 0:
                #combine masks
                #imputation_mask_df = protmissing_mask_df.loc[data_df.index,data_df.columns] + "/" + ha_la_mask_df.loc[data_df.index,data_df.columns]
                
                a = protmissing_mask_df.loc[data_df.index, data_df.columns]
                b = ha_la_mask_df.loc[a.index.get_level_values(0),data_df.columns]
                b.index = a.index 
                imputation_mask_df = a.astype(str) + "/" + b.astype(str)
                
                #if one category of missingness evaluation (protein presence or ha/la) is not applied, keep "simple" imputation for precursors that do not fall into other category
                if not parameters_dict["eval_missingness_on_protein_presence"]:
                    imputation_mask_df = imputation_mask_df.replace({"simple/HA":"HA","simple/LA":"LA"})
                if not parameters_dict["eval_missingness_by_detection_threshold"]:
                    imputation_mask_df = imputation_mask_df.replace(parameters_dict["missingness_type_protein_absence"]+"/simple",parameters_dict["missingness_type_protein_absence"])
                #replace / in beginning or end
                #imputation_mask_df = imputation_mask_df.replace(["^/","/$"],"",regex=True) #does the same but slower
                imputation_mask_df = imputation_mask_df.replace({"/":"",
                                                                 parameters_dict["missingness_type_protein_absence"]+"/":parameters_dict["missingness_type_protein_absence"],
                                                                 "/HA":"HA",
                                                                 "/LA":"LA",
                                                                 "simple/":"simple",
                                                                 "/simple":"simple"})    
                #reset index to precursor id
                imputation_mask_df.index = imputation_mask_df.index.get_level_values(parameters_dict["precursor_col"])
                if parameters_dict["save_intermediate_output_for_QA"]:
                    imputation_mask_df.to_csv(os.path.join(out_dir_fp, "imputation_mask.tsv"),sep="\t")
                    log = time.strftime("%Y-%m-%d%t%H:%M:%S") + "\tImputation mask storing missingness types created and saved.\n"
                else:
                    log = time.strftime("%Y-%m-%d%t%H:%M:%S") + "\tImputation mask storing missingness types created.\n"
                #Logging missing value types
                log += time.strftime("%Y-%m-%d%t%H:%M:%S") + "\tMissingness types and corresponding numbers of values:\n\t\t\t\t" + str(Counter(imputation_mask_df.to_numpy().flatten())) + "\n"
                helper.logger(log_file, module_output=log)

                #extract missingness types
                if parameters_dict["remember_missingness_type_in_mask"]:
                    missingness_types_all = pd.Series(imputation_mask_df.to_numpy().flatten()).replace("",np.nan).dropna().unique()
                    missingness_types_df = pd.DataFrame(columns=["filter","value"])
                    missingness_types_df["filter"] = missingness_types_all
                    missingness_types_df["value"] = [x/10 for x in range(1,(len(missingness_types_all)+1))]
                    mask_description_df = pd.concat([mask_description_df,missingness_types_df.set_index("filter")],axis=0)
            else:
                imputation_mask_df = pd.DataFrame(index=data_df.index,columns=data_df.columns,data="")
                imputation_mask_df[pd.isna(data_df)] = "simple"
                # no missingness evaluation: all missing values have the same type ("simple"), nothing to distinguish in the mask
                # (as for simple_imputation); imputed values get the "Imputed" value in the mask
                if parameters_dict["remember_missingness_type_in_mask"]:
                    log = "###WARNING###: remember_missingness_type_in_mask ignored, as no missingness evaluation (eval_missingness_on_protein_presence, eval_missingness_by_detection_threshold) is applied. Imputed values are marked as 'Imputed' in the mask.\n"
                    helper.logger(log_file, module_output=log)
                    parameters_dict["remember_missingness_type_in_mask"] = 0
            #remember which and how many values were missing initially
            total_num_values0,num_missing_values0,missing_val_locs0 = obtain_missingness_for_log(data_df=data_df)
            # hierarchical imputation
            
            if parameters_dict["hierarchical_imputation"]:
                #IMPORTANT: hierarchy values should be unique, e.g. there cannot be plate "1" in several batches, or name them as "batch1_plate1" and "batch2_plate2" etc. by concatenating hierarchies
                sample_hierarchies = impu_table_df.columns.tolist()
                sample_hierarchies = sample_hierarchies[:sample_hierarchies.index("missingness_thresh")] #sample hierarchy columns must be present before column precursor_hierarchy
                sample_hierarchies.reverse() #sort from lowest to highest hierarchy for correct imputation
                for sample_hierarchy in sample_hierarchies: #start with lowest sample hierarchy, go up, e.g. plate, batch, superbatch. This way one can define different precursor_hierarchies such as missingness thresholds and impute on larger hierarchy with higher threshold
                    # select hierarchy values
                    sample_hierarchy_values = impu_table_df[sample_hierarchy].dropna().unique()
                    #Logging
                    log = time.strftime("%Y-%m-%d%t%H:%M:%S") + "\tImputing per sample hierarchy: " + str(sample_hierarchy) + ".\n"
                    log += "\t\t\t\tThis sample hierarchy contains " + str(len(sample_hierarchy_values)) + " instances.\n"
                    helper.logger(log_file, module_output=log)
                    for sample_hierarchy_value in sample_hierarchy_values:
                        samples = list(set(metadata_df[metadata_df[sample_hierarchy]==sample_hierarchy_value][parameters_dict["metadata_sample_column"]]) & set(data_df.columns))
                        #Logging number of samples
                        log = time.strftime("%Y-%m-%d%t%H:%M:%S") + "\tImputing per " + str(sample_hierarchy_value) + " on " + str(len(samples)) + " samples.\n"
                        helper.logger(log_file, module_output=log)
                        # select precursor_hierarchy (e.g. missingness 0.3, 0.5)
                        precursor_hierarchies = impu_table_df[impu_table_df[sample_hierarchy]==sample_hierarchy_value]["missingness_thresh"].unique()
                        # calculate missingness per precursor for given samples
                        missingness = data_df[samples].isnull().mean(axis=parameters_dict["axis"]) #if one missingness_type is in imputed in inner loop, it shall not affect missingness calculation. However the precursor could already be imputed.
                        for precursor_hierarchy in precursor_hierarchies:
                            # select precursors matching hierarchy (with prior calculated missingness)
                            precursors = missingness[missingness<=precursor_hierarchy].index
                            #Logging number of precursors
                            log = time.strftime("%Y-%m-%d%t%H:%M:%S") + "\tImputing " + str(len(precursors)) + " precursors with missingness up to " + str(precursor_hierarchy*100) + "%.\n"
                            helper.logger(log_file, module_output=log)
                            # extract missingness types from mask
                            missingness_types = sorted(pd.Series(imputation_mask_df.loc[precursors,samples].to_numpy().flatten()).replace("",np.nan).dropna().unique())
                            if len(missingness_types) == 0:
                                log = "\t\t\t\tNo missing values in this sample and precursor subset.\n"
                                helper.logger(log_file, module_output=log)
                                continue
                            for missingness_type in missingness_types:
                                if missingness_type == "simple":
                                    imputation_method = parameters_dict.get("imputation_method")
                                    imputation_parameters = parameters_dict
                                    if imputation_method in ("knn", "knn-ML"):
                                        k = int(imputation_parameters["knn_k"])
                                else:
                                    imputation_method = impu_table_df.loc[(impu_table_df[sample_hierarchy]==sample_hierarchy_value) & (impu_table_df["missingness_thresh"]==precursor_hierarchy) & (impu_table_df["missingness_type"]==missingness_type),"imputation_method"].iloc[0]
                                    imputation_parameters = impu_table_df.loc[(impu_table_df[sample_hierarchy]==sample_hierarchy_value) & (impu_table_df["missingness_thresh"]==precursor_hierarchy) & (impu_table_df["missingness_type"]==missingness_type)].iloc[0].to_dict()
                                    if imputation_method in ("knn", "knn-ML"):
                                        k = int(imputation_parameters["k"])
                                # Impute all missing values for selected precursors and samples, set those which should not be imputed because of different missingness type to nan after imputation
                                # precursors and samples with all missing values in this subset are not imputed at all in this step
                                data_part_df = data_df.loc[precursors,samples].dropna(axis=1,how="all").dropna(axis=0,how="all")
                                #remember which and how many values were missing prior imputation with given missingness_type
                                missing_val_locs_m = getIndexes(imputation_mask_df.loc[data_part_df.index,data_part_df.columns] == missingness_type,True)
                                total_num_values,num_missing_values,missing_val_locs = obtain_missingness_for_log(data_df=data_part_df) # all missingness_types
                                missing_val_locs_m = list(set(missing_val_locs_m) & set(missing_val_locs)) # to exclude prior imputed values
                                num_missing_values_m = len(missing_val_locs_m) 
                                
                                #IMPUTATION FUNCTION CALLS
                                if imputation_method == "knn":
                                    data_part_df = knn_imputation(data_df=data_part_df,k=k,weights=parameters_dict["knn_weights"],metric=parameters_dict["knn_metric"],transposed=True)
                                elif imputation_method == "knn-ML":
                                    data_part_df = knn_imputation(data_df=data_part_df,k=k,weights=parameters_dict["knn_weights"],metric=parameters_dict["knn_metric"],transposed=False)
                                elif imputation_method == "minval-noise":
                                    data_part_df = minval_imputation(data_df=data_part_df,axis=parameters_dict["axis"],add_noise=True,shift=parameters_dict["minval_noise_shift"],width=parameters_dict["minval_noise_width"])
                                elif imputation_method == "minval":
                                    data_part_df = minval_imputation(data_df=data_part_df,axis=parameters_dict["axis"],add_noise=False)
                                elif imputation_method == "meanval-noise":
                                    data_part_df = meanval_imputation(data_df=data_part_df,axis=parameters_dict["axis"],add_noise=True)
                                elif imputation_method == "meanval":
                                    data_part_df = meanval_imputation(data_df=data_part_df,axis=parameters_dict["axis"],add_noise=False)
                                elif imputation_method == "medianval-noise":
                                    data_part_df = medianval_imputation(data_df=data_part_df,axis=parameters_dict["axis"],add_noise=True)
                                elif imputation_method == "medianval":
                                    data_part_df = medianval_imputation(data_df=data_part_df,axis=parameters_dict["axis"],add_noise=False)
                                elif imputation_method == "bpca":
                                    data_part_df = bpca_fill(data_part_df.T, n_components=parameters_dict.get("nPCs_impute"))
                                    helper.logger(log_file, data_part_df.attrs["n_components_warning"] + time.strftime("%Y-%m-%d%t%H:%M:%S")
                                                  + f"\tbpca imputation with {data_part_df.attrs['n_components']} principal components.\n")
                                    data_part_df = data_part_df.T
                                elif imputation_method == "graphbased":
                                    data_part_df = graphbased_imputation(data_df=data_part_df,
                                                                         id_mapping_df=id_mapping_df,
                                                                         protein_col=parameters_dict["protein_col"],
                                                                         precursor_col=parameters_dict["precursor_col"],
                                                                         impute_modifications=parameters_dict["graphbased_imputation_impute_modifications"],
                                                                         fixed_modifications=parameters_dict["graphbased_imputation_fixed_modifications"].split(";"),
                                                                         min_precursor_estimates=parameters_dict["graphbased_imputation_threshold"],
                                                                         min_ratio_observations=parameters_dict["graphbased_imputation_min_ratio_observations"],
                                                                         weighting=parameters_dict["graphbased_imputation_weighting"],
                                                                         consistency_weighting=parameters_dict["graphbased_imputation_consistency_weighting"])
                                elif imputation_method == "no_imputation":
                                    pass
                                else:
                                    # unknown or missing method: values of this missingness type stay missing
                                    helper.logger(log_file, "###WARNING###: Unknown imputation method '" + str(imputation_method) + "' for missingness type '" + str(missingness_type) + "', not imputed. Allowed: " + ", ".join(IMPUTATION_METHODS) + " (missforest, bpca_R, ppca, ppm and lcg run in R).\n")

                                #only allow imputed values for selected missingness type
                                #missingness_mask_df = imputation_mask_df.loc[precursors,samples]
                                #data_part_df = data_part_df[(missingness_mask_df == missingness_type) | (missingness_mask_df == "")]
                                data_part_df =  data_part_df[(imputation_mask_df.loc[data_part_df.index,data_part_df.columns] == missingness_type) & (data_df.loc[data_part_df.index,data_part_df.columns].isna())]
                                #update data_df with data_part_df (only missing cells are filled, measured values incl. 0 are kept)
                                data_df.loc[data_part_df.index,data_part_df.columns] = data_df.loc[data_part_df.index,data_part_df.columns].fillna(data_part_df)
                                # remember which and how many values are missing after imputation
                                still_total_num_values,num_still_missing_values,still_missing_val_locs = obtain_missingness_for_log(data_df=data_part_df)
                                #update mask_df with imputed values
                                if parameters_dict["remember_missingness_type_in_mask"]:
                                    mask_value = mask_description_df.loc[missingness_type,"value"]
                                else:
                                    mask_value = mask_description_df.loc["Imputed","value"]
                                impu_val_locs = list(set(missing_val_locs_m) - set(still_missing_val_locs))
                                mask_df = update_mask(mask_df=mask_df, locs=impu_val_locs, mask_value=mask_value)
                                #Logging number of imputed values
                                if num_missing_values_m !=0:
                                    frac_imputed_missingness_type = len(impu_val_locs)/num_missing_values_m
                                else:
                                    frac_imputed_missingness_type = 0
                                if num_missing_values!=0:
                                    frac_missingness_type_from_missing = num_missing_values_m/num_missing_values
                                else:
                                    frac_missingness_type_from_missing = 0
                                frac_missingness_type_from_all = num_missing_values_m/total_num_values
                                log = "\t\t\t\t" + str(np.round(frac_missingness_type_from_all*100,2)) + "% of values of precursors with missingness up to " + str(precursor_hierarchy*100) + "% were missing, of these " + str(np.round(frac_missingness_type_from_missing*100,2)) +"% with missingness type " + missingness_type + "\n"
                                log += "\t\t\t\t" + str(np.round(frac_imputed_missingness_type*100,2)) + "% of values with missingness type " + str(missingness_type) + " were imputed using imputation method " + str(imputation_method) + ".\n"
                                helper.logger(log_file, module_output=log)

            if not parameters_dict["hierarchical_imputation"] or parameters_dict["impute_over_whole_dataset"]: #no hierarchical imputation
                log = time.strftime("%Y-%m-%d%t%H:%M:%S") + "\tImputing over entire dataset.\n"
                helper.logger(log_file, module_output=log)
                if parameters_dict["eval_missingness_on_protein_presence"] + parameters_dict["eval_missingness_by_detection_threshold"] > 0:
                    missingness_types = pd.Series(imputation_mask_df.to_numpy().flatten()).replace("",np.nan).dropna().unique()
                    notimplemented_missingness_types = set(missingness_types) - {"HA","LA",parameters_dict["missingness_type_protein_absence"],parameters_dict["missingness_type_protein_absence"] + "/HA",parameters_dict["missingness_type_protein_absence"] + "/LA", "simple"}
                    if  notimplemented_missingness_types != set():
                        log = "###WARNING###: No imputation method defined for missingness type(s) " + str(notimplemented_missingness_types) + "\n\t\t\t\tPlease define a variable specifying the missingness_type and change the source code.\n\t\t\t\tMissingness types skipped for now.\n"
                        helper.logger(log_file, module_output=log)
                else: 
                    missingness_types = ["simple"]

                for missingness_type in missingness_types:
                    # a missing method parameter is handled as unknown method (warning, not imputed)
                    if missingness_type == "simple": #no distinguishment of missingness types
                        imputation_method = parameters_dict.get("imputation_method")
                    elif missingness_type == "HA":
                        imputation_method = parameters_dict.get("imputation_method_HA")
                    elif missingness_type == "LA":
                        imputation_method = parameters_dict.get("imputation_method_LA")
                    elif missingness_type == parameters_dict["missingness_type_protein_absence"]:
                        imputation_method = parameters_dict.get("imputation_method_ProtAbsence")
                    elif missingness_type == parameters_dict["missingness_type_protein_absence"] + "/HA":
                        imputation_method = parameters_dict.get("imputation_method_ProtAbsenceHA")
                    elif missingness_type == parameters_dict["missingness_type_protein_absence"] + "/LA":
                        imputation_method = parameters_dict.get("imputation_method_ProtAbsenceLA")
                    else:
                        continue
                    #remember which and how many values were missing prior imputation
                    if parameters_dict["eval_missingness_on_protein_presence"] + parameters_dict["eval_missingness_by_detection_threshold"] > 0:
                        missing_val_locs_m = getIndexes(imputation_mask_df == missingness_type,True)
                    else:
                        missing_val_locs_m =  getIndexes(pd.isna(data_df),True)
  
                    total_num_values,num_missing_values,missing_val_locs = obtain_missingness_for_log(data_df=data_df) # all missingness_types
                    missing_val_locs_m = list(set(missing_val_locs_m) & set(missing_val_locs))
                    num_missing_values_m = len(missing_val_locs_m)
                    
                    # select precursors matching missingness
                    precursors = data_df[data_df.isna().mean(axis=1)<=parameters_dict["missingness_threshold_over_whole_dataset"]].index
                    #Logging number of precursors
                    log = time.strftime("%Y-%m-%d%t%H:%M:%S") + "\tImputing " + str(len(precursors)) + " precursors with missingness up to " + str(parameters_dict["missingness_threshold_over_whole_dataset"]*100) + "% on " + str(data_df.shape[1]) + " samples.\n"
                    log += "\t\t\t\t" + str(data_df.shape[0]-len(precursors)) + " precursors with missingness above " + str(parameters_dict["missingness_threshold_over_whole_dataset"]*100) + "% are not imputed in this step.\n"
                    helper.logger(log_file, module_output=log)
                    # missing values of the given missingness type within the selected precursors
                    selected_precursors = set(precursors)
                    num_missing_values_m_selected = len([loc for loc in missing_val_locs_m if loc[0] in selected_precursors])
                    
                    data_part_df = data_df.loc[precursors].dropna(axis=1,how="all").dropna(axis=0,how="all")

                    #IMPUTATION FUNCTION CALLS
                    if imputation_method == "knn":
                        data_part_df = knn_imputation(data_df=data_part_df,k=parameters_dict["knn_k"],weights=parameters_dict["knn_weights"],metric=parameters_dict["knn_metric"],transposed=True)
                    elif imputation_method == "knn-ML":
                        data_part_df = knn_imputation(data_df=data_part_df,k=parameters_dict["knn_k"],weights=parameters_dict["knn_weights"],metric=parameters_dict["knn_metric"],transposed=False)
                    elif imputation_method == "minval-noise":
                        data_part_df = minval_imputation(data_df=data_part_df,axis=parameters_dict["axis"],add_noise=True,shift=parameters_dict["minval_noise_shift"],width=parameters_dict["minval_noise_width"])
                    elif imputation_method == "minval":
                        data_part_df = minval_imputation(data_df=data_part_df,axis=parameters_dict["axis"],add_noise=False)
                    elif imputation_method == "meanval-noise":
                        data_part_df = meanval_imputation(data_df=data_part_df,axis=parameters_dict["axis"],add_noise=True)
                    elif imputation_method == "meanval":
                        data_part_df = meanval_imputation(data_df=data_part_df,axis=parameters_dict["axis"],add_noise=False)
                    elif imputation_method == "medianval-noise":
                        data_part_df = medianval_imputation(data_df=data_part_df,axis=parameters_dict["axis"],add_noise=True)
                    elif imputation_method == "medianval":
                        data_part_df = medianval_imputation(data_df=data_part_df,axis=parameters_dict["axis"],add_noise=False)
                    elif imputation_method == "bpca":
                        data_part_df = bpca_fill(data_part_df.T, n_components=parameters_dict.get("nPCs_impute"))
                        helper.logger(log_file, data_part_df.attrs["n_components_warning"] + time.strftime("%Y-%m-%d%t%H:%M:%S")
                                      + f"\tbpca imputation with {data_part_df.attrs['n_components']} principal components.\n")
                        data_part_df = data_part_df.T
                    elif imputation_method == "graphbased":
                        data_part_df = graphbased_imputation(data_df=data_part_df,
                                                        id_mapping_df=id_mapping_df,
                                                        protein_col=parameters_dict["protein_col"],
                                                        precursor_col=parameters_dict["precursor_col"],
                                                        impute_modifications=parameters_dict["graphbased_imputation_impute_modifications"],
                                                        fixed_modifications=parameters_dict["graphbased_imputation_fixed_modifications"].split(";"),
                                                        min_precursor_estimates=parameters_dict["graphbased_imputation_threshold"],
                                                        min_ratio_observations=parameters_dict["graphbased_imputation_min_ratio_observations"],
                                                        weighting=parameters_dict["graphbased_imputation_weighting"],
                                                        consistency_weighting=parameters_dict["graphbased_imputation_consistency_weighting"])
                    elif imputation_method == "no_imputation":
                        pass
                    else:
                        # unknown or missing method: values of this missingness type stay missing
                        helper.logger(log_file, "###WARNING###: Unknown imputation method '" + str(imputation_method) + "' for missingness type '" + str(missingness_type) + "', not imputed. Allowed: " + ", ".join(IMPUTATION_METHODS) + " (missforest, bpca_R, ppca, ppm and lcg run in R).\n")

                    if parameters_dict["eval_missingness_on_protein_presence"] + parameters_dict["eval_missingness_by_detection_threshold"] > 0:
                        data_part_df =  data_part_df[(imputation_mask_df.loc[data_part_df.index,data_part_df.columns] == missingness_type) & (data_df.loc[data_part_df.index,data_part_df.columns].isna())]
                        # only missing cells are filled, measured values incl. 0 are kept
                        data_df.loc[data_part_df.index,data_part_df.columns] = data_df.loc[data_part_df.index,data_part_df.columns].fillna(data_part_df)
                    else:
                        # write imputed values back; precursors above the missingness threshold stay in data_df unimputed
                        data_df.loc[data_part_df.index,data_part_df.columns] = data_part_df
                    
                    # remember which and how many values are missing after imputation
                    still_total_num_values,num_still_missing_values,still_missing_val_locs = obtain_missingness_for_log(data_df=data_df)
                    #update mask_df with imputed values
                    if parameters_dict["remember_missingness_type_in_mask"]:
                        mask_value = mask_description_df.loc[missingness_type,"value"]
                    else:
                        mask_value = mask_description_df.loc["Imputed","value"]
                    impu_val_locs = list(set(missing_val_locs_m) - set(still_missing_val_locs))
                    mask_df = update_mask(mask_df=mask_df, locs=impu_val_locs, mask_value=mask_value)
                    #Logging number of imputed values
                    if num_missing_values_m != 0:
                        frac_imputed_missingness_type = len(impu_val_locs)/num_missing_values_m
                    else:
                        frac_imputed_missingness_type = 0
                    if num_missing_values != 0:
                        frac_missingness_type_from_missing = num_missing_values_m/num_missing_values
                    else:
                        frac_missingness_type_from_missing = 0
  
                    frac_missingness_type_from_all = num_missing_values/total_num_values
                    log = "\t\t\t\t" + str(np.round(frac_missingness_type_from_all*100,2)) + "% of values were missing, of these " + str(np.round(frac_missingness_type_from_missing*100,2)) +"% with missingness type " + missingness_type + "\n"
                    log += "\t\t\t\t" + str(np.round(frac_imputed_missingness_type*100,2)) + "% of values with missingness type " + str(missingness_type) + " were imputed using imputation method " + str(imputation_method) + ".\n"
                    if num_missing_values_m_selected != 0:
                        frac_imputed_missingness_type_selected = len(impu_val_locs)/num_missing_values_m_selected
                    else:
                        frac_imputed_missingness_type_selected = 0
                    log += "\t\t\t\t" + str(np.round(frac_imputed_missingness_type_selected*100,2)) + "% of values with missingness type " + str(missingness_type) + " in precursors with missingness up to " + str(parameters_dict["missingness_threshold_over_whole_dataset"]*100) + "% were imputed.\n"

                    helper.logger(log_file, log)
            #Count final number of imputed and missing values
            num_values,num_still_missing_values,still_missing_val_locs = obtain_missingness_for_log(data_df=data_df)
            frac_imputed_values = (num_missing_values0 - num_still_missing_values) / total_num_values0
            log = time.strftime("%Y-%m-%d%t%H:%M:%S")+"\tImputation finished.\n"
            log += "\t\t\t\tFinally " + str(np.round(frac_imputed_values*100,2)) + "% of the dataset was imputed.\n"
            log += "\t\t\t\t" + str(np.round((num_missing_values0-num_still_missing_values)/num_missing_values0*100,2)) + "% of the missing values were imputed.\n"
            log += "\t\t\t\t" + str(np.round(num_still_missing_values/total_num_values0*100,2)) + "% of the dataset remains missing.\n"
            helper.logger(log_file,log)
            

        except Exception as e:
            e_type, e_obj, e_tb = sys.exc_info()
            script_name = os.path.split(e_tb.tb_frame.f_code.co_filename)[1]
            helper.logger(log_file, "###ERROR### Module " +script_name + " ran into an error at line : " + str(e_tb.tb_lineno) + ": " + str(e) + "\n")
            if exit_module:
                sys.exit("Imputation exited with an error.")
    else:
        log = time.strftime("%Y-%m-%d%t%H:%M:%S")+"\tNo missing values identified, imputation skipped.\n"
        helper.logger(log_file,log)
    
    #module_output = time.strftime("%Y-%m-%d%t%H:%M:%S") + "\tmodule_imputation ends without errors.\n"  
    log = ""
    helper.close_module(data_processed_df=data_df, masked_df=mask_df, mask_description_df=mask_description_df, log_file=log_file, module_output=log, out_dir_fp=out_dir_fp, outname=outname, mask=True, exit_module=exit_module)
       
    
