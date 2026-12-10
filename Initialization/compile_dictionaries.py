#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Created on Thu Dec 10 10:17:12 2026

@author: oliverlemke
"""

import json
import os
import re

import numpy as np
import pandas as pd

class NumpyEncoder(json.JSONEncoder):
    def default(self, obj):
        if isinstance(obj, np.integer):
            return int(obj)
        if isinstance(obj, np.floating):
            return float(obj)
        if isinstance(obj, np.ndarray):
            return obj.tolist()
        if isinstance(obj, np.bool_):
            return bool(obj)
        return super().default(obj)

def generate_dictionaries(parameter_overview_table_file_path):
    # Read in parameter overview
    data, data_flag, data_parameters = load_data(parameter_overview_table_file_path)

    # Get dictionary flags (step:flag:flag_values->options,default,comment)
    dict_flags =  get_dictionary_flags(data_flag)

    # Expand data_parameters to break down ";" in Flag_value/variable
    data_parameters = expand_data_parameters(data_parameters)

    # Get dictionary parameters (flag:flag_value:parameter->options,default,comment)
    dict_parameters = get_dictionary_parameters(data_parameters, data_flag)
    
    # Expand data_flags with all allowed flag values (needed for language)
    data_flag = expand_data_flags(data_flag)

    # Get programming language property
    dict_parameters = get_language(dict_parameters, data_flag)
    
    return dict_flags, dict_parameters

def load_data(parameter_overview_table_file_path):
    # Read in parameter overview
    data = pd.read_csv(parameter_overview_table_file_path,sep="\t")
    # Get flag parameters
    data_flag = data[data["IsFlag"]==1]
    # Get non-flag parameters
    data_parameters = data[data["IsFlag"]==0]
    return data, data_flag, data_parameters

def get_dictionary_flags(data_flag):
    dict_flags = {step:{
        data_flag.loc[index,"Variable"]:{"Options":[el if re.search(";",str(item)) else item
                                                    for item in data_flag[(data_flag["Variable"]==data_flag.loc[index,"Variable"]) & (data_flag.loc[index,"Step"]==step)]["AllowedValues"].values 
                                                        for el in str(item).replace(" ","").split(";")],
                                         "Default":data_flag.loc[index,"PrimaryDefault"] if not data_flag.loc[index,"PrimaryDefault"] is np.nan else None,
                                         "Comment":data_flag.loc[index,"Comment in parameters.txt"],
                                         "Type":data_flag.loc[index,"Type"],
                                         "Check Operation":data_flag.loc[index,"Operations"],
                                         "GUI":data_flag.loc[index,"GUI"],
                                         "GUI comment":data_flag.loc[index,"Comment in GUI"],
                                         "Child":data_flag.loc[index,"Child"].split(";") if not data_flag.loc[index,"Child"] is np.nan else None,
                                         "M_column":data_flag.loc[index,"M_column"] if not data_flag.loc[index,"M_column"] is np.nan else None,
                                         "NoneValid":1 if "None" in data_flag.loc[index,"Type"].split(";") else 0
                                         }
                                         
        for index in data_flag[(data_flag["Step"]==step)].index} 
        for step in data_flag["Step"]}
    
    # Setup imputation setup to separate one vs. type-specific method
    dict_flags["IMPUTATION_setup"] = {"simple_imputation":{"Options":["1","0"],
                                                           "Default":"1",
                                                           "Comment":"use one (1) or missingness type specific method (0)"},
                                      "imputation_method":{"Options":dict_flags["IMPUTATION"]["imputation_method"]["Options"],
                                                           "Default":dict_flags["IMPUTATION"]["imputation_method"]["Default"],
                                                           "Comment": "simple_imputation == 0 only implemented for "+str(dict_flags["IMPUTATION"]["imputation_method_HA"]["Options"])}
                                      }
    return dict_flags

def get_dictionary_parameters(data_parameters, data_flag):
    dict_parameters = {flag:{flag_value:{parameter:{"Options":[el if re.search(";",str(item)) else item
                                                for item in data_parameters[(data_parameters["Flag_variable"]==flag)&(data_parameters["Flag_value"]==flag_value)&(data_parameters["Variable"]==parameter)]["AllowedValues"].values 
                                                    for el in str(item).replace(" ","").split(";")],
                                                    "Default":data_parameters.loc[data_parameters[(data_parameters["Flag_variable"]==flag)&(data_parameters["Flag_value"]==flag_value)&(data_parameters["Variable"]==parameter)].index[0],"PrimaryDefault"] if not data_parameters.loc[data_parameters[(data_parameters["Flag_variable"]==flag)&(data_parameters["Flag_value"]==flag_value)&(data_parameters["Variable"]==parameter)].index[0],"PrimaryDefault"] is np.nan else None, ########
                                                    "Comment":data_parameters.loc[data_parameters[(data_parameters["Flag_variable"]==flag)&(data_parameters["Flag_value"]==flag_value)&(data_parameters["Variable"]==parameter)].index[0],"Comment in parameters.txt"],
                                                    "Type":data_parameters.loc[data_parameters[(data_parameters["Flag_variable"]==flag)&(data_parameters["Flag_value"]==flag_value)&(data_parameters["Variable"]==parameter)].index[0],"Type"],
                                                    "Check Operation":data_parameters.loc[data_parameters[(data_parameters["Flag_variable"]==flag)&(data_parameters["Flag_value"]==flag_value)&(data_parameters["Variable"]==parameter)].index[0],"Operations"],
                                                    "GUI":data_parameters.loc[data_parameters[(data_parameters["Flag_variable"]==flag)&(data_parameters["Flag_value"]==flag_value)&(data_parameters["Variable"]==parameter)].index[0],"GUI"],
                                                    "GUI comment":data_parameters.loc[data_parameters[(data_parameters["Flag_variable"]==flag)&(data_parameters["Flag_value"]==flag_value)&(data_parameters["Variable"]==parameter)].index[0],"Comment in GUI"],
                                                    "Child":data_parameters.loc[data_parameters[(data_parameters["Flag_variable"]==flag)&(data_parameters["Flag_value"]==flag_value)&(data_parameters["Variable"]==parameter)].index[0],"Child"].split(";") if not data_parameters.loc[data_parameters[(data_parameters["Flag_variable"]==flag)&(data_parameters["Flag_value"]==flag_value)&(data_parameters["Variable"]==parameter)].index[0],"Child"] is np.nan else None,
                                                    "M_column":data_parameters.loc[data_parameters[(data_parameters["Flag_variable"]==flag)&(data_parameters["Flag_value"]==flag_value)&(data_parameters["Variable"]==parameter)].index[0],"M_column"] if not data_parameters.loc[data_parameters[(data_parameters["Flag_variable"]==flag)&(data_parameters["Flag_value"]==flag_value)&(data_parameters["Variable"]==parameter)].index[0],"M_column"] is np.nan else None,
                                                    "NoneValid":1 if "None" in data_parameters.loc[data_parameters[(data_parameters["Flag_variable"]==flag)&(data_parameters["Flag_value"]==flag_value)&(data_parameters["Variable"]==parameter)].index[0],"Type"].split(";") else 0
                                                    } 
                                for parameter in data_parameters[(data_parameters["Flag_variable"]==flag)&(data_parameters["Flag_value"]==flag_value)]["Variable"].values}
                            for flag_value in set(data_parameters[data_parameters["Flag_variable"]==flag]["Flag_value"].values)}
                       for flag in data_flag["Variable"].values}
    return dict_parameters

def get_language(dict_parameters, data_flag):
    for flag in dict_parameters:
        for flag_value in dict_parameters[flag]:
            try:
                dict_parameters[flag][flag_value].update({"Language":data_flag.loc[data_flag[(data_flag["Variable"]==flag)&(data_flag["AllowedValues"]==flag_value)].index[0],"Language"].strip()})
            except:
                pass
    # Check if entries are missing
    for flag in dict_parameters:
        values = [value for value in data_flag[data_flag["Variable"]==flag]["AllowedValues"].values if ";" not in value]
        try:
            for flag_value in values:
                if not flag_value in dict_parameters[flag]:
                    dict_parameters[flag][flag_value]={"Language":data_flag.loc[data_flag[(data_flag["Variable"]==flag)&(data_flag["AllowedValues"]==flag_value)].index[0],"Language"].strip()}
        except:
            print(flag_value)
    
    
    return dict_parameters
    
def expand_data_parameters(data_parameters):
    # Expand data_parameters to break down ";" in Flag_value/variable
    indices = data_parameters.index
    for index in indices:
        if re.search(";",str(data_parameters.loc[index,"Flag_value"])):
            values = data_parameters.loc[index,"Flag_value"].replace(" ","").split(";")
            for value in values:
                new_line = pd.DataFrame(data_parameters.loc[index].copy()).T
                new_line.index = ["tmp"]
                new_line["Flag_value"] = value
                data_parameters = pd.concat([data_parameters,new_line],axis=0)
    data_parameters.reset_index(drop=True,inplace=True)
    
    indices = data_parameters.index
    for index in indices:
        if re.search(";",str(data_parameters.loc[index,"Flag_variable"])):
            values = data_parameters.loc[index,"Flag_variable"].replace(" ","").split(";")
            for value in values:
                new_line = pd.DataFrame(data_parameters.loc[index].copy()).T
                new_line.index = ["tmp"]
                new_line["Flag_variable"] = value
                data_parameters = pd.concat([data_parameters,new_line],axis=0)
    data_parameters.reset_index(drop=True,inplace=True)

    # Drop expanded rows
    data_parameters.drop(index=[index for index in data_parameters.index 
                                  if re.search(";",str(data_parameters.loc[index,"Flag_value"]))
                                                       or re.search(";",str(data_parameters.loc[index,"Flag_variable"]))],inplace=True)
    data_parameters.reset_index(drop=True,inplace=True)
    return data_parameters
    
def expand_data_flags(data_flag):
    indices = data_flag.index
    for index in indices:
        if re.search(";",str(data_flag.loc[index,"AllowedValues"])):
            values = data_flag.loc[index,"AllowedValues"].replace(" ","").split(";")
            for value in values:
                new_line = pd.DataFrame(data_flag.loc[index].copy()).T
                new_line.index = ["tmp"]
                new_line["AllowedValues"] = value
                data_flag = pd.concat([data_flag,new_line],axis=0)
    data_flag.reset_index(drop=True,inplace=True)
    return data_flag

if __name__ == "__main__":
    parameter_overview_table_file_path = "Parameter_Overview.tsv"
    dict_path = "."
    
    dict_flags, dict_parameters = generate_dictionaries(parameter_overview_table_file_path)
    with open(os.path.join(dict_path, "dict_flags.json"), "w") as f:
        json.dump(dict_flags, f, cls=NumpyEncoder)
    with open(os.path.join(dict_path, "dict_parameters.json"), "w") as f:
        json.dump(dict_parameters, f, cls=NumpyEncoder)