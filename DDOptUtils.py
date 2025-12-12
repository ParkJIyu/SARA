import olexex
from olexFunctions import OlexFunctions
OV = OlexFunctions()

from CommonUtils import *

import os
import math
import pandas as pd
import numpy as np
from collections import defaultdict

def dfix_calc(df):
    atom_labels = df['Fragment']
    mean = df['Mean']
    sigma = df['Std. dev.']
    num_hits = df['No. of hits']
    weight = df['weight']
    if num_hits == 0:
        return None
    if len(set(atom_labels.split(' '))) == 1:
        return None
    esd = round(sigma / (math.log10(num_hits) * weight), 3)
    if esd == 0:
        esd = 0.001
    command = f'dfix {atom_labels} {mean} {esd}'
    return command


def dang_calc(df, total_df):
    atom_labels = df['Fragment'].split(' ')
    ang_mean = df['Mean']
    sigma = df['Std. dev.']
    num_hits = df['No. of hits']
    weight = df['weight']
    if num_hits == 0:
        return None
    bond_1_atoms = [f'{atom_labels[0]} {atom_labels[1]}', f'{atom_labels[1]} {atom_labels[0]}']
    bond_2_atoms = [f'{atom_labels[1]} {atom_labels[2]}', f'{atom_labels[2]} {atom_labels[1]}']
    bond_1 = total_df[total_df['Fragment'].isin(bond_1_atoms)].iloc[0]['Mean']
    bond_2 = total_df[total_df['Fragment'].isin(bond_2_atoms)].iloc[0]['Mean']
    mean = math.sqrt(bond_1**2 + bond_2**2 - 2 * bond_1 * bond_2 * math.cos(math.pi / 180 * ang_mean))
    sigma *= mean / ang_mean
    esd = round(sigma / (math.log10(num_hits) * weight), 3) 
    if esd == 0:
        esd = 0.001
    command = f'dang {atom_labels[0]} {atom_labels[2]} {mean} {esd}'
    return command


def dfix_dang_maker(df, iteration, data_dir, olexrefinement):
    total_row = df.shape[0]
    command_list = []
    for i in range(total_row):
        row = df.iloc[i]
        if row['weight'] == 0:
            continue
        if row['Type'] == 'bond':
            command = dfix_calc(row)
            if command and command not in command_list:
                #OV.runCommands(command)
                command_list.append(command)
        elif row['Type'] == 'angle':
            command = dang_calc(row, df)
            if command and command not in command_list:
                #OV.runCommands(command)
                command_list.append(command)
        # Track weights greater than or equal to 1 for weight history CSV
    if olexrefinement: 
        for command in command_list:
            OV.runCommands(command)
    # Save weight history to CSV if there are any records
    weight_history_df_path = f'{data_dir}weight_history.csv'

def csv_weight_update(initial, relaxation_step, weight_history, step, UNIT_CELL, data_dir, mode, olexrefinement):
    def _calc_bond_length(labels):
        label1 = str(labels[0])
        label2 = str(labels[1])
        index1 = np.where(atom_info_df['label'] == label1)[0][0]
        index2 = np.where(atom_info_df['label'] == label2)[0][0]
        coord1 = np.array([float(atom_info_df.iloc[index1]['crd'].split(' ')[0]),
                        float(atom_info_df.iloc[index1]['crd'].split(' ')[1]),
                        float(atom_info_df.iloc[index1]['crd'].split(' ')[2])
        ])
        coord2 = np.array([float(atom_info_df.iloc[index2]['crd'].split(' ')[0]),
                        float(atom_info_df.iloc[index2]['crd'].split(' ')[1]),
                        float(atom_info_df.iloc[index2]['crd'].split(' ')[2])
        ])
        coord1 = fractional_to_cartesian(coord1, UNIT_CELL)
        coord2 = fractional_to_cartesian(coord2, UNIT_CELL)
        return np.sqrt(np.sum((np.array(coord1) - np.array(coord2)) ** 2))

    def _calc_bond_angle(labels): 
        label1 = str(labels[0])
        label2 = str(labels[1])
        label3 = str(labels[2])
        index1 = np.where(atom_info_df['label'] == label1)[0][0]
        index2 = np.where(atom_info_df['label'] == label2)[0][0]
        index3 = np.where(atom_info_df['label'] == label3)[0][0]
        coord1 = np.array([float(atom_info_df.iloc[index1]['crd'].split(' ')[0]),
                        float(atom_info_df.iloc[index1]['crd'].split(' ')[1]),
                        float(atom_info_df.iloc[index1]['crd'].split(' ')[2])
        ])
        coord2 = np.array([float(atom_info_df.iloc[index2]['crd'].split(' ')[0]),
                        float(atom_info_df.iloc[index2]['crd'].split(' ')[1]),
                        float(atom_info_df.iloc[index2]['crd'].split(' ')[2])
        ])

        coord3 = np.array([float(atom_info_df.iloc[index3]['crd'].split(' ')[0]),
                        float(atom_info_df.iloc[index3]['crd'].split(' ')[1]),
                        float(atom_info_df.iloc[index3]['crd'].split(' ')[2])
        ])           
        coord1 = fractional_to_cartesian(coord1, UNIT_CELL)
        coord2 = fractional_to_cartesian(coord2, UNIT_CELL)
        coord3 = fractional_to_cartesian(coord3, UNIT_CELL)
       
        vec1 = coord2 - coord1
        vec2 = coord2 - coord3
        angle = np.arccos(np.dot(vec1, vec2) / (np.linalg.norm(vec1) * np.linalg.norm(vec2)))

        return np.degrees(angle)
    
    def _make_bond_length(dataframe):
        fragment = dataframe[dataframe['Type'] == 'bond']['Fragment']
        fragment = fragment.apply(lambda x: x.split(' '))
        bond_length = fragment.apply(lambda x: _calc_bond_length(x) if len(x) == 2 else np.nan)
        return bond_length

    def _make_bond_angle(dataframe):
        fragment = dataframe[dataframe['Type'] == 'angle']['Fragment']
        fragment = fragment.apply(lambda x: x.split(' '))
        bond_angle = fragment.apply(lambda x: _calc_bond_angle(x) if len(x) == 3 else np.nan)
        return bond_angle
    
    def _update_weight(dataframe, data_dir, file_name, relaxation_step):
        mask_bond = dataframe['Type'] == 'bond'
        mask_z_bond = np.abs(dataframe['Mean'] - dataframe['bond_length']) / dataframe['Std. dev.'] > 2
        mask_z_angle = np.abs(dataframe['Mean'] - dataframe['bond_angle']) / dataframe['Std. dev.'] > 2
        mask_weight = dataframe['weight'] > 0
        mask_n_hits = dataframe['No. of hits'] < 30
        # bond restraint
        dataframe.loc[mask_bond & mask_z_bond & mask_weight, 'weight'] += relaxation_step     # z > 2, weight > 0
        dataframe.loc[mask_bond & mask_z_bond & ~mask_weight, 'weight'] = 1 + 4 / (1 + np.exp( - dataframe['No. of hits']))     # z > 2, weight == 0
        dataframe.loc[mask_bond & ~mask_z_bond & mask_weight, 'weight'] -= relaxation_step     # z < 2, weight > 0
        dataframe.loc[mask_bond & ~mask_z_bond & mask_weight, 'weight'] = 0     # z < 2, weight == 0

        # angle restraint
        dataframe.loc[~mask_bond & mask_z_angle & mask_weight, 'weight'] += relaxation_step     # z > 2, weight > 0
        dataframe.loc[~mask_bond & mask_z_angle & ~mask_weight, 'weight'] = 1 + 4 / (1 + np.exp( - dataframe['No. of hits']))     # z > 2, weight == 0
        dataframe.loc[~mask_bond & ~mask_z_angle & mask_weight, 'weight'] -= relaxation_step     # z < 2, weight > 0
        dataframe.loc[~mask_bond & ~mask_z_angle & mask_weight, 'weight'] = 0     # z < 2, weight == 0

        dataframe.loc[mask_n_hits, 'weight'] = 0
        mask_weight = dataframe['weight'] > 0
        dataframe.loc[~mask_weight, 'weight'] = 0
        dataframe.to_csv(f'{data_dir}{file_name}', index=False)

        return dataframe

    original_file = None
    extracted_file = None
    atom_info = None
    file_name_list = os.listdir(data_dir)

    if olexrefinement:    
        for file_name in file_name_list:
            if 'extracted' in file_name:
                extracted_file = file_name
            elif 'extracted' not in file_name and 'atom_info' not in file_name:
                original_file = file_name 
            elif 'atom_info' in file_name:
                atom_info = file_name

        if not extracted_file:
            extracted_file = original_file.split('.')[0] + '_extracted.' + original_file.split('.')[1]
        if not atom_info:
            atom_info = 'atom_info.csv'

        if initial:
            df = pd.read_csv(f'{data_dir}{original_file}')
            columns_to_extract = ['Type', 'Fragment', 'No. of hits', 'Query value', 'Mean', 'Std. dev.']
            extracted_df = df[columns_to_extract]
            atom_to_csv(data_dir)
        else:
            extracted_df = pd.read_csv(f'{data_dir}{extracted_file}')
            atom_info_df = pd.read_csv(f'{data_dir}{atom_info}')

        # weight initialize
        if initial:
            extracted_df['weight'] = 0

        # weight calculation
        if mode == 'false':
            if initial:
                extracted_df['bond_length'] = extracted_df['Query value']
                extracted_df['bond_angle'] = extracted_df['Query value']
            if not initial:
                extracted_df['bond_length'] = _make_bond_length(extracted_df)
                extracted_df['bond_angle'] = _make_bond_angle(extracted_df)
            extracted_df = _update_weight(extracted_df, data_dir, extracted_file, relaxation_step)
            atom_to_csv(data_dir)
        else:
            if initial:
                extracted_df['bond_length'] = extracted_df['Query value']
                extracted_df['bond_angle'] = extracted_df['Query value']
                extracted_df['weight'] = np.where(extracted_df['No. of hits'] == 0, 0, 1 + 4 / (1 + np.exp( - extracted_df['No. of hits'])))               
                extracted_df.to_csv(f'{data_dir}{extracted_file}', index=False)
            else:
                extracted_df['bond_length'] = _make_bond_length(extracted_df)
                extracted_df['bond_angle'] = _make_bond_angle(extracted_df)
                extracted_df = _update_weight(extracted_df, data_dir, extracted_file, relaxation_step)
            atom_to_csv(data_dir)

        if initial:
            weight_history['Fragment'] = extracted_df['Fragment']
        weight_history[str(step)] = extracted_df['weight']

    else:
        for file_name in file_name_list:
            if 'extracted' in file_name:
                extracted_file = file_name
            
            if not extracted_file:
                extracted_file = original_file.split('.')[0] + '_extracted.' + original_file.split('.')[1]

            if initial:
               df = pd.read_csv(f'{data_dir}{original_file}')
               columns_to_extract = ['Type', 'Fragment', 'No. of hits', 'Query value', 'Mean', 'Std. dev.']
               extracted_df = df[columns_to_extract]
            else:  
                extracted_df = pd.read_csv(f'{data_dir}{extracted_file}')
               
    return extracted_df, weight_history


def atom_to_csv(data_dir):
    def _format_value(value):
        """
        Format the value for DataFrame.
        """
        if isinstance(value, (list, tuple)):
            if all(isinstance(item, (list, tuple)) for item in value):  # Nested list/tuple
                return ' '.join(' '.join(f'{v}' for v in item) for item in value)
            else:
                return ' '.join(f'{v}' for v in value if not isinstance(v, (list, tuple)))
        elif isinstance(value, float):
            return f'{value}'
        else:
            return str(value)
    

    def _convert_list_of_dicts_to_dataframe(data):
        """
        Convert a list of dictionaries to a Pandas DataFrame with formatted string values.
        """
        formatted_data = []
        for d in data:
            formatted_entry = {key: _format_value(value) for key, value in d.items()}
            formatted_data.append(formatted_entry)
        
        df = pd.DataFrame(formatted_data)
        return df

    atoms = olexex.OlexRefinementModel().atoms()
    df = _convert_list_of_dicts_to_dataframe(atoms)
    df.to_csv(f'{data_dir}/atom_info.csv', index=False)



def merge_csv_files(directory, keyword, output_file):
    # Find all CSV files in the specified directory that contain the keyword
    csv_files = [os.path.join(directory, file) for file in os.listdir(directory) if keyword in file and file.endswith('.csv')]
    
    # If no CSV files are found, print a message and exit
    if not csv_files:
        print(f"No CSV files to merge found in the directory '{directory}' with keyword '{keyword}'.")
        return
    
    
    # Read all CSV files and store them in a list of dataframes
    df_list = [pd.read_csv(file) for file in csv_files]
    
    # Merge all dataframes (include all unique rows)
    merged_df = pd.concat(df_list, ignore_index=True).drop_duplicates()
    
    # Save the merged dataframe to a new CSV file
    output_path = os.path.join(directory, output_file)
    merged_df.to_csv(output_path, index=False)
    print(f"Merged file saved as {output_path}")
    
    # Delete the original CSV files
    for file in csv_files:
        os.remove(file)
        print(f"Deleted file: {file}")
