import olexex
import olx
from olexFunctions import OlexFunctions
OV = OlexFunctions()

import numpy as np
import re
import os
import math
from rdkit import Chem
from CommonUtils import *
        
def dict_num_atoms():
    atoms = olexex.OlexRefinementModel().atoms()
    num_atoms = {}
    for atom in atoms:
        type = atom['type']
        if type not in num_atoms:
            num_atoms[type] = 1
        else:
            num_atoms[type] += 1
    return num_atoms
       
def check_num_atoms(formula_num_atoms, Z_prime, hadd=False):
    num_atoms = dict_num_atoms()        
    return_flag = False
    if len(formula_num_atoms) >= len(num_atoms):
        for atom in formula_num_atoms:
            if not hadd and atom == 'H':
                continue
            if atom not in num_atoms:
                print(f'You need to add {formula_num_atoms[atom]} {atom}.')
                return_flag = True 
                continue
            diff = num_atoms[atom] - formula_num_atoms[atom] * Z_prime
            if diff < 0:
                print(f'You need to add {-diff} {atom}')
                return_flag = True
            elif diff > 0:
                print(f'You need to remove {diff} {atom}')           
                return_flag = True
    else:
        for atom in num_atoms:
            if not hadd and atom == 'H':
                continue
            if atom not in formula_num_atoms:
                print(f'You need to remove {num_atoms[atom]} {atom}.')
                return_flag = True 
                continue
            diff = num_atoms[atom] - formula_num_atoms[atom] * Z_prime
            if diff < 0:
                print(f'You need to add {-diff} {atom}')
                return_flag = True
            elif diff > 0:
                print(f'You need to remove {diff} {atom}')           
                return_flag = True

    return return_flag


def refine_and_update_weight(init_weight='0.1,0.1'):
    max_refine = 10
    if init_weight:
        init_weight = init_weight.split(',')
    else:
        init_weight = olx.Ins('weight').split()
        if len(init_weight) < 2:
            init_weight.append('0')
    OV.runCommands(f'updatewght {init_weight[0]} {init_weight[1]}')
    OV.runCommands('refine')
    current_weight = olx.Ins('weight').split()
    sugg = OV.GetParam('snum.refinement.suggested_weight')

    refine_counter = 0
    while True and refine_counter < max_refine:
        current_weight = olx.Ins('weight').split()
        if len(current_weight) < 2:
            current_weight.append('0')
        sugg = OV.GetParam('snum.refinement.suggested_weight')
        refine_counter += 1
        curr = np.array(current_weight, dtype=float)
        flag = np.array([curr[0] * 0.99 <= sugg[0] <= curr[0] * 1.01,
                        curr[1] * 0.99 <= sugg[1] <= curr[1] * 1.01])
        if flag[0] and flag[1]:
            for i in range(3):
                OV.runCommands('refine')
            break
        else:
            OV.runCommands(f'updatewght {sugg[0]} {sugg[1]}')
            OV.runCommands('refine')    

def omit_angle(statistic_type, threshold, UNIT_CELL, previous_angle=None, step=2, max_omit=10):
    if previous_angle is not None:
        cutoff_angle = previous_angle
    else:
        cutoff_angle = 2 * resolution_cutoff(UNIT_CELL)
    max_omit = 10
    cnt = 0
    min_angle = 48.5
    while check_statistic()[statistic_type] > threshold:
        if cnt == max_omit:
            break 
        cnt += 1
        cutoff_angle -= step
        if cutoff_angle < min_angle:
            cutoff_angle = min_angle
        OV.runCommands(f'OMIT -3 {cutoff_angle}')
        refine_and_update_weight()
        new_statistic = check_statistic()[statistic_type]
        if new_statistic < threshold:
            while cnt < max_omit:
                cnt += 1
                cutoff_angle -= 1
                if cutoff_angle < min_angle:
                    cutoff_angle = min_angle
                OV.runCommands(f'OMIT -3 {cutoff_angle}')
                refine_and_update_weight()
                previous_statistic = new_statistic
                new_statistic = check_statistic()[statistic_type]
                if previous_statistic < new_statistic:
                    cutoff_angle += 1
                    OV.runCommands(f'OMIT -3 {cutoff_angle}')
                    refine_and_update_weight()
                    return cutoff_angle
    return cutoff_angle

            
            

def resolution_cutoff(UNIT_CELL):
    a = UNIT_CELL['a']
    b = UNIT_CELL['b']
    c = UNIT_CELL['c']
    alpha = UNIT_CELL['alpha'] * math.pi / 180
    beta = UNIT_CELL['beta'] * math.pi / 180
    gamma = UNIT_CELL['gamma'] * math.pi / 180

    data_dir = OV.FilePath()
    files = os.listdir(data_dir)
    hkl_file = None
    for file in files:
        if '.hkl' in file:
            hkl_file = f'{data_dir}/{file}'
            break
    f = open(hkl_file)
    hkl_lines = f.readlines()
    f.close()
    hkl_array = []
    for hkl_line in hkl_lines:
        word = [hkl_line[:4], hkl_line[4:8], hkl_line[8:12], hkl_line[12:20], hkl_line[20:28]]
        word = [float(i.strip()) for i in word]
        if set(word) == {0}:
            break
        hkl_array.append(word)
    hkl_array = np.array(hkl_array)
    V = float(OV.GetCellVolume())
    term1 = hkl_array[:,0]**2 * b**2 * c**2 * (math.sin(alpha))**2
    term2 = hkl_array[:,1]**2 * a**2 * c**2 * (math.sin(beta))**2
    term3 = hkl_array[:,2]**2 * a**2 * b**2 * (math.sin(gamma))**2
    term4 = 2 * hkl_array[:,0] * hkl_array[:,1] * a * b * c**2 * (math.cos(alpha) * math.cos(beta) - math.cos(gamma))
    term5 = 2 * hkl_array[:,1] * hkl_array[:,2] * a**2 * b * c * (math.cos(beta) * math.cos(gamma) - math.cos(alpha))
    term6 = 2 * hkl_array[:,0] * hkl_array[:,2] * a * b**2 * c * (math.cos(alpha) * math.cos(gamma) - math.cos(beta))
    reciprocal_d = np.sqrt(1 / V**2 * (term1 + term2 + term3 + term4 + term5 + term6))
    theta = np.arcsin(0.7 / 2 * reciprocal_d) * 180 / math.pi
    np.seterr(invalid='ignore')
    theta[np.isnan(theta)] = -1
    
    I_over_sigma = hkl_array[:-1,3] / hkl_array[:-1,4]
    noise_index = np.where(I_over_sigma < 3)
    max_noise_theta = int(np.max(theta[noise_index]))
    return max_noise_theta


def check_statistic():
    R1 = float(olx.Lst('R1'))
    wR2 = float(olx.Lst('wR2'))
    goof = float(olx.Lst('s'))
    shift = float(olx.Lst('max_shift/esd'))
    max_peak = float(olx.Lst('peak'))
    statistic = {'R1': R1,
                 'wR2': wR2,
                 'goof': goof,
                 'shift': shift,
                 'max_peak': max_peak}

    return statistic

def q_peaks():
    res_path = OV.FilePath()
    file_list = os.listdir(res_path)
    res_file_name = None
    for file in file_list:
        if '.res' in file:
            res_file_name = file 
    res_file_path = f'{res_path}/{res_file_name}'
    f = open(res_file_path)
    lines = f.readlines()
    f.close()
    q_patterns = re.compile(r'Q\d')
    q_peaks_list = []
    for line in lines:
        if q_patterns.search(line):
            q_info = line.strip().split(' ')
            q_info = [word for word in q_info if word != '']
            q_peaks_list.append([int(q_info[0][1:]),
                                 float(q_info[2]),
                                 float(q_info[3]),
                                 float(q_info[4]),
                                 float(q_info[7])])
    
    return np.array(q_peaks_list)

def check_q_peaks(q_peaks, ignore_qpeaks, unit_cell):
    q_peaks_intensity = q_peaks[:,4]
    large_q_peaks = q_peaks[np.where(q_peaks_intensity > 0.8)]
    solvent_q_peaks = []
    atom_q_peaks = []
    if ignore_qpeaks == 'false':
        if len(large_q_peaks) != 0:
            atoms = olexex.OlexRefinementModel().atoms()
            for q_peak in large_q_peaks:
                q_peak_crd = fractional_to_cartesian(q_peak[1:-1], unit_cell)
                solvent = True
                for atom in atoms:
                    atomic_num = Chem.Atom(atom['type']).GetAtomicNum()
                    atom_crd = np.array(list(atom['crd'][0]))
                    atom_crd = fractional_to_cartesian(atom_crd, unit_cell)
                    dist = np.linalg.norm(q_peak_crd-atom_crd) 
                    if dist < 2:
                        solvent = False
                        if atomic_num < 14:
                            atom_q_peaks.append(q_peak[0])
                            break 
                if solvent:
                    solvent_q_peaks.append(q_peak[0])
            atom_q_peaks = [f'q{int(index)}' for index in atom_q_peaks]
            solvent_q_peaks = [f'q{int(index)}' for index in solvent_q_peaks]
    else:
        pass

    return solvent_q_peaks, atom_q_peaks

def check_NPD_atoms(lst_lines):
    NPD_lines = [line.strip().split(' ') for line in lst_lines if 'NON POSITIVE DEFINITE' in line] 
    if len(NPD_lines) == 0:
        return [] 
    NPD_atoms = []
    for line in NPD_lines:
        word = [i for i in line if i != '']
        NPD_atoms.append(word[3])
    for NPD_atom in NPD_atoms:
        command = 'isot ' + NPD_atom
        OV.runCommands(command)
    return NPD_atoms

def check_exti(lst_lines):
    for line in lst_lines:
        if 'Extinction (EXTI) or solvent water (SWAT)' in line:
            EXTI = True
            break
        else:
            EXTI = False
    if EXTI:
        OV.runCommands("AddIns EXTI")
        OV.SetParam('snum.refinement.refine_extinction', 1)
        OV.SetParam('snum.refinement.refine_extinction_tickbox', True)
        refine_and_update_weight()


