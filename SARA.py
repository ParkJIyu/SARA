import olexex
import numpy as np
import re
import os
import pandas as pd
import math
import shutil
from collections import defaultdict
from rdkit import Chem
from rdkit import RDLogger
RDLogger.DisableLog('rdApp.*')    
from olexFunctions import OlexFunctions
OV = OlexFunctions()

import os
import olx
import gui

import time
debug = bool(OV.GetParam("olex2.debug", False))


instance_path = OV.DataDir()

try:
  from_outside = False
  p_path = os.path.dirname(os.path.abspath(__file__))
except:
  from_outside = True
  p_path = os.path.dirname(os.path.abspath("__file__"))

l = open(os.sep.join([p_path, 'def.txt'])).readlines()
d = {}
for line in l:
  line = line.strip()
  if not line or line.startswith("#"):
    continue
  d[line.split("=")[0].strip()] = line.split("=")[1].strip()

p_name = d['p_name']
p_htm = d['p_htm']
p_img = eval(d['p_img'])
p_scope = d['p_scope']

OV.SetVar('SARA_plugin_path', p_path)

from PluginTools import PluginTools as PT
from AutoRUtils import *
from CommonUtils import *
from DDOptUtils import * 

class SARA(PT):
    def __init__(self):
        super(SARA, self).__init__()
        self.data_dir = None
        self.p_name = p_name
        self.p_path = p_path
        self.p_scope = p_scope
        self.p_htm = p_htm
        self.p_img = p_img
        self.Z_prime = 1.0
        self.formula_num_atoms = None
        self.opt_max_iter = 1
        self.opt_mode = 'false'
        self.deal_with_phil(operation='read')
        self.print_version_date()
        if not from_outside:
            self.setup_gui()
        self.ignore_qpeaks = 'false'
        self.UNIT_CELL = extract_cell_param()

        # Add Ref
        cif_file, cif_path = file_open('.cif')
        ref_txt = 'REM SARA Reference: SARA, Semi-AutoRefinement Assitant'
        Flag = True
        for line in cif_file:
            if 'REM SARA Reference' in line:
                Flag = False
        if Flag:
            cif_file.append(ref_txt)
            with open(cif_path, 'w') as file:
                for line in cif_file:
                    file.write(line)

    


    def set_Z_prime_variable(self, Z_prime): 
        varname = 'sara.sara.z_prime'
        if ',' in Z_prime:
            Z_prime = Z_prime.replace(',', '.')
        try:
            if Z_prime == '':
                return
        except(SyntaxError, NameError, ValueError):
            print('Invalid value for Z')

        Z_prime = float(Z_prime)    
        self.Z_prime = Z_prime
        OV.SetParam(varname, Z_prime)
        olx.html.SetValue('Z_PRIME', Z_prime)

    def set_num_atoms(self, formula):
        varname = 'sara.sara.formula'
        #pattern = r'([A-Z][a-z]*)(\d*)'
        pattern = r'([A-Z][a-z]*)(\d+(?:\.\d+)?)'
        matches = re.findall(pattern, formula)
        atom_counts = defaultdict(float)
    
        for (element, count) in matches:
            count = float(count) if count else 1
            atom_counts[element] += count         
        
        self.formula_num_atoms = atom_counts
        OV.SetParam(varname, formula)
        olx.html.SetValue('FORMULA', formula)
        
    def set_ignore_qpeaks(self, ignore_q):
        self.ignore_qpeaks = ignore_q
 
    def set_dd_opt_max_iter(self, max_opt_iter):
        varname = 'sara.restraintoptimizer.max_iter'
        self.opt_max_iter = int(max_opt_iter)
        OV.SetParam(varname, max_opt_iter)
        olx.html.SetValue('MAX_ITER', max_opt_iter)

    def set_mode(self, mode):
        varname = 'sara.restraintoptimizer.optimization_mode'
        self.opt_mode = mode
        OV.SetParam(varname, mode)
        olx.html.SetValue('OPT_MODE', mode)
    
    def set_data_dir(self): 
        r = OV.GetParam('user.folder_view_root')
        if not r:
            r = '.'
        try:
            f = olx.ChooseDir('Select folder', '%s' % r)
        except:
            f = None
        if '/' != f[-1]:
            f += '/'
        self.data_dir  = f
        varname = 'sara.restraintoptimizer.data_dir'
        OV.SetParam(varname, f)
        olx.html.SetValue('DATA_DIR', f)
    
    def auto_refinement(self):
        # Check heavy atoms.
        OV.runCommands('refine') 
        if check_num_atoms(self.formula_num_atoms, self.Z_prime):
            return
        
        # Check hydrogen atoms.
        OV.runCommands('anis') 
        OV.runCommands('hadd')
        OV.runCommands('refine') 
        if check_num_atoms(self.formula_num_atoms, self.Z_prime, True):
            return

        # First refinement process.
        refine_and_update_weight('0.1,0.1')
        lines, _ = file_open('.lst')
        NPD_atoms = check_NPD_atoms(lines)
        check_exti(lines)

        # Check statistics. If goof > 1.2, OMIT low resolution part.
        statistic = check_statistic()
        cutoff_angle = 2*resolution_cutoff(self.UNIT_CELL)
        if statistic['goof'] > 1.1:
            cutoff_angle = omit_angle('goof', 1.1, self.UNIT_CELL) 

        statistic = check_statistic()
        if statistic['wR2'] > 0.32:
            omit_angle('wR2', 0.32, self.UNIT_CELL, previous_angle=cutoff_angle, step=1) 

        # Check statistics. If model is not improved, cancel the OMIT process.
        statistic = check_statistic()        
        if statistic['goof'] > 1.2:
            OV.runCommands('delIns(OMIT)')
            refine_and_update_weight('0.1,0.1')
        else:
            OV.runCommands('delins EXTI')
            OV.SetParam('snum.refinement.refine_extinction', 0)
            OV.SetParam('snum.refinement.refine_extinction_tickbox', False)
            refine_and_update_weight('0.1,0.1')
            lines, _ = file_open('.lst')
            NPD_atoms = check_NPD_atoms(lines)
            check_exti(lines)

        # Check atom shifts.
        statistic = check_statistic()
        if abs(statistic['shift']) > 0.005:
            for i in range(3):
                OV.runCommands('refine')

        # print guidance for your model
        statistic = check_statistic()
        if statistic['goof'] > 1.2:
            print('Your model is still underfitted. Try to remove residual electron density. For example, check solvent masking or disordered structure')
        if abs(statistic['shift']) > 0.005:
            print('Your model have large shift. Increase refinement cycle or check atoms with clicking "Shift" on pannel')

        # Check high electron densities. 
        q_peaks_list = q_peaks()
        solvent_q_peaks, atom_q_peaks = check_q_peaks(q_peaks_list, self.ignore_qpeaks, self.UNIT_CELL)
        if len(atom_q_peaks) > 0:
            print(f'Check q{atom_q_peaks}. Select q peaks or atoms and Use command: "name (atom name)".')             
        if len(solvent_q_peaks) > 0:
            print(f'Check q{solvent_q_peaks}. Use solvent masking.')             
        if len(NPD_atoms) > 0:
            print(f'Check {NPD_atoms}. They are isotropic')

    def dfix_dang_optimizer(self):
        #-----------------------------------------------------------------
        # Init weight and make csv file

        # Remove weight history
        if self.data_dir == None:
            print('Please set your CSV file directory.')
            return
         
        csv_files = [os.path.join(self.data_dir, file) for file in os.listdir(self.data_dir)]
        if len(csv_files) == 0:
            print('There are no csv files in your directory.')
            return
        
        history_path = os.path.join(self.data_dir, 'weight_history.csv')
        history = pd.DataFrame()

        if os.path.exists(history_path):
            os.remove(history_path)
        history['Fragment'] = np.nan
        for col in range(1, self.opt_max_iter + 1):
            history[str(col)] = np.nan

        step = 1
        merge_csv_files(self.data_dir, 'part', 'merge.csv')
        weight, history = csv_weight_update(True, 0.5, history, step, self.UNIT_CELL, self.data_dir, self.opt_mode, True)
        dfix_dang_maker(weight, 0, self.data_dir, True)
        refine_and_update_weight('0.1,0.1')
        atom_to_csv(self.data_dir)
        #-----------------------------------------------------------------
        # Save old csv and weight update
        # Relaxation of weight on "usual" atom
        for i in range(self.opt_max_iter-1):
            step += 1
            weight, history = csv_weight_update(False, 0.5, history, step, self.UNIT_CELL, self.data_dir, self.opt_mode, True)
            dfix_dang_maker(weight, i+1, self.data_dir, True)
            refine_and_update_weight('0.1,0.1')
            atom_to_csv(self.data_dir)
        weight, history = csv_weight_update(False, 0, history, step, self.UNIT_CELL, self.data_dir, self.opt_mode, True)
        mask_bond = weight['Type'] == 'bond'
        mask_z_bond = np.abs(weight['Mean'] - weight['bond_length']) / weight['Std. dev.'] > 2
        mask_z_angle = np.abs(weight['Mean'] - weight['bond_angle']) / weight['Std. dev.'] > 2
        mask_n_hits = weight['No. of hits'] > 30
        length_history = history[mask_bond & mask_z_bond & mask_n_hits]
        angle_history = history[~mask_bond & mask_z_angle & mask_n_hits]
        history = pd.concat([length_history, angle_history])
        history.to_csv(history_path, index=False)


        return    

SARA_instance = SARA()
OV.registerFunction(SARA_instance.auto_refinement,False,"SARA")
OV.registerFunction(SARA_instance.dfix_dang_optimizer,False,"SARA")
OV.registerFunction(SARA_instance.set_Z_prime_variable,False,"SARA")
OV.registerFunction(SARA_instance.set_num_atoms,False,"SARA")
OV.registerFunction(SARA_instance.set_ignore_qpeaks,False,"SARA")
OV.registerFunction(SARA_instance.set_dd_opt_max_iter,False,"SARA")
OV.registerFunction(SARA_instance.set_mode,False,"SARA")
OV.registerFunction(SARA_instance.set_data_dir,False,"SARA")
print("OK.")
