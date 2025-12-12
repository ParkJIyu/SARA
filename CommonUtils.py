from olexFunctions import OlexFunctions
OV = OlexFunctions()

import numpy as np
import os
import re

def fractional_to_cartesian(fractional_coords, unit_cell):
    """
    Convert fractional coordinates to Cartesian coordinates using unit cell parameters.

    Parameters:
    fractional_coords (array-like): List of fractional coordinates (u, v, w).
    unit_cell (dict): Dictionary with unit cell parameters:
                    'a', 'b', 'c' (lengths) and 'alpha', 'beta', 'gamma' (angles in degrees).

    Returns:
    np.ndarray: Cartesian coordinates (x, y, z).
    """
    # Extract unit cell parameters
    a = unit_cell['a']
    b = unit_cell['b']
    c = unit_cell['c']
    alpha = np.radians(unit_cell['alpha'])
    beta = np.radians(unit_cell['beta'])
    gamma = np.radians(unit_cell['gamma'])

    # Calculate the lattice vectors
    volume = np.sqrt(1 - np.cos(alpha)**2 - np.cos(beta)**2 - np.cos(gamma)**2 + 2 * np.cos(alpha) * np.cos(beta) * np.cos(gamma))
    v_a = np.array([a, 0.0, 0.0])
    v_b = np.array([b * np.cos(gamma), b * np.sin(gamma), 0.0])
    v_c_x = c * np.cos(beta)
    v_c_y = c * (np.cos(alpha) - np.cos(beta) * np.cos(gamma)) / np.sin(gamma)
    v_c_z = c * volume / np.sin(gamma)
    v_c = np.array([v_c_x, v_c_y, v_c_z])

    lattice_vectors = np.array([v_a, v_b, v_c])

    # Ensure inputs are numpy arrays
    fractional_coords = np.array(fractional_coords).T

    # Perform the transformation
    cartesian_coords = np.dot(fractional_coords,lattice_vectors)

    return cartesian_coords

def file_open(extension):
    path = OV.FilePath()
    file_list = os.listdir(path)
    file_name = None
    for file in file_list:
        if extension == file[-len(extension):]:
            file_name = file
    file_path = f'{path}/{file_name}'
    f = open(file_path)
    lines = f.readlines()
    f.close()
    return lines, file_path


def extract_cell_param():
    crystal_data = OV.GetCrystalData()
    a = re.search(r'<i>a</i>&nbsp;= ([\d\.]+)\([\d\.]+\)&nbsp;&Aring;', crystal_data).group(1)
    b = re.search(r'<i>b</i>&nbsp;= ([\d\.]+)\([\d\.]+\)&nbsp;&Aring;', crystal_data) 
    if b == None:
        b = a
    else:
        b = b.group(1)
    c = re.search(r'<i>c</i>&nbsp;= ([\d\.]+)\([\d\.]+\)&nbsp;&Aring;', crystal_data)
    if c == None:
        c = a
    else:
        c = c.group(1)
    
    alpha = re.search(r'<i>&alpha;</i>&nbsp;= ([\d\.]+)\([\d\.]+\)&deg;', crystal_data)
    beta = re.search(r'<i>&beta;</i>&nbsp;= ([\d\.]+)\([\d\.]+\)&deg;', crystal_data)
    gamma = re.search(r'<i>&gamma;</i>&nbsp;= ([\d\.]+)\([\d\.]+\)&deg;', crystal_data)
    
    if alpha == None:
        alpha = 90
    else:
        alpha = alpha.group(1)
    if beta == None:
        beta = 90
    else:
        beta = beta.group(1)
    if gamma == None:
        gamma = 90
    else:
        gamma = gamma.group(1)

    unit_cell = {'a': float(a),
                'b': float(b),
                'c': float(c),
                'alpha': float(alpha),
                'beta': float(beta),
                'gamma': float(gamma)}
    return unit_cell
