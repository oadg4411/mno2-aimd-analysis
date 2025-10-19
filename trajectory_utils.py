#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Common utilities for AIMD trajectory analysis.
Functions for parsing PDB files and calculating atomic properties.
"""

import numpy as np


def split_trajectory_file(filename):
    """
    Split trajectory file into individual frames.

    Parameters:
    -----------
    filename : str
        Path to the trajectory file in PDB format

    Returns:
    --------
    frames : list
        List of frames, each frame is a list of lines
    """
    frames = []
    current_frame = []

    with open(filename, 'r') as file:
        for line in file:
            line = line.strip()

            if line.startswith('ENDMDL'):
                if current_frame:
                    frames.append(current_frame)
                    current_frame = []
            else:
                current_frame.append(line)

    return frames


def get_coordinates(frame):
    """
    Extract atomic coordinates from a single frame.

    Parameters:
    -----------
    frame : list
        List of lines representing one frame

    Returns:
    --------
    coordinates : dict
        Dictionary mapping atom index to (x, y, z, atom_type) tuple
    """
    coordinates = {}

    for line in frame:
        if line.startswith('ATOM'):
            atom_info = line.split()
            atom_index = int(atom_info[1])
            atom_type = atom_info[2]
            atom_x = float(atom_info[5])
            atom_y = float(atom_info[6])
            atom_z = float(atom_info[7])
            coordinates[atom_index] = (atom_x, atom_y, atom_z, atom_type)

    return coordinates


def apply_pbc(coord1, coord2, cell_parameters):
    """
    Apply periodic boundary conditions to calculate minimum image distance.

    Parameters:
    -----------
    coord1, coord2 : tuple
        3D coordinates (x, y, z)
    cell_parameters : list
        Cell parameters [a, b, c]

    Returns:
    --------
    dx, dy, dz : float
        Minimum image distances in each direction
    """
    x1, y1, z1 = coord1
    x2, y2, z2 = coord2
    a, b, c = cell_parameters

    dx = min(abs(x2 - x1), abs(x2 - x1 + a), abs(x2 - x1 - a))
    dy = min(abs(y2 - y1), abs(y2 - y1 + b), abs(y2 - y1 - b))
    dz = min(abs(z2 - z1), abs(z2 - z1 + c), abs(z2 - z1 - c))

    return dx, dy, dz


def calculate_distance(coord1, coord2, cell_parameters):
    """
    Calculate distance between two atoms considering periodic boundary conditions.

    Parameters:
    -----------
    coord1, coord2 : tuple
        3D coordinates (x, y, z)
    cell_parameters : list
        Cell parameters [a, b, c]

    Returns:
    --------
    distance : float
        Euclidean distance considering PBC
    """
    dx, dy, dz = apply_pbc(coord1, coord2, cell_parameters)
    distance = np.sqrt(dx**2 + dy**2 + dz**2)

    return distance


def read_cell_parameters(filename):
    """
    Read cell parameters from PDB file header.

    Parameters:
    -----------
    filename : str
        Path to the PDB file

    Returns:
    --------
    cell_parameters : list
        Cell parameters [a, b, c]
    """
    with open(filename, "r") as f:
        for i, line in enumerate(f):
            if i == 3:  # Cell parameters are in the 4th line
                cell_parameters = list(map(float, line.split()[1:4]))
                return cell_parameters

    raise ValueError("Cell parameters not found in file")