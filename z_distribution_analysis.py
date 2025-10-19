#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Atomic distribution analysis along z-axis for δ-MnO2 interlayer.

This script analyzes AIMD trajectories to compute the distribution of
H atoms, O atoms, and protons (H3O+) along the z-direction in the
δ-MnO2 interlayer region.
"""

import os
import numpy as np
import matplotlib.pyplot as plt
from tqdm import tqdm
from trajectory_utils import (
    split_trajectory_file,
    get_coordinates,
    calculate_distance,
    read_cell_parameters
)


class ProtonIdentifier:
    """Identify and track protons in H3O+ species."""

    def __init__(self, cell_parameters):
        self.cell_parameters = cell_parameters

    def find_nearest_oxygen(self, hydrogen_coordinates, oxygen_coordinates):
        """
        Find nearest oxygen atom for each hydrogen.

        Parameters:
        -----------
        hydrogen_coordinates : dict
            Dictionary of hydrogen coordinates
        oxygen_coordinates : dict
            Dictionary of oxygen coordinates

        Returns:
        --------
        nearest_oxygen : list
            List of tuples (oxygen_index, oxygen_coord) for each hydrogen
        """
        nearest_oxygen = []

        for _, hydrogen_coord in hydrogen_coordinates.items():
            distances = []
            for oxygen_index, oxygen_coord in oxygen_coordinates.items():
                distance = calculate_distance(
                    hydrogen_coord, oxygen_coord, self.cell_parameters
                )
                distances.append((oxygen_index, oxygen_coord, distance))

            distances.sort(key=lambda x: x[2])
            closest_oxygen_index = distances[0][0]
            closest_oxygen_coord = distances[0][1]
            nearest_oxygen.append((closest_oxygen_index, closest_oxygen_coord))

        return nearest_oxygen

    def identify_proton_oxygen(self, nearest_oxygen, num_proton, hydrogen_coordinates):
        """
        Identify oxygen atoms that are part of H3O+ species.

        Parameters:
        -----------
        nearest_oxygen : list
            List of nearest oxygen for each hydrogen
        num_proton : int
            Expected number of protons in the system
        hydrogen_coordinates : dict
            Dictionary of hydrogen coordinates

        Returns:
        --------
        proton_oxygen : list
            List of oxygen atoms that are part of H3O+
        """
        # Count hydrogens around each oxygen
        oxygen_counts = {}
        for oxygen_index, _ in nearest_oxygen:
            oxygen_counts[oxygen_index] = oxygen_counts.get(oxygen_index, 0) + 1

        proton_oxygen = []
        oh_minus = []

        for oxygen_index, count in oxygen_counts.items():
            # Oxygen with 3 hydrogens or within MnO2 layer (indices 16-48)
            if count == 3 or 16 <= oxygen_index <= 48:
                for index, atom in nearest_oxygen:
                    if index == oxygen_index:
                        oxygen_coord = atom
                        proton_oxygen.append((oxygen_index, oxygen_coord))

            # OH- species (single hydrogen, water oxygen)
            elif count == 1 and oxygen_index > 48:
                for index, atom in nearest_oxygen:
                    if index == oxygen_index:
                        oxygen_coord = atom
                        oh_minus.append((oxygen_index, oxygen_coord))

        # Remove duplicates
        proton_oxygen = list(set(proton_oxygen))

        # Handle water dissociation anomalies
        if len(proton_oxygen) > num_proton:
            proton_oxygen = self._handle_anomalies(
                proton_oxygen, oh_minus, hydrogen_coordinates, num_proton
            )

        return proton_oxygen

    def _handle_anomalies(self, proton_oxygen, oh_minus, hydrogen_coordinates, num_proton):
        """Handle water dissociation anomalies in proton identification."""
        new_proton_oxygens = []

        for atom in oh_minus:
            oh_coord = atom[1]
            distances = []

            for oxygen_index, oxygen_coord in proton_oxygen:
                distance = calculate_distance(
                    oh_coord, oxygen_coord, self.cell_parameters
                )
                distances.append((oxygen_index, oxygen_coord, distance))

            distances.sort(key=lambda x: x[2])

            # Compare two possible H3O+ related to OH-
            two_distance = []
            for oxygen_index, oxygen_coord, _ in distances[:2]:
                new_distances = []
                for _, hydrogen_coord in hydrogen_coordinates.items():
                    new_distance = calculate_distance(
                        hydrogen_coord, oxygen_coord, self.cell_parameters
                    )
                    new_distances.append((oxygen_index, oxygen_coord, new_distance))
                new_distances.sort(key=lambda x: x[2])
                two_distance.append(new_distances[2])

            two_distance.sort(key=lambda x: x[2])
            closest_oxygen_index = two_distance[0][0]
            closest_oxygen_coord = two_distance[0][1]
            new_proton_oxygens.append((closest_oxygen_index, closest_oxygen_coord))

            if len(distances[2:]) > 0:
                for atom_and_dist in distances[2:]:
                    new_proton_oxygens.append((atom_and_dist[0], atom_and_dist[1]))

        return new_proton_oxygens

    def find_protons(self, proton_oxygen, hydrogen_coordinates):
        """
        Identify actual proton positions based on H3O+ oxygen positions.

        Parameters:
        -----------
        proton_oxygen : list
            List of oxygen atoms that are part of H3O+
        hydrogen_coordinates : dict
            Dictionary of hydrogen coordinates

        Returns:
        --------
        protons : list
            List of tuples (proton_index, proton_coord)
        """
        protons = []

        for index, coord in proton_oxygen:
            if 16 < index <= 48:  # MnO2 layer oxygen
                distances = []
                for hydrogen_index, hydrogen_coord in hydrogen_coordinates.items():
                    distance = calculate_distance(
                        coord, hydrogen_coord, self.cell_parameters
                    )
                    distances.append((hydrogen_index, distance))

                sorted_distances = sorted(distances, key=lambda x: x[1])
                proton_index = sorted_distances[0][0]  # Closest hydrogen
                proton_coord = hydrogen_coordinates[proton_index]
                protons.append((proton_index, proton_coord))

        return protons


def analyze_z_distribution(frames, cell_parameters, num_proton):
    """
    Analyze z-axis distribution for all atoms across all frames.

    Parameters:
    -----------
    frames : list
        List of trajectory frames
    cell_parameters : list
        Cell parameters [a, b, c]
    num_proton : int
        Number of protons in the system

    Returns:
    --------
    distributions : list
        [H_distribution, O_distribution, proton_distribution]
    """
    identifier = ProtonIdentifier(cell_parameters)

    all_protons_z = []
    all_oxygen_z = []
    all_hydrogen_z = []

    for frame in tqdm(frames, desc="Processing frames"):
        coordinates = get_coordinates(frame)

        # Separate oxygen and hydrogen coordinates
        oxygen_coords = {
            idx: coord[:3] for idx, coord in coordinates.items()
            if coord[3].startswith('O')
        }
        hydrogen_coords = {
            idx: coord[:3] for idx, coord in coordinates.items()
            if coord[3].startswith('H')
        }

        # Identify protons
        nearest_oxygen = identifier.find_nearest_oxygen(hydrogen_coords, oxygen_coords)
        proton_oxygen = identifier.identify_proton_oxygen(
            nearest_oxygen, num_proton, hydrogen_coords
        )
        protons = identifier.find_protons(proton_oxygen, hydrogen_coords)

        # Extract z-coordinates
        proton_indices = {atom[0] for atom in protons}
        all_protons_z.extend([atom[1][2] for atom in protons])

        # Non-proton hydrogens
        all_hydrogen_z.extend([
            coord[2] for idx, coord in hydrogen_coords.items()
            if idx not in proton_indices
        ])

        # Water oxygens only (exclude MnO2 layer)
        all_oxygen_z.extend([
            coord[2] for idx, coord in oxygen_coords.items()
            if idx > 48
        ])

    return [all_hydrogen_z, all_oxygen_z, all_protons_z]


def save_distribution(data, filename):
    """Save distribution data to CSV file."""
    with open(filename, 'w') as f:
        f.write("z_coord\n")
        for z_coord in data:
            f.write(f"{z_coord}\n")


def main():
    """Main execution function."""
    # Configuration
    base_path = r"E:\AIMD"
    systems = {
        '12W1H': 1, '12W2H': 2, '12W4H': 4,
        '28W1H': 1, '28W2H': 2, '28W4H': 4, '28W8H': 8,
        '45W1H': 1, '45W2H': 2, '45W4H': 4, '45W8H': 8
    }

    for system_name, num_proton in systems.items():
        print(f"\nProcessing system: {system_name}")

        # Read trajectory file
        filename = os.path.join(base_path, system_name, f"{system_name}-XDATCAR.pdb")
        frames = split_trajectory_file(filename)
        cell_parameters = read_cell_parameters(filename)

        # Analyze distributions
        h_dist, o_dist, proton_dist = analyze_z_distribution(
            frames, cell_parameters, num_proton
        )

        # Save results
        output_path = os.path.join(base_path, system_name)
        save_distribution(h_dist, os.path.join(output_path, "Distribution_H.csv"))
        save_distribution(o_dist, os.path.join(output_path, "Distribution_O.csv"))
        save_distribution(proton_dist, os.path.join(output_path, "Distribution_protons.csv"))

        print(f"Results saved. Counts - H: {len(h_dist)}, O: {len(o_dist)}, Protons: {len(proton_dist)}")


if __name__ == "__main__":
    main()