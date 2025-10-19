#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Free energy profile calculation for proton transport in δ-MnO2.

This script analyzes proton hopping events and calculates free energy
profiles using collective variables and Boltzmann distribution.
"""

import os
import csv
import math
import numpy as np
import matplotlib.pyplot as plt
from trajectory_utils import (
    split_trajectory_file,
    get_coordinates,
    calculate_distance,
    read_cell_parameters
)


class ProtonHoppingAnalyzer:
    """Analyze proton hopping events and calculate collective variables."""

    def __init__(self, cell_parameters):
        self.cell_parameters = cell_parameters

    def find_nearest_oxygen(self, hydrogen_coords, oxygen_coords):
        """Find nearest oxygen for each hydrogen atom."""
        nearest_oxygen = []

        for _, h_coord in hydrogen_coords.items():
            distances = []
            for o_idx, o_coord in oxygen_coords.items():
                dist = calculate_distance(h_coord, o_coord, self.cell_parameters)
                distances.append((o_idx, o_coord, dist))

            distances.sort(key=lambda x: x[2])
            nearest_oxygen.append((distances[0][0], distances[0][1]))

        return nearest_oxygen

    def identify_proton_oxygen(self, nearest_oxygen, num_proton, hydrogen_coords):
        """Identify oxygen atoms associated with protons (H3O+)."""
        # Count hydrogens around each oxygen
        oxygen_counts = {}
        for o_idx, _ in nearest_oxygen:
            oxygen_counts[o_idx] = oxygen_counts.get(o_idx, 0) + 1

        proton_oxygen = []
        oh_species = []

        for o_idx, count in oxygen_counts.items():
            # H3O+ identification: 3 hydrogens or MnO2 layer oxygen
            if count == 3 or 16 <= o_idx <= 48:
                for idx, coord in nearest_oxygen:
                    if idx == o_idx:
                        proton_oxygen.append((o_idx, coord))

            # OH- identification
            elif count == 1 and o_idx > 48:
                for idx, coord in nearest_oxygen:
                    if idx == o_idx:
                        oh_species.append((o_idx, coord))

        proton_oxygen = list(set(proton_oxygen))

        # Handle anomalies
        if len(proton_oxygen) > num_proton:
            print("Water dissociation anomaly detected")
            proton_oxygen = self._resolve_anomalies(
                proton_oxygen, oh_species, hydrogen_coords
            )

        return proton_oxygen[:num_proton]

    def _resolve_anomalies(self, proton_oxygen, oh_species, hydrogen_coords):
        """Resolve water dissociation anomalies."""
        resolved = []

        for oh_idx, oh_coord in oh_species:
            distances = []
            for p_idx, p_coord in proton_oxygen:
                dist = calculate_distance(oh_coord, p_coord, self.cell_parameters)
                distances.append((p_idx, p_coord, dist))

            distances.sort(key=lambda x: x[2])

            # Select H3O+ with shorter proton-oxygen bonds
            candidates = []
            for o_idx, o_coord, _ in distances[:2]:
                h_dists = []
                for _, h_coord in hydrogen_coords.items():
                    d = calculate_distance(h_coord, o_coord, self.cell_parameters)
                    h_dists.append((o_idx, o_coord, d))
                h_dists.sort(key=lambda x: x[2])
                candidates.append(h_dists[2])  # Third shortest H-O distance

            candidates.sort(key=lambda x: x[2])
            resolved.append((candidates[0][0], candidates[0][1]))

            # Add remaining oxygens
            for atom in distances[2:]:
                resolved.append((atom[0], atom[1]))

        return resolved

    def find_protons(self, proton_oxygen, hydrogen_coords):
        """Identify proton positions based on H3O+ oxygen atoms."""
        protons = []

        for o_idx, o_coord in proton_oxygen:
            distances = []
            for h_idx, h_coord in hydrogen_coords.items():
                dist = calculate_distance(o_coord, h_coord, self.cell_parameters)
                distances.append((h_idx, dist))

            distances.sort(key=lambda x: x[1])

            if 16 <= o_idx <= 48:  # MnO2 layer
                proton_idx = distances[0][0]  # Closest H
            else:  # Water layer
                proton_idx = distances[2][0]  # Third closest H (for H3O+)

            protons.append((proton_idx, hydrogen_coords[proton_idx]))

        return protons


class CollectiveVariableCalculator:
    """Calculate collective variables for proton transport."""

    def __init__(self, cell_parameters):
        self.cell_parameters = cell_parameters

    def track_oxygen_pairs(self, proton_oxygens):
        """Track oxygen atom pairs between consecutive frames."""
        closest_pairs = []

        for frame_idx in range(len(proton_oxygens) - 1):
            frame1 = proton_oxygens[frame_idx]
            frame2 = proton_oxygens[frame_idx + 1]
            pairs = []

            for o1_idx, o1_coord in frame1:
                min_dist = float('inf')
                closest = None

                for o2_idx, o2_coord in frame2:
                    dist = calculate_distance(
                        o1_coord, o2_coord, self.cell_parameters
                    )
                    if dist < min_dist:
                        min_dist = dist
                        closest = (o2_idx, o2_coord)

                pairs.append(((o1_idx, o1_coord), closest))

            # Resolve conflicts when multiple oxygens map to the same target
            pairs = self._resolve_pair_conflicts(pairs, frame2)
            closest_pairs.append(pairs)

        return closest_pairs

    def _resolve_pair_conflicts(self, pairs, frame2):
        """Resolve conflicts in oxygen pair mapping."""
        used_targets = set()
        resolved = []

        for source, target in pairs:
            if target in used_targets:
                # Find alternative target
                for atom in frame2:
                    if atom not in used_targets:
                        target = atom
                        break
            used_targets.add(target)
            resolved.append((source, target))

        return resolved

    def identify_hopping_events(self, proton_oxygen_trajectory):
        """Identify individual proton hopping events."""
        hopping_events = []
        start_frames = []
        end_frames = []

        i = 0
        while i < len(proton_oxygen_trajectory):
            current_o = proton_oxygen_trajectory[i]
            event = [current_o]

            # Find next different oxygen
            j = i + 1
            while j < len(proton_oxygen_trajectory):
                next_o = proton_oxygen_trajectory[j]
                if next_o[0] != current_o[0]:
                    event.append(next_o)
                    start_frames.append(i)
                    end_frames.append(j - 1)
                    hopping_events.append(event)
                    i = j
                    break
                j += 1
            else:
                i = len(proton_oxygen_trajectory)

        return hopping_events, start_frames, end_frames

    def calculate_collective_coords(self, frames, hopping_events, start_frames,
                                   end_frames, protons_trajectory):
        """Calculate collective variables for hopping events."""
        collective_vars = []

        for evt_idx, event in enumerate(hopping_events):
            o1_idx, _ = event[0]
            o2_idx, _ = event[1]

            for frame_idx in range(start_frames[evt_idx], end_frames[evt_idx] + 1):
                frame = frames[frame_idx]
                coords = get_coordinates(frame)

                # Get atom coordinates
                o_coords = {
                    idx: coord[:3] for idx, coord in coords.items()
                    if coord[3].startswith('O')
                }
                h_coords = {
                    idx: coord[:3] for idx, coord in coords.items()
                    if coord[3].startswith('H')
                }

                # Get H1 proton
                h1_idx = protons_trajectory[end_frames[evt_idx]][0][0]
                h1_coord = h_coords[h1_idx]
                o1_coord = o_coords[o1_idx]
                o2_coord = o_coords[o2_idx]

                # Calculate collective variables
                d_h_o1 = calculate_distance(h1_coord, o1_coord, self.cell_parameters)
                d_h_o2 = calculate_distance(h1_coord, o2_coord, self.cell_parameters)
                d_o1_o2 = calculate_distance(o1_coord, o2_coord, self.cell_parameters)

                cv1 = d_h_o1 - d_h_o2  # Asymmetric stretch
                cv2 = d_o1_o2  # O-O distance

                # Filter anomalous events
                if cv1 < 1.5 and cv2 < 3.0:
                    collective_vars.append([cv1, cv2])

        return collective_vars


class FreeEnergyCalculator:
    """Calculate free energy from collective variables using Boltzmann distribution."""

    def __init__(self, cv1_range=(-1.5, 1.5), cv2_range=(0, 3), grid_size=(240, 240)):
        self.cv1_start, self.cv1_end = cv1_range
        self.cv2_start, self.cv2_end = cv2_range
        self.m, self.n = grid_size
        self.step1 = (self.cv1_end - self.cv1_start) / self.m
        self.step2 = (self.cv2_end - self.cv2_start) / self.n

    def calculate_free_energy(self, collective_vars, temperature=330):
        """
        Calculate free energy using Boltzmann distribution.

        Parameters:
        -----------
        collective_vars : list
            List of [cv1, cv2] pairs
        temperature : float
            Temperature in Kelvin

        Returns:
        --------
        free_energy : list
            Free energy values for each point
        """
        # Calculate probability distribution
        probabilities = self._calculate_probabilities(collective_vars)

        # Boltzmann constant in eV/K
        kb = 8.617e-5

        # Calculate free energy
        free_energy = []
        for p in probabilities:
            if p > 0:
                # ΔG = -kT ln(P)
                delta_g = -kb * temperature * math.log(p)
            else:
                delta_g = 0
            free_energy.append(delta_g)

        return free_energy

    def _calculate_probabilities(self, collective_vars):
        """Calculate probability distribution on grid."""
        probabilities = [0] * len(collective_vars)
        total_points = len(collective_vars)

        # Count points in each grid cell
        for i in range(self.m):
            x0 = self.cv1_start + self.step1 * i
            x1 = self.cv1_start + self.step1 * (i + 1)

            for j in range(self.n):
                y0 = self.cv2_start + self.step2 * j
                y1 = self.cv2_start + self.step2 * (j + 1)

                # Find points in this cell
                cell_points = []
                for idx, (cv1, cv2) in enumerate(collective_vars):
                    if x0 <= cv1 < x1 and y0 <= cv2 < y1:
                        cell_points.append(idx)

                # Assign probability
                if cell_points:
                    prob = len(cell_points) / total_points
                    for idx in cell_points:
                        probabilities[idx] = prob

        return probabilities


def save_results(collective_vars, free_energy, filename):
    """Save collective variables and free energy to CSV."""
    with open(filename, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['CV1', 'CV2', 'Delta_G'])

        for i, (cv1, cv2) in enumerate(collective_vars):
            writer.writerow([cv1, cv2, free_energy[i]])


def plot_free_energy(collective_vars, free_energy):
    """Create free energy plots."""
    cv1_vals = [cv[0] for cv in collective_vars]
    cv2_vals = [cv[1] for cv in collective_vars]

    # 2D scatter plot
    plt.figure(figsize=(10, 4))

    plt.subplot(1, 2, 1)
    plt.scatter(cv1_vals, cv2_vals, alpha=0.5)
    plt.xlabel('CV1: δ(H-O) (Å)')
    plt.ylabel('CV2: d(O-O) (Å)')
    plt.title('Collective Variable Distribution')

    # Contour plot
    plt.subplot(1, 2, 2)
    plt.tricontourf(cv1_vals, cv2_vals, free_energy, levels=20, cmap='viridis')
    plt.colorbar(label='ΔG (eV)')
    plt.xlabel('CV1: δ(H-O) (Å)')
    plt.ylabel('CV2: d(O-O) (Å)')
    plt.title('Free Energy Surface')

    plt.tight_layout()
    plt.show()


def main():
    """Main execution function."""
    # Input configuration
    filename = "12W8H-XDATCAR.pdb"
    num_proton = int(input("Enter number of protons: "))

    # Read trajectory
    frames = split_trajectory_file(filename)
    cell_parameters = read_cell_parameters(filename)

    # Initialize analyzers
    hop_analyzer = ProtonHoppingAnalyzer(cell_parameters)
    cv_calculator = CollectiveVariableCalculator(cell_parameters)
    fe_calculator = FreeEnergyCalculator()

    # Analyze all frames
    print("Analyzing trajectory...")
    all_proton_oxygens = []
    all_protons = []

    for frame in frames:
        coords = get_coordinates(frame)
        o_coords = {
            idx: coord[:3] for idx, coord in coords.items()
            if coord[3].startswith('O')
        }
        h_coords = {
            idx: coord[:3] for idx, coord in coords.items()
            if coord[3].startswith('H')
        }

        nearest_o = hop_analyzer.find_nearest_oxygen(h_coords, o_coords)
        proton_o = hop_analyzer.identify_proton_oxygen(nearest_o, num_proton, h_coords)
        protons = hop_analyzer.find_protons(proton_o, h_coords)

        all_proton_oxygens.append(proton_o)
        all_protons.append(protons)

    # Track oxygen pairs and build trajectories
    print("Tracking proton trajectories...")
    oxygen_pairs = cv_calculator.track_oxygen_pairs(all_proton_oxygens)

    # Analyze each proton's trajectory
    collective_vars_all = []

    for proton_idx in range(num_proton):
        print(f"\nAnalyzing proton {proton_idx + 1}/{num_proton}")

        # Extract trajectory for this proton
        proton_trajectory = [frame[proton_idx] for frame in all_proton_oxygens]
        proton_h_trajectory = [frame[proton_idx] if proton_idx < len(frame) else None
                               for frame in all_protons]

        # Identify hopping events
        events, start_frames, end_frames = cv_calculator.identify_hopping_events(
            proton_trajectory
        )

        if events:
            # Calculate collective variables
            cvs = cv_calculator.calculate_collective_coords(
                frames, events, start_frames, end_frames, proton_h_trajectory
            )
            collective_vars_all.extend(cvs)

    # Calculate free energy
    print("\nCalculating free energy...")
    free_energy = fe_calculator.calculate_free_energy(collective_vars_all)

    # Save and plot results
    save_results(collective_vars_all, free_energy, "free_energy_profile.csv")
    plot_free_energy(collective_vars_all, free_energy)

    print(f"Analysis complete. Processed {len(collective_vars_all)} data points.")


if __name__ == "__main__":
    main()