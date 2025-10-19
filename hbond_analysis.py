#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Hydrogen bond analysis for δ-MnO2 interlayer water.

This script analyzes hydrogen bond geometries (angles and distances)
in the MnO2 interlayer region, distinguishing between water-water
and water-MnO2 hydrogen bonds.
"""

import os
import numpy as np
import matplotlib.pyplot as plt
from tqdm import tqdm
from trajectory_utils import (
    split_trajectory_file,
    get_coordinates,
    calculate_distance,
    apply_pbc,
    read_cell_parameters
)


class HydrogenBondAnalyzer:
    """Analyze hydrogen bond geometries in trajectory frames."""

    def __init__(self, cell_parameters):
        """
        Initialize analyzer with cell parameters.

        Parameters:
        -----------
        cell_parameters : list
            Cell parameters [a, b, c]
        """
        self.cell_parameters = cell_parameters
        self.hbond_distance_cutoff = 3.5  # Å
        self.hbond_angle_cutoff = 30.0  # degrees

    def find_nearest_oxygens(self, hydrogen_coords, oxygen_coords):
        """
        Find two nearest oxygen atoms for each hydrogen.

        Parameters:
        -----------
        hydrogen_coords : dict
            Dictionary of hydrogen coordinates
        oxygen_coords : dict
            Dictionary of oxygen coordinates

        Returns:
        --------
        nearest_pairs : list
            List of (H, O1, O2) tuples where O1 and O2 are nearest oxygens
        """
        nearest_pairs = []

        for h_idx, h_coord in hydrogen_coords.items():
            # Calculate distances to all oxygens
            distances = []
            for o_idx, o_coord in oxygen_coords.items():
                dist = calculate_distance(h_coord, o_coord, self.cell_parameters)
                distances.append((o_idx, o_coord, dist))

            # Sort by distance
            distances.sort(key=lambda x: x[2])

            if len(distances) >= 2:
                o1_idx, o1_coord, _ = distances[0]
                o2_idx, o2_coord, _ = distances[1]

                # Check O-O distance constraint
                oo_dist = calculate_distance(o1_coord, o2_coord, self.cell_parameters)

                if oo_dist <= self.hbond_distance_cutoff:
                    nearest_pairs.append((
                        (h_idx, h_coord),
                        (o1_idx, o1_coord),
                        (o2_idx, o2_coord)
                    ))

        return nearest_pairs

    def calculate_hbond_geometry(self, nearest_pairs):
        """
        Calculate hydrogen bond angles and distances.

        Parameters:
        -----------
        nearest_pairs : list
            List of (H, O1, O2) tuples

        Returns:
        --------
        hbonds : dict
            Dictionary with 'water' and 'mno2' keys containing bond geometries
        """
        hbonds_water = {'lengths': [], 'angles': []}
        hbonds_mno2 = {'lengths': [], 'angles': []}

        for h_atom, o1_atom, o2_atom in nearest_pairs:
            h_idx, h_coord = h_atom
            o1_idx, o1_coord = o1_atom
            o2_idx, o2_coord = o2_atom

            # Calculate H-O1-O2 angle using vectors
            dx1, dy1, dz1 = apply_pbc(h_coord, o1_coord, self.cell_parameters)
            dx2, dy2, dz2 = apply_pbc(o1_coord, o2_coord, self.cell_parameters)

            vec1 = np.array([dx1, dy1, dz1])  # H->O1 vector
            vec2 = np.array([dx2, dy2, dz2])  # O1->O2 vector

            # Calculate angle
            norm1 = np.linalg.norm(vec1)
            norm2 = np.linalg.norm(vec2)

            if norm1 > 0 and norm2 > 0:
                cos_angle = np.dot(vec1, vec2) / (norm1 * norm2)
                # Ensure cos_angle is in valid range [-1, 1]
                cos_angle = np.clip(cos_angle, -1.0, 1.0)
                angle = np.degrees(np.arccos(cos_angle))

                # Check angle criterion
                if angle <= self.hbond_angle_cutoff:
                    # Calculate O-O distance (hydrogen bond length)
                    hbond_length = calculate_distance(
                        o1_coord, o2_coord, self.cell_parameters
                    )

                    # Classify hydrogen bond type
                    # MnO2 layer oxygen indices: 17-48
                    is_mno2 = (17 <= o1_idx <= 48) or (17 <= o2_idx <= 48)

                    if is_mno2:
                        hbonds_mno2['lengths'].append(hbond_length)
                        hbonds_mno2['angles'].append(angle)
                    else:
                        hbonds_water['lengths'].append(hbond_length)
                        hbonds_water['angles'].append(angle)

        return {'water': hbonds_water, 'mno2': hbonds_mno2}


def analyze_trajectory(frames, cell_parameters):
    """
    Analyze hydrogen bonds for entire trajectory.

    Parameters:
    -----------
    frames : list
        List of trajectory frames
    cell_parameters : list
        Cell parameters [a, b, c]

    Returns:
    --------
    all_hbonds : dict
        Dictionary containing all hydrogen bond data
    """
    analyzer = HydrogenBondAnalyzer(cell_parameters)

    all_hbonds_water = {'lengths': [], 'angles': []}
    all_hbonds_mno2 = {'lengths': [], 'angles': []}

    for frame in tqdm(frames, desc="Analyzing hydrogen bonds"):
        coords = get_coordinates(frame)

        # Separate oxygen and hydrogen coordinates
        o_coords = {
            idx: coord[:3] for idx, coord in coords.items()
            if coord[3].startswith('O')
        }
        h_coords = {
            idx: coord[:3] for idx, coord in coords.items()
            if coord[3].startswith('H')
        }

        # Find nearest oxygen pairs for each hydrogen
        nearest_pairs = analyzer.find_nearest_oxygens(h_coords, o_coords)

        # Calculate hydrogen bond geometries
        hbonds = analyzer.calculate_hbond_geometry(nearest_pairs)

        # Accumulate results
        all_hbonds_water['lengths'].extend(hbonds['water']['lengths'])
        all_hbonds_water['angles'].extend(hbonds['water']['angles'])
        all_hbonds_mno2['lengths'].extend(hbonds['mno2']['lengths'])
        all_hbonds_mno2['angles'].extend(hbonds['mno2']['angles'])

    return {'water': all_hbonds_water, 'mno2': all_hbonds_mno2}


def plot_polar_distribution(hbond_data, title):
    """
    Create polar plot of hydrogen bond angle-length distribution.

    Parameters:
    -----------
    hbond_data : dict
        Dictionary with 'lengths' and 'angles' lists
    title : str
        Plot title
    """
    if not hbond_data['lengths']:
        print(f"No data to plot for {title}")
        return

    # Convert angles to radians
    angles_rad = np.array(hbond_data['angles']) * np.pi / 180
    lengths = np.array(hbond_data['lengths'])

    # Create polar plot
    fig = plt.figure(figsize=(8, 8))
    ax = plt.subplot(projection='polar')

    # Set angular range (0-30 degrees)
    ax.set_thetamin(0.0)
    ax.set_thetamax(30.0)
    ax.set_theta_direction(-1)  # Clockwise
    ax.set_theta_zero_location('N')  # Zero at top

    # Create 2D histogram for density plot
    theta_bins = np.linspace(0, 30 * np.pi / 180, 31)
    r_bins = np.linspace(lengths.min(), lengths.max(), 31)

    # Plot scatter points with density coloring
    scatter = ax.scatter(angles_rad, lengths, c='blue', alpha=0.3, s=1)

    # Add grid and labels
    ax.set_thetagrids(np.arange(0, 31, 5))
    ax.set_rlabel_position(45)
    ax.set_xlabel('H-bond angle (degrees)')
    ax.set_ylabel('O-O distance (Å)', labelpad=30)
    ax.set_title(title, pad=20)

    plt.tight_layout()
    plt.show()


def plot_distributions(hbond_data_water, hbond_data_mno2):
    """
    Create comparison plots for hydrogen bond distributions.

    Parameters:
    -----------
    hbond_data_water : dict
        Water-water hydrogen bond data
    hbond_data_mno2 : dict
        Water-MnO2 hydrogen bond data
    """
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))

    # Length distributions
    if hbond_data_water['lengths']:
        axes[0, 0].hist(hbond_data_water['lengths'], bins=50, alpha=0.7,
                       label='Water-Water', color='blue', density=True)
    if hbond_data_mno2['lengths']:
        axes[0, 0].hist(hbond_data_mno2['lengths'], bins=50, alpha=0.7,
                       label='Water-MnO2', color='red', density=True)
    axes[0, 0].set_xlabel('O-O Distance (Å)')
    axes[0, 0].set_ylabel('Probability Density')
    axes[0, 0].set_title('H-bond Length Distribution')
    axes[0, 0].legend()

    # Angle distributions
    if hbond_data_water['angles']:
        axes[0, 1].hist(hbond_data_water['angles'], bins=30, alpha=0.7,
                       label='Water-Water', color='blue', density=True)
    if hbond_data_mno2['angles']:
        axes[0, 1].hist(hbond_data_mno2['angles'], bins=30, alpha=0.7,
                       label='Water-MnO2', color='red', density=True)
    axes[0, 1].set_xlabel('H-O-O Angle (degrees)')
    axes[0, 1].set_ylabel('Probability Density')
    axes[0, 1].set_title('H-bond Angle Distribution')
    axes[0, 1].legend()

    # 2D distributions
    if hbond_data_water['lengths']:
        axes[1, 0].scatter(hbond_data_water['angles'], hbond_data_water['lengths'],
                          alpha=0.3, s=1, label='Water-Water')
    axes[1, 0].set_xlabel('H-O-O Angle (degrees)')
    axes[1, 0].set_ylabel('O-O Distance (Å)')
    axes[1, 0].set_title('Water-Water H-bonds')
    axes[1, 0].set_xlim(0, 30)

    if hbond_data_mno2['lengths']:
        axes[1, 1].scatter(hbond_data_mno2['angles'], hbond_data_mno2['lengths'],
                          alpha=0.3, s=1, color='red', label='Water-MnO2')
    axes[1, 1].set_xlabel('H-O-O Angle (degrees)')
    axes[1, 1].set_ylabel('O-O Distance (Å)')
    axes[1, 1].set_title('Water-MnO2 H-bonds')
    axes[1, 1].set_xlim(0, 30)

    plt.tight_layout()
    plt.show()


def save_hbond_data(hbond_data, filename):
    """Save hydrogen bond data to CSV file."""
    import csv

    with open(filename, 'w', newline='') as f:
        writer = csv.writer(f)
        writer.writerow(['Angle (degrees)', 'Length (Å)'])

        for angle, length in zip(hbond_data['angles'], hbond_data['lengths']):
            writer.writerow([angle, length])


def main():
    """Main execution function."""
    # Configuration
    path = r"E:\AIMD\Free_Water"
    filename = os.path.join(path, "XDATCAR.pdb")

    print("Reading trajectory file...")
    frames = split_trajectory_file(filename)
    cell_parameters = read_cell_parameters(filename)

    print(f"Loaded {len(frames)} frames")
    print(f"Cell parameters: {cell_parameters}")

    # Analyze hydrogen bonds
    print("\nAnalyzing hydrogen bonds...")
    hbond_results = analyze_trajectory(frames, cell_parameters)

    # Print statistics
    print("\n--- Hydrogen Bond Statistics ---")
    print(f"Water-Water H-bonds: {len(hbond_results['water']['lengths'])}")
    print(f"Water-MnO2 H-bonds: {len(hbond_results['mno2']['lengths'])}")

    if hbond_results['water']['lengths']:
        print(f"\nWater-Water H-bonds:")
        print(f"  Average length: {np.mean(hbond_results['water']['lengths']):.3f} Å")
        print(f"  Average angle: {np.mean(hbond_results['water']['angles']):.1f}°")

    if hbond_results['mno2']['lengths']:
        print(f"\nWater-MnO2 H-bonds:")
        print(f"  Average length: {np.mean(hbond_results['mno2']['lengths']):.3f} Å")
        print(f"  Average angle: {np.mean(hbond_results['mno2']['angles']):.1f}°")

    # Save results
    save_hbond_data(hbond_results['water'], os.path.join(path, "hbonds_water.csv"))
    save_hbond_data(hbond_results['mno2'], os.path.join(path, "hbonds_mno2.csv"))

    # Create plots
    print("\nGenerating plots...")
    plot_distributions(hbond_results['water'], hbond_results['mno2'])
    plot_polar_distribution(hbond_results['water'], 'Water-Water Hydrogen Bonds')
    plot_polar_distribution(hbond_results['mno2'], 'Water-MnO2 Hydrogen Bonds')

    print("\nAnalysis complete!")


if __name__ == "__main__":
    main()