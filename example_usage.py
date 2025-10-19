#!/usr/bin/env python
# -*- coding: utf-8 -*-
"""
Example usage of AIMD analysis tools.

This script demonstrates how to use the analysis modules
for processing AIMD trajectories of δ-MnO2 systems.
"""

import os
from trajectory_utils import split_trajectory_file, read_cell_parameters
from z_distribution_analysis import analyze_z_distribution
from hbond_analysis import HydrogenBondAnalyzer, analyze_trajectory


def example_basic_trajectory_reading():
    """Example: Read and parse a trajectory file."""
    print("=" * 50)
    print("Example 1: Basic Trajectory Reading")
    print("=" * 50)

    # Replace with your actual file path
    trajectory_file = "example_trajectory.pdb"

    if not os.path.exists(trajectory_file):
        print(f"File {trajectory_file} not found. Please provide a valid trajectory file.")
        return

    # Read trajectory
    frames = split_trajectory_file(trajectory_file)
    cell_params = read_cell_parameters(trajectory_file)

    print(f"Number of frames: {len(frames)}")
    print(f"Cell parameters: {cell_params}")
    print()


def example_z_distribution():
    """Example: Analyze z-axis atomic distribution."""
    print("=" * 50)
    print("Example 2: Z-axis Distribution Analysis")
    print("=" * 50)

    # Configuration
    trajectory_file = "example_trajectory.pdb"
    num_protons = 2  # Number of protons in system

    if not os.path.exists(trajectory_file):
        print(f"File {trajectory_file} not found.")
        return

    # Read trajectory
    frames = split_trajectory_file(trajectory_file)
    cell_params = read_cell_parameters(trajectory_file)

    # Analyze distributions
    print(f"Analyzing {len(frames)} frames for {num_protons} protons...")
    h_dist, o_dist, proton_dist = analyze_z_distribution(
        frames, cell_params, num_protons
    )

    print(f"Found distributions:")
    print(f"  H atoms: {len(h_dist)} positions")
    print(f"  O atoms: {len(o_dist)} positions")
    print(f"  Protons: {len(proton_dist)} positions")

    # Calculate average z-positions
    if h_dist:
        print(f"\nAverage z-positions:")
        print(f"  H atoms: {sum(h_dist)/len(h_dist):.2f} Å")
    if o_dist:
        print(f"  O atoms: {sum(o_dist)/len(o_dist):.2f} Å")
    if proton_dist:
        print(f"  Protons: {sum(proton_dist)/len(proton_dist):.2f} Å")
    print()


def example_hbond_analysis():
    """Example: Analyze hydrogen bonds."""
    print("=" * 50)
    print("Example 3: Hydrogen Bond Analysis")
    print("=" * 50)

    trajectory_file = "example_trajectory.pdb"

    if not os.path.exists(trajectory_file):
        print(f"File {trajectory_file} not found.")
        return

    # Read trajectory
    frames = split_trajectory_file(trajectory_file)
    cell_params = read_cell_parameters(trajectory_file)

    # Analyze hydrogen bonds
    print(f"Analyzing hydrogen bonds in {len(frames)} frames...")
    hbond_results = analyze_trajectory(frames[:10], cell_params)  # Use first 10 frames for demo

    print(f"\nResults:")
    print(f"  Water-Water H-bonds: {len(hbond_results['water']['lengths'])}")
    print(f"  Water-MnO2 H-bonds: {len(hbond_results['mno2']['lengths'])}")

    # Calculate averages if data exists
    import numpy as np

    if hbond_results['water']['lengths']:
        avg_length = np.mean(hbond_results['water']['lengths'])
        avg_angle = np.mean(hbond_results['water']['angles'])
        print(f"\nWater-Water H-bonds:")
        print(f"  Average O-O distance: {avg_length:.3f} Å")
        print(f"  Average H-O-O angle: {avg_angle:.1f}°")

    if hbond_results['mno2']['lengths']:
        avg_length = np.mean(hbond_results['mno2']['lengths'])
        avg_angle = np.mean(hbond_results['mno2']['angles'])
        print(f"\nWater-MnO2 H-bonds:")
        print(f"  Average O-O distance: {avg_length:.3f} Å")
        print(f"  Average H-O-O angle: {avg_angle:.1f}°")
    print()


def example_custom_analysis():
    """Example: Custom analysis using the utilities."""
    print("=" * 50)
    print("Example 4: Custom Analysis")
    print("=" * 50)

    from trajectory_utils import get_coordinates, calculate_distance

    trajectory_file = "example_trajectory.pdb"

    if not os.path.exists(trajectory_file):
        print(f"File {trajectory_file} not found.")
        print("This example shows how to build custom analyses.")
        print("\nExample code structure:")
        print("""
    frames = split_trajectory_file(trajectory_file)
    cell_params = read_cell_parameters(trajectory_file)

    for frame_idx, frame in enumerate(frames):
        coords = get_coordinates(frame)

        # Separate atom types
        mn_atoms = {idx: coord for idx, coord in coords.items()
                    if coord[3] == 'Mn'}
        o_atoms = {idx: coord for idx, coord in coords.items()
                   if coord[3].startswith('O')}

        # Custom analysis here
        # Example: Calculate Mn-O distances
        for mn_idx, mn_coord in mn_atoms.items():
            for o_idx, o_coord in o_atoms.items():
                distance = calculate_distance(
                    mn_coord[:3], o_coord[:3], cell_params
                )
                # Process distance...
        """)
        return

    print("See code comments for custom analysis template.")
    print()


def main():
    """Run all examples."""
    print("\n" + "=" * 60)
    print("AIMD Analysis Tools - Usage Examples")
    print("=" * 60 + "\n")

    # Note: These examples require actual trajectory files
    # Comment out examples if files are not available

    # example_basic_trajectory_reading()
    # example_z_distribution()
    # example_hbond_analysis()
    example_custom_analysis()

    print("\n" + "=" * 60)
    print("For full analysis, run the individual scripts:")
    print("  - python z_distribution_analysis.py")
    print("  - python proton_transport_analysis.py")
    print("  - python hbond_analysis.py")
    print("=" * 60 + "\n")


if __name__ == "__main__":
    main()