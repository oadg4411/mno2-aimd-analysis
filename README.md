# AIMD Analysis Tools for δ-MnO2 Interlayer Proton Transport

## Overview

This repository contains Python scripts for analyzing Ab Initio Molecular Dynamics (AIMD) trajectories of proton transport in δ-MnO2 interlayer water systems. These tools were developed as part of research published in *Chinese Journal of Structural Chemistry* (DOI: 10.1016/j.cjsc.2025.100528).

The analysis focuses on understanding how proton transport mechanisms vary with:
- MnO2 interlayer spacing
- Proton concentration
- Water content

## Features

### 1. **Z-axis Distribution Analysis** (`z_distribution_analysis.py`)
- Analyzes atomic distributions along the z-axis (perpendicular to MnO2 layers)
- Identifies and tracks H3O+ species (protons)
- Separates distributions for:
  - Protons (H+ in H3O+)
  - Regular hydrogen atoms (in H2O)
  - Oxygen atoms (water molecules)
- Handles water dissociation anomalies

### 2. **Proton Transport Free Energy** (`proton_transport_analysis.py`)
- Calculates free energy profiles for proton hopping events
- Uses collective variables:
  - CV1: Asymmetric O-H stretch coordinate
  - CV2: O-O distance
- Implements Boltzmann distribution for free energy estimation
- Tracks individual proton trajectories through multiple hopping events
- Generates 2D free energy surfaces

### 3. **Hydrogen Bond Analysis** (`hbond_analysis.py`)
- Analyzes hydrogen bond geometries in the interlayer region
- Distinguishes between:
  - Water-water hydrogen bonds
  - Water-MnO2 surface hydrogen bonds
- Calculates bond angles and lengths
- Creates polar plots for angle-length distributions

### 4. **Common Utilities** (`trajectory_utils.py`)
- Shared functions for trajectory parsing
- PDB file reading
- Periodic boundary condition handling
- Distance calculations

## Installation

### Requirements
```bash
pip install numpy matplotlib tqdm
```

### Clone Repository
```bash
git clone https://github.com/yourusername/mno2-aimd-analysis.git
cd mno2-aimd-analysis
```

## Usage

### Input Data Format
All scripts expect AIMD trajectories in PDB format with:
- Multiple frames separated by `ENDMDL` markers
- Cell parameters in the header (4th line)
- Atom indices following the convention:
  - 1-16: MnO2 framework Mn atoms
  - 17-48: MnO2 framework O atoms
  - 49+: Water molecules (O and H atoms)

### Running the Scripts

#### 1. Z-axis Distribution Analysis
```python
python z_distribution_analysis.py
```
This script processes multiple systems automatically based on the configuration in `main()`. Output:
- `Distribution_H.csv`: Hydrogen atom z-coordinates
- `Distribution_O.csv`: Oxygen atom z-coordinates
- `Distribution_protons.csv`: Proton (H3O+) z-coordinates

#### 2. Free Energy Profile Calculation
```python
python proton_transport_analysis.py
```
Interactive script that prompts for the number of protons. Output:
- `free_energy_profile.csv`: Collective variables and free energies
- Interactive plots of CV distributions and free energy surface

#### 3. Hydrogen Bond Analysis
```python
python hbond_analysis.py
```
Analyzes a single trajectory file. Output:
- `hbonds_water.csv`: Water-water hydrogen bond data
- `hbonds_mno2.csv`: Water-MnO2 hydrogen bond data
- Distribution plots and polar angle-length plots

## Algorithm Details

### Proton Identification
The scripts identify protons (H3O+) using the following criteria:
1. Count hydrogen atoms around each oxygen
2. Oxygen with 3 hydrogens → H3O+
3. MnO2 layer oxygens (indices 17-48) can also be protonated
4. Handle water dissociation cases (OH- formation)

### Collective Variables
For proton transport analysis:
- **CV1**: δ(H-O) = d(H-O₁) - d(H-O₂)
  - Measures proton position between donor and acceptor
- **CV2**: d(O-O) = distance between donor and acceptor oxygens
  - Captures the hydrogen bond network

### Hydrogen Bond Criteria
- O-O distance < 3.5 Å
- H-O-O angle < 30°
- Distinguishes bonds based on oxygen atom indices

## System Configuration

The scripts are configured for the following systems:
- **12W1H**: 12 water molecules, 1 proton
- **12W2H**: 12 water molecules, 2 protons
- **12W4H**: 12 water molecules, 4 protons
- **28W1H**: 28 water molecules, 1 proton
- **28W2H**: 28 water molecules, 2 protons
- **28W4H**: 28 water molecules, 4 protons
- **28W8H**: 28 water molecules, 8 protons
- **45W1H**: 45 water molecules, 1 proton
- **45W2H**: 45 water molecules, 2 protons
- **45W4H**: 45 water molecules, 4 protons
- **45W8H**: 45 water molecules, 8 protons

## Customization

To adapt for different systems:

1. **Modify atom index ranges** in the scripts:
   - MnO2 Mn atoms: Update range in proton identification
   - MnO2 O atoms: Update indices 17-48
   - Water molecules: Update indices > 48

2. **Adjust analysis parameters**:
   - Hydrogen bond cutoffs in `HydrogenBondAnalyzer`
   - Grid resolution for free energy calculation
   - Temperature for Boltzmann distribution (default: 330K)

3. **Change file paths**:
   - Update `base_path` in main functions
   - Modify output file names as needed

## Output Files

### Distribution Analysis
- CSV files with z-coordinates for atomic distributions
- Can be used for density profile calculations

### Free Energy Analysis
- CSV with collective variables and free energies
- Suitable for plotting with external tools (Origin, gnuplot, etc.)

### Hydrogen Bond Analysis
- CSV files with angle-length pairs
- Statistical summaries printed to console

## Citation

If you use these tools in your research, please cite:

```bibtex
@article{cai2025proton,
  title={Confined proton transport in water-containing layered manganese oxide electrodes},
  author={Wenwei Cai, Feng Pan*, Shunning Li*},
  journal={Chinese Journal of Structural Chemistry},
  year={2025},
  doi={10.1016/j.cjsc.2025.100528}
}
```