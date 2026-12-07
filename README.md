# DNA–Nanocarbon Corona Analysis

Analysis scripts associated with *Nanocarbon Surface Geometry Shapes Corona Phase Molecular Recognition*. The repository contains analysis methods only; experimental spectra, response matrices, docking structures and MD trajectories are not included.

## Installation

Python 3.11 or later:

```sh
python -m pip install -r requirements.txt
```

Run the following commands from the repository root. Supply local inputs and save results outside the repository.

## 1. Photoluminescence response

Average three replicate spectra per condition, fit a Gaussian with a constant offset, and extract the fitted peak intensity and wavelength. The sensor + DI water spectrum defines I0 and λ0. Intensity and wavelength responses are calculated as `100*(I-I0)/I0` and `100*(λ-λ0)/λ0`, respectively. Fitting intervals are 1100–1150 nm (SWCNT), 300–600 nm (CQD), and 500–800 nm (GQD). Use the same emission band for the reference and analyte-treated samples.

Place two-column spectra (wavelength in nm, intensity) in one subdirectory per sensor. Name the baseline files `DI_1.csv` through `DI_3.csv` and the analyte spectra `<analyte>_1.csv` through `<analyte>_3.csv`.

```sh
python 01_Photoluminescence_Response/pl_response.py --material SWCNT --input path/to/spectra --output path/to/pl_responses.csv
```

The script exports both responses, including absolute wavelength shifts in nm. No separate DI-water blank is subtracted: DI is the analyte-free sensor, as clarified in the analysis protocol. The fitting window and Gaussian width settings can be supplied explicitly. The CQD/GQD numerical width initialization is generic; original fitting bounds were not supplied.

## 2. Principal component analysis

Use CSV matrices with `Material`, `Sensor`, and one numeric response column per analyte. Supply relative response values in percent. The scripts preserve input label order, aligning the two matrices by labels for fused PCA. Each orientation uses one PCA across materials: material–analyte observations with sensor features, or material–sensor observations with analyte features. Fused PCA concatenates intensity features followed by wavelength features.

Apply `sign(x)*log1p(abs(x))`, feature-wise z-score standardization, and two-component PCA. Scores, explained variance, loadings, and material-specific convex hulls are exported. Hull area describes score-space dispersion, not classification accuracy.

```sh
python 02_Principal_Component_Analysis/intensity_PCA.py --input path/to/intensity.csv --output path/to/intensity_pca
python 02_Principal_Component_Analysis/wavelength_PCA.py --input path/to/wavelength.csv --output path/to/wavelength_pca
python 02_Principal_Component_Analysis/fused_PCA.py --intensity path/to/intensity.csv --wavelength path/to/wavelength.csv --output path/to/fused_pca
```

For the study library, separate PCA matrices are 27 × 10 and 30 × 9; fused matrices are 27 × 20 and 30 × 18. No unit conversion or missing-value imputation is applied.

## 3. Molecular docking analysis

Post-process the top-ranked AutoDock Vina pose (Mode 1). The study used a 100 × 100 × 100 Å search box and exhaustiveness 8. Use the receptor and docked ligand PDBQT files in the same coordinate frame. Nucleobase heavy atoms exclude sugar, phosphate and hydrogen atoms.

- Projected footprint: `sum(A_max * cos(theta))`, using the reference maximum base areas (nm²) and angles (degrees) to the local surface tangent. Supply these in a CSV with columns `base,maximum_footprint_nm2,angle_deg`.
- Predicted binding affinity: original Mode-1 Vina score (kcal/mol).
- Surface-contact fraction: percentage of base heavy atoms within 4.0 Å of the nearest receptor carbon center.
- Mean DNA–surface distance: mean of all nearest-center distances (Å).
- Geometric packing: reference area (10 nm²) divided by projected footprint. This is an idealized area ratio, not an adsorption density.

```sh
python 03_Molecular_Docking_Analysis/footprint.py --base-geometry path/to/geometry.csv --output path/to/footprint.json
python 03_Molecular_Docking_Analysis/binding_affinity.py --ligand path/to/pose.pdbqt
python 03_Molecular_Docking_Analysis/surface_contact_fraction.py --receptor path/to/receptor.pdbqt --ligand path/to/pose.pdbqt
python 03_Molecular_Docking_Analysis/mean_dna_surface_distance.py --receptor path/to/receptor.pdbqt --ligand path/to/pose.pdbqt
python 03_Molecular_Docking_Analysis/geometric_packing.py --footprint-json path/to/footprint.json
```

The footprint script uses supplied base areas and angles rather than imposing an unverified method to derive them. The PDBQT reader uses canonical DNA heavy-atom names and standard carbon atom types (C/A).

## 4. Molecular dynamics trajectory analysis

Copy `04_Molecular_Dynamics_Analysis/config.example.json` to a local JSON file and fill in PSF, production-initial coordinates (PDB or NAMD COOR), DCD, frame times (ps), and atom selections. Use complete, nonoverlapping DNA and nanocarbon selections, including hydrogens but excluding solvent and counterions. Residues in each DNA strand must be in 5′–3′ topology order. For the multicore comparison, use the production initial structure as 0 ps and the saved 500 ps endpoint.

- Mass-weighted radius of gyration: `sqrt(sum(m_i*|r_i-COM|²)/sum(m_i))`, using PSF masses and independent centers of mass for each group. Report Rg and endpoint changes in nm and percent.
- DNA end-to-end distance: O5T of the first residue to O3′ of the last residue, using Euclidean distance. Report nm and endpoint difference.
- Surface contacts: count nucleobase/backbone contacts with a supplied cutoff and counting convention.
- Distance distribution: histogram the nearest surface distances of selected DNA atoms over the selected frames.

```sh
python 04_Molecular_Dynamics_Analysis/radius_of_gyration.py path/to/config.json
python 04_Molecular_Dynamics_Analysis/end_to_end_distance.py path/to/config.json
python 04_Molecular_Dynamics_Analysis/surface_contact.py path/to/config.json
python 04_Molecular_Dynamics_Analysis/distance_distribution.py path/to/config.json
```

Rg and end-to-end calculations use saved Cartesian coordinates without unwrapping, minimum-image correction or alignment; divide Å by 10 to obtain nm. Boundary-crossing structures can distort these metrics. Contact and distribution settings (atom selections, cutoff, unique atoms or atom pairs, periodic convention, initial-frame inclusion and bin width) must be supplied from the actual analysis. No undocumented study-specific values are assigned.

## Scope

These scripts implement the documented analysis equations and the supplied computational workflow, not the experimental data or complete simulation setup. Reproduction of study-specific numerical results requires the original inputs and verified analysis settings.
