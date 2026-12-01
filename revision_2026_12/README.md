# Supplementary code and source data for the revised manuscript

This directory accompanies the revised study of monolayer NbSe₂ between hBN and sapphire. Figure numbers here refer to manuscript V3. The repository root contains the earlier review package, which uses different figure numbers.

| Manuscript item | Files and provenance |
| --- | --- |
| Fig. 4 and Fig. S7 | [Plotting script and two source tables](figures/fig4_s7/). The tables contain the binding and displacement data used in the figures, including the comparison of encapsulated and unencapsulated cells. |
| Fig. 6 and Fig. S8 | [Plotting script and source tables](figures/fig6_s8/). The tables include the layer-resolved forces with and without sapphire, the plane-averaged electron-density difference, structural coordinates and the orbital-weight data. The force and density exports are from analysis job `29795435` using SCF array `29785151`. |
| Low-moment orbital-projected DOS | [Original QE spectral files, reduction code and instructions](spectra/). These reproduce the two energy-resolved orbital tables and both sets of orbital weights at the Fermi energy. |
| D3 force decomposition and density reduction | [Analysis scripts, units and input requirements](analysis/). These separate the printed D3 contribution from the total force and compute density differences from matched three-dimensional grids. |
| Signed Nb–Se displacement series | [Absolute total energies](Source_data_signed_displacement.csv) for eight displacements with paired encapsulated and unencapsulated QE XML records. [Fig. S7 source data](figures/fig4_s7/Figure_S7_source_data.csv) give the deformation energies and projected forces at all nine displacements. |
| Original QE records for six displacement arrays | [Archive and verification instructions](records/). The archive contains 26 sets of executed inputs, standard output and XML, including two unsuccessful calculations, plus verification and analysis scripts. |

## Reproduce the figures

From this directory, run the following in a Python environment. The two scripts read the neighboring CSV files and save PDF and PNG copies in `output/`.

```sh
python verify_source_table.py
python -m pip install -r requirements.txt
python figures/fig4_s7/plot_figure_4_and_S7.py --output-dir output
python figures/fig6_s8/plot_figure_6_and_S8.py --output-dir output
```

The four PNG figures were compared pixel by pixel with the images embedded in the revised manuscript and supplementary information on the authors’ Windows environment. Other platforms may substitute fonts. The figure scripts use the supplied numerical data and do not require running Quantum ESPRESSO.

On systems with `sha256sum`, run `sha256sum -c SHA256SUMS.txt` from this directory to verify the downloaded files.

## Reading the energy tables

Each deformation energy is measured relative to the zero-displacement structure of the same system. Subtracting the unencapsulated deformation energy from the encapsulated value gives the change in interfacial interaction energy. At +0.10 Å, the converged encapsulated run (job `29608234`) gave 106.5809 meV per supercell and the unencapsulated run (job `29556139_7`) gave 146.2539 meV per supercell. Fig. S7 reports their difference as −39.67299 meV per supercell.
