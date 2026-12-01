# Interface forces and electron-density differences

These two Python programs require NumPy. Both are byte-for-byte copies of the authors' revision analysis code.

## D3 force decomposition

From `revision_2026_12/analysis/` in a checkout of this repository, run the following command to reproduce the original low-moment pair using the existing Quantum ESPRESSO outputs for the encapsulated (C) and unencapsulated (U) structures at the same frozen coordinates.

```sh
python qe_sites.py ../../data/qe_outputs/k3_stack.out ../../data/qe_outputs/k3_uncapped.out d3_results
```

`d3_atoms.csv` contains the Cartesian components of the C-minus-U force on each shared atom. `d3_planes.csv` gives the mean and sum of the perpendicular components for each Nb and Se plane, in eV/Å. Each table reports the total, the D3 contribution printed by Quantum ESPRESSO, and their difference. The difference contains all remaining contributions; no further decomposition into electrostatic and exchange terms was performed. `d3_sources.json` records the input file names and SHA-256 digests.

For jobs 26303038 and 26228617_1, the repository inputs reproduced the archived plane means and sums for all nine term/plane combinations within 10⁻¹² eV/Å. The SHA-256 digests of the repository files in command order are `65a8308e5c7e32a7d486a486ccfbf767cd14d8738771c4205fe2b8c662b2e2e4` and `ef1e7ab268f4cd2ac5190eb0c2111cb7e3820c7908de486586c00d1d7eba975d`.

`qe_sites.py` is the November 19 electronic-analysis script and is identical to the copy distributed in the November 29 archive. SHA-256 `0d5e60f91e80a137cfc3fc3b7329b878c2b2a53b0c0b723f746b6baa775179bf`.

## Density difference at the supported interface

`fields.py` is the density postprocessor in the November 28 matched-geometry control input package. It reads the electron-density CUBE and corresponding QE stdout for the full system (C), the unencapsulated supported structure (U), and the isolated hBN sheet (H). The archived input package supplies this invocation.

```sh
python fields.py density --cubes C/density.cube U/density.cube H/density.cube --scfs C/scf.out U/scf.out H/scf.out --charge-tolerance 0.02 --out supported_density
```

The program checks each grid against the matching SCF geometry and electron count. It then evaluates C − U − H on a common grid. The output includes the full periodic difference CUBE, the in-plane mean in electrons/Å³, and the cumulative electron excess below each grid plane. The tolerance above applies to integrals in electrons. Positive density difference denotes electron accumulation.

Job 29795435 used the high-moment branch of the matched controls. The exact branch-specific driver used by that job could not be verified in the local archive. The program here documents the archived density reduction. Repeating the original three-dimensional reduction requires the three parent electron-density grids and matching stdout. The distributed planar table contains the plane averages. It cannot reconstruct the parent grids or uniquely assign atom-resolved charge transfer.

`fields.py` has SHA-256 `982426a4c48760975a2989972672dedb6e652244948512847e70db35e2c9abc7`.
