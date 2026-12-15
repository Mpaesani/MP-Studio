# MP Studio v0.3

Build a flexible nanoparticle from a fullerene graph, inspect its geometry and export a ready-to-run LAMMPS input. MP Studio works offline and includes a desktop interface and a command line. The [MetaParticle model](https://doi.org/10.1063/5.0232274) represents a deformable shell as a network of beads joined by elastic bonds.

**New in v0.3** · Use [Particle Properties](#particle-properties) to compare isomers before running LAMMPS. Explore the ideal point group, shared pentagon edges and principal axes, then see how the geometry fluctuates during a simulation.

[Download v0.3 (ZIP)](https://github.com/Mpaesani/MP-Studio/archive/refs/tags/v0.3.zip) · [Get started](#get-started) · [Run the MP60 example](#try-mp60) · [Output files](#output-files)

| Initial MP60 | Mean energy per bond |
|:---:|:---:|
| ![Orange MP60 beads on the initial cage](docs/mp60.png) | ![Mean bond energy mapped onto the final geometry](docs/mp60-energy.png) |

These are outputs of the [MP60 example](#try-mp60). Each edge on the right shows its mean energy over the sampling run, from violet (low) to gold (high).

## Get started

Use Python 3.9+ with Tk. On Linux, Tk may be a separate system package. Download and unpack the repository or clone it with Git. From the project directory run

```sh
python -m pip install -r requirements.txt
python studio.py
```

On Windows you can also double-click **Launch MP Studio.cmd** after installing dependencies. Preview and export work without LAMMPS. For simulations, install [LAMMPS](https://www.lammps.org/) with molecular bonds and FENE. Make `lmp` or `lmp_serial` available on PATH or set the environment variable `LAMMPS_EXE` to the full executable path.

1. Choose **52** nodes and an isomer. Select **Build preview**. Drag the particle to rotate it. Double-click to reset the view. The beads use the orange palette of MP60 in [Paesani & Ilie (2026), Supplementary Fig. S1](https://doi.org/10.1063/5.0310512). Apricot and ivory mark pentagons and hexagons.
2. Select **Export inputs** to save an initial structure, preview and LAMMPS script. Or use **Run & analyze** to also minimize, thermalize, sample, and plot the results. Each action makes a new folder under `runs/` by default. Choose a writable output location if needed.
3. After a run, the viewer shows the last sampled geometry. Toggle **Bond energy** to color edges by their time averages or return to face colors. **Open output folder** opens the latest export. Changing the model clears the plots. Use the saved PNGs and CSVs to compare earlier runs.

From the command line, the first example exports only. The second runs the full check.

```text
python studio.py --nodes 52 --isomer 1
python studio.py --nodes 52 --isomer 2 --steps 20000 --temp 1 --seed 198098 --run
```

To run the exported simulation separately, use `lmp -in run.in` in a fresh copy of the output directory with the matching data file. This produces the raw outputs. MP Studio computes the plots and CSVs when it launches a simulation itself.

## Particle Properties

Set **Nodes** to **60** and press Enter. Select a row in **Particle Properties** to load its preview. Changing isomers clears the current run display and leaves saved results on disk.

| MP60 isomer | Ideal point group | Operations | Shared pentagon edges | Rg (σ) | Mesh Ψ | Asphericity |
|:---|:---|---:|---:|---:|---:|---:|
| 01 | Iₕ | 120 | 0 | 3.4444 | 0.9032 | 0.0000 |
| 02 | C₁ | 1 | 5 | 3.4484 | 0.8467 | 0.0676 |
| 03 | C₁ | 1 | 5 | 3.4501 | 0.8593 | 0.0993 |
| 04 | C₁ | 1 | 5 | 3.4498 | 0.8462 | 0.0772 |

These are rounded values for the initial previews. All four have nearly the same Rg. Compare **02** and **03** to see why the choice of metric matters. Isomer 03 has higher mesh sphericity, while 02 has lower asphericity. The first measure uses surface area and volume, and the second uses the distribution of beads about the center of mass.

To find a round MP100 with few adjacent pentagons, enter **100**, press Enter and use **Pairs first**. This sorts the initial geometries by increasing number of shared pentagon edges, breaking ties by decreasing mesh sphericity. **Highest Ψ** and **Lowest asphericity** sort by one metric each. Only the bundled isomers for this size participate. The comparison uses initial geometry and makes no prediction of stability. **IPR** stands for the isolated pentagon rule. Each edge shared by two pentagons counts once, and zero such edges satisfies the rule.

**Ideal point group.** The symmetry label describes the ideal polyhedron of the connectivity graph. A thermal snapshot or a numerically optimized preview can have lower geometric symmetry. MP Studio maps one pentagon to all possible images in both orientations, propagates each map through the cyclic neighbor orders, and counts the valid automorphisms. It classifies orbits of vertices, edges and faces by stabilizer order using [Schwerdtfeger, Wirz & Avery (2015), equations 10–11 and Fig. 13](https://doi.org/10.1002/wcms.1207). No distance tolerance enters this classification.

**Geometry.** The initial column uses the exported coordinates before minimization. After **Run & analyze**, switch back from **Run plots** to **Particle Properties** for the temporal mean and population SD across all saved post-warm-up frames. Each measurement uses the unwrapped coordinates of a single frame. SD describes fluctuations over time. The isomer table always refers to the initial structures.

- For the descending eigenvalues λ₁ ≥ λ₂ ≥ λ₃ of the equal-mass gyration tensor, Rg² = λ₁ + λ₂ + λ₃. Normalized asphericity is [λ₁ − (λ₂ + λ₃)/2] / Rg² and acylindricity is (λ₂ − λ₃) / Rg², following [Paesani & Ilie (2024), Supplementary Figs. S2–S3](https://doi.org/10.1063/5.0232274).
- **Axes** overlays the principal directions of the displayed configuration, initially the preview and after a run the last frame. Blue, purple and green correspond to axes 1, 2 and 3. Lengths scale with the RMS projections √λᵢ. Directions with eigenvalue gaps ≤ 10⁻⁵ λ₁ are hidden because they are ambiguous. Equal variances imply isotropic second moments, even for a faceted cage.
- Mesh sphericity Ψ = 36πV²/A³. Each oriented polygon connects its bead centers to the polygon centroid in a fan of triangles. A sums triangle areas and V takes the absolute value of the signed tetrahedral volume sum. This mesh estimate differs from the OVITO alpha shape in the paper. It omits bead radii, depends on the triangulation for nonplanar faces and assumes a closed, non-self-intersecting surface.

## Try MP60

```sh
python studio.py --nodes 60 --isomer 1 --steps 20000 --temp 1 --seed 198098 --run
```

This example has 60 beads, 90 bonds, 12 isolated pentagons and 20 hexagons. A complete run saves 401 configurations. Start with `summary.json` for the diagnostic status, then inspect `msd.png` and `bond_energy.csv`. The two example plots below come from one short simulation. Numerical results can vary across platforms and builds.

| Center-of-mass motion | Distribution across 90 bonds |
|:---:|:---:|
| ![MSD with the fitted time window](docs/mp60-msd.png) | ![Histogram of mean bond energies](docs/mp60-histogram.png) |

## Model and references

MP Studio implements the isolated-particle model from Massimiliano Paesani and Ioana M. Ilie, [*Metaparticles: Computationally engineered nanomaterials with tunable and responsive properties*](https://doi.org/10.1063/5.0232274), J. Chem. Phys. **161**, 244905 (2024). When reporting simulations, cite the model and specify the MP Studio version, isomer, LAMMPS build, integration scheme and sampling settings. The historical [MP60 inputs](https://github.com/ilieim/MetaParticle) use a different integration scheme.

## Which structures are supported?

The bundled catalogue has 388 selected face spirals across 110 sizes, N = 20 and all even N from 24 to 240. MP22 is impossible for this class. For example, MP52 has 78 edges, 12 pentagons and 16 hexagons. Its four options are distinct graphs. The local isomer numbers indicate catalogue order, not a standard chemical index, point group, energy ranking or a complete enumeration. Larger sizes can have adjacent pentagons. Only the first MP60 is explicitly matched to the historical MP60 graph. Atom numbering, orientation and coordinates can differ.

- `build_catalog.py` is an optional offline sampler that regenerates and replaces `spirals.json`. It samples candidate face sequences, filters duplicates with a graph hash and favors fewer adjacent pentagons and a more isotropic low-lying graph spectrum. Keep the saved indices or the entire model JSON when sharing a variant. The catalogue ships precomputed for instant selection.
- `spiral.py` triangulates the dual along the face sequence. `cage.py` takes the dual again and independently checks the simple cubic graph, connectivity under removal of any two vertices, planarity, faces of the embedding and Euler characteristic. A regularized spectral embedding uses a target edge of 1.39 σ and polygon diagonals for the initial shape. These geometric restraints are absent from LAMMPS. Initial distance checks reject overstretched bonds or nonbonded overlaps.
- The graph construction follows the face spiral and dual representation described by [Schwerdtfeger, Wirz & Avery (2015)](https://doi.org/10.1002/wcms.1207), especially Figs. 3 and 6. The first MP60 uses their illustrated pentagon indices. Model background and observables follow [Paesani & Ilie (2024)](https://doi.org/10.1063/5.0232274).

## Simulation and scope

The simulation uses reduced LJ units, periodic boundaries, mass 1, FENE bonds (K = 30, R0 = 1.8, ε = 1, σ = 1) and the original nonbonded LJ settings (ε = 1, pair σ = 2.5, absolute cutoff = 2.5). Thus the nonbonded potential samples its repulsive branch. Direct bonded pairs are excluded from pair interactions. The bond energy includes the WCA term in the FENE bond style.

The new utility uses **Langevin with damping 2.37 and NVE integration**, with no Brownian fix. Defaults for the isolated particle are T* = 1, timestep 0.002 τ, minimization, 5,000 warm-up steps and 20,000 sampling steps. The thermostat and initial velocities use separate seeds. The center-of-mass velocity is zeroed on initialization only. Input limits are 1,000–200,000 sampling steps in multiples of 50, 0 < T* ≤ 3 and seed 1–899999999. The local subprocess timeout is 300 seconds.

A passing check means LAMMPS completed the run without reported warnings, the sampled dumps had the expected frames, IDs, finite coordinates and bond data, and no sampled length reached 95% of R0. It does not establish equilibration, long-term stability, a converged diffusion coefficient or agreement of kinetic times with the 2024 Brownian protocol. No pulling forces are applied. Review warnings and the log before using a structure further.

## Estimating 3D diffusion

The MSD panel shows a short-run estimate of the particle's translational diffusion coefficient in σ²/τ. MP Studio computes the center of mass from unwrapped positions of the equal-mass beads, averages squared displacements over time origins and fits MSD(t) = 6 D t + b by ordinary least squares. The intercept is free. The dashed segment marks the fitted lags. The GUI also reports the fit window and R².

The fit window is a heuristic for this Langevin setup. It starts at three damping times to skip the early velocity transient and ends at the earlier of six damping times or 40% of the sampling duration. At the defaults this selects lags 7.2–14.2 τ. At least ten lag points spanning one damping time are required. The estimate is withheld for shorter runs or nonpositive slopes. A fit with R² below 0.90 is marked weak. Try 20,000 sampling steps or more.

The time origins and neighboring lags overlap. A high R² does not establish a diffusive regime or quantify uncertainty. Inspect window dependence and independent replicas for quantitative work. The original paper used different dynamics. Avoid comparing absolute transport coefficients across the two protocols without a time and friction mapping.

## Output files

| Files | Contents |
|---|---|
| MP52.data (or other size), run.in, model.json | Initial geometry, interactions and protocol, face cycles, edge list, one-based pentagon indices, seeds, timing and initial particle_properties including ideal symmetry |
| particle.png, energy_map.png | Initial face colors and final geometry with mean bond energies. Energy colors run from violet (minimum) to gold (maximum), rescaled per run |
| trajectory.lammpstrj, bonds.dump, relaxed.data | Unwrapped positions and local bond data every 50 steps including step 0 after warm-up, and final configuration |
| msd.csv, msd.png | Three-dimensional COM MSD and the number of origins at each lag, plus the plotted diffusion estimate. The diffusion_3d field in summary.json records D_sigma2_per_tau, fit status and available diagnostics |
| bond_energy.csv, histogram.png | Temporal mean and population SD for each sorted pair of bead IDs. The histogram counts the means, one per bond. SD measures temporal fluctuations |
| shape.csv | Time, Rg, longest bond, mesh sphericity, asphericity, acylindricity, three RMS projections, mesh area and volume for every sampled frame |
| summary.json, log.lammps, screen.txt | Numerical check summary with particle_properties (initial, mean and sd_time), LAMMPS log and console |

## Tests

Run `python -m unittest -v` in this folder. Set `MP_FULL=1` for all catalogue entries and `MP_GUI=1` for an invisible Tk window test with LAMMPS. The original MP60 comparison is skipped when the PhD ZIP is absent. Numerical checks were developed with Python 3.9 and LAMMPS 2 Apr 2025.
