# MP Studio v0.85

Build a flexible nanoparticle from a fullerene graph, a parametric shape or an external structure. Inspect the geometry, export a ready-to-run LAMMPS input and test how the shell deforms. MP Studio works offline through a desktop interface and a command line. The [MetaParticle model](https://doi.org/10.1063/5.0232274) represents a deformable shell as a network of beads joined by elastic bonds.

**New in v0.85** · Use the [Shape Library](#shape-library) to fit one of eight parametric surfaces without an input file. Adjust the proportions, check the target overlay and measure how the shell relaxes. [Remesh](#remesh-a-shape) and [Import](#import-a-structure) still accept external files.

[Get started](#get-started) · [MP180 gallery](#mp180-gallery) · [How the fit works (PDF)](docs/How-the-fit-works.pdf) · [Try a PDB](#one-pdb-two-models) · [Find isomers](#find-isomers) · [Run the MP60 example](#try-mp60) · [Census data](census.csv) · [Output files](#output-files)

| Initial MP60 | Mean energy per bond |
|:---:|:---:|
| ![Orange MP60 beads on the initial cage](docs/mp60.png) | ![Mean bond energy mapped onto the final geometry](docs/mp60-energy.png) |

These are outputs of the [MP60 example](#try-mp60). Each edge on the right shows its mean energy over the sampling run, from violet (low) to gold (high).

## Get started

Use Python 3.9+ with Tk. On Linux, Tk may be a separate system package. Unpack the entire ZIP or clone the repository. Keep `census.csv` and `isomers.npz` alongside `studio.py` for offline use. From the project directory run

```sh
python -m pip install -r requirements.txt
python studio.py
```

On Windows you can also double-click **Launch MP Studio.cmd** after installing dependencies. Preview and export work without LAMMPS. For simulations, install [LAMMPS](https://www.lammps.org/) with molecular bonds and FENE. Make `lmp` or `lmp_serial` available on PATH or set the environment variable `LAMMPS_EXE` to the full executable path.

1. Choose **52** nodes and an isomer. Select **Build preview**. Drag the particle to rotate it. Double-click to reset the view. The beads use the orange palette of MP60 in [Paesani & Ilie (2026), Supplementary Fig. S1](https://doi.org/10.1063/5.0310512). Apricot and ivory mark pentagons and hexagons.
2. Select **Export inputs** to save an initial structure, preview and LAMMPS script. Or use **Run & analyze** to also minimize, thermalize, sample, and plot the results. Each action makes a new folder under `runs/` by default. Choose a writable output location if needed.
3. After a run, the viewer shows the last sampled geometry. Use the view menu above the particle to switch between **Bond energy** and the other views. **Open output folder** opens the latest output. Changing the model clears the plots. Use the saved PNGs and CSVs to compare earlier runs.

From the command line, the first example exports only. The second runs the full check.

```text
python studio.py --nodes 52 --isomer 1
python studio.py --nodes 52 --isomer 2 --steps 20000 --temp 1 --seed 198098 --run
```

To run the exported simulation separately, use `lmp -in run.in` in a fresh copy of the output directory with the matching data file. This produces the raw outputs. MP Studio computes the plots and CSVs when it launches a simulation itself.

## Shape Library

1. Select **Shape Library…** in the top bar. Choose a shape. The orange preview shows the target before remeshing.
2. Set **Target nodes** and adjust the sliders. Start at 180 nodes for curved shapes. Other valid sizes are 20 and every even number from 24 to 240. **Reset** restores the selected shape's proportions.
3. Select **Build MP**. Use **Target overlay** to inspect the initial fit. **Shape details** explains the construction, distance checks and errors. Select **Edit shape…** to adjust the same target or **Back to catalogue** to return.
4. **Export inputs** saves the unscaled target as `target.obj` and the fitted MP as a LAMMPS data file. Reopen `model.json` through **Open isomer…** to recover the editable settings and initial network.

![Parametric Shape Library with eight targets and a banana preview](docs/shape-library.png)

### MP180 gallery

These are the initial fitted networks for all eight default shapes. Each has 180 beads and 270 bonds. The images use independent scales. In Studio, select **Open isomer…**, open a JSON file in [examples/shapes](examples/shapes) and select **Edit shape…** to change its proportions. The files include the reference mesh and bead coordinates, so you can open them offline without LAMMPS.

| [Sphere](examples/shapes/sphere.json) | [Ellipsoid](examples/shapes/ellipsoid.json) | [Capsule](examples/shapes/capsule.json) | [Banana](examples/shapes/banana.json) |
|:---:|:---:|:---:|:---:|
| ![Spherical MP180](docs/shapes/sphere.png) | ![Ellipsoidal MP180](docs/shapes/ellipsoid.png) | ![Capsule MP180](docs/shapes/capsule.png) | ![Banana MP180](docs/shapes/banana.png) |
| **[Star](examples/shapes/star.json)** | **[Biconcave](examples/shapes/biconcave.json)** | **[Helix](examples/shapes/helix.json)** | **[U-bend](examples/shapes/u.json)** |
| ![Five-pointed MP180](docs/shapes/star.png) | ![Biconcave MP180](docs/shapes/biconcave.png) | ![Helical MP180](docs/shapes/helix.png) | ![U-shaped MP180](docs/shapes/u.png) |

### Build or reopen a shape

To export the saved banana, change its bend and tip asymmetry, or try a finer biconcave mesh, run these examples from the project directory. Each command writes to a separate output folder. Append `--run` for a LAMMPS quick check.

```sh
python studio.py --from-model examples/shapes/banana.json
python studio.py --shape banana --nodes 180 --param bend=150 --param taper=0.2
python studio.py --shape biconcave --nodes 240
python studio.py --shape helix --nodes 180 --param turns=1.5 --param pitch=2.4
```

Use `--shape` with a name below. The default resolution is 180 nodes. Repeat `--param` to change more than one setting.

| Target | CLI parameters and defaults | Meaning |
|---|---|---|
| Sphere | `sphere` | Unit sphere. Use the catalogue to select a specific graph symmetry. |
| Ellipsoid | `ellipsoid`, `length=1.8`, `height=0.85` | Semiaxes relative to a unit width semiaxis. |
| Capsule | `capsule`, `aspect=2.5` | Total length divided by diameter, including rounded ends. |
| Banana | `banana`, `bend=190`, `taper=0.15` | Bend in degrees and tip asymmetry. |
| Star | `star`, `tips=5`, `depth=0.36` | Number of tips and radial modulation. |
| Biconcave | `biconcave`, `center=1` | Factor on the central thickness coefficient. |
| Helix | `helix`, `turns=1.75`, `pitch=2.6` | Turns and axial rise per turn in tube diameters. |
| U-bend | `u`, `arms=3.75` | Straight arm length in tube radii. |

The library uses the same direct adaptive remeshing and MP dynamics as v0.8. Each bead has three bonds. The graph and ring sizes can change when you adjust a shape. Small networks may lose details or fail the initial distance checks. In that case try more nodes or reduce the complexity. The target exerts no force during minimization or dynamics.

### A reference for the biconcave profile

At `center=1`, Studio takes the proportions of the [Evans and Fung erythrocyte profile](https://pubmed.ncbi.nlm.nih.gov/4635577/) with the [parameters used in Eq. 25](https://pmc.ncbi.nlm.nih.gov/articles/PMC4975752/). For u = r/3.9, the reference thickness is √(1 − u²) (0.81 + 7.83 u² − 4.39 u⁴). Studio scales the entire surface to reduced units. Other center factors multiply only the 0.81 coefficient.

**Shape fidelity** compares the initial MP thickness at the center with the average over 32 vertical cuts at the radius of maximum target thickness. The dimensionless center-to-rim ratio of the analytic profile is about 0.316. A larger ratio means a shallower central depression. Ambiguous intersections are flagged. The global surface error can miss this local discrepancy. This geometric comparison makes no assumption of erythrocyte elasticity, membrane structure, size or motility.

## Remesh a shape

**[How the fit works (PDF)](docs/How-the-fit-works.pdf)** covers surface selection, network construction, fit errors and a worked MP180 example. For a printable copy, [download the guide](https://raw.githubusercontent.com/Mpaesani/MP-Studio/v0.8/docs/How-the-fit-works.pdf). The app also includes a [detailed offline guide](docs/remeshing.html) with the numerical settings. Open the HTML locally after downloading the project.

1. Click **Remesh…** and choose [U.obj](examples/U.obj), [Banana.obj](examples/Banana.obj) or [Star.obj](examples/Star.obj). The same points without connectivity are supplied as XYZ files. All examples work offline.
2. Keep **180** nodes, **Adaptive** and **Auto**. Click **Preview shape**. Choose **Target overlay** in the viewer to compare the initial shell with the teal samples of the target. Drag to rotate. Pale blue faces have sizes other than five or six.
3. Open **Import details** and click **?** beside **Shape fidelity** for the measured surface error. Click **How the fit works** for the [offline equations and assumptions](docs/remeshing.html). Try **Run & analyze** to see how far the freely evolving network moves from the starting geometry.
4. To explore point reconstruction, reopen **Remesh…**, select [U.xyz](examples/U.xyz) and change **Surface** to **Alpha shape**. Auto uses the convex hull for points and would fill the opening. Use the original mesh whenever available.

![Direct MP180 fit to a U-shaped mesh with its opening preserved](docs/remesh-u.png)

### Can I remesh any molecule?

Remesh can use many molecular shapes. File support alone does not guarantee a usable surface. Studio builds a new mechanical shell from the selected coordinates, replaces the source bonds and rescales the shape in reduced units. Atom types, bond orders, charges and biological activity are discarded. The current target sizes are 20 and even N from 24 to 240.

| What you have | What to use |
|---|---|
| An existing trivalent fullerene cage | [Import](#import-a-structure) to preserve its sites and supplied connectivity. |
| One XYZ frame or a PDB model | **Remesh** with **Auto** for the outer convex envelope. Choose **Adaptive** and **Alpha shape** for a concave point cloud. |
| A closed OBJ or VRML mesh | **Remesh** with **Adaptive** and **Auto** to follow the faces directly. |
| LAMMPS data or a WRL cylinder network | **Remesh** uses site positions. Use unwrapped coordinates for a structure crossing a periodic boundary. |

Point-based fitting needs at least four finite, non-coplanar sites. A flat molecule has no enclosed 3D volume. Sparse points can obscure narrow features and a single envelope can bridge separate components. Check **Target overlay** before running. A torus, an internal cavity or several separate shells cannot be preserved by this single genus-zero network.

### Choosing a surface and a network

| Choice | Interpretation |
|---|---|
| Auto | Use polygon faces from OBJ or VRML when present. Otherwise use the convex hull of the selected points. Invalid faces produce an error. |
| Mesh faces | Adaptive edits the triangles directly. Use one closed, consistently wound, genus-zero mesh. Triangulate complex polygons before export. Through holes, self-intersections and separate shells are unsupported. |
| Alpha shape | Adaptive builds a solid from Delaunay tetrahedra and searches for one closed genus-zero boundary. The chosen circumradius is shown under Source. This approximation can round tips, bridge gaps or fail on sparse points. |
| Convex hull | Fill dents, gaps and cavities. For PDB use heavy ATOM sites in the first model and optionally select a chain. HETATM sites are a fallback when there are no ATOM sites. Water is excluded. |
| Adaptive | Use N triangles and place one bead per triangle. Shared sides give bonds. Ring sizes can vary. Extended shells have no fullerene census or IPR assignment. |
| Classical 5/6 | Project the default catalogue isomer along rays. Requires exactly one hit per ray and cannot fit deep bends like the U. Keeps 12 pentagons and N/2 − 10 hexagons. Graph symmetry can exceed shape symmetry. |

Both networks are planar, three-connected and trivalent. Studio checks Σₖ(6−k) Fₖ = 12 and screens direct fits for self-intersection. Fitting ends before export. All fits use the same MP interactions and Langevin + NVE settings. No surface, volume, angle or bending restraints are added to LAMMPS.

**How close is the fit?** Direct fits sample 1,024 points by area on each surface and measure the distance to the nearest point on the other surface. Surface error is the RMS over both directions divided by the RMS radius of the sampled target. Convex hull, Classical and saved v0.75 models retain the radial error over 1,024 common directions. These metrics differ. Each evaluates the chosen envelope, including any smoothing or convexification. **Shape retention** measures the aligned displacement of beads during a run. A good initial fit can still relax substantially. Extended shells are experimental.

```sh
python studio.py --remesh examples/U.obj --nodes 180 --run
python studio.py --remesh examples/Banana.xyz --surface alpha --nodes 180
python studio.py --remesh examples/Star.obj --nodes 240
python studio.py --remesh examples/Pear.xyz --nodes 120 --network classical
python studio.py --remesh 5ET3.pdb --surface convex --network adaptive --nodes 180 --run
```

### One PDB, two models

Download [5ET3.pdb](https://files.rcsb.org/download/5ET3.pdb) from [RCSB PDB](https://www.rcsb.org/structure/5ET3) and run these commands from the directory containing the file and `studio.py`.

```sh
python studio.py --import-structure 5ET3.pdb --component 60C:A:101
python studio.py --remesh 5ET3.pdb --nodes 180 --surface alpha
```

| Action | Selected sites | Result in v0.8 |
|---|---|---|
| Import | 60 carbon sites in the C60 guest | 60 beads and 90 preserved bonds |
| Remesh | 446 heavy ATOM sites across both peptide chains | 180 beads and 270 newly constructed bonds |

For Remesh, the first model and blank or A alternate locations are used. Select a single chain with `--chain A`. Water, hydrogen and deuterium are excluded. Studio uses HETATM records only when no eligible ATOM sites remain. The fit error measures the match to the selected envelope. It cannot tell whether that envelope faithfully represents the original molecule.

## Import a structure

1. Download [5ET3.pdb](https://files.rcsb.org/download/5ET3.pdb) from [RCSB PDB](https://www.rcsb.org/structure/5ET3). Click **Import…** and choose the file. The **Import details** tab should identify `60C:A:101`, a [buckminsterfullerene](https://www.rcsb.org/ligand/60C) in the deposited peptide complex. Studio selects its 60 atoms, excludes the other 475 sites and reads 90 bonds. The MP is a mechanical analogue of the selected cage.
2. Select **?** next to **Topology** to see how those 90 bonds give 12 pentagons and 20 hexagons. **Connectivity** explains how the graph was obtained. **Scale** shows the conversion to reduced units. This inspection works offline. Opening the reference links requires a connection.
3. Use the viewer and **Particle Properties** as usual. **Run & analyze** adds a shape retention measurement. **Open isomer…** can reopen the exported `model.json` without the source file. **Back to catalogue** restores your previous selection.

![MP Studio displaying the C60 component of 5ET3 and its topology calculation](docs/import-5et3.png)

The importer accepts a single simple, three-connected planar cage with three bonds per node and pentagonal and hexagonal faces. It preserves the supplied node positions up to centering and a single optional scale factor. It can import cages above MP240, including a 540-node JSV cylinder network. Catalogue IDs and the census still end at MP240. Imported structures stay separate from the isomer list.

| Input | Interpretation |
|---|---|
| PDB | First model, blank or A alternate locations, atom serials and [CONECT](https://www.wwpdb.org/documentation/file-format-content/format33/sect10.html). A unique connected trivalent component is selected when present. Multiple eligible HET residues can be selected by ID. Bond order and chemistry are discarded. |
| XYZ | One frame with a count, comment and element plus x, y, z. |
| LAMMPS data | Explicit Bonds and Atoms in atomic, charge, bond, angle, molecular, full or the original MP60 hybrid dipole ellipsoid bond layout. Include an Atoms style comment. Orthogonal image flags are applied when present. Supply unwrapped coordinates if a cage spans a boundary without flags. |
| OBJ | Vertices with polygon faces or line paths. A supplied face list must describe the entire shell. |
| WRL / VRML | One explicit, untransformed IndexedFaceSet or flat JSV-style cylinder transforms. Cylinder endpoints are merged in triples within 0.0001 times the median cylinder height. |

If a file supplies coordinates alone, Studio tries the three nearest neighbors of each site. Every choice must be reciprocal and the fourth distance must exceed the third by more than 10%. This conservative heuristic can reject distorted cages. A partial bond list is never silently completed. All resulting graphs undergo the same topology checks. For a closed trivalent spherical map, 2E = 3N and N − E + F = 2. Restricting the faces to pentagons and hexagons gives F₅ = 12 and F₆ = N/2 − 10. See [Schwerdtfeger, Wirz & Avery (2015)](https://doi.org/10.1002/wcms.1207).

### Reading the import measurements

- **Scale** centers the selected coordinates and multiplies them by one factor. **Keep scale** uses 1. **MP scale** uses 1.39 divided by the original mean bond length, the same target as the built-in geometric preview. This is a reduced-unit convention. Auto keeps the scale of compatible LAMMPS structures with bonds and uses MP scale otherwise. Switching scales starts again from the original coordinates and clears run plots.
- **Shape fidelity** gives the initial RMSD relative to the selected source after unit conversion and rigid alignment. It should be zero to numerical precision. This checks coordinate preservation only. For cylinder files the reference points are the merged endpoints.
- **Compatibility** requires initial bond lengths in [1.10, 1.60) σ and all nonbonded distances ≥ 1.90 σ. These are Studio preview checks. They do not prove stability. Incompatible scales remain viewable with export and simulation disabled.
- **Shape retention** compares each sampled frame with the initial MP using the same bead IDs. [Kabsch alignment](https://doi.org/10.1107/S0567739476001873) removes translation and proper rotation, keeping scale fixed. RMSD = √(Σᵢ |Δxᵢ|² / N). RMSD/Rg₀ expresses the deviation as a fraction of the initial radius of gyration. Lower values mean a closer match. Thermal motion and any size change contribute.

```sh
python studio.py --import-structure 5ET3.pdb --component 60C:A:101
python studio.py --import-structure MP60.data --scale original --run
python studio.py --import-structure c540f.wrl --scale mp
python studio.py --from-model path/to/model.json
```

## Find isomers

Set **Nodes** to **180**, press Enter and open **Find isomers**. Try **IPR = Yes**, **Min Ψ = 0.90** and **Max asph. = 0.05**. With the bundled catalogue you should see two previews, Ih (21) and D5 (17). Select either row to rotate the particle while keeping the results open.

![MP180 search and the selected family of 20 equivalent hexagons](docs/mp180-explorer.png)

Select **Ih (21)** and choose **Equivalent faces** above the particle. Click a hexagon and read the family size below the viewer. Try another hexagon to find the other family. Both belong to the same MP180 cage, with 20 hexagons in one family and 60 in the other.

The filters update as you type. Choose **All** under **Nodes** to browse the 1,495 bundled previews and any structures added during the session. Leave a numeric field empty to skip it. The thresholds are inclusive. **Exact pairs** counts edges shared by two pentagons. **IPR = Yes** means zero such edges. Results use the initial geometry, including the stored precision of the catalogue metrics. The table displays rounded values.

To look beyond these previews, choose one size, set **Check up to** and click **Explore new**. Studio checks distinct candidates in the background. **Any** cycles through available point groups in shuffled order. New matches appear at the top and are saved as JSON in the output folder under `isomers/`. **Stop** keeps matches already saved. Select a row once the search has stopped or finished.

The counter includes rejected candidates. A search can finish below the requested limit if the available streams end. A search with no matches does not prove that no such graph exists. The [full census](#choose-a-symmetry) counts graphs by symmetry, while property search evaluates a limited set of initial geometries. No simulation starts during a search.

## Explore the particle

Use the menu at the top right of the viewer. Drag to rotate and double-click to reset the orientation.

| View | What to look for |
|---|---|
| Original MP | Orange beads, bonds and apricot pentagons on an ivory shell. |
| Pentagons | Stronger contrast and a count of shared pentagon edges. |
| Radial distance | Blue beads lie closest to the center of mass and red beads farthest away. The scale adapts to the displayed frame. Radial CV is 100 times the population standard deviation of bead radii divided by their mean. Equal radii give one color. |
| Equivalent faces | Click a face. Teal marks your selection and orange marks all other members of its orbit. Click it again or click the background to clear. The family count includes the selected face and hidden members. |
| Symmetry axes | Click the particle to cycle through rotation orders. For Ih there are six fivefold, ten threefold and fifteen twofold axes. Each axis is counted at its highest order. |
| Bond energy | Available after a run. Edges show the time-averaged energy of each bond. |

Face families use all automorphisms of the ideal graph. For MP180 Ih, the 12 pentagons form one family and the 80 hexagons split into families of 20 and 60. MP240 Ih has hexagon families of 20, 30 and 60. A C1 graph has a separate family for every face. Face numbers refer to the one-based order of the face list in `model.json`.

For **Symmetry axes**, Studio uses orientation-preserving automorphisms. Each rotation fixes two cells of the spherical map. The viewer draws the direction between their centers through the particle center. The labels describe the ideal topology even on a distorted frame. **Shape axes** separately displays the principal directions of the current coordinates. Switching views does not change the exported coordinates or the standard PNGs.

## Choose a symmetry

Enter **180** in **Nodes** and press Enter. MP Studio opens the icosahedral cage (Ih) and shows 20 point groups under the viewer. Click **D6h** or **D5d** to compare cages with the same bead count. The highlighted button gives the ideal full group of the selected graph. The scrollable table lists individual isomers, so more than one row can have the same group.

| Nodes | Distinct graphs | Full point groups | Default group |
|---:|---:|---:|:---:|
| 36 | 15 | 8 | D2d |
| 52 | 437 | 11 | C2 |
| 60 | 1,812 | 15 | Ih |
| 140 | 7,341,204 | 19 | I |
| 180 | 79,538,751 | 20 | Ih |
| 240 | 1,176,632,247 | 22 | Ih |

**Full census** covers all 110 supported sizes. The [counts by size and group](census.csv) include cages with adjacent pentagons. Each connectivity graph counts once, including its mirror image, under its full ideal point group. For example, MP180 has 79,538,751 graphs across 20 groups. One has Ih, two have D5d and 79,426,654 have C1. The numbers count possible topologies. Geometry checks and simulations happen separately.

The default prioritizes Ih, then I. Otherwise it chooses the bundled preview with the fewest adjacent pentagon pairs, breaking ties by highest initial mesh sphericity. Each group button uses this same ranking within its group. The Goldberg–Coxeter construction on the dodecahedron gives N = 20(h² + hk + k²). The cases k = 0 or h = k give Ih at 20, 60, 80, 180 and 240. The chiral case (2,1) gives I at 140. See [Schwerdtfeger, Wirz & Avery (2015), p. 111](https://doi.org/10.1002/wcms.1207).

## Generate another isomer

1. Set **Nodes** to **180** and select **C1**. The first preview loads immediately. **Possible isomers** refers to the selected full group. **Particle Properties** lists just the previews available in your session.
2. Select **Generate another isomer**. Studio builds one new topology, verifies the group and initial distances, and selects it in the comparison table. No simulation starts. Use the table to switch back. The button is disabled for a unique graph or once all graphs in the group are loaded.
3. Each new GUI preview is saved as a small JSON file in `isomers/` under your chosen output folder. **Open isomer…** reads that file or a previous `model.json`. To get the data file and LAMMPS script, select **Export inputs** or **Run & analyze**.

**Try a small group.** Select **MP180 → D5d** and generate the second isomer. The button now reads **All isomers loaded**. Switch between the two D5d rows to compare their sphericity and asphericity. Select **Ih** to return to the unique icosahedral graph.

**Upgrading from [v0.5](https://github.com/Mpaesani/MP-Studio/tree/v0.5)** · All 1,495 catalogue IDs retain their topologies. Use **Open isomer…** to load a saved isomer JSON or a previous `model.json`. Studio rebuilds the initial geometry from the twelve one-based pentagon indices. To inspect the previous simulation, keep its original output folder.

Generated preview numbers are local to the session. Share the JSON to reproduce a topology. Duplicate checks cover alternative starting faces, traversal directions and mirror images.

Studio reads one compressed block from `isomers.npz` for the selected group. The index covers every group other than C1 through MP240. It also covers C1 through MP80. For larger C1 families, Studio searches for closing face spirals on demand, with a limit of 120,000 trials per request. A failed search leaves the previous preview intact. The census includes graphs that could fail the initial geometry checks. Use generation for exploration. It does not sample the graph population uniformly or estimate thermodynamic probabilities.

```sh
python studio.py --nodes 180 --list-groups
python studio.py --nodes 180 --group Ih --run
python studio.py --nodes 180 --isomer 1
python studio.py --nodes 180 --group C1 --generate --generation-seed 123
python studio.py --from-model path/to/model.json --run
```

The optional search seed is independent of the MD seed. CLI generation starts with the bundled previews each time, so reusing a search seed in the same version repeats the search. Use the saved file for exact topology replay across sessions.

## Particle Properties

Set **Nodes** to **60** and press Enter. Select a row in **Particle Properties** to load its preview. Changing isomers clears the current run display and leaves saved results on disk.

| MP60 isomer | Ideal point group | Operations | Shared pentagon edges | Rg (σ) | Mesh Ψ | Asphericity |
|:---|:---|---:|---:|---:|---:|---:|
| 01 | Iₕ | 120 | 0 | 3.4444 | 0.9032 | 0.0000 |
| 02 | C₁ | 1 | 5 | 3.4484 | 0.8467 | 0.0676 |
| 03 | C₁ | 1 | 5 | 3.4501 | 0.8593 | 0.0993 |
| 04 | C₁ | 1 | 5 | 3.4498 | 0.8462 | 0.0772 |

These are the first four MP60 entries, with rounded values for the initial previews. All four have nearly the same Rg. Compare **02** and **03** to see why the choice of metric matters. Isomer 03 has higher mesh sphericity, while 02 has lower asphericity. The first measure uses surface area and volume, and the second uses the distribution of beads about the center of mass.

To find a round MP100 with few adjacent pentagons, enter **100**, press Enter and use **Pairs first**. This sorts the initial geometries by increasing number of shared pentagon edges, breaking ties by decreasing mesh sphericity. **Highest Ψ** and **Lowest asphericity** sort by one metric each. The table includes bundled and newly loaded previews of this size. The comparison uses initial geometry and makes no prediction of stability. **IPR** stands for the isolated pentagon rule. Each edge shared by two pentagons counts once, and zero such edges satisfies the rule.

**Ideal point group.** The symmetry label describes the ideal polyhedron of the connectivity graph. A thermal snapshot or a numerically optimized preview can have lower geometric symmetry. MP Studio maps one pentagon to all possible images in both orientations, propagates each map through the cyclic neighbor orders, and counts the valid automorphisms. It classifies orbits of vertices, edges and faces by stabilizer order using [Schwerdtfeger, Wirz & Avery (2015), equations 10–11 and Fig. 13](https://doi.org/10.1002/wcms.1207). No distance tolerance enters this classification.

**Geometry.** The initial column uses the exported coordinates before minimization. After **Run & analyze**, switch back from **Run plots** to **Particle Properties** for the temporal mean and population SD across all saved post-warm-up frames. Each measurement uses the unwrapped coordinates of a single frame. SD describes fluctuations over time. The isomer table always refers to the initial structures.

- For the descending eigenvalues λ₁ ≥ λ₂ ≥ λ₃ of the equal-mass gyration tensor, Rg² = λ₁ + λ₂ + λ₃. Normalized asphericity is [λ₁ − (λ₂ + λ₃)/2] / Rg² and acylindricity is (λ₂ − λ₃) / Rg², following [Paesani & Ilie (2024), Supplementary Figs. S2–S3](https://doi.org/10.1063/5.0232274).
- **Shape axes** overlays the principal directions of the displayed configuration, initially the preview and after a run the last frame. Blue, purple and green correspond to axes 1, 2 and 3. Lengths scale with the RMS projections √λᵢ. Directions with eigenvalue gaps ≤ 10⁻⁵ λ₁ are hidden because they are ambiguous. Equal variances imply isotropic second moments, even for a faceted cage.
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

The bundled catalogue has 1,495 previews across 110 sizes, N = 20 and all even N from 24 to 240. MP22 is impossible for this class. All 28 fullerene point groups appear across the catalogue, spanning 1,237 distinct size and group combinations. MP52 has 78 edges, 12 pentagons and 16 hexagons. The isomer IDs are local to MP Studio. A shared node count and point group do not establish identity with a specific published structure. Atom numbering, orientation and coordinates can differ.

- The offline census used [Buckygen 1.1](https://twicaagt.ugent.be/buckygen/) to enumerate 14,206,467,600 unoriented fullerene graphs through MP240. We checked totals against the Buckygen guide and [House of Graphs](https://houseofgraphs.org/meta-directory/fullerenes). See the [audit and index generation notes](tools/census/README.md) for reproduction. No external graph software is needed to run Studio.
- `spirals.json` retains all 388 v0.3 entries. The offline index `symmetries.json` stores a legacy ID or twelve one-based pentagon positions followed by the group, shared pentagon count and two rounded initial shape metrics. New examples were found by growing cyclically repeated rings on the dual triangulation, joining compatible caps, modifying local edges and enumerating small graphs. The interface reads this index immediately and rebuilds the selected graph from its spiral. Save `model.json` when sharing a structure.
- `build_catalog.py` is the optional legacy sampler. Its output goes to `sampled_spirals.json` so it cannot change the shipped IDs. Sampling alone misses many high-symmetry cages.
- `spiral.py` triangulates the dual along the face sequence. `cage.py` takes the dual again and independently checks the simple cubic graph, connectivity under removal of any two vertices, planarity, faces of the embedding and Euler characteristic. A regularized spectral embedding uses a target edge of 1.39 σ and polygon diagonals for the initial shape. If this fails on an elongated cage, Studio tries higher transverse modes and then classical multidimensional scaling of graph distances. All methods use the same distance checks to reject overstretched bonds or nonbonded overlaps. These geometric restraints are absent from LAMMPS.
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
| target.obj | Unscaled Shape Library surface before fitting. Open it with **Remesh…** to try another resolution or use **Open isomer…** on the JSON to edit the library parameters. |
| MP52.data (or other size), run.in, model.json | Initial geometry, interactions, face cycles, edges, seeds, timing and particle properties. Catalogue models store a face spiral. Imports store source IDs and coordinates. Remeshed models store fitted coordinates, network, offset and a reference mesh or radii. Both file modes retain the SHA-256 digest. |
| import_recipe.txt | File-specific calculations, source identification, checks and references. For preserved cages only, bead i corresponds to `import_info.node_ids[i−1]`. |
| surface_profile.csv | For direct fits, 2,048 samples with nearest points and distances in σ. Rows with from_fit = 0 start on the target, rows with 1 on the initial MP. |
| radial_profile.csv, target_overlay.png | Radial fits export 1,024 target and fitted radii with signed differences. Both fit types include the overlay image. |
| retention.csv | Sample time, aligned RMSD and RMSD/Rg₀ after a run on an import. See `shape_retention` in summary.json for the mean and final measurements. |
| particle.png, energy_map.png | Initial face colors and final geometry with mean bond energies. Energy colors run from violet (minimum) to gold (maximum), rescaled per run |
| trajectory.lammpstrj, bonds.dump, relaxed.data | Unwrapped positions and local bond data every 50 steps including step 0 after warm-up, and final configuration |
| msd.csv, msd.png | Three-dimensional COM MSD and the number of origins at each lag, plus the plotted diffusion estimate. The diffusion_3d field in summary.json records D_sigma2_per_tau, fit status and available diagnostics |
| bond_energy.csv, histogram.png | Temporal mean and population SD for each sorted pair of bead IDs. The histogram counts the means, one per bond. SD measures temporal fluctuations |
| shape.csv | Time, Rg, longest bond, mesh sphericity, asphericity, acylindricity, three RMS projections, mesh area and volume for every sampled frame |
| summary.json, log.lammps, screen.txt | Numerical check summary with particle_properties (initial, mean and sd_time), LAMMPS log and console |

## Tests

Run `python -m unittest -v` in this folder. For an independent check of a small size, run `python audit_groups.py 36`. Set `MP_FULL=1` for all catalogue entries and `MP_GUI=1` for an invisible Tk window test with LAMMPS. The original MP60 comparison is skipped when the PhD ZIP is absent. Numerical checks were developed with Python 3.9 and LAMMPS 2 Apr 2025.

To reproduce the three import reference checks, set `MP_IMPORT_TEST_DIR` to a directory containing `5ET3.pdb`, the [original MP60.data](https://github.com/ilieim/MetaParticle/blob/main/MP60.data) and the JSV file `c540f.wrl`. Run `python -m unittest -v test_import`. The tests never download files.
