"""Portable LAMMPS files and diagnostics. All exported bead IDs start at 1."""
import csv
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

import numpy as np

from cage import CENSUS
from external import aligned_rmsd, compatible, distances, write_recipe
from properties import Mesh, properties

VERSION = "0.85"
DT = 0.002
WARMUP = 5000
STRIDE = 50
DAMP = 2.37
R0 = 1.8


def export(cage, root, steps=20000, temp=1.0, seed=198098):
    if cage.import_info and not compatible(distances(cage.xyz, cage.edges)):
        raise ValueError("Preview only. Check the distances under Compatibility or change scale.")
    if not 1000 <= steps <= 200000 or steps % STRIDE:
        raise ValueError("Sampling steps must be 1,000–200,000 in multiples of 50.")
    if not 0 < temp <= 3 or not 1 <= seed <= 899999999:
        raise ValueError("Use 0 < T* ≤ 3 and a seed from 1 to 899999999.")
    root = Path(root).resolve()
    root.mkdir(exist_ok=True, parents=True)
    folder = Path(tempfile.mkdtemp(prefix=f"MP{cage.n}_v{cage.variant}_", dir=root))
    name = f"MP{cage.n}"
    half = max(20, int(np.ceil(np.max(np.abs(cage.xyz)))) + 8)
    topology = "external structure" if cage.import_info else f"face spiral {cage.spiral}"
    data = [f"{name} | {topology}", "", f"{cage.n} atoms",
            f"{len(cage.edges)} bonds", "1 atom types", "1 bond types", ""]
    data += [f"-{half} {half} {axis}lo {axis}hi" for axis in "xyz"]
    data += ["", "Masses", "", "1 1.0", "", "Atoms # bond", ""]
    data += [f"{i} 1 1 {x:.12g} {y:.12g} {z:.12g}"
             for i, (x, y, z) in enumerate(cage.xyz, 1)]
    data += ["", "Bonds", ""]
    data += [f"{i} 1 {a+1} {b+1}" for i, (a, b) in enumerate(cage.edges, 1)]
    (folder / f"{name}.data").write_text("\n".join(data) + "\n", encoding="ascii")
    (folder / "run.in").write_text(f"""# MP Studio v{VERSION} | {name} | isomer {cage.variant} | reduced LJ units
units lj
atom_style bond
boundary p p p
bond_style fene
special_bonds fene
pair_style lj/cut 2.5
read_data {name}.data
pair_coeff 1 1 1.0 2.5
bond_coeff 1 30.0 {R0} 1.0 1.0
neighbor 0.5 bin
neigh_modify delay 0 every 1 check yes
comm_modify cutoff 6.0
thermo 500
thermo_style custom step temp pe ke etotal ebond
thermo_modify lost error flush yes
min_style cg
minimize 1e-8 1e-8 1000 10000
reset_timestep 0
timestep {DT}
velocity all create {temp} {seed} mom yes rot no dist gaussian
fix bath all langevin {temp} {temp} {DAMP} {seed+1}
fix integrate all nve
run {WARMUP}

# Preserve COM diffusion. No momentum removal during sampling.
reset_timestep 0
compute ends all property/local batom1 batom2
compute bondinfo all bond/local dist engpot
dump coords all custom {STRIDE} trajectory.lammpstrj id type xu yu zu
dump_modify coords sort id format float %.14g
dump links all local {STRIDE} bonds.dump c_ends[1] c_ends[2] c_bondinfo[1] c_bondinfo[2]
dump_modify links format float %.14g
run {steps}
write_data relaxed.data
""", encoding="ascii")
    meta = dict(version=VERSION, n=cage.n, variant=cage.variant, pentagon_indices=cage.spiral,
                faces=[[i+1 for i in f] for f in cage.faces],
                edges=[[a+1, b+1] for a, b in cage.edges], pentagon_contacts=cage.contacts,
                particle_properties=properties(cage),
                dt=DT, temperature=temp, damping=DAMP, velocity_seed=seed,
                langevin_seed=seed+1, warmup=WARMUP, steps=steps, stride=STRIDE)
    group = meta["particle_properties"]["point_group"]
    meta.update(point_group=group, possible_isomers=CENSUS.get(cage.n, {}).get(group) if cage.classical else None,
                source=cage.source, generation_seed=cage.generation_seed)
    if cage.import_info:
        meta.update(import_info=cage.import_info, initial_xyz=cage.xyz.tolist())
        write_recipe(folder, cage)
        if cage.source == "remesh":
            from remesh import write_profile
            write_profile(folder, cage)
    (folder / "model.json").write_text(json.dumps(meta, indent=2))
    return folder


def executable():
    return os.environ.get("LAMMPS_EXE") or shutil.which("lmp") or shutil.which("lmp_serial")


def simulate(folder):
    exe = executable()
    if not exe:
        raise FileNotFoundError("Set LAMMPS_EXE or add lmp to PATH. Inputs saved.")
    with (folder / "screen.txt").open("w") as screen:
        proc = subprocess.run([exe, "-in", "run.in"], cwd=folder, stdout=screen,
                              stderr=subprocess.STDOUT, timeout=300,
                              creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
    log = (folder / "screen.txt").read_text(errors="replace")
    if proc.returncode or "ERROR" in log or not (folder / "relaxed.data").exists():
        errors = [l for l in log.splitlines() if "ERROR" in l]
        raise RuntimeError((errors or [log[-350:] or "LAMMPS failed"])[0])
    return analyze(folder)


def frames(path, count, columns):
    with path.open() as stream:
        while True:
            header = stream.readline()
            if not header:
                return
            if header.strip() != "ITEM: TIMESTEP":
                raise ValueError("Unexpected dump header")
            step = int(stream.readline())
            stream.readline()
            if int(stream.readline()) != count:
                raise ValueError("Missing particles or bonds")
            for _ in range(4):
                stream.readline()
            if stream.readline().split()[2:] != columns:
                raise ValueError("Wrong dump columns")
            array = np.array([stream.readline().split() for _ in range(count)], dtype=float)
            if array.shape != (count, len(columns)) or not np.isfinite(array).all():
                raise ValueError("Incomplete or non-finite dump")
            yield step, array


def msd(com):
    # All available time origins for each lag, retaining at least half the origins.
    return np.array([0.] + [np.mean(np.sum((com[k:]-com[:-k])**2, axis=1))
                            for k in range(1, len(com)//2 + 1)])


def diffusion_3d(lag, curve, damping, duration):
    """Quick Einstein slope of the COM MSD, with a free intercept in LJ units."""
    # Avoid the initial velocity transient and the noisiest long lags.
    # For long trajectories cap the window so more origins contribute.
    mask = (lag >= 3*damping) & (lag <= min(6*damping, 0.4*duration))
    x, y = lag[mask], curve[mask]
    fit = dict(D_sigma2_per_tau=None, status="too short", points=len(x))
    if len(x) < 10 or x[-1]-x[0] < damping:
        return fit
    slope, intercept = np.polyfit(x, y, 1)
    ss = np.sum((y-y.mean())**2)
    r2 = 1 - np.sum((y-(slope*x+intercept))**2)/ss if ss > 0 else None
    fit.update(start_tau=float(x[0]), end_tau=float(x[-1]), slope=float(slope),
               intercept_sigma2=float(intercept), r2=None if r2 is None else float(r2))
    if slope <= 0 or r2 is None:
        fit["status"] = "no positive slope"
    else:
        fit["D_sigma2_per_tau"] = float(slope/6)
        fit["status"] = "estimate" if r2 >= .90 else "weak fit"
    return fit


def table(file, header, rows):
    with file.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(header)
        writer.writerows(rows)


def analyze(folder):
    m = json.loads((folder / "model.json").read_text())
    n, edges = m["n"], np.asarray(m["edges"])
    ids = np.arange(1, n+1)
    coords = frames(folder / "trajectory.lammpstrj", n, ["id", "type", "xu", "yu", "zu"])
    links = frames(folder / "bonds.dump", len(edges),
                   ["c_ends[1]", "c_ends[2]", "c_bondinfo[1]", "c_bondinfo[2]"])
    mesh = Mesh([np.asarray(f)-1 for f in m["faces"]])
    initial = np.asarray(m["initial_xyz"]) if "initial_xyz" in m else None
    change = []
    com, shapes, energies, longest = [], [], [], []
    for expected in range(0, m["steps"]+1, m["stride"]):
        try:
            t, p = next(coords)
            u, b = next(links)
        except StopIteration:
            raise ValueError("Run ended before the requested sampling time") from None
        if t != expected or u != expected or not np.array_equal(p[:, 0], ids):
            raise ValueError("Step or atom IDs inconsistent")
        ends = np.sort(b[:, :2], axis=1)
        order = np.lexsort((ends[:, 1], ends[:, 0]))
        if not np.array_equal(ends[order], edges):
            raise ValueError("Bond identities changed")
        xyz = p[:, 2:]
        if initial is not None:
            change.append(aligned_rmsd(initial, xyz))
        a, c = edges.T - 1
        d = np.linalg.norm(xyz[a] - xyz[c], axis=1)
        if not np.allclose(d, b[order, 2], atol=1e-6) or d.max() >= R0:
            raise ValueError("Inconsistent bond distances or exceeded FENE limit")
        com.append(xyz.mean(axis=0))
        shapes.append(mesh.measure(xyz))
        energies.append(b[order, 3])
        longest.append(d.max())
    if next(coords, None) or next(links, None):
        raise ValueError("Unexpected extra frames")
    curve = msd(np.array(com))
    delta = m["stride"]*m["dt"]
    lag = np.arange(len(curve))*delta
    diffusion = diffusion_3d(lag, curve, m["damping"], m["steps"]*m["dt"])
    avg = np.mean(energies, axis=0)
    table(folder / "msd.csv", ["lag_tau", "msd_sigma2", "origins"],
          zip(lag, curve, len(com)-np.arange(len(curve))))
    table(folder / "bond_energy.csv", ["atom1", "atom2", "mean_energy_epsilon", "sd_time"],
          zip(*edges.T, avg, np.std(energies, axis=0)))
    series = {key: np.array([s[key] for s in shapes]) for key in shapes[0]}
    radii = series["Rg_sigma"]
    extra = [key for key in series if key != "Rg_sigma"]
    table(folder / "shape.csv", ["time_tau", "Rg_sigma", "max_bond_sigma", *extra],
          zip(np.arange(len(shapes))*delta, radii, longest, *(series[k] for k in extra)))
    measured = dict(mean={k: v.mean() for k, v in series.items()},
                    sd_time={k: v.std() for k, v in series.items()})
    log = (folder / "log.lammps").read_text(errors="replace")
    warnings = sorted(set(l for l in log.splitlines() if "WARNING" in l))
    if max(longest) >= 0.95 * R0:
        warnings.append("Sampled bond within 5% of the FENE limit")
    summary = dict(analysis_version=VERSION, diffusion_3d=diffusion,
                   particle_properties={**m.get("particle_properties", {}), **measured},
                   frames=len(com), max_bond=max(longest), mean_rg=np.mean(radii),
                   mean_bond_energy=avg.mean(), warnings=warnings,
                   status="review" if warnings else "quick check passed")
    if initial is not None:
        rg0 = mesh.measure(initial)["Rg_sigma"]
        table(folder / "retention.csv", ["time_tau", "rmsd_sigma", "rmsd_over_Rg0"],
              zip(np.arange(len(change))*delta, change, np.array(change)/rg0))
        summary["shape_retention"] = dict(initial_rg_sigma=rg0, mean_rmsd_sigma=np.mean(change),
                                           final_rmsd_sigma=change[-1], final_relative=change[-1]/rg0)
    (folder / "summary.json").write_text(json.dumps(summary, indent=2))
    return dict(summary=summary, lag=lag, msd=curve, energy=avg, xyz=xyz-xyz.mean(axis=0))
