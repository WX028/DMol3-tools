
"""
AtomGrid Toolkit
=========================
Convert between DMol3 .grd, VASP CHGCAR, and Gaussian .cube formats. Grid arithmetic for charge density difference (CDD) and 1D profile analysis along lattice axes.

Developed for:
    Wang, X., Zhang, R., et al. (2026). Theoretical Insights into Pd and Sc-Decorated PtS2 Monolayer for Strain-Tunable Sensing of Toxic Gases from LIB Thermal Runaway.

License: MIT
"""

__version__ = "2.1.0"
__author__ = "Wang, X."

import re
import numpy as np
from pathlib import Path


#  0. CONSTANTS

BOHR_PER_ANGSTROM = 1.0 / 0.529177249
ANGSTROM_PER_BOHR = 0.529177249

ATOMIC_NUMBERS = {
    'H': 1, 'He': 2, 'Li': 3, 'Be': 4, 'B': 5, 'C': 6, 'N': 7, 'O': 8,
    'F': 9, 'Ne': 10, 'Na': 11, 'Mg': 12, 'Al': 13, 'Si': 14, 'P': 15,
    'S': 16, 'Cl': 17, 'Ar': 18, 'K': 19, 'Ca': 20, 'Sc': 21, 'Ti': 22,
    'V': 23, 'Cr': 24, 'Mn': 25, 'Fe': 26, 'Co': 27, 'Ni': 28, 'Cu': 29,
    'Zn': 30, 'Ga': 31, 'Ge': 32, 'As': 33, 'Se': 34, 'Br': 35, 'Kr': 36,
    'Rb': 37, 'Sr': 38, 'Y': 39, 'Zr': 40, 'Nb': 41, 'Mo': 42, 'Tc': 43,
    'Ru': 44, 'Rh': 45, 'Pd': 46, 'Ag': 47, 'Cd': 48, 'In': 49, 'Sn': 50,
    'Sb': 51, 'Te': 52, 'I': 53, 'Xe': 54, 'Cs': 55, 'Ba': 56, 'La': 57,
    'Ce': 58, 'Pr': 59, 'Nd': 60, 'Pm': 61, 'Sm': 62, 'Eu': 63, 'Gd': 64,
    'Tb': 65, 'Dy': 66, 'Ho': 67, 'Er': 68, 'Tm': 69, 'Yb': 70, 'Lu': 71,
    'Hf': 72, 'Ta': 73, 'W': 74, 'Re': 75, 'Os': 76, 'Ir': 77, 'Pt': 78,
    'Au': 79, 'Hg': 80, 'Tl': 81, 'Pb': 82, 'Bi': 83, 'Po': 84, 'At': 85,
    'Rn': 86,
}


#  1. GEOMETRY UTILITIES

def cell_params_from_vectors(lattice_vectors):
    va, vb, vc = lattice_vectors
    a, b, c = np.linalg.norm(va), np.linalg.norm(vb), np.linalg.norm(vc)
    cos_alpha = np.clip(np.dot(vb, vc) / (b * c), -1.0, 1.0)
    cos_beta  = np.clip(np.dot(va, vc) / (a * c), -1.0, 1.0)
    cos_gamma = np.clip(np.dot(va, vb) / (a * b), -1.0, 1.0)
    return {
        'a': a, 'b': b, 'c': c,
        'alpha': np.rad2deg(np.arccos(cos_alpha)),
        'beta':  np.rad2deg(np.arccos(cos_beta)),
        'gamma': np.rad2deg(np.arccos(cos_gamma)),
    }


def vectors_from_cell_params(cell_params):
    a, b, c = cell_params['a'], cell_params['b'], cell_params['c']
    alpha, beta, gamma = np.deg2rad([cell_params['alpha'], cell_params['beta'], cell_params['gamma']])
    va = np.array([a, 0.0, 0.0])
    vb = np.array([b * np.cos(gamma), b * np.sin(gamma), 0.0])
    vcx = c * np.cos(beta)
    vcy = c * (np.cos(alpha) - np.cos(beta) * np.cos(gamma)) / np.sin(gamma)
    vcz = np.sqrt(max(c**2 - vcx**2 - vcy**2, 0.0))
    vc = np.array([vcx, vcy, vcz])
    return np.array([va, vb, vc])


def lattices_match(lv_a, lv_b, atol=1e-4):
    """Check whether two sets of lattice vectors are the same within tolerance."""
    return np.allclose(lv_a, lv_b, atol=atol)



#  2. FILE PARSERS
#     All parsers return density in e/Angstrom^3 and geometry in Angstrom.

def parse_grd(filepath):
    filepath = Path(filepath)
    if not filepath.exists():
        raise FileNotFoundError(f"Data file not found: {filepath}")

    print(f"  -> Reading DMol3 .grd: {filepath.name}")
    with filepath.open('r') as f:
        header_lines = [next(f) for _ in range(5)]

    comment = header_lines[0].strip()

    def first_numeric_index(tokens):
        for i, tok in enumerate(tokens):
            try:
                float(tok)
                return i
            except ValueError:
                continue
        return 0

    lp_tokens = header_lines[2].split()
    gd_tokens = header_lines[3].split()

    raw_params = [float(x) for x in lp_tokens[first_numeric_index(lp_tokens):]]
    cell_params = dict(zip(['a', 'b', 'c', 'alpha', 'beta', 'gamma'], raw_params))
    gd_start = first_numeric_index(gd_tokens)
    nx, ny, nz = [int(x) + 1 for x in gd_tokens[gd_start:]]

    data_1d = np.loadtxt(str(filepath), skiprows=5)
    expected = nx * ny * nz
    if len(data_1d) < expected:
        raise ValueError(f"Data mismatch in {filepath.name}: expected {expected}, found {len(data_1d)}.")

    density_grid = data_1d[:expected].reshape((nx, ny, nz), order='F')
    lattice_vectors = vectors_from_cell_params(cell_params)

    print(f"     - Grid size: {nx} x {ny} x {nz}")
    return {
        'density_grid': density_grid,
        'lattice_vectors': lattice_vectors,
        'cell_params': cell_params,
        'comment': comment,
    }


def parse_chgcar(filepath):
    filepath = Path(filepath)
    if not filepath.exists():
        raise FileNotFoundError(f"Data file not found: {filepath}")

    print(f"  -> Reading VASP CHGCAR: {filepath.name}")
    with filepath.open('r') as f:
        lines = f.readlines()

    comment = lines[0].strip()
    scale = float(lines[1].strip())
    lattice_vectors = np.array([list(map(float, line.split())) for line in lines[2:5]]) * scale

    symbols = lines[5].split()
    counts = list(map(int, lines[6].split()))

    coord_start = 7
    if lines[coord_start].strip().lower().startswith('s'):
        coord_start += 1

    coord_mode = lines[coord_start].strip().lower()[0] if lines[coord_start].strip() else 'd'
    if coord_mode in ('c', 'k'):
        raise ValueError(
            f"CHGCAR '{filepath.name}' uses Cartesian coordinates. "
            "Standard VASP CHGCAR always uses Direct. Please verify the file."
        )
    coord_start += 1

    total_atoms = sum(counts)
    direct_coords = [list(map(float, lines[i].split()[:3]))
                     for i in range(coord_start, coord_start + total_atoms)]

    grid_start = coord_start + total_atoms
    while not lines[grid_start].strip():
        grid_start += 1

    nx, ny, nz = map(int, lines[grid_start].split())
    flat_data = np.array("".join(lines[grid_start + 1:]).split(), dtype=float)

    volume = np.abs(np.linalg.det(lattice_vectors))
    if np.isclose(volume, 0):
        raise ValueError(f"Cell volume for '{filepath.name}' is zero.")

    vasp_charge = flat_data[:nx * ny * nz].reshape((nx, ny, nz), order='F')
    density_grid = vasp_charge / volume

    full_symbols = [s for s, c in zip(symbols, counts) for _ in range(c)]
    atoms = []
    for sym, dc in zip(full_symbols, direct_coords):
        cart = np.dot(np.array(dc), lattice_vectors)
        atoms.append({
            'atomic_number': ATOMIC_NUMBERS.get(sym.capitalize(), 0),
            'charge': 0.0,
            'coords_ang': cart,
        })

    cell_params = cell_params_from_vectors(lattice_vectors)
    print(f"     - Grid size: {nx} x {ny} x {nz}")
    return {
        'density_grid': density_grid,
        'lattice_vectors': lattice_vectors,
        'cell_params': cell_params,
        'comment': comment,
        'symbols': symbols,
        'counts': counts,
        'direct_coords': direct_coords,
        'atoms': atoms,
    }


def parse_cube(filepath):
    filepath = Path(filepath)
    if not filepath.exists():
        raise FileNotFoundError(f"Data file not found: {filepath}")

    print(f"  -> Reading Gaussian .cube: {filepath.name}")
    with filepath.open('r') as f:
        title = f.readline().strip()
        _ = f.readline()

        line3 = f.readline().split()
        natoms_raw = int(line3[0])
        natoms = abs(natoms_raw)
        origin_bohr = np.array(list(map(float, line3[1:4])))

        t4 = f.readline().split(); nx = int(t4[0]); vx = np.array(list(map(float, t4[1:4])))
        t5 = f.readline().split(); ny = int(t5[0]); vy = np.array(list(map(float, t5[1:4])))
        t6 = f.readline().split(); nz = int(t6[0]); vz = np.array(list(map(float, t6[1:4])))

        atoms = []
        for _ in range(natoms):
            p = f.readline().split()
            atoms.append({
                'atomic_number': int(p[0]),
                'charge': float(p[1]),
                'coords_ang': np.array(list(map(float, p[2:5]))) * ANGSTROM_PER_BOHR,
            })

        if natoms_raw < 0:
            f.readline()

        flat_data = np.array(f.read().split(), dtype=float)

    density_ang = flat_data[:nx * ny * nz].reshape((nx, ny, nz), order='C') * (BOHR_PER_ANGSTROM ** 3)
    lattice_vectors = np.array([vx * nx, vy * ny, vz * nz]) * ANGSTROM_PER_BOHR
    origin_ang = origin_bohr * ANGSTROM_PER_BOHR
    cell_params = cell_params_from_vectors(lattice_vectors)

    print(f"     - Grid size: {nx} x {ny} x {nz}")
    return {
        'density_grid': density_ang,
        'lattice_vectors': lattice_vectors,
        'cell_params': cell_params,
        'title': title,
        'atoms': atoms,
        'origin_ang': origin_ang,
    }


def parse_cif(filepath):
    filepath = Path(filepath)
    if not filepath.exists():
        raise FileNotFoundError(f"Structure file not found: {filepath}")

    print(f"  -> Reading structure from .cif: {filepath.name}")
    with filepath.open('r') as f:
        lines = f.readlines()

    cell_params = {}
    atom_data = []
    in_atom_loop = False
    header_map = {}
    param_keys = {
        '_cell_length_a': 'a', '_cell_length_b': 'b', '_cell_length_c': 'c',
        '_cell_angle_alpha': 'alpha', '_cell_angle_beta': 'beta', '_cell_angle_gamma': 'gamma',
    }

    for line in lines:
        parts = line.strip().split()
        if not parts:
            continue
        key = parts[0].lower()

        if key in param_keys:
            cell_params[param_keys[key]] = float(parts[1].split('(')[0])
            continue

        if key.startswith('_atom_site_'):
            if not in_atom_loop:
                header_map.clear()
            in_atom_loop = True
            header_map[key] = len(header_map)
            continue

        if in_atom_loop and not line.strip().startswith(('_', 'loop_', 'data_')):
            try:
                symbol = parts[header_map['_atom_site_type_symbol']].capitalize()
                x = float(parts[header_map['_atom_site_fract_x']].split('(')[0])
                y = float(parts[header_map['_atom_site_fract_y']].split('(')[0])
                z = float(parts[header_map['_atom_site_fract_z']].split('(')[0])
                atom_data.append({'symbol': symbol, 'coords': [x, y, z]})
            except (IndexError, KeyError, ValueError):
                in_atom_loop = False

    atom_groups = {s: [] for s in sorted({a['symbol'] for a in atom_data})}
    for atom in atom_data:
        atom_groups[atom['symbol']].append(atom['coords'])
    symbols = list(atom_groups.keys())
    counts = [len(atom_groups[s]) for s in symbols]
    direct_coords = [c for s in symbols for c in atom_groups[s]]

    lattice_vectors = vectors_from_cell_params(cell_params)
    atoms = []
    for atom in atom_data:
        cart = np.dot(np.array(atom['coords']), lattice_vectors)
        atoms.append({
            'atomic_number': ATOMIC_NUMBERS.get(atom['symbol'].capitalize(), 0),
            'charge': 0.0,
            'coords_ang': cart,
        })

    print(f"     - Elements found: {list(zip(symbols, counts))}")
    return {
        'cell_params': cell_params,
        'lattice_vectors': lattice_vectors,
        'comment': filepath.stem,
        'symbols': symbols,
        'counts': counts,
        'direct_coords': direct_coords,
        'atoms': atoms,
    }


def detect_and_parse(filepath):
    filepath = Path(filepath)
    suffix = filepath.suffix.lower()
    name_lower = filepath.name.lower()

    if suffix == '.grd':
        return parse_grd(filepath), 'grd'
    elif 'chgcar' in name_lower or suffix == '.vasp':
        return parse_chgcar(filepath), 'chgcar'
    elif suffix == '.cube':
        return parse_cube(filepath), 'cube'
    else:
        raise ValueError(
            f"Unrecognized file type '{suffix}' for '{filepath.name}'. "
            "Supported: .grd, CHGCAR (name contains 'chgcar'), .cube"
        )



#  3. FILE WRITERS

def write_grd(filepath, comment, lattice_vectors, density_grid):
    """Write a DMol3 .grd file. Grid dimensions stored as (N-1) per DMol3 convention."""
    filepath = Path(filepath)
    print(f"  -> Writing DMol3 .grd: {filepath.name}")

    cell = cell_params_from_vectors(lattice_vectors)
    nx, ny, nz = density_grid.shape

    with filepath.open('w', newline='\n') as f:
        f.write(f"{comment}\n")
        f.write("(1p,e16.9)\n")
        f.write(f"  {cell['a']:.6f}  {cell['b']:.6f}  {cell['c']:.6f}"
                f"  {cell['alpha']:.6f}  {cell['beta']:.6f}  {cell['gamma']:.6f}\n")
        f.write(f"  {nx - 1}  {ny - 1}  {nz - 1}\n")
        f.write(f"    1    0  {nx - 1}    0  {ny - 1}    0  {nz - 1}\n")
        np.savetxt(f, density_grid.flatten(order='F'), fmt=' %.9E')

    print(f"     - Created '{filepath.name}'")


def write_chgcar(filepath, comment, lattice_vectors, symbols, counts, direct_coords, density_grid):
    """Write a VASP CHGCAR file. Converts density (e/Angstrom^3) to total charge (e) internally."""
    filepath = Path(filepath)
    print(f"  -> Writing VASP CHGCAR: {filepath.name}")

    volume = np.abs(np.linalg.det(lattice_vectors))
    if np.isclose(volume, 0):
        raise ValueError(f"Cell volume is zero for '{filepath.name}', cannot write CHGCAR.")

    nx, ny, nz = density_grid.shape
    with filepath.open('w', newline='\n') as f:
        f.write(f"{comment}\n")
        f.write("   1.0\n")
        for vec in lattice_vectors:
            f.write(f"  {vec[0]:12.8f}{vec[1]:12.8f}{vec[2]:12.8f}\n")
        f.write("  " + "   ".join(symbols) + "\n")
        f.write("  " + "   ".join(map(str, counts)) + "\n")
        f.write("Direct\n")
        for coord in direct_coords:
            f.write(f" {coord[0]:15.10f} {coord[1]:15.10f} {coord[2]:15.10f}\n")
        f.write("\n")
        f.write(f" {nx} {ny} {nz}\n")

        flat_data = (density_grid * volume).flatten(order='F')
        for i in range(0, len(flat_data), 5):
            chunk = flat_data[i:i + 5]
            f.write(" " + " ".join(f"{x:22.12E}" for x in chunk) + "\n")

    print(f"     - Created '{filepath.name}'")


def write_cube(filepath, title, atoms, origin_ang, lattice_vectors, density_grid):
    """
    Write a Gaussian .cube file.
    Input density in e/Angstrom^3, output in atomic units (Bohr).
    Lattice vectors used directly, no lossy scalar round-trip.
    """
    filepath = Path(filepath)
    print(f"  -> Writing Gaussian .cube: {filepath.name}")

    nx, ny, nz = density_grid.shape
    origin_ang = np.asarray(origin_ang)

    vx_ang = lattice_vectors[0] / nx
    vy_ang = lattice_vectors[1] / ny
    vz_ang = lattice_vectors[2] / nz

    with filepath.open('w', newline='\n') as f:
        f.write(f"{title}\n")
        f.write(f"Converted by AtomGrid Toolkit v{__version__}\n")

        ob = origin_ang * BOHR_PER_ANGSTROM
        f.write(f"{len(atoms):5d} {ob[0]:12.6f} {ob[1]:12.6f} {ob[2]:12.6f}\n")

        for n, v in [(nx, vx_ang), (ny, vy_ang), (nz, vz_ang)]:
            vb = v * BOHR_PER_ANGSTROM
            f.write(f"{n:5d} {vb[0]:12.6f} {vb[1]:12.6f} {vb[2]:12.6f}\n")

        for atom in atoms:
            cb = atom['coords_ang'] * BOHR_PER_ANGSTROM
            f.write(f"{atom['atomic_number']:5d} {atom['charge']:12.6f}"
                    f" {cb[0]:12.6f} {cb[1]:12.6f} {cb[2]:12.6f}\n")

        flat = density_grid.flatten(order='C') * (ANGSTROM_PER_BOHR ** 3)
        for i in range(0, len(flat), 6):
            chunk = flat[i:i + 6]
            f.write(" " + " ".join(f"{v: .5E}" for v in chunk) + "\n")

    print(f"     - Created '{filepath.name}'")



#  4. ANALYSIS: 1D PROFILE CALCULATION

def calculate_1d_profiles(density_grid, lattice_vectors, axis):
    axis = axis.lower()
    volume = np.abs(np.linalg.det(lattice_vectors))
    nx, ny, nz = density_grid.shape

    axis_map = {
        'x': ((1, 2), np.linalg.norm(lattice_vectors[0]), nx),
        'y': ((0, 2), np.linalg.norm(lattice_vectors[1]), ny),
        'z': ((0, 1), np.linalg.norm(lattice_vectors[2]), nz),
    }
    if axis not in axis_map:
        raise ValueError(f"Invalid axis '{axis}'. Use 'x', 'y', or 'z'.")

    plane_axes, length, npts = axis_map[axis]
    print(f"  -> Calculating 1D profiles along {axis.upper()}-axis...")

    area = volume / length if length > 1e-9 else 0.0
    delta = length / npts
    voxel_vol = volume / (nx * ny * nz)
    npts_in_plane = (nx * ny * nz) / npts

    density_sum = np.sum(density_grid, axis=plane_axes)
    rho_avg = density_sum / npts_in_plane
    n_slice = density_sum * voxel_vol
    line_density = n_slice / delta if delta > 1e-9 else np.zeros_like(n_slice)
    n_per_S = n_slice / area if area > 1e-9 else np.zeros_like(n_slice)
    charge_displacement = np.cumsum(n_slice)
    position = np.linspace(0, length, num=npts, endpoint=False)

    print("     - Calculation complete.")
    return {
        'Position': position,
        'LineDensity': line_density,
        'ChargeDisplacement': charge_displacement,
        'rho_avg': rho_avg,
        'n_slice': n_slice,
        'n_per_S': n_per_S,
    }



#  5. INTERACTIVE WORKFLOWS

def _ask_output_format(options_text):
    while True:
        choice = input(options_text).strip()
        if choice in ('1', '2', '3', '4'):
            return choice
        print(" ! Invalid choice. Please enter 1, 2, 3, or 4.")


def _ask_unit_system():
    while True:
        choice = input(
            " > Select output unit system:\n"
            "   1: Angstrom\n"
            "   2: Bohr (a.u.)\n"
            "   Your choice: "
        ).strip()
        if choice == '1':
            return 'A', False
        elif choice == '2':
            return 'Bohr', True
        print(" ! Invalid choice. Please enter 1 or 2.")


def workflow_grid_calculation():
    print("\n--- [a] Grid Data Calculation (Add/Subtract) ---")
    print("Example: total.grd - frag1.grd + frag2.grd")
    calc_str = input(" > Enter calculation: ").strip()

    tokens = re.split(r'([+-])', calc_str.replace(' ', ''))
    if len(tokens) < 3:
        print(" ! ERROR: Need at least two files and one operator.")
        return

    base_data, _ = detect_and_parse(tokens[0])
    result_grid = base_data['density_grid'].copy()
    lattice_vectors = base_data['lattice_vectors']

    for i in range(1, len(tokens), 2):
        op = tokens[i]
        operand_data, _ = detect_and_parse(tokens[i + 1])
        if operand_data['density_grid'].shape != result_grid.shape:
            print(f"\n !!! FATAL: Grid dimension mismatch: "
                  f"{result_grid.shape} vs {operand_data['density_grid'].shape}. Aborting.")
            return
        if not lattices_match(operand_data['lattice_vectors'], lattice_vectors):
            print(f"  !! WARNING: Lattice vectors of '{tokens[i+1]}' differ from base file. "
                  "Proceeding, but verify that files share the same cell.")
        if op == '+':
            print(f"  -> Adding '{tokens[i+1]}'...")
            result_grid += operand_data['density_grid']
        elif op == '-':
            print(f"  -> Subtracting '{tokens[i+1]}'...")
            result_grid -= operand_data['density_grid']

    print("\n  -> Grid calculation complete.")

    cif_input = input(
        " > Press Enter to skip atomic info, or enter .cif file path: "
    ).strip()

    struct = None
    if cif_input:
        struct = parse_cif(cif_input)
        if not lattices_match(struct['lattice_vectors'], lattice_vectors, atol=0.1):
            print("  !! WARNING: CIF cell differs from grid cell by > 0.1 Angstrom. "
                  "Atomic positions may be inconsistent with the grid.")

    prefix = Path(tokens[0]).stem + "_result"
    choice = _ask_output_format(
        " > Output format:\n   1: .grd\n   2: CHGCAR\n   3: .cube\n   4: All\n   Your choice: "
    )

    if struct:
        comment = f"Result for {struct['comment']}"
        if choice in ('1', '4'):
            write_grd(Path(f"{prefix}.grd"), comment, lattice_vectors, result_grid)
        if choice in ('2', '4'):
            write_chgcar(Path(f"CHGCAR_{prefix}"), comment, lattice_vectors,
                         struct['symbols'], struct['counts'], struct['direct_coords'], result_grid)
        if choice in ('3', '4'):
            write_cube(Path(f"{prefix}.cube"), comment, struct['atoms'],
                       np.zeros(3), lattice_vectors, result_grid)
    else:
        comment = "Grid Calculation Result (no atomic data)"
        if choice in ('1', '4'):
            write_grd(Path(f"{prefix}.grd"), comment, lattice_vectors, result_grid)
        if choice in ('2', '3', '4'):
            print("\n ! WARNING: CHGCAR and .cube require atomic info (provide a .cif). Skipping.")
            if choice in ('2', '3'):
                print(" ! No files were generated.")


def workflow_1d_profile():
    print("\n--- [b] 1D Profile Analysis ---")
    print("Accepts .grd, CHGCAR, or .cube files.")
    parts = input(" > Enter data file and axis (e.g., my_cdd.grd z): ").split()
    if len(parts) != 2:
        print(" ! ERROR: Expected '<filename> <axis>'.")
        return

    data_path, axis = parts[0], parts[1]
    parsed, _ = detect_and_parse(data_path)
    density_ang = parsed['density_grid']
    lv_ang = parsed['lattice_vectors']

    unit_label, use_bohr = _ask_unit_system()

    if use_bohr:
        density_calc = density_ang * (ANGSTROM_PER_BOHR ** 3)
        lv_calc = lv_ang * BOHR_PER_ANGSTROM
    else:
        density_calc = density_ang
        lv_calc = lv_ang

    results = calculate_1d_profiles(density_calc, lv_calc, axis)

    stem = Path(data_path).stem
    dat_file = Path(f"{stem}_1D_profile_{axis.upper()}_{unit_label}.dat")
    print(f"  -> Writing '{dat_file.name}'...")

    u = unit_label
    header_lines = [
        f"1D Profile along {axis.upper()}-axis for {Path(data_path).name}",
        f"Units: electrons (e) and {u}.",
        f"Col 1: Position ({u})",
        f"Col 2: LineDensity (e/{u})",
        "Col 3: ChargeDisplacement (e)",
        f"Col 4: rho_avg (e/{u}^3)",
        "Col 5: n_slice (e)",
        f"Col 6: n_per_S (e/{u}^2)",
    ]
    short_names = ["Pos", "LineDens", "ChgDisp", "rho_avg", "n_slice", "n_per_S"]
    col_units = [f"({u})", f"(e/{u})", "(e)", f"(e/{u}^3)", "(e)", f"(e/{u}^2)"]
    col_w = 18
    col_header = "".join(f"{n}_{unit}".ljust(col_w) for n, unit in zip(short_names, col_units))
    header = "\n".join(header_lines) + "\n" + col_header

    data_matrix = np.vstack(list(results.values())).T
    np.savetxt(str(dat_file), data_matrix, fmt=f'%{col_w}.8f', header=header, comments='# ')
    print("     - Done. Plot Col 1 vs Col 2 (LineDensity) or Col 1 vs Col 3 (ChargeDisplacement).")


def workflow_convert():
    print("\n--- [c] Universal Format Conversion ---")
    filepath = Path(input(" > Enter file to convert: ").strip())
    parsed, _ = detect_and_parse(filepath)

    density = parsed['density_grid']
    lv = parsed['lattice_vectors']
    title = parsed.get('comment', parsed.get('title', filepath.stem))
    atoms = parsed.get('atoms', [])
    symbols = parsed.get('symbols', [])
    counts = parsed.get('counts', [])
    direct_coords = parsed.get('direct_coords', [])
    origin_ang = parsed.get('origin_ang', np.zeros(3))
    has_struct = bool(atoms)

    choice = _ask_output_format(
        " > Output format:\n   1: CHGCAR\n   2: .cube\n   3: .grd\n   4: All\n   Your choice: "
    )

    cif_input = input(
        " > Press Enter to keep current atomic info, or enter .cif path to override: "
    ).strip()
    if cif_input:
        cif_data = parse_cif(cif_input)
        if not lattices_match(cif_data['lattice_vectors'], lv, atol=0.1):
            print("  !! WARNING: CIF cell differs from grid cell by > 0.1 Angstrom.")
        title = cif_data['comment']
        symbols = cif_data['symbols']
        counts = cif_data['counts']
        direct_coords = cif_data['direct_coords']
        atoms = cif_data['atoms']
        has_struct = True
        print("     - Using structural info from .cif for all outputs.")

    prefix = filepath.stem
    fmt_map = {
        '1': ['chgcar'], '2': ['cube'], '3': ['grd'], '4': ['chgcar', 'cube', 'grd']
    }
    targets = fmt_map[choice]
    written = 0

    if 'chgcar' in targets:
        if not has_struct:
            print("\n ! WARNING: CHGCAR requires atomic info. Skipping.")
        else:
            write_chgcar(Path(f"CHGCAR_conv_{prefix}"), title, lv,
                         symbols, counts, direct_coords, density)
            written += 1

    if 'cube' in targets:
        if not has_struct:
            print("\n ! WARNING: .cube requires atomic info. Skipping.")
        else:
            write_cube(Path(f"{prefix}_conv.cube"), title, atoms, origin_ang, lv, density)
            written += 1

    if 'grd' in targets:
        write_grd(Path(f"{prefix}_conv.grd"), title, lv, density)
        written += 1

    if written == 0:
        print("\n ! No files generated. Provide a .cif for CHGCAR/.cube output.")



#  6. HELP AND MAIN MENU

def show_help():
    print("\n" + "-" * 80)
    print("Explanation of 1D Profile Quantities (Function [b])".center(80))
    print("-" * 80)
    print(
        "These quantities are standard for analyzing charge transfer.\n"
        "\n"
        "[Primary Curves for Publication]\n"
        "  1. LineDensity (e/L), i.e. Delta_rho(z):\n"
        "     Plane-integrated charge density. Shows accumulation/depletion along an axis.\n"
        "  2. ChargeDisplacement (e), i.e. Delta_Q(z):\n"
        "     Net charge transferred across a plane at position z.\n"
        "\n"
        "[Intermediate Quantities]\n"
        "  3. rho_avg (e/L^3):  Plane-averaged volumetric density.\n"
        "  4. n_slice (e):      Total charge in a thin slice.\n"
        "  5. n_per_S (e/L^2):  Surface charge density at each slice."
    )
    print("-" * 80)


def main():
    print(f"\n{'=' * 50}")
    print(f" AtomGrid Toolkit v{__version__} ".center(50, "="))
    print(f"{'=' * 50}")

    while True:
        print("\nPlease choose a function:")
        print("  [a] Grid Data Calculation (Add/Subtract)")
        print("  [b] 1D Profile Analysis")
        print("  [c] Universal Format Conversion")
        print("  [h] Help: Explain 1D profile quantities")
        print("  [q] Quit")
        print("-" * 50)
        choice = input(" > Your choice: ").lower().strip()

        try:
            if choice == 'a':
                workflow_grid_calculation()
            elif choice == 'b':
                workflow_1d_profile()
            elif choice == 'c':
                workflow_convert()
            elif choice == 'h':
                show_help()
            elif choice == 'q':
                print("Exiting AtomGrid Toolkit. Goodbye!")
                break
            else:
                print(" ! Invalid choice. Please try again.")
        except FileNotFoundError as e:
            print(f"\n !!! FILE ERROR: {e}")
        except ValueError as e:
            print(f"\n !!! VALUE ERROR: {e}")
        except Exception as e:
            print(f"\n !!! UNEXPECTED ERROR: {type(e).__name__}: {e}")
            print(" ! Please check your input files and try again.")


if __name__ == '__main__':
    main()
