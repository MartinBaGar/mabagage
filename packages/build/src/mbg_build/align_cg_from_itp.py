"""Fit a standalone CG GRO ligand to a 3D V2000 SDF using ITP atom groups.

Only NumPy is required. Use as a module:

    from align_cg_from_itp import align_cg_ligand

    result = align_cg_ligand('reference.sdf', 'ligand.gro', 'ligand.itp',
                             output='ligand_aligned.gro',
                             box_gro='system.gro', overwrite=True)
    print(result.rmsd)

Pass ``output=None`` (the default) to compute the fit without writing a file;
the fitted coordinates are in ``result.coords`` (angstroms).

Use the SDF in the original pose, with the same atom order as the ITP mapping.
For these files, C0 means SDF atom row 1; O8 means row 9. The checks verify
all label elements and require each SDF atom to be mapped exactly once.
Those checks cannot detect arbitrary swaps between atoms of the same element.

Reference bead positions are equal-weight centers of geometry in angstroms.
The fit applies only a rotation and translation to the existing CG geometry.
GRO input is one frame at standard coordinate precision (8.3 fields).
GRO output retains the source box unless ``box_gro`` is supplied; neither
option wraps or recenters the molecule. PDB output is for inspection.

All errors are raised as ``ValueError`` (bad input), ``OSError`` (file
problems, including an existing output without ``overwrite=True``) or
``numpy.linalg.LinAlgError``.
"""

from collections import Counter
from dataclasses import dataclass
from pathlib import Path
import re

import numpy as np

__all__ = ['AlignmentResult', 'align_cg_ligand']


@dataclass(frozen=True)
class AlignmentResult:
    """Outcome of a rigid fit. Coordinates are in angstroms."""

    names: list              # bead names, in GRO order
    coords: np.ndarray       # (N, 3) fitted CG bead positions
    targets: np.ndarray      # (N, 3) SDF-derived reference positions
    rotation: np.ndarray     # (3, 3); fitted = (x - x.mean) @ rotation + target.mean
    distances: np.ndarray    # (N,) per-bead distance from its target
    output: Path | None      # file written, or None
    box_from_ligand: bool    # True if a GRO output kept the ligand's own box

    @property
    def rmsd(self):
        return float(np.sqrt(np.mean(self.distances ** 2)))


def read_sdf(path):
    records = [r for r in re.split(r'^\$\$\$\$[ \t]*\r?$', Path(path).read_text(), flags=re.M) if r.strip()]
    if len(records) != 1:
        raise ValueError('Expected one molecule in the SDF.')
    lines = records[0].splitlines()  # Keep blank header lines.
    if len(lines) < 4 or 'V2000' not in lines[3]:
        raise ValueError('Expected a V2000 SDF.')
    n = int(lines[3][:3])
    if n < 1 or len(lines) < 4 + n:
        raise ValueError('Invalid SDF atom count.')
    coords, elements = [], []
    for line in lines[4:4 + n]:
        coords.append([float(line[i:i + 10]) for i in (0, 10, 20)])
        elements.append(line[31:34].strip().upper())
    return np.array(coords), elements


def read_itp(path):
    groups = {}
    in_atoms = False
    for line in Path(path).read_text().splitlines():
        data, _, comment = line.partition(';')
        header = re.fullmatch(r'\s*\[\s*(\w+)\s*\]\s*', data)
        if header:
            in_atoms = header[1].lower() == 'atoms'
            continue
        fields = data.split()
        if not in_atoms or not fields or data.lstrip().startswith('#'):
            continue
        bead_id, name = int(fields[0]), fields[4]
        labels = re.search(r'\batoms\s*:\s*([^;]+)', comment, re.I)
        if labels is None or bead_id in groups:
            raise ValueError(f'Missing mapping or duplicate ITP bead ID: {bead_id} ({name}).')
        atoms = [token.strip() for token in labels[1].split(',') if token.strip()]
        if not atoms:
            raise ValueError(f'Empty ITP atom group for {name}.')
        groups[bead_id] = name, atoms
    if not groups:
        raise ValueError('No mapped beads found in the ITP [ atoms ] section.')
    return groups


def read_gro(path):
    lines = Path(path).read_text().splitlines()
    n = int(lines[1])
    if n < 1 or len(lines) != n + 3:
        raise ValueError(f'Expected a single frame in {path}.')
    return lines[2:2 + n], lines[-1]


def mapped_coords(rows, groups, aa, elements):
    xyz, targets, names, indices = [], [], [], []
    seen = set()
    for row in rows:
        bead_id, name = int(row[15:20]), row[10:15].strip()
        if bead_id in seen or bead_id not in groups or groups[bead_id][0] != name:
            raise ValueError(f'GRO bead {bead_id} ({name}) does not uniquely match the ITP.')
        seen.add(bead_id)
        group = []
        for label in groups[bead_id][1]:
            match = re.fullmatch(r'([A-Za-z]{1,2})(\d+)', label)
            if match is None:
                raise ValueError(f'Invalid ITP label: {label}.')
            element, idx = match[1].upper(), int(match[2])
            if idx >= len(aa) or elements[idx] != element:
                raise ValueError(f'{name}: {label} does not match SDF atom row {idx + 1}. Check the input atom order.')
            group.append(idx)
        indices.extend(group)
        targets.append(aa[group].mean(axis=0))
        xyz.append([float(row[i:i + 8]) * 10 for i in (20, 28, 36)])
        names.append(name)
    if seen != groups.keys():
        raise ValueError('The GRO does not contain exactly the beads listed in the ITP.')
    counts = Counter(indices)
    missing = [i for i in range(len(aa)) if i not in counts]
    repeated = [i for i, count in sorted(counts.items()) if count > 1]
    if missing or repeated:
        raise ValueError(f'Expected one assignment per SDF atom. Missing zero-based indices: {missing}; repeated: {repeated}.')
    return np.array(xyz), np.array(targets), names


def fit(mobile, target):
    origin, destination = mobile.mean(axis=0), target.mean(axis=0)
    x, y = mobile - origin, target - destination
    u, s, vt = np.linalg.svd(x.T @ y)
    if s[1] <= s[0] * 1e-12:
        raise ValueError('The matched points cannot determine a unique rotation.')
    if np.linalg.det(u @ vt) < 0:
        u[:, -1] *= -1  # Forbid reflections.
    rotation = u @ vt
    return x @ rotation + destination, rotation


def write_pdb(path, xyz, names, overwrite=False):
    with Path(path).open('w' if overwrite else 'x') as out:
        out.write('REMARK  CG LIGAND RIGID-FITTED TO MAPPED SDF POINTS\n')
        for i, (name, (x, y, z)) in enumerate(zip(names, xyz), 1):
            # C is a display placeholder, not a chemical element assignment for the bead.
            out.write(f'HETATM{i:5d} {name:>4s} UQ1 F   1    {x:8.3f}{y:8.3f}{z:8.3f}{1:6.2f}{0:6.2f}           C\n')
        out.write('END\n')


def write_gro(path, rows, xyz, rotation, box, overwrite=False):
    atom_lines = []
    for row, point in zip(rows, xyz):
        fields = [f'{x:8.3f}' for x in point / 10]
        if row[44:].strip():
            if len(row.rstrip()) != 68:
                raise ValueError('Unexpected GRO velocity field layout.')
            v = np.array([float(row[i:i + 8]) for i in (44, 52, 60)])
            fields.extend(f'{value:8.4f}' for value in v @ rotation)
        if any(len(field) != 8 for field in fields):
            raise ValueError('Coordinate or velocity is too large for standard GRO output.')
        atom_lines.append(row[:20] + ''.join(fields))
    with Path(path).open('w' if overwrite else 'x') as out:
        out.write('\n'.join(['CG ligand rigid-fitted to SDF', f'{len(rows):5d}', *atom_lines, box]) + '\n')


def align_cg_ligand(sdf, gro, itp, output=None, *, box_gro=None, overwrite=False):
    """Rigidly fit a CG ligand (GRO) onto bead centers derived from an SDF.

    Parameters
    ----------
    sdf, gro, itp : path-like
        Reference 3D V2000 SDF, single-frame CG ligand GRO, and ITP whose
        [ atoms ] comments carry ``atoms: C0, C1, ...`` mappings.
    output : path-like, optional
        ``.pdb`` or ``.gro`` file to write. If None, nothing is written.
    box_gro : path-like, optional
        Single-frame GRO whose box line replaces the ligand's (``.gro`` output only).
    overwrite : bool
        Allow replacing an existing output file (default: raise FileExistsError).

    Returns
    -------
    AlignmentResult
    """
    suffix = None
    if output is not None:
        output = Path(output)
        suffix = output.suffix.lower()
        if suffix not in {'.pdb', '.gro'}:
            raise ValueError('Output must be a .pdb or .gro file.')
    if box_gro is not None and suffix != '.gro':
        raise ValueError('box_gro applies only to .gro output.')

    aa, elements = read_sdf(sdf)
    rows, box = read_gro(gro)
    mobile, target, names = mapped_coords(rows, read_itp(itp), aa, elements)
    aligned, rotation = fit(mobile, target)

    box_from_ligand = suffix == '.gro' and box_gro is None
    if suffix == '.pdb':
        write_pdb(output, aligned, names, overwrite)
    elif suffix == '.gro':
        if box_gro is not None:
            _, box = read_gro(box_gro)
        write_gro(output, rows, aligned, rotation, box, overwrite)

    return AlignmentResult(
        names=names,
        coords=aligned,
        targets=target,
        rotation=rotation,
        distances=np.linalg.norm(aligned - target, axis=1),
        output=output,
        box_from_ligand=box_from_ligand,
    )
