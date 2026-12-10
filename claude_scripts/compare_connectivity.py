#!/usr/bin/env python3
"""
Compare how the conformers of two multi-conformer models are connected.

    python claude_scripts/compare_connectivity.py MODEL.pdb REFERENCE.pdb [--out-dir DIR] [--zoom] [--no-image] [--reuse-solver]
                                                  [--angle-tolerance DEGREES] [--match-radius ANGSTROM]
                                                  [--stretch-size N] [--shift-tolerance ANGSTROM]

Both files must be the same structure: the same residues and atoms, with the same
number of conformers (altlocs) per atom. Waters are removed before comparing.
Needs Phenix on the PATH. Missing REMARK 290 symmetry records are generated from CRYST1.

For every atom, each model conformer is matched to the nearest reference conformer.
Measures/evaluate_tangle.py then finds the bonds that must be reconnected to give the
model the reference's connectivity. Bad connections (the model's conformer bonds that differ) within the
tolerances (--angle-tolerance, --match-radius, --stretch-size, --shift-tolerance) are hidden, each conformer
bond separately; the reference connections are all shown. This script prints and saves a summary table, then uses
pymol_scripts/drawstate.py to draw an image of where the connectivity differs.

Outputs go to output/compare_connectivity/<model>_vs_<reference>/ unless --out-dir is set:
    summary.txt        the table printed at the end
    changed_bonds.csv  one row per shown changed bond
    connections.json   every conformer bond (bad and reference connections) and whether it is shown
    connectivity.png   the image
    connectivity.html  the interactive webpage
"""
import argparse
import csv
import json
import multiprocessing
import os
import pathlib
import re
import sys
from collections import Counter

import numpy as np

REPO_DIR = pathlib.Path(__file__).resolve().parent.parent
sys.path.append(str(REPO_DIR))

# ---------------------------------------------------------------- PDB helpers

def load(path):
    from LinearOptimizer.OrderedAtomLookup import OrderedAtomLookup
    return OrderedAtomLookup(path, waters=False, check_consecutive_resnums=False)


def xyz(d, r, n, a):
    """Coordinates of residue r, atom name n, altloc a, from an OrderedAtomLookup's better_dict."""
    return np.asarray(d[r][n][a].get_coord(), float)


def prepare_copy(in_path, out_path):
    """Copy a PDB file without its waters, giving atoms with a blank altloc the first altloc."""
    from UntangleFunctions import PDB_Atom_Entry
    lookup = load(in_path)
    lookup.output_as_pdb_file(in_path, out_path)
    first_altloc = next(a for a in lookup.protein_altlocs if a != " ")
    with open(out_path) as f:
        lines = f.readlines()
    for i, line in enumerate(lines):
        P = PDB_Atom_Entry(line)
        if (P.valid or P.is_anisou_record) and line[16] == " ":
            lines[i] = P.new_line(new_altloc=first_altloc)
    with open(out_path, "w") as f:
        f.writelines(lines)
    return load(out_path)


def check_same_structure(model, reference):
    """Exit with a clear message if the two lookups can't be compared."""
    problems = []
    m_res, r_res = model.residue_nums, reference.residue_nums
    if len(m_res) != len(r_res):
        problems.append(f"The model has {len(m_res)} residues but the reference has {len(r_res)}.")
    for m, r in zip(m_res, r_res):
        m_name, r_name = model.res_names[m], reference.res_names[r]
        m_atoms, r_atoms = model.better_dict[m], reference.better_dict[r]
        where = f"model {m_name}{m} / reference {r_name}{r}"
        if m_name != r_name:
            problems.append(f"Residue names differ: {where}.")
            continue
        if set(m_atoms) != set(r_atoms):
            only_m, only_r = set(m_atoms) - set(r_atoms), set(r_atoms) - set(m_atoms)
            problems.append(f"Atom names differ at {where}: model-only {sorted(only_m)}, reference-only {sorted(only_r)}.")
            continue
        for name in m_atoms:
            if len(m_atoms[name]) != len(r_atoms[name]):
                problems.append(f"{where} atom {name}: model has {len(m_atoms[name])} altlocs, "
                                f"reference has {len(r_atoms[name])}.")
    if problems:
        shown = problems[:10] + ([f"... and {len(problems) - 10} more"] if len(problems) > 10 else [])
        sys.exit("ERROR: the model and reference must contain the same atoms and altloc counts.\n  "
                 + "\n  ".join(shown))


def conformer_colors(altlocs):
    """
    PyMOL colour for each of these altlocs: confmode's, except red, which is kept for the bad connections.
    The red conformer gets a colour that no other conformer here uses.
    """
    from pymol_scripts.confmode import ALTLOC_COLORS
    spare = next(c for c in ("deepteal", "hotpink", "wheat", "lime") if c not in {ALTLOC_COLORS[a] for a in altlocs})
    return {a: spare if ALTLOC_COLORS[a] == "red" else ALTLOC_COLORS[a] for a in altlocs}


def residue_labels(lookup):
    """
    prepare_pdb() renumbers residues 1, 2, 3, ... in file order (collapsing chains).
    Map those numbers to the lookup's residue labels.
    """
    show_chain = len(set(lookup.chain_dict.values())) > 1
    return {i: (f"{lookup.chain_dict[r]}/" if show_chain else "") + f"{lookup.res_names[r]}{r}"
            for i, r in enumerate(lookup.residue_nums, 1)}


# ---------------------------------------------------------- solver log parsing

def parse_changed_bonds(changed_bonds_file, changed_connections_file):
    """
    One entry per disordered bond whose connectivity differs from the reference.
    ChangedBonds-1.txt lists the model's conformer bonds that are replaced;
    ChangedConnections-1.txt adds how the reference connects them, with Z-scores.
    """
    from LinearOptimizer.Solver_sites_formulation import read_changed_bonds
    bonds = {}
    for bond_id, altlocs, _ in read_changed_bonds(changed_bonds_file):
        atoms = re.findall(r"(\d+)\.([^_\s]+)", bond_id)[-2:]
        bonds[bond_id] = dict(id=bond_id, atoms=[(int(r), n) for r, n in atoms], conformers=sorted(altlocs),
                              active_bonds=[], z_model=None, z_relinked=None)

    block, section = None, None
    with open(changed_connections_file) as f:
        for line in f:
            s = line.strip()
            if s.startswith("*****"):
                block, section = None, None
            elif block is None:
                block = bonds.get(s)  # None for non-bond connections
            elif s in ("Original", "Active"):
                section = s
            elif section and s:
                pair, z = s.split()[0].split(","), float(s.split()[1])
                if section == "Original":
                    block["z_model"] = max(z, block["z_model"] or 0)
                else:
                    block["active_bonds"].append(tuple(pair))
                    block["z_relinked"] = max(z, block["z_relinked"] or 0)
    for b in bonds.values():
        b["active_bonds"].sort()
    return list(bonds.values())


# ------------------------------------------------- tolerances for showing a change

def angle_between(u, v):
    """Angle (degrees) between vectors u and v."""
    return float(np.degrees(np.arccos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1))))


def active_bond_measurer(fmtd_model, swapped_model, fmtd_reference):
    """
    Returns measure(r1, n1, x, r2, n2, y) -> (angles, match_distances, L) for the Active bond X,Y (model atom1 altloc X
    bonded to model atom2 altloc Y, both matched to reference conformer L):
      angles:          (at atom1, at atom2), in the reference's coordinates: the angle between the reference's bond
                       atom1 L - atom2 L and the model's Original bond at that atom, placed on the reference atoms its
                       atoms were matched to. At atom1: atom1 L - atom2 M, M the match of atom2 X. At atom2: likewise
                       with the match of atom1 Y. 0 for a bond that is not changed.
      match_distances: (atom1 X, atom2 Y), the distance to the reference atom it was matched to
      L:               the reference conformer; the reference's own bond is atom1 L - atom2 L
    The model supplies only the labelling: the matched reference conformer is the atom's altloc in the relinked model.
    """
    model, relinked, reference = (load(p).better_dict for p in (fmtd_model, swapped_model, fmtd_reference))

    def matched_label(r, n, a):
        c = xyz(model, r, n, a)
        label = min(relinked[r][n], key=lambda L: np.linalg.norm(xyz(relinked, r, n, L) - c))
        assert np.linalg.norm(xyz(relinked, r, n, label) - c) < 1e-3, f"{r}.{n}.{a} not found in {swapped_model}"
        return label

    def measure(r1, n1, x, r2, n2, y):
        L, L2 = matched_label(r1, n1, x), matched_label(r2, n2, y)
        assert L == L2, f"Active bond {r1}.{n1}.{x}-{r2}.{n2}.{y} is matched to reference conformers {L},{L2}"
        ref1, ref2 = xyz(reference, r1, n1, L), xyz(reference, r2, n2, L)
        original_partner_of_1 = xyz(reference, r2, n2, matched_label(r2, n2, x))  # atom2 X, on its match
        original_partner_of_2 = xyz(reference, r1, n1, matched_label(r1, n1, y))  # atom1 Y, on its match
        angles = (angle_between(ref2 - ref1, original_partner_of_1 - ref1),
                  angle_between(ref1 - ref2, original_partner_of_2 - ref2))
        match_distances = (float(np.linalg.norm(ref1 - xyz(model, r1, n1, x))),
                           float(np.linalg.norm(ref2 - xyz(model, r2, n2, y))))
        return angles, match_distances, L

    return measure


BOND_LINE = re.compile(r"^Bond_(\d+)\.([^.;]+)\.(\w);(\d+)\.([^.;]+)\.(\w)\s")  # a bond in Original/ActiveConnections.txt


def stretch_measurer(bonds, original_connections_file, fmtd_model):
    """
    Stretches: the model's atom conformers (heavy atoms) joined by its unchanged Original bonds.
    Returns measure(r1, n1, x, r2, n2, y) -> ((size, shift) at atom1 X, (size, shift) at atom2 Y) for the Active bond X,Y:
      size:  the number of atoms in the stretch holding that atom conformer (0 for a hydrogen)
      shift: the largest shift in coordinates, over that stretch's label shifts. A label shift is at an Active bond's
             atom in the stretch: in the model, the distance between that atom's altlocs X and Y.
    """
    model = load(fmtd_model).better_dict
    changed = {frozenset([(r1, n1, x), (r2, n2, x)]) for b in bonds for (r1, n1), (r2, n2) in [b["atoms"]]
               for x in b["conformers"]}
    parent = {}

    def find(a):
        parent.setdefault(a, a)
        while parent[a] != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    with open(original_connections_file) as f:
        for line in f:
            m = BOND_LINE.match(line)
            if not m or m.group(2).startswith("H") or m.group(5).startswith("H"):
                continue
            r1, n1, x, r2, n2, y = m.groups()
            a, b = (int(r1), n1, x), (int(r2), n2, y)
            find(a), find(b)
            if frozenset([a, b]) not in changed:
                parent[find(a)] = find(b)
    size = Counter(find(a) for a in list(parent))

    def label_shifts(r1, n1, x, r2, n2, y):
        return (((r1, n1, x), float(np.linalg.norm(xyz(model, r1, n1, x) - xyz(model, r1, n1, y)))),
                ((r2, n2, y), float(np.linalg.norm(xyz(model, r2, n2, x) - xyz(model, r2, n2, y)))))

    shift = Counter()
    for b in bonds:
        (r1, n1), (r2, n2) = b["atoms"]
        for x, y in b["active_bonds"]:
            for atom, d in label_shifts(r1, n1, x, r2, n2, y):
                shift[find(atom)] = max(shift[find(atom)], d)

    def measure(r1, n1, x, r2, n2, y):
        return tuple((size[find(atom)], shift[find(atom)]) for atom, _ in label_shifts(r1, n1, x, r2, n2, y))

    return measure


def measure_changed_bonds(bonds, fmtd_model, swapped_model, fmtd_reference, original_connections_file):
    """
    For each changed bond, add 'angles', 'match_distances' and 'reference_conformers' (L; see active_bond_measurer)
    and 'stretches' (see stretch_measurer), one per Active bond.
    """
    measure = active_bond_measurer(fmtd_model, swapped_model, fmtd_reference)
    measure_stretches = stretch_measurer(bonds, original_connections_file, fmtd_model)
    for b in bonds:
        (r1, n1), (r2, n2) = b["atoms"]
        b["angles"], b["match_distances"], b["reference_conformers"], b["stretches"] = [], [], [], []
        for x, y in b["active_bonds"]:
            angles, match_distances, L = measure(r1, n1, x, r2, n2, y)
            b["angles"].append(angles)
            b["match_distances"].append(match_distances)
            b["reference_conformers"].append(L)
            b["stretches"].append(measure_stretches(r1, n1, x, r2, n2, y))


def original_bond_measures(b):
    """
    Per Original bond X of changed bond b (model atom1 X - atom2 X): (angles, match_distances, stretches), each a
    pair (at atom1 X, at atom2 X), taken from its Active bonds X,_ (at atom1) and _,X (at atom2).
    """
    at_atom1 = {x: i for i, (x, _) in enumerate(b["active_bonds"])}
    at_atom2 = {y: i for i, (_, y) in enumerate(b["active_bonds"])}
    assert set(at_atom1) == set(at_atom2) == set(b["conformers"]), f"{b['id']}: Active bonds don't match its conformers"
    return {x: tuple((b[k][at_atom1[x]][0], b[k][at_atom2[x]][1]) for k in ("angles", "match_distances", "stretches"))
            for x in b["conformers"]}


def apply_tolerances(bonds, angle_tolerance, match_radius, stretch_size, shift_tolerance):
    """
    Decide, for each conformer bond separately, whether it is shown. Adds to each changed bond:
      'bad':             {X: (angles, match_distances, shown)} per Original bond (bad connection) atom1 X - atom2 X
      'reference_shown': [shown] per Active bond (reference connection)
    A conformer bond is hidden if neither atom's angle exceeds angle_tolerance, or if neither atom is within
    match_radius of its matched reference atom, or if the stretch holding one of its atoms has at most stretch_size
    atoms or only label shifts that shift coordinates by less than shift_tolerance.
    """
    hides = lambda size, shift: (stretch_size > 0 and size <= stretch_size) or shift < shift_tolerance
    shown = lambda angles, dists, stretches: (max(angles) > angle_tolerance and min(dists) <= match_radius
                                              and not any(hides(*s) for s in stretches))
    for b in bonds:
        b["bad"] = {x: (angles, dists, shown(angles, dists, stretches))
                    for x, (angles, dists, stretches) in original_bond_measures(b).items()}
        b["reference_shown"] = [shown(*m) for m in zip(b["angles"], b["match_distances"], b["stretches"])]


def shown_part(b):
    """Changed bond b with only its shown bad connections, as its conformers (None if none)."""
    shown = [x for x, (_, _, is_shown) in b["bad"].items() if is_shown]
    if not shown:
        return None
    return dict(b, conformers=shown, original_angles=[b["bad"][x][0] for x in shown],
                original_match_distances=[b["bad"][x][1] for x in shown])


def write_shown_changed_bonds(out_path, shown):
    """One line per shown changed bond: its id and the model altlocs of its shown bad connections."""
    with open(out_path, "w") as f:
        f.write("Shown bad connections | model altlocs\n==============\n")
        f.writelines(f"{b['id']} | {''.join(b['conformers'])}\n" for b in shown)


def ranges(numbers):
    """[1,2,3,7,9,10] -> [(1,3),(7,7),(9,10)]"""
    out = []
    for n in sorted(set(numbers)):
        if out and n == out[-1][1] + 1:
            out[-1][1] = n
        else:
            out.append([n, n])
    return [tuple(r) for r in out]


def format_table(header, rows):
    widths = [max(len(str(x)) for x in col) for col in zip(header, *rows)]
    line = lambda r: "  ".join(str(x).ljust(w) for x, w in zip(r, widths)).rstrip()
    return "\n".join([line(header), line(["-" * w for w in widths])] + [line(r) for r in rows])


# ---------------------------------------------------------------------- main

def result_paths(model_path, reference_path, out_dir=None):
    """Paths of everything a comparison of these two files reads or writes."""
    from UntangleFunctions import UNTANGLER_WORKING_DIRECTORY, get_out_path
    from Measures.evaluate_tangle import get_tangled_bonds_path
    m_handle = os.path.basename(model_path)[:-4]
    r_handle = os.path.basename(reference_path)[:-4]
    out_dir = out_dir or os.path.join(UNTANGLER_WORKING_DIRECTORY, "output", "compare_connectivity",
                                      f"{m_handle}_vs_{r_handle}")
    handle = f"{m_handle}_nowater"  # the water-free copy's handle, used by evaluate_tangle for its outputs
    log_dir = os.path.join(UNTANGLER_WORKING_DIRECTORY, "output", "linear_optimizer_logs", f"cheat_{handle}")
    return dict(
        out_dir=out_dir,
        model=os.path.join(out_dir, f"{handle}.pdb"),
        reference=os.path.join(out_dir, f"{r_handle}_nowater_ref.pdb"),
        fmtd_model=get_out_path(handle, "fmtd"),
        fmtd_reference=get_out_path(f"{r_handle}_nowater_ref", "fmtd"),
        log_dir=log_dir,
        changed_bonds=os.path.join(log_dir, "ChangedBonds-1.txt"),
        changed_connections=os.path.join(log_dir, "ChangedConnections-1.txt"),
        original_connections=os.path.join(log_dir, "OriginalConnections.txt"),
        swapped_model=os.path.join(UNTANGLER_WORKING_DIRECTORY, "output", f"cheat_{handle}.pdb"),
        tangled_bonds=get_tangled_bonds_path(handle),
        changed_bonds_shown=os.path.join(out_dir, "ChangedBonds_shown.txt"),    # without the hidden changes
        tangled_bonds_shown=os.path.join(out_dir, "tangled_bonds_shown.pdb"),   # likewise
        summary=os.path.join(out_dir, "summary.txt"),
        csv=os.path.join(out_dir, "changed_bonds.csv"),
        connections=os.path.join(out_dir, "connections.json"),  # every conformer bond and whether it is shown
        image=os.path.join(out_dir, "connectivity.png"),
        webpage=os.path.join(out_dir, "connectivity.html"),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("model", help="multi-conformer model (PDB format)")
    parser.add_argument("reference", help="multi-conformer reference model of the same structure (PDB format)")
    parser.add_argument("--out-dir", help="where to write the summary and image")
    parser.add_argument("--zoom", action="store_true", help="zoom the image on the differences instead of the whole model")
    parser.add_argument("--no-image", action="store_true", help="skip the PyMOL image")
    parser.add_argument("--reuse-solver", action="store_true",
                        help="don't run evaluate_tangle: reuse its results from an earlier run of the same two files "
                             "(e.g. to try other tolerances). Don't use it if either file has changed since")
    parser.add_argument("--angle-tolerance", type=float, default=0, metavar="DEGREES",
                        help="hide a bad connection (a model conformer bond that differs from the reference) if neither "
                             "of its atoms' angles between the reference's bond and the bad connection (both in the "
                             "reference's coordinates) exceeds this (default 0: hide none). Reference connections are "
                             "filtered the same way only on the webpage, when its checkbox is ticked")
    parser.add_argument("--match-radius", type=float, default=0.5, metavar="ANGSTROM",
                        help="hide a bad connection if neither of its atoms is within this distance of the reference "
                             "atom it was matched to (default 0.5)")
    parser.add_argument("--stretch-size", type=int, default=3, metavar="N",
                        help="hide a bad connection if the stretch holding one of its atoms (stretch: the model's atom "
                             "conformers, heavy atoms only, joined by its unchanged bonds) has at most N atoms "
                             "(default 3; 0: off)")
    parser.add_argument("--shift-tolerance", type=float, default=0.1, metavar="ANGSTROM",
                        help="also hide it if that stretch's label shifts all shift coordinates by less than this "
                             "(default 0.1; 0: off). A label shift's shift in coordinates: at the stretch's atom of a "
                             "reference connection X,Y, the distance in the model between its altlocs X and Y")
    args = parser.parse_args()

    for path in (args.model, args.reference):
        if not os.path.isfile(path) or not path.endswith(".pdb"):
            sys.exit(f"ERROR: {path} is not a .pdb file")

    # The untangler's worker pool needs "fork" (the default only on Linux before Python 3.14).
    try:
        multiprocessing.set_start_method("fork")
    except (RuntimeError, ValueError):
        pass

    from Measures.evaluate_tangle import evaluate_tangle, write_to_b_factors

    paths = result_paths(args.model, args.reference, args.out_dir)
    out_dir = paths["out_dir"]
    os.makedirs(out_dir, exist_ok=True)

    # Waters are not considered: compare water-free copies.
    model, reference = paths["model"], paths["reference"]
    for src, dst in ((args.model, model), (args.reference, reference)):
        if os.path.abspath(src) == os.path.abspath(dst):
            sys.exit(f"ERROR: please rename {src}; its name clashes with this script's working copy")
    model_lookup = prepare_copy(args.model, model)
    ref_lookup = prepare_copy(args.reference, reference)
    check_same_structure(model_lookup, ref_lookup)

    if args.reuse_solver:
        needed = ("changed_bonds", "changed_connections", "original_connections", "swapped_model", "fmtd_model",
                  "fmtd_reference")
        missing = [paths[k] for k in needed if not os.path.exists(paths[k])]
        if missing:
            sys.exit("ERROR: --reuse-solver needs the outputs of an earlier run; missing:\n  " + "\n  ".join(missing))
        print(f"Reusing the solver's results in {paths['log_dir']}", flush=True)
        n_bonds_differ = None
    else:
        print("=" * 80)
        print(f"Running evaluate_tangle on {model}\n  against {reference}")
        print("=" * 80, flush=True)
        n_bonds_differ, _ = evaluate_tangle(model, reference)

    log_dir, swapped_model = paths["log_dir"], paths["swapped_model"]

    all_bonds = parse_changed_bonds(paths["changed_bonds"], paths["changed_connections"])
    if n_bonds_differ is None:
        n_bonds_differ = sum(len(b["conformers"]) for b in all_bonds)
    assert sum(len(b["conformers"]) for b in all_bonds) == n_bonds_differ, "ChangedBonds-1.txt disagrees with evaluate_tangle"

    # ---- hide changes within the tolerances
    measure_changed_bonds(all_bonds, paths["fmtd_model"], swapped_model, paths["fmtd_reference"],
                          paths["original_connections"])
    apply_tolerances(all_bonds, args.angle_tolerance, args.match_radius, args.stretch_size, args.shift_tolerance)
    bonds = [p for p in map(shown_part, all_bonds) if p is not None]
    write_shown_changed_bonds(paths["changed_bonds_shown"], bonds)
    write_to_b_factors(paths["fmtd_model"], [f"{r}.{n}.{x}" for b in bonds for r, n in b["atoms"] for x in b["conformers"]],
                       paths["tangled_bonds_shown"])
    n_conformer_bonds_shown = sum(len(b["conformers"]) for b in bonds)

    # ---- summary table
    m_labels = residue_labels(model_lookup)
    r_labels = residue_labels(ref_lookup)

    def res(labels, r):
        return labels.get(r, f"#{r}")

    def bond_name(labels, atoms):
        (r1, n1), (r2, n2) = atoms
        return f"{res(labels, r1)} {n1}-{n2}" if r1 == r2 else f"{res(labels, r1)} {n1} - {res(labels, r2)} {n2}"

    fmt_z = lambda z: "-" if z is None else f"{z:.2f}"
    rows, csv_rows = [], []
    for i, b in enumerate(bonds, 1):
        active = " ".join(f"{x},{y}" for x, y in b["active_bonds"]) or "-"
        max_angle = f"{max(max(a) for a in b['original_angles']):.1f}"
        min_match = f"{min(min(d) for d in b['original_match_distances']):.2f}"
        row = [i, bond_name(m_labels, b["atoms"]), bond_name(r_labels, b["atoms"]),
               "".join(b["conformers"]), active, f"{fmt_z(b['z_model'])} -> {fmt_z(b['z_relinked'])}",
               max_angle, min_match]
        rows.append(row)
        csv_rows.append(row[:5] + [fmt_z(b["z_model"]), fmt_z(b["z_relinked"]), max_angle, min_match])

    all_confs = sorted(model_lookup.protein_altlocs)
    per_conf = {c: sum(c in b["conformers"] for b in bonds) for c in all_confs}
    res_ranges = ranges(r for b in bonds for r, _ in b["atoms"])
    res_range = lambda lo, hi: res(m_labels, lo) if lo == hi else f"{res(m_labels, lo)}-{res(m_labels, hi)}"

    summary = "\n".join([
        "CONNECTIVITY COMPARISON (waters ignored)",
        f"  Model:      {args.model}",
        f"  Reference:  {args.reference}",
        "",
        f"  Conformers:                        {' '.join(all_confs)}",
        f"  Conformer bonds that differ:       {n_bonds_differ} ({n_conformer_bonds_shown} shown)",
        f"  Changed bonds:                     {len(all_bonds)}",
        f"  Hidden (angle tolerance {args.angle_tolerance:g} deg, match radius {args.match_radius:g} A,",
        f"          stretch size {args.stretch_size}, shift tolerance {args.shift_tolerance:g} A): "
        f"{len(all_bonds) - len(bonds)}",
        f"  Shown:                             {len(bonds)}",
        "  (everything below is for the shown changed bonds only)",
        f"  Residues involved:                 {len({r for b in bonds for r, _ in b['atoms']})}",
        f"  Differing bonds per conformer:     {'  '.join(f'{c}:{n}' for c, n in per_conf.items())}",
        f"  Residue ranges (model numbering):  {', '.join(res_range(lo, hi) for lo, hi in res_ranges) or 'none'}",
        "",
        "  'Bad connections': model conformers whose bond here differs from the reference (shown ones only).",
        "  'Reference connections': X,Y means the reference bonds model conformer X of the first atom",
        "  to model conformer Y of the second atom (all of them; these are not filtered).",
        "  'Bond Z': worst bond-length Z-score of the bad connections -> of the reference connections,",
        "  both measured on the model's coordinates.",
        "  'Max angle': largest angle (deg) at an atom between the reference's bond and the bad",
        "  connection, both in the reference's coordinates.",
        "  'Min match': smallest distance (A) from an atom to the reference atom it was matched to.",
        "",
        format_table(["#", "Bond (model numbering)", "Bond (reference numbering)", "Bad connections",
                      "Reference connections", "Bond Z", "Max angle", "Min match"], rows)
        if rows else "  No changed bonds to show.",
    ])

    with open(paths["summary"], "w") as f:
        f.write(summary + "\n")
    with open(paths["csv"], "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["#", "bond_model_numbering", "bond_reference_numbering", "bad_connections",
                    "reference_connections", "bond_z_model", "bond_z_relinked", "max_angle_deg", "min_match_distance_A"])
        w.writerows(csv_rows)
    with open(paths["connections"], "w") as f:  # for the webpage, which can show the hidden conformer bonds too
        json.dump(dict(
            tolerances=dict(angle_tolerance=args.angle_tolerance, match_radius=args.match_radius,
                            stretch_size=args.stretch_size, shift_tolerance=args.shift_tolerance),
            changed_bonds=[dict(
                atoms=b["atoms"], bond_model=bond_name(m_labels, b["atoms"]), bond_reference=bond_name(r_labels, b["atoms"]),
                bond_z=f"{fmt_z(b['z_model'])} -> {fmt_z(b['z_relinked'])}",
                bad=[dict(conformer=x, max_angle=max(a), min_match=min(d), shown=s) for x, (a, d, s) in b["bad"].items()],
                reference=[dict(pair=[x, y], conformer=L, shown=s)  # drawn as the reference's bond atom1 L - atom2 L
                           for (x, y), L, s in zip(b["active_bonds"], b["reference_conformers"], b["reference_shown"])],
            ) for b in all_bonds]), f)

    # ---- image
    image = None
    if not args.no_image:
        from pymol_scripts.drawstate import drawstate
        image = paths["image"]
        drawstate(
            swapped_model,                 # model coordinates, relabelled to the reference's conformers
            image,
            bad_bonds=paths["tangled_bonds_shown"],              # red: the shown bad connections
            reference_pdb=paths["fmtd_reference"],               # white: all the reference connections, as the
            reference_bonds=[tuple(f"resi {r} and name {n} and alt {L}" for r, n in b["atoms"])   # reference's own bonds
                             for b in all_bonds for L in b["reference_conformers"]],
            altloc_colors=conformer_colors([a for a in all_confs if a.strip()]),  # no red conformer
            auto_focus=args.zoom,
            save_to_most_recent_image_path=False,
        )
        from connectivity_webpage import write_webpage
        write_webpage(args.model, args.reference, args.out_dir)

    print("\n" + summary + "\n")
    print(f"Summary:        {paths['summary']}")
    print(f"Table (CSV):    {paths['csv']}")
    if image:
        print(f"Webpage:        {paths['webpage']}")
        print(f"Image:          {image}")
        print("                lines = model coordinates connected as in the reference (coloured by reference conformer)")
        print("                red = the shown bad connections, white = all the reference connections (the reference's")
        print("                own bonds, in the reference's coordinates)")
    print(f"Solver logs:    {log_dir}")
    print(f"Relinked model: {swapped_model}")


if __name__ == "__main__":
    main()
