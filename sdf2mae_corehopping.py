#!/usr/bin/env python3
"""Convert an SDF molecule to a Maestro core-hopping template.

Example:
    python sdf_to_core_hopping_template.py sample.sdf sample_template.mae \
        -bond 26,28 -bond 22,2

Each -bond is directed: CORE,RETAINED.  The bond is cut, the connected
fragment containing CORE is replaced, and the fragment containing RETAINED
is kept.  Atom numbers are 1-based and refer to the atom order in the SDF.
"""

from __future__ import annotations

import argparse
import sys
from collections import deque
from pathlib import Path

from rdkit import Chem


def parse_bond(text: str) -> tuple[int, int]:
    parts = text.replace(",", " ").split()
    if len(parts) != 2:
        raise argparse.ArgumentTypeError(
            f"Invalid -bond {text!r}; expected CORE,RETAINED, for example 26,28"
        )
    try:
        core_atom, retained_atom = (int(x) for x in parts)
    except ValueError as exc:
        raise argparse.ArgumentTypeError(
            f"Invalid -bond {text!r}; atom numbers must be integers"
        ) from exc
    if core_atom < 1 or retained_atom < 1:
        raise argparse.ArgumentTypeError("Atom numbers are 1-based and must be >= 1")
    if core_atom == retained_atom:
        raise argparse.ArgumentTypeError("The two atoms in a cut bond must differ")
    return core_atom, retained_atom


def compact_ranges(atom_numbers: set[int]) -> str:
    """Return e.g. {22,23,24,35} -> '22-24,35'."""
    nums = sorted(atom_numbers)
    if not nums:
        return ""
    ranges: list[str] = []
    start = prev = nums[0]
    for n in nums[1:]:
        if n == prev + 1:
            prev = n
            continue
        ranges.append(str(start) if start == prev else f"{start}-{prev}")
        start = prev = n
    ranges.append(str(start) if start == prev else f"{start}-{prev}")
    return ",".join(ranges)


def connected_component(adjacency: list[set[int]], start: int) -> set[int]:
    seen = {start}
    queue = deque([start])
    while queue:
        atom = queue.popleft()
        for neighbor in adjacency[atom]:
            if neighbor not in seen:
                seen.add(neighbor)
                queue.append(neighbor)
    return seen


def derive_core_and_attachments(
    mol: Chem.Mol, cuts: list[tuple[int, int]]
) -> tuple[set[int], set[int], list[tuple[int, int]]]:
    """Derive 1-based core/retained atom sets and directed attachments."""
    n_atoms = mol.GetNumAtoms()
    for core_atom, retained_atom in cuts:
        if max(core_atom, retained_atom) > n_atoms:
            raise ValueError(
                f"Atom number {max(core_atom, retained_atom)} exceeds the "
                f"molecule's atom count ({n_atoms})"
            )
        bond = mol.GetBondBetweenAtoms(core_atom - 1, retained_atom - 1)
        if bond is None:
            raise ValueError(
                f"No bond between atoms {core_atom} and {retained_atom} in the SDF"
            )

    cut_pairs = {
        (min(core - 1, retained - 1), max(core - 1, retained - 1))
        for core, retained in cuts
    }
    if len(cut_pairs) != len(cuts):
        raise ValueError("The same bond was specified more than once")

    adjacency = [set() for _ in range(n_atoms)]
    for bond in mol.GetBonds():
        i, j = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if (min(i, j), max(i, j)) in cut_pairs:
            continue
        adjacency[i].add(j)
        adjacency[j].add(i)

    core_components = {
        frozenset(connected_component(adjacency, core - 1)) for core, _ in cuts
    }
    if len(core_components) != 1:
        raise ValueError(
            "The core-side atoms do not form one connected fragment after "
            "cutting the specified bonds"
        )
    core_atoms = set(next(iter(core_components)))

    retained_endpoints = {retained - 1 for _, retained in cuts}
    bad_retained = sorted(i + 1 for i in retained_endpoints if i in core_atoms)
    if bad_retained:
        raise ValueError(
            "A retained-side atom lies in the core fragment: "
            f"{bad_retained}. Check the direction of -bond arguments"
        )

    core_atoms_1based = {i + 1 for i in core_atoms}
    retained_atoms = set(range(1, n_atoms + 1)) - core_atoms_1based
    if not retained_atoms:
        raise ValueError("The retained fragment is empty")
    if not any(mol.GetAtomWithIdx(i).GetAtomicNum() > 1 for i in core_atoms):
        raise ValueError("The core fragment contains no heavy atoms")

    return core_atoms_1based, retained_atoms, cuts


def mae_text(value: object) -> str:
    """Format a scalar for a Maestro property/atom/bond block."""
    text = str(value)
    if not text:
        return '""'
    if any(ch.isspace() for ch in text) or '"' in text:
        return '"' + text.replace("\\", "\\\\").replace('"', '\\"') + '"'
    return text


def write_mae(
    mol: Chem.Mol,
    output_path: Path,
    title: str,
    core_atoms: set[int],
    attachments: list[tuple[int, int]],
) -> None:
    conf = mol.GetConformer()
    n_atoms = mol.GetNumAtoms()
    core_asl = f"at.n {compact_ranges(core_atoms)}"

    props = [
        "s_m_title",
        "i_m_ct_stereo_status",
        "i_m_ct_enhanced_stereo_status",
        "i_m_stars",
        "s_m_entry_id",
        "s_m_entry_name",
        "s_core_hop_asl",
        "i_m_ct_format",
    ]
    values = [
        mae_text(title),
        "1",
        "0",
        "0",
        "1",
        mae_text(title),
        mae_text(core_asl),
        "2",
    ]

    lines = [
        "{ ",
        " s_m_m2io_version",
        " :::",
        " 2.0.0 ",
        "} ",
        "",
        "f_m_ct { ",
    ]
    lines.extend(f" {prop}" for prop in props)
    lines.append(" :::")
    lines.extend(f" {value} " for value in values)

    atom_columns = [
        "r_m_x_coord",
        "r_m_y_coord",
        "r_m_z_coord",
        "i_m_residue_number",
        "i_m_atomic_number",
        "i_m_formal_charge",
        "s_m_atom_name",
        "b_cg_iscore",
        "i_cg_enum",
        "i_sd_original_parity",
    ]
    lines.append(f" m_atom[{n_atoms}] {{ ")
    lines.append("  # First column is atom index #")
    lines.extend(f"  {column}" for column in atom_columns)
    lines.append("  :::")
    for atom in mol.GetAtoms():
        idx = atom.GetIdx() + 1
        pos = conf.GetAtomPosition(atom.GetIdx())
        parity = atom.GetProp("molParity") if atom.HasProp("molParity") else "<>"
        atom_name = f"{atom.GetSymbol()}{idx}"
        fields = [
            idx,
            f"{pos.x:.6f}",
            f"{pos.y:.6f}",
            f"{pos.z:.6f}",
            900,
            atom.GetAtomicNum(),
            atom.GetFormalCharge(),
            atom_name,
            1 if idx in core_atoms else 0,
            0,
            parity,
        ]
        lines.append("  " + " ".join(str(x) for x in fields))
    lines.append("  :::")
    lines.append(" } ")

    # Kekulize a copy so aromatic bonds have explicit single/double orders.
    bond_mol = Chem.Mol(mol)
    try:
        Chem.Kekulize(bond_mol, clearAromaticFlags=True)
    except Exception:
        pass

    lines.append(f" m_bond[{mol.GetNumBonds()}] {{ ")
    lines.append("  # First column is bond index #")
    for column in [
        "i_m_from",
        "i_m_to",
        "i_m_order",
        "i_m_from_rep",
        "i_m_to_rep",
        "b_m_thin_bond",
    ]:
        lines.append(f"  {column}")
    lines.append("  :::")
    for bond in bond_mol.GetBonds():
        if bond.GetBondType() == Chem.BondType.AROMATIC:
            order = 1
        else:
            order = int(round(bond.GetBondTypeAsDouble()))
            if order not in (1, 2, 3):
                order = 1
        lines.append(
            f"  {bond.GetIdx() + 1} {bond.GetBeginAtomIdx() + 1} "
            f"{bond.GetEndAtomIdx() + 1} {order} 2 2 1"
        )
    lines.append("  :::")
    lines.append(" } ")

    lines.append(f" m_attachment[{len(attachments)}] {{ ")
    for column in [
        "i_m_atom1",
        "i_m_atom2",
        "i_m_num_reagents",
        "i_cgch_minlinker",
        "i_cgch_maxlinker",
        "i_m_ap_atnum",
        "i_m_ap_numbonds",
        "i_m_ap_fcharge",
        "s_m_attachment_name",
        "s_m_reagent_path",
        "s_m_functional_group",
    ]:
        lines.append(f"  {column}")
    lines.append("  :::")
    for i, (core_atom, retained_atom) in enumerate(attachments, start=1):
        lines.append(
            f'  {i} {core_atom} {retained_atom} 0 0 0 999 999 999 '
            f'"Attachment {i}" "" "" '
        )
    lines.append("  :::")
    lines.append(" } ")
    lines.append("} ")
    lines.append("")

    output_path.write_text("\n".join(lines), encoding="utf-8", newline="\n")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Convert SDF to a Maestro core-hopping template using RDKit"
    )
    parser.add_argument("sdf", type=Path, help="Input SDF file (first record)")
    parser.add_argument("output", type=Path, help="Output .mae file")
    parser.add_argument(
        "-bond",
        "--bond",
        dest="bonds",
        action="append",
        required=True,
        type=parse_bond,
        metavar="CORE,RETAINED",
        help="Directed cut bond; repeatable. Example: -bond 26,28 -bond 22,2",
    )
    parser.add_argument(
        "--title",
        default=None,
        help="Maestro structure title (default: SDF title or file stem)",
    )
    args = parser.parse_args()

    if args.sdf.resolve() == args.output.resolve():
        print("ERROR: output path must differ from the input SDF", file=sys.stderr)
        return 1

    mol = Chem.MolFromMolFile(str(args.sdf), sanitize=True, removeHs=False)
    if mol is None:
        print(f"ERROR: RDKit could not read {args.sdf}", file=sys.stderr)
        return 1
    if mol.GetNumAtoms() == 0:
        print("ERROR: the input molecule has no atoms", file=sys.stderr)
        return 1
    if mol.GetNumConformers() == 0 or not mol.GetConformer().Is3D():
        print("ERROR: a 3D SDF conformer is required", file=sys.stderr)
        return 1

    try:
        core_atoms, retained_atoms, attachments = derive_core_and_attachments(
            mol, args.bonds
        )
    except ValueError as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    title = args.title
    if title is None:
        title = mol.GetProp("_Name") if mol.HasProp("_Name") else ""
    if not title.strip():
        title = args.sdf.stem

    write_mae(mol, args.output, title, core_atoms, attachments)

    core_heavy = {
        i for i in core_atoms if mol.GetAtomWithIdx(i - 1).GetAtomicNum() > 1
    }
    print(f"Wrote {args.output}")
    print(f"Core atoms:     {compact_ranges(core_atoms)} ({len(core_atoms)} atoms)")
    print(f"Core heavy:     {compact_ranges(core_heavy)} ({len(core_heavy)} atoms)")
    print(f"Retained atoms: {len(retained_atoms)} atoms")
    print(
        "Attachments:   "
        + ", ".join(f"{core}->{retained}" for core, retained in attachments)
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
