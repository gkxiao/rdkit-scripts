#!/usr/bin/env python3
"""Build a Maestro Core Hopping template from a ligand .mae/.maegz or .sdf file.

Two input modes:

1. Full GUI-exported MAE (m_atom carries i_m_mmod_type, i_m_color,
   b_cg_iscore): the original MAE blocks are preserved verbatim and only the
   Core Hopping definitions are patched in (CT properties, b_cg_iscore atom
   flags, m_attachment, m_pharma_required).

2. Lean MAE or SDF (missing MMOD/color/b_cg_iscore columns): the structure is
   normalized to the Maestro-accepted representation used by Core Hopping
   templates -- MMOD atom typing, atom colors/names, b_cg_iscore flags, and a
   bidirectional m_bond[2*N] block with i_m_from_rep / b_m_thin_bond -- before
   the definitions are written.  RDKit is used to read SDF/MAE; its MaeWriter
   is deliberately never used because it emits the rejected single-direction
   bond representation and drops MMOD/color columns.

Example (lean MAE or SDF input; GUI-exported MAE works identically):
    python rdkit_make_mae_template.py summary/sample.sdf sample_template.mae \
        -bond 13,12 -bond 18,19 \
        -pharm 4,HBA,C -pharm 14,HBA,C -pharm 24,HBA,O \
        --important-pharma 1

Each -bond is directed: CORE,RETAINED.  The bond is cut, the connected
fragment containing CORE becomes the replacement core, and the fragment
containing RETAINED is kept.  Atom numbers are 1-based and follow the input
SDF/MAE atom order.

Each -pharm is INDEX,TYPE,IMPORTANT, where INDEX is the 1-based atom index,
TYPE is HBA (hydrogen-bond acceptor) or HBD (hydrogen-bond donor), and
IMPORTANT is C (critical, red) or O (optional, blue).  It populates the
m_pharma_required block.  CT i_m_important_pharma (the number of optional
matches required by the GUI) defaults to 0 and can be set with
--important-pharma.
"""

from __future__ import annotations

import argparse
import gzip
import re
import sys
from collections import deque
from pathlib import Path

from rdkit import Chem

INPUT_SUFFIXES = (".mae", ".maegz", ".gz", ".sdf", ".sdf.gz")

# MMOD atom types produced by Maestro for SDF-derived Core Hopping templates.
MMOD_BY_Z = {1: 48, 6: 14, 7: 40, 9: 56}
MMOD_COLOR = 19
MMOD_RGB = "E11EE1"


def parse_bond(text: str) -> tuple[int, int]:
    parts = text.replace(",", " ").split()
    if len(parts) != 2:
        raise argparse.ArgumentTypeError(
            f"Invalid -bond {text!r}; expected CORE,RETAINED, for example 13,12"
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


def parse_pharm(text: str) -> tuple[int, int, int]:
    """Parse INDEX,TYPE,IMPORTANT into (1-based index, i_m_donor, i_m_required)."""
    parts = text.replace(",", " ").split()
    if len(parts) != 3:
        raise argparse.ArgumentTypeError(
            f"Invalid -pharm {text!r}; expected INDEX,TYPE,IMPORTANT, "
            "for example 14,HBA,C"
        )
    try:
        atom_index = int(parts[0])
    except ValueError as exc:
        raise argparse.ArgumentTypeError(
            f"Invalid -pharm {text!r}; atom index must be an integer"
        ) from exc
    if atom_index < 1:
        raise argparse.ArgumentTypeError(
            "-pharm atom index is 1-based and must be >= 1"
        )
    pharm_type = parts[1].upper()
    important = parts[2].upper()
    if pharm_type not in ("HBA", "HBD"):
        raise argparse.ArgumentTypeError(
            f"Invalid -pharm type {parts[1]!r}; expected HBA or HBD"
        )
    if important not in ("C", "O"):
        raise argparse.ArgumentTypeError(
            f"Invalid -pharm importance {parts[2]!r}; expected C (critical) or O (optional)"
        )
    donor = 1 if pharm_type == "HBD" else 0
    required = 1 if important == "C" else 0
    return atom_index, donor, required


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


def mae_text(value: object) -> str:
    """Format a scalar for a Maestro CT property."""
    text = str(value)
    if not text:
        return '""'
    if any(ch.isspace() for ch in text) or '"' in text:
        return '"' + text.replace("\\", "\\\\").replace('"', '\\"') + '"'
    return text


TOKEN_RE = re.compile(r'"[^"]*"|\S+')


def tokens(line: str) -> list[str]:
    return TOKEN_RE.findall(line)


def replace_token(line: str, token_idx: int, new_value: str) -> str:
    """Replace one whitespace-delimited token while preserving surrounding spacing."""
    spans = [(m.start(), m.end()) for m in TOKEN_RE.finditer(line)]
    if token_idx >= len(spans):
        raise ValueError(f"Token index {token_idx} out of range in line {line!r}")
    start, end = spans[token_idx]
    return line[:start] + new_value + line[end:]


def read_text(path: Path) -> str:
    if path.suffix.lower() in (".maegz", ".gz"):
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            return fh.read()
    return path.read_text(encoding="utf-8", errors="replace")


def iter_blocks(lines: list[str]):
    """Yield (start, end, block_name, columns, rows) for every m_*[...] block."""
    i = 0
    while i < len(lines):
        match = re.match(r"^\s*(m_\w+\[\d+\])\s*\{", lines[i])
        if not match:
            i += 1
            continue
        block_name = match.group(1)
        j = i + 1
        cols: list[str] = []
        while j < len(lines) and lines[j].strip() != ":::":
            text = lines[j].strip()
            if text and not text.startswith("#"):
                cols.append(text)
            j += 1
        if j >= len(lines):
            raise ValueError(f"Unterminated header in block {block_name}")
        j += 1
        rows: list[list[str]] = []
        while j < len(lines) and lines[j].strip() != ":::":
            rows.append(tokens(lines[j]))
            j += 1
        if j >= len(lines):
            raise ValueError(f"Unterminated data in block {block_name}")
        k = j + 1
        while k < len(lines) and "}" not in lines[k]:
            k += 1
        if k >= len(lines):
            raise ValueError(f"Missing closing brace for block {block_name}")
        yield i, k, block_name, cols, rows
        i = k + 1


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
    n_atoms: int, adjacency: list[set[int]], cuts: list[tuple[int, int]]
) -> tuple[set[int], list[tuple[int, int]]]:
    """Derive 1-based core atom set and directed attachments from cut bonds."""
    bond_sets = {
        frozenset((min(core - 1, retained - 1), max(core - 1, retained - 1)))
        for core, retained in cuts
    }
    for core_atom, retained_atom in cuts:
        if max(core_atom, retained_atom) > n_atoms:
            raise ValueError(
                f"Atom number {max(core_atom, retained_atom)} exceeds the "
                f"molecule's atom count ({n_atoms})"
            )
        if retained_atom - 1 not in adjacency[core_atom - 1]:
            raise ValueError(
                f"No bond between atoms {core_atom} and {retained_atom} in the input"
            )
    if len(bond_sets) != len(cuts):
        raise ValueError("The same bond was specified more than once")

    trimmed = [set(adj) for adj in adjacency]
    for pair in bond_sets:
        a, b = tuple(pair)
        trimmed[a].discard(b)
        trimmed[b].discard(a)

    core_components = {
        frozenset(connected_component(trimmed, core - 1)) for core, _ in cuts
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
    return core_atoms_1based, cuts


def make_block(block_name: str, columns: list[str], rows: list[list[object]]) -> list[str]:
    lines = [f" {block_name} {{ "]
    lines.extend(f"  {column}" for column in columns)
    lines.append("  :::")
    for i, values in enumerate(rows, start=1):
        lines.append("  " + " ".join(str(v) for v in [i, *values]))
    lines.append("  :::")
    lines.append(" } ")
    return lines


def make_definition_blocks(
    core_atoms: set[int],
    attachments: list[tuple[int, int]],
    pharma: list[tuple[int, int, int]],
) -> list[str]:
    attachment_block = make_block(
        f"m_attachment[{len(attachments)}]",
        [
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
        ],
        [
            [core, retained, 0, 0, 0, 999, 999, 999,
             mae_text(f"Attachment {i}"), '""', '""']
            for i, (core, retained) in enumerate(attachments, start=1)
        ],
    )
    pharma_block = make_block(
        f"m_pharma_required[{len(pharma)}]",
        ["i_m_atom", "i_m_donor", "i_m_required"],
        [[atom_index, donor, required] for atom_index, donor, required in pharma],
    ) if pharma else []
    return attachment_block + pharma_block


def parse_sdf_structure(path: Path) -> tuple[str, list[dict], list[tuple[int, int, int]], dict]:
    """Read the first SDF record with RDKit into atoms/bonds in 1-based order."""
    text = read_text(path)
    mol = Chem.MolFromMolBlock(text, sanitize=True, removeHs=False)
    if mol is None:
        raise ValueError("RDKit could not parse the input SDF")
    if mol.GetNumConformers() == 0:
        raise ValueError("Input SDF has no 3D coordinates")
    mol = Chem.Mol(mol)
    try:
        Chem.Kekulize(mol, clearAromaticFlags=True)
    except Exception:
        pass
    conf = mol.GetConformer()
    atoms: list[dict] = []
    for atom in mol.GetAtoms():
        pos = conf.GetAtomPosition(atom.GetIdx())
        atoms.append({
            "z": atom.GetAtomicNum(),
            "x": pos.x, "y": pos.y, "zc": pos.z,
            "resnum": 900,
            "mmod": None,
        })
    bonds: list[tuple[int, int, int]] = []
    for bond in mol.GetBonds():
        order = int(round(bond.GetBondTypeAsDouble()))
        if order not in (1, 2, 3):
            order = 1
        bonds.append((bond.GetBeginAtomIdx() + 1, bond.GetEndAtomIdx() + 1, order))
    ct_props: dict[str, str] = {}
    for match in re.finditer(r"^>\s*<(\w+)>\s*\(.*?\)\s*\n(.*?)\n\s*$", text, re.M | re.S):
        ct_props[match.group(1)] = match.group(2).strip()
    title = mol.GetProp("_Name") if mol.HasProp("_Name") else path.stem
    return title.strip(), atoms, bonds, ct_props


def parse_mae_structure(text: str) -> tuple[str, list[dict], list[tuple[int, int, int]], dict, bool]:
    """Parse the first f_m_ct of an MAE; report whether it is already ready."""
    lines = text.splitlines()
    ct_start = next(
        (i for i, line in enumerate(lines) if re.match(r"^\s*f_m_ct\s*\{", line)),
        None,
    )
    if ct_start is None:
        raise ValueError("No f_m_ct block found in the MAE")
    sep = next(
        (i for i in range(ct_start + 1, len(lines)) if lines[i].strip() == ":::"),
        None,
    )
    if sep is None:
        raise ValueError("No property separator found in f_m_ct")
    ct_names = [line.strip() for line in lines[ct_start + 1 : sep]]
    ct_values = [line.strip() for line in lines[sep + 1 : sep + 1 + len(ct_names)]]
    ct_props = dict(zip(ct_names, ct_values))
    body = lines[sep + 1 + len(ct_names) :]

    blocks: dict[str, tuple[list[str], list[list[str]]]] = {}
    for _, _, block_name, cols, rows in iter_blocks(body):
        blocks[block_name] = (cols, rows)
    atom_block = next(((k, v) for k, v in blocks.items() if k.startswith("m_atom[")), None)
    bond_block = next(((k, v) for k, v in blocks.items() if k.startswith("m_bond[")), None)
    if atom_block is None or bond_block is None:
        raise ValueError("Input MAE must contain m_atom and m_bond blocks")
    atom_cols, atom_rows = atom_block[1]
    bond_cols, bond_rows = bond_block[1]

    def col_index(cols: list[str], name: str) -> int | None:
        return cols.index(name) + 1 if name in cols else None

    z_col = col_index(atom_cols, "i_m_atomic_number")
    mmod_col = col_index(atom_cols, "i_m_mmod_type")
    color_col = col_index(atom_cols, "i_m_color")
    iscore_col = col_index(atom_cols, "b_cg_iscore")
    x_col = col_index(atom_cols, "r_m_x_coord")
    y_col = col_index(atom_cols, "r_m_y_coord")
    zc_col = col_index(atom_cols, "r_m_z_coord")
    res_col = col_index(atom_cols, "i_m_residue_number")
    if None in (z_col, x_col, y_col, zc_col):
        raise ValueError("m_atom lacks atomic number or x/y/z coordinates")

    atoms: list[dict] = []
    for row in atom_rows:
        atoms.append({
            "z": int(row[z_col]),  # type: ignore[index]
            "x": float(row[x_col]),  # type: ignore[index]
            "y": float(row[y_col]),  # type: ignore[index]
            "zc": float(row[zc_col]),  # type: ignore[index]
            "resnum": int(row[res_col]) if res_col is not None else 900,
            "mmod": int(row[mmod_col]) if mmod_col is not None else None,
        })

    from_col = col_index(bond_cols, "i_m_from")
    to_col = col_index(bond_cols, "i_m_to")
    order_col = col_index(bond_cols, "i_m_order")
    if None in (from_col, to_col, order_col):
        raise ValueError("m_bond lacks i_m_from / i_m_to / i_m_order")
    seen: set[frozenset[int]] = set()
    bonds: list[tuple[int, int, int]] = []
    for row in bond_rows:
        a, b = int(row[from_col]), int(row[to_col])  # type: ignore[index]
        order = int(row[order_col])  # type: ignore[index]
        pair = frozenset((a, b))
        if pair in seen:
            continue
        seen.add(pair)
        bonds.append((a, b, order))

    ready = all(c is not None for c in (mmod_col, color_col, iscore_col))
    title = ct_props.get("s_m_title", "sample").strip('"')
    return title, atoms, bonds, ct_props, ready


def build_normalized_mae(
    title: str,
    atoms: list[dict],
    bonds: list[tuple[int, int, int]],
    ct_props: dict,
    core_atoms: set[int],
    attachments: list[tuple[int, int]],
    pharma: list[tuple[int, int, int]],
    important_pharma: int,
    override_title: str | None,
) -> str:
    """Write the Maestro-accepted atom/bond representation used by Core Hopping."""
    n_atoms = len(atoms)
    out_title = override_title if override_title is not None else title
    unknown_z = sorted({a["z"] for a in atoms if a["z"] not in MMOD_BY_Z})
    if unknown_z:
        print(
            f"WARNING: no verified MMOD type for Z={unknown_z}; "
            "falling back to input mmod or atomic number",
            file=sys.stderr,
        )
    atom_rows = []
    for idx, atom in enumerate(atoms, start=1):
        z = atom["z"]
        mmod = MMOD_BY_Z.get(z, atom["mmod"] or z)
        symbol = Chem.GetPeriodicTable().GetElementSymbol(z)
        atom_rows.append([
            mmod,
            f'{atom["x"]:.6f}', f'{atom["y"]:.6f}', f'{atom["zc"]:.6f}',
            atom["resnum"], MMOD_COLOR, z, MMOD_RGB,
            f"{symbol}{idx}", 1 if idx in core_atoms else 0, 0,
        ])

    # Every bond is emitted in both directions, sorted by (from, to).
    # i_m_from_rep = 2; b_m_thin_bond = 0 for the (low, high) direction, 1 for
    # the reverse, so SDF bond iteration order cannot flip the bond style.
    directed: list[tuple[int, int, int, str]] = []
    for a, b, order in bonds:
        lo, hi = min(a, b), max(a, b)
        directed.append((lo, hi, order, "0"))
        directed.append((hi, lo, order, "1"))
    directed.sort(key=lambda r: (r[0], r[1]))
    bond_rows = [[a, b, order, 2, thin] for a, b, order, thin in directed]

    ct_pairs = [
        ("s_m_title", mae_text(out_title)),
        ("i_m_ct_stereo_status", ct_props.get("i_m_ct_stereo_status", "1")),
        ("i_m_ct_enhanced_stereo_status", ct_props.get("i_m_ct_enhanced_stereo_status", "0")),
        ("i_m_important_pharma", str(important_pharma)),
        ("i_m_stars", ct_props.get("i_m_stars", "0")),
        ("s_core_hop_asl", mae_text(f"at.n {compact_ranges(core_atoms)}")),
        ("s_m_entry_id", "1"),
        ("s_m_entry_name", mae_text(out_title)),
        ("i_m_ct_format", "2"),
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
    lines.extend(f" {name}" for name, _ in ct_pairs)
    lines.append(" :::")
    lines.extend(f" {value}" for _, value in ct_pairs)
    lines.extend(make_block(
        f"m_atom[{n_atoms}]",
        [
            "i_m_mmod_type", "r_m_x_coord", "r_m_y_coord", "r_m_z_coord",
            "i_m_residue_number", "i_m_color", "i_m_atomic_number",
            "s_m_color_rgb", "s_m_atom_name", "b_cg_iscore", "i_cg_enum",
        ],
        atom_rows,
    ))
    lines.extend(make_block(
        f"m_bond[{len(bond_rows)}]",
        ["i_m_from", "i_m_to", "i_m_order", "i_m_from_rep", "b_m_thin_bond"],
        bond_rows,
    ))
    lines.extend(make_definition_blocks(core_atoms, attachments, pharma))
    lines.append("} ")
    return "\n".join(lines) + "\n"


def patch_ready_mae(
    text: str,
    output_path: Path,
    core_atoms: set[int],
    attachments: list[tuple[int, int]],
    pharma: list[tuple[int, int, int]],
    important_pharma: int,
    title: str | None,
) -> None:
    """Patch only CT properties, b_cg_iscore, m_attachment, m_pharma_required."""
    lines = text.splitlines()
    ct_start = next(
        (i for i, line in enumerate(lines) if re.match(r"^\s*f_m_ct\s*\{", line)),
        None,
    )
    if ct_start is None:
        raise ValueError("No f_m_ct block found in the MAE")
    sep = next(
        (i for i in range(ct_start + 1, len(lines)) if lines[i].strip() == ":::"),
        None,
    )
    if sep is None:
        raise ValueError("No property separator found in f_m_ct")

    ct_names = [line.strip() for line in lines[ct_start + 1 : sep]]
    ct_values = lines[sep + 1 : sep + 1 + len(ct_names)]
    body = lines[sep + 1 + len(ct_names) :]

    blocks = {}
    for start, end, block_name, cols, rows in iter_blocks(body):
        blocks[block_name] = (start, end, cols, rows)

    atom_block = next(((k, v) for k, v in blocks.items() if k.startswith("m_atom[")), None)
    if atom_block is None:
        raise ValueError("Input MAE must contain an m_atom block")
    atom_block_name, (_, _, atom_cols, atom_rows) = atom_block
    iscore_col = atom_cols.index("b_cg_iscore")
    atom_start = next(
        start for start, _, name, _, _ in iter_blocks(body) if name == atom_block_name
    )
    atom_data_start = atom_start + 1 + 1 + len(atom_cols) + 1
    for offset, row in enumerate(atom_rows):
        atom_index = int(row[0])
        body[atom_data_start + offset] = replace_token(
            body[atom_data_start + offset],
            iscore_col + 1,
            "1" if atom_index in core_atoms else "0",
        )

    ct_updates = {
        "s_core_hop_asl": mae_text(f"at.n {compact_ranges(core_atoms)}"),
        "i_m_important_pharma": str(important_pharma),
        "s_m_entry_name": '""',
    }
    if title is not None:
        ct_updates["s_m_title"] = mae_text(title)

    all_names = list(dict.fromkeys([*ct_names, *ct_updates]))
    canonical = [
        "s_m_title", "i_m_important_pharma", "i_m_stars", "s_core_hop_asl",
        "s_m_entry_id", "s_m_entry_name", "i_m_ct_format",
    ]
    ordered_names = [n for n in canonical if n in all_names]
    ordered_names.extend(n for n in all_names if n not in ordered_names)
    original = dict(zip(ct_names, ct_values))
    ct_names = ordered_names
    ct_values = [
        f" {ct_updates[name]}" if name in ct_updates else original[name]
        for name in ordered_names
    ]

    drop = set()
    for start, end, block_name, _, _ in iter_blocks(body):
        if block_name.split("[")[0] in ("m_attachment", "m_pharma_required"):
            drop.update(range(start, end + 1))
    body = [line for i, line in enumerate(body) if i not in drop]

    last_brace = max(
        (i for i, line in enumerate(body) if re.match(r"^\s*\}\s*$", line)),
        default=None,
    )
    if last_brace is None:
        raise ValueError("Could not find closing brace of f_m_ct")
    body[last_brace:last_brace] = make_definition_blocks(core_atoms, attachments, pharma)

    result = (
        lines[: ct_start + 1]
        + [f" {name}" for name in ct_names]
        + [" :::"]
        + ct_values
        + body
    )
    output = "\n".join(result) + "\n"
    write_output(output_path, output)


def write_output(output_path: Path, output: str) -> None:
    if output_path.suffix.lower() in (".maegz", ".gz"):
        output_path.write_bytes(gzip.compress(output.encode("utf-8")))
    else:
        output_path.write_text(output, encoding="utf-8", newline="\n")


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Build a Maestro Core Hopping template from a .mae/.maegz or .sdf ligand"
    )
    parser.add_argument("input", type=Path, help="Input ligand .mae/.maegz or .sdf file")
    parser.add_argument("output", type=Path, help="Output template .mae or .maegz file")
    parser.add_argument(
        "-bond",
        "--bond",
        dest="bonds",
        action="append",
        required=True,
        type=parse_bond,
        metavar="CORE,RETAINED",
        help="Directed cut bond; repeatable. Example: -bond 13,12 -bond 18,19",
    )
    parser.add_argument(
        "-pharm",
        "--pharm",
        dest="pharm",
        action="append",
        default=[],
        type=parse_pharm,
        metavar="INDEX,HBA|HBD,C|O",
        help=(
            "Hydrogen-bond pharmacophore constraint; repeatable. INDEX is the "
            "1-based atom index, HBA/HBD = acceptor/donor, C/O = critical/optional. "
            "Example: -pharm 4,HBA,C -pharm 14,HBA,C -pharm 24,HBA,O"
        ),
    )
    parser.add_argument(
        "--important-pharma",
        type=int,
        default=0,
        metavar="N",
        help=(
            "Number of optional (blue) pharmacophore matches required "
            "(CT i_m_important_pharma; default 0, matching the GUI export)"
        ),
    )
    parser.add_argument(
        "--title",
        default=None,
        help="Override Maestro structure title (default: keep input title)",
    )
    args = parser.parse_args()

    if not args.input.is_file():
        print(f"ERROR: input file does not exist: {args.input}", file=sys.stderr)
        return 1
    if args.input.suffix.lower() not in INPUT_SUFFIXES:
        print(
            f"ERROR: input must be .mae, .maegz, .mae.gz or .sdf "
            f"(got {args.input.suffix})",
            file=sys.stderr,
        )
        return 1
    if args.input.resolve() == args.output.resolve():
        print("ERROR: output path must differ from the input file", file=sys.stderr)
        return 1

    try:
        text = read_text(args.input)
    except OSError as exc:
        print(f"ERROR: could not read input {args.input}: {exc}", file=sys.stderr)
        return 1

    name_lower = args.input.name.lower()
    is_sdf = name_lower.endswith(".sdf") or name_lower.endswith(".sdf.gz")
    try:
        if is_sdf:
            title, atoms, bonds, ct_props = parse_sdf_structure(args.input)
            ready = False
        else:
            title, atoms, bonds, ct_props, ready = parse_mae_structure(text)
        n_atoms = len(atoms)
        adjacency = [set() for _ in range(n_atoms)]
        for a, b, _ in bonds:
            if not (1 <= a <= n_atoms and 1 <= b <= n_atoms):
                raise ValueError(f"Bond references invalid atom indices: {a}, {b}")
            adjacency[a - 1].add(b - 1)
            adjacency[b - 1].add(a - 1)
        core_atoms, attachments = derive_core_and_attachments(
            n_atoms, adjacency, args.bonds
        )
    except (ValueError, StopIteration) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 1

    h_count = [0] * (n_atoms + 1)
    for a, b, _ in bonds:
        if atoms[a - 1]["z"] == 1:
            h_count[b] += 1
        if atoms[b - 1]["z"] == 1:
            h_count[a] += 1

    seen_pharma = set()
    for atom_index, donor, _ in args.pharm:
        if atom_index > n_atoms:
            print(
                f"ERROR: -pharm atom index {atom_index} exceeds the molecule's "
                f"atom count ({n_atoms})",
                file=sys.stderr,
            )
            return 1
        key = (atom_index, donor)
        if key in seen_pharma:
            kind = "HBD" if donor else "HBA"
            print(
                f"ERROR: duplicate -pharm constraint for atom {atom_index} ({kind})",
                file=sys.stderr,
            )
            return 1
        seen_pharma.add(key)
        z = atoms[atom_index - 1]["z"]
        if donor and (z not in (7, 8, 9, 16) or h_count[atom_index] == 0):
            print(
                f"WARNING: -pharm {atom_index},HBD on atom {atom_index} "
                f"(Z={z}, attached H={h_count[atom_index]}); Schrödinger donor "
                "candidates are N/O/F/S bearing H",
                file=sys.stderr,
            )
        elif not donor and z not in (7, 8, 9, 16):
            print(
                f"WARNING: -pharm {atom_index},HBA on atom {atom_index} "
                f"(Z={z}); Schrödinger acceptor candidates are N/O/F/S",
                file=sys.stderr,
            )

    n_optional = sum(1 for _, _, required in args.pharm if required == 0)
    if args.important_pharma < 0 or args.important_pharma > n_optional:
        print(
            f"ERROR: --important-pharma must be between 0 and the number of "
            f"optional -pharm entries ({n_optional})",
            file=sys.stderr,
        )
        return 1

    try:
        if ready:
            patch_ready_mae(
                text, args.output, core_atoms, attachments,
                args.pharm, args.important_pharma, args.title,
            )
            mode = "GUI MAE patched verbatim"
        else:
            output = build_normalized_mae(
                title, atoms, bonds, ct_props, core_atoms, attachments,
                args.pharm, args.important_pharma, args.title,
            )
            write_output(args.output, output)
            mode = "normalized MAE (MMOD + bidirectional bonds)"
    except (ValueError, OSError) as exc:
        print(f"ERROR: could not write template: {exc}", file=sys.stderr)
        return 1

    core_heavy = {i for i in core_atoms if atoms[i - 1]["z"] > 1}
    print(f"Wrote {args.output}")
    print(f"Mode:          {mode}")
    print(f"MAE atoms:     {n_atoms}, bonds: {len(bonds)}")
    print(f"Core atoms:    {compact_ranges(core_atoms)} ({len(core_atoms)} atoms)")
    print(f"Core heavy:    {compact_ranges(core_heavy)} ({len(core_heavy)} atoms)")
    print(
        "Attachments:   "
        + ", ".join(f"{core}->{retained}" for core, retained in attachments)
    )
    print(
        "Pharmacophore: "
        + (
            ", ".join(
                f"{idx}:{'HBD' if donor else 'HBA'}:{'C' if required else 'O'}"
                for idx, donor, required in args.pharm
            )
            if args.pharm
            else "none"
        )
        + f" (i_m_important_pharma={args.important_pharma})"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
