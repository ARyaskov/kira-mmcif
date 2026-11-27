"""Regenerate the offline test oracles with Gemmi 0.7.5 and Biotite 2.0.0."""

import csv
import gzip
from pathlib import Path

import biotite.structure.io.pdbx as pdbx
import gemmi


DIRECTORY = Path(__file__).resolve().parents[1] / "tests" / "fixtures" / "interop"
BACKBONE = {"N", "CA", "C", "O"}
FIELDS = (
    "pdbx_PDB_model_num", "label_asym_id", "auth_asym_id", "label_seq_id",
    "auth_seq_id", "pdbx_PDB_ins_code", "label_comp_id", "label_atom_id",
    "label_alt_id", "Cartn_x", "Cartn_y", "Cartn_z", "occupancy", "B_iso_or_equiv",
)


def normalize(value):
    return "" if value in (".", "?", " ", "\0", None, False) else str(value)


def first_conformer(rows):
    """Project to backbone first, then select the first residue-wide alternate."""
    groups = {}
    for row in rows:
        groups.setdefault(row[:7], []).append(row)

    result = {}
    for atoms in groups.values():
        chosen = next((row[8] for row in atoms if row[8]), "")
        common = {row[7] for row in atoms if not row[8]}
        for row in atoms:
            if not row[8] or (row[8] == chosen and row[7] not in common):
                result.setdefault(row[:9], tuple(map(float, row[9:])))
    return result


def gemmi_mmcif(path):
    block = gemmi.cif.read(str(path)).sole_block()
    rows = block.find("_atom_site.", ["group_PDB", *FIELDS])
    return first_conformer(
        tuple(normalize(value) for value in list(row)[1:])
        for row in rows
        if row[0] == "ATOM" and row[8] in BACKBONE and row[1] in ("1", "2")
    )


def biotite_binary_cif(path, models):
    with gzip.open(path, "rb") as stream:
        file = pdbx.BinaryCIFFile.read(stream)
    rows = []
    for model in models:
        atoms = pdbx.get_structure(
            file, model=int(model), altloc="all",
            extra_fields=["auth_asym_id", "auth_seq_id", "occupancy", "b_factor"],
        )
        for atom in atoms:
            if atom.hetero or atom.atom_name not in BACKBONE:
                continue
            fields = (
                model, atom.chain_id, atom.auth_asym_id, str(atom.res_id),
                atom.auth_seq_id, atom.ins_code, atom.res_name, atom.atom_name,
                atom.altloc_id,
            )
            rows.append((
                *(normalize(value) for value in fields), *atom.coord,
                atom.occupancy, atom.b_factor,
            ))
    return first_conformer(rows)


def gemmi_pdb(path):
    structure = gemmi.read_structure(str(path))
    return first_conformer(
        (
            str(model.num), chain.name, chain.name, str(residue.seqid.num),
            str(residue.seqid.num), normalize(residue.seqid.icode), residue.name,
            atom.name, normalize(atom.altloc), atom.pos.x, atom.pos.y, atom.pos.z,
            atom.occ, atom.b_iso,
        )
        for model in structure for chain in model for residue in chain for atom in residue
        if residue.het_flag == "A" and atom.name in BACKBONE
    )


def write(name, result):
    with (DIRECTORY / name).open("w", newline="") as stream:
        writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        for key in sorted(result):
            writer.writerow((*key, *(f"{number:.6f}" for number in result[key])))


def main():
    for entry, models in [("1ejg", ("1",)), ("1l2y", ("1", "2"))]:
        result = gemmi_mmcif(DIRECTORY / f"{entry}.cif.gz")
        independent = biotite_binary_cif(DIRECTORY / f"{entry}.bcif.gz", models)
        if result.keys() != independent.keys():
            raise ValueError(f"{entry} keys differ between independent readers")
        for key, expected in result.items():
            if any(abs(a - b) > 0.001 for a, b in zip(expected, independent[key], strict=True)):
                raise ValueError(f"{entry} numeric values differ at {key}")
        write(f"{entry}.cif.tsv", result)
    write("1ejg.pdb.tsv", gemmi_pdb(DIRECTORY / "1ejg.pdb.gz"))


if __name__ == "__main__":
    main()
