"""Load a version-1 kira-mmcif ProteinIR exchange file into NumPy arrays."""

from dataclasses import dataclass
import json
from pathlib import Path

import numpy as np


@dataclass(frozen=True)
class ResidueKey:
    chain_index: int
    chain_id: str
    label_chain_id: str | None
    label_seq_id: int | None
    author_chain_id: str
    author_seq_id: int | str | None
    insertion_code: str | None
    component_id: str


@dataclass(frozen=True)
class ProteinArrays:
    model_number: int | None
    coordinates: np.ndarray
    atom_kind: np.ndarray
    atom_residue_index: np.ndarray
    alternate_location: np.ndarray
    occupancy: np.ma.MaskedArray
    b_factor: np.ma.MaskedArray
    residue_keys: tuple[ResidueKey, ...]
    backbone_present: np.ndarray


def load(path: str | Path) -> ProteinArrays:
    """Read JSON produced by the Rust protein_ir_json example or ProteinIR.exchange()."""
    with Path(path).open(encoding="utf-8") as stream:
        return from_exchange(json.load(stream))


def _int(value, lo, hi):
    if type(value) is not int or not lo <= value <= hi:
        raise ValueError("integer outside ProteinIR schema range")
    return value


def _float_column(values, count):
    if len(values) != count or any(type(value) not in (int, float) for value in values):
        raise ValueError("invalid float column")
    with np.errstate(over="ignore", invalid="ignore"):
        array = np.asarray(values, dtype=np.float32)
    if not np.all(np.isfinite(array)):
        raise ValueError("nonfinite value in atom column")
    return array


def _masked(column, present):
    if not present:
        present = [False] * len(column)
    if len(present) != len(column) or any(type(value) is not bool for value in present):
        raise ValueError("invalid source-presence column")
    return np.ma.array(column, mask=~np.asarray(present, dtype=bool), copy=False)


def _code(value):
    return "" if value is None else chr(_int(value, 0, 255))


def from_exchange(document: dict) -> ProteinArrays:
    """Validate an exchange object and preserve coordinate-file missing values."""
    try:
        return _from_exchange(document)
    except (KeyError, TypeError, AttributeError, OverflowError) as error:
        raise ValueError("invalid ProteinIR exchange object") from error


def _from_exchange(document):
    if type(document.get("schema_version")) is not int or document["schema_version"] != 1:
        raise ValueError("unsupported ProteinIR exchange version")
    ir = document["protein_ir"]
    atoms = ir["atoms"]
    residues = ir["residues"]
    chains = ir["chains"]
    count = len(atoms["x"])
    coordinates = np.column_stack([_float_column(atoms[axis], count) for axis in "xyz"])
    atom_kind = np.asarray([_int(i, 0, 5) for i in atoms["atom_kind"]], dtype=np.uint8)
    residue_index = np.asarray(
        [_int(i, 0, len(residues) - 1) for i in atoms["residue_idx"]], dtype=np.uint32,
    )
    alternates = atoms.get("alternate_ids") or atoms.get("altloc") or [None] * count
    if len(atom_kind) != count or len(residue_index) != count or len(alternates) != count:
        raise ValueError("atom column lengths differ")

    flags = np.empty((len(residues), 4), dtype=bool)
    end = 0
    for number, residue in enumerate(residues):
        offset = _int(residue["atom_offset"], 0, count)
        size = _int(residue["atom_count"], 0, count - offset)
        if offset != end or not np.all(residue_index[offset:offset + size] == number):
            raise ValueError("invalid residue atom range or atom owner")
        end = offset + size
        flags[number] = np.isin(np.arange(4), atom_kind[offset:end])
    if end != count:
        raise ValueError("residue ranges do not cover all atoms")

    keys = []
    for chain_index, chain in enumerate(chains):
        start = _int(chain["residue_start"], 0, len(residues))
        end = _int(chain["residue_end"], start, len(residues))
        if start != len(keys):
            raise ValueError("invalid chain residue range")
        for residue in residues[start:end]:
            if residue["chain_id"] != chain["chain_id"]:
                raise ValueError("residue belongs to the wrong chain")
            owner = residue.get("chain_idx")
            if owner is not None and _int(owner, 0, len(chains) - 1) != chain_index:
                raise ValueError("residue chain index does not match its range")
            label = residue.get("label_seq_id")
            if label is None and owner is None:
                legacy_label = _int(residue["residue_number"], -(2**31), 2**31 - 1)
                label = None if legacy_label == -(2**31) else legacy_label
            elif label is not None:
                label = _int(label, -(2**31), 2**31 - 1)
            author = residue.get("author_seq_id")
            if author is None:
                numeric = _int(residue["auth_residue_number"], -(2**31), 2**31 - 1)
                author = None if numeric == -(2**31) else numeric
            elif isinstance(author, str):
                if not author:
                    raise ValueError("empty author identifier")
            else:
                author = _int(author, -(2**31), 2**31 - 1)
            keys.append(ResidueKey(
                chain_index, chain["chain_id"], chain.get("label_chain_id"), label,
                chain["auth_chain_id"], author,
                _code(residue["ins_code"]).strip("\0") or None, residue["comp_id"],
            ))
    if len(keys) != len(residues):
        raise ValueError("chain ranges do not cover all residues")

    model = ir.get("model_number")
    if model is not None:
        model = _int(model, -(2**31), 2**31 - 1)
    return ProteinArrays(
        model_number=model,
        coordinates=coordinates,
        atom_kind=atom_kind,
        atom_residue_index=residue_index,
        alternate_location=np.asarray([value if isinstance(value, str) else _code(value) for value in alternates], dtype=str),
        occupancy=_masked(_float_column(atoms["occupancy"], count), atoms.get("occupancy_present")),
        b_factor=_masked(_float_column(atoms["b_factor"], count), atoms.get("b_factor_present")),
        residue_keys=tuple(keys),
        backbone_present=flags,
    )
