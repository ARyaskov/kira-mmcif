"""Generate Gemmi 0.7.5 reference rows for the extended interoperability corpus."""

import argparse
from collections import defaultdict
import gzip
from pathlib import Path

import gemmi


DIRECTORY = Path(__file__).resolve().parents[1] / "tests" / "fixtures" / "interop"
BACKBONE = {"N", "CA", "C", "O"}


def coordinate_rows(path):
    block = gemmi.cif.read(str(path)).sole_block()
    return block.get_mmcif_category("_atom_site.")


def rows(columns):
    return (dict(zip(columns, values, strict=True)) for values in zip(*columns.values(), strict=True))


def write(name, lines):
    (DIRECTORY / name).write_text(
        "".join("\t".join(map(str, line)) + "\n" for line in lines),
        encoding="utf-8",
    )


def modified_reference():
    columns = coordinate_rows(DIRECTORY / "1cx6.cif.gz")
    write("1cx6.mse.tsv", (
        (row["label_asym_id"], row["label_seq_id"], row["label_atom_id"],
         row["Cartn_x"], row["Cartn_y"], row["Cartn_z"], row["occupancy"], row["B_iso_or_equiv"])
        for row in rows(columns)
        if row["group_PDB"] == "HETATM" and row["label_comp_id"] == "MSE"
        and row["label_atom_id"] in BACKBONE
    ))


def highest_reference():
    columns = coordinate_rows(DIRECTORY / "1ejg.cif.gz")
    groups = defaultdict(list)
    for row in rows(columns):
        if row["group_PDB"] == "ATOM" and row["label_atom_id"] in BACKBONE:
            key = (row["label_asym_id"], row["label_seq_id"], row["label_comp_id"])
            groups[key].append(row)

    output = []
    for (chain, number, component), atoms in groups.items():
        totals = defaultdict(float)
        for atom in atoms:
            if alternate := atom["label_alt_id"]:
                totals[alternate] += float(atom["occupancy"])
        if len(totals) < 2:
            continue
        best = min(totals, key=lambda alternate: (-totals[alternate], alternate))
        for atom in atoms:
            if atom["label_alt_id"] == best:
                output.append((chain, number, component, atom["label_atom_id"], best,
                               atom["Cartn_x"], atom["Cartn_y"], atom["Cartn_z"],
                               atom["occupancy"]))

    write("1ejg.occupancy.tsv", output)


def modelarchive_reference(source_path):
    projection = DIRECTORY / "ma-kul-lams-02-projected.cif.gz"
    if source_path is not None:
        source = gemmi.cif.read(str(source_path)).sole_block()
        result = gemmi.cif.Document()
        block = result.add_new_block(source.name)
        for category in ("_entry.", "_atom_site.", "_ma_qa_metric.", "_ma_qa_metric_local."):
            block.set_mmcif_category(
                category, source.get_mmcif_category(category, raw=True), raw=True,
            )
        projection.write_bytes(gzip.compress(result.as_string().encode("utf-8"), mtime=0))

    model = gemmi.cif.read(str(projection)).sole_block()
    definitions = {
        row["id"]: row["name"] for row in rows(model.get_mmcif_category("_ma_qa_metric."))
    }
    local = rows(model.get_mmcif_category("_ma_qa_metric_local."))
    write("ma-kul-lams-02.metrics.tsv", (
        (row["model_id"], row["label_asym_id"], row["label_seq_id"], row["label_comp_id"],
         row["metric_id"], definitions[row["metric_id"]], row["metric_value"])
        for row in local
    ))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--modelarchive-source", type=Path)
    args = parser.parse_args()
    modified_reference()
    highest_reference()
    modelarchive_reference(args.modelarchive_source)


if __name__ == "__main__":
    main()
