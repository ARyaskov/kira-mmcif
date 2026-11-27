"""Exercise the NumPy adapter on the Rust example's output."""

from copy import deepcopy
import json
from pathlib import Path
import sys

import numpy as np

from kira_mmcif_numpy import from_exchange


def main():
    document = json.load(sys.stdin)
    arrays = from_exchange(document)
    assert arrays.model_number == 1
    assert arrays.coordinates.shape == (191, 3)
    assert arrays.coordinates.dtype == np.float32
    assert len(arrays.residue_keys) > 46
    assert arrays.residue_keys[0].chain_id == "A"
    assert arrays.residue_keys[0].author_seq_id == 1
    assert not np.any(arrays.b_factor.mask)
    assert np.any(arrays.alternate_location == "A")
    assert np.any(arrays.backbone_present[:, 1])

    invalid = deepcopy(document)
    invalid["protein_ir"]["residues"][0]["atom_count"] += 1
    try:
        from_exchange(invalid)
    except ValueError:
        pass
    else:
        raise AssertionError("overlapping residue range was accepted")

    legacy = deepcopy(document)
    del legacy["protein_ir"]["atoms"]["b_factor_present"]
    assert np.all(from_exchange(legacy).b_factor.mask)


    fixtures = Path(__file__).resolve().parents[1] / "tests" / "fixtures" / "exchange"
    for path in sorted(fixtures.glob("*.json")):
        try:
            fixture = from_exchange(json.loads(path.read_text(encoding="utf-8")))
        except ValueError:
            assert path.stem.startswith("invalid-"), path
        else:
            assert path.stem == "valid", path
            assert fixture.alternate_location.tolist() == ["A2"]
            assert fixture.residue_keys[0].chain_index == 0


if __name__ == "__main__":
    main()
