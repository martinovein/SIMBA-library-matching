"""Create artificial count exports, without any sequencing inputs."""

import json
import sys
from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd


def generate(path, reps=3):
    path.mkdir(parents=True)
    config = {
        "experiment": "Demo",
        "input": "input-library",
        "constructs": ["North", "South", "East"],
        "references": ["North", "South"],
        "replicates": [f"REP{i + 1}" for i in range(reps)],
        "times": [0, 4],
        "controls": [
            {"name": "ExampleA", "sequence": "AA", "role": "negative"},
            {"name": "ExampleB", "sequence": "AC", "role": "positive"},
        ],
    }
    ids = ["input-library"] + [
        f"{c}-{r}-T{t}"
        for c, r, t in product(config["constructs"], config["replicates"], config["times"])
    ]
    meta = {"experiment": "Demo", "library_type": "classic"}
    ref = []
    for i, aa in enumerate(["AA", "AC", "AD", "AE", "AF", "AG"]):
        for j, codon in enumerate(["GCT", "GCC", "GCA"][: 2 if i == 3 else 3]):
            ref.append(
                dict(
                    **meta,
                    Name=f"p{i}.{j}",
                    peptide_id=f"p{i}",
                    amino_acid_sequence=aa,
                    dna_sequence=codon + ["GCT", "TGT", "GAT", "GAA", "TTT", "GGT"][i],
                    synonym_id=str(j + 1),
                    mapping_status="unique",
                )
            )
    ref = pd.DataFrame(ref)
    ref.to_csv(path / "reference_library.csv", index=False)
    dna = pd.concat([ref.assign(condition=c) for c in ids], ignore_index=True)
    dna["read_count"] = np.random.default_rng(42).integers(10, 80, len(dna))
    dna.loc[(dna.condition == ids[1]) & (dna.peptide_id == "p4"), "read_count"] = 1
    dna.loc[(dna.condition == ids[2]) & (dna.peptide_id == "p2"), "read_count"] = 0
    pep = dna.groupby(
        [*meta, "condition", "peptide_id", "amino_acid_sequence"], as_index=False
    ).read_count.sum()
    for name, frame in [("dna", dna), ("peptide", pep)]:
        frame["read_frequency"] = frame.read_count / frame.groupby(
            "condition"
        ).read_count.transform("sum")
        frame.to_csv(path / (name + "_counts.csv"), index=False)
    m = pep.groupby("condition").read_count.sum().reset_index(name="matched_reads")
    m.assign(processing_status="success").to_csv(path / "condition_qc.csv", index=False)
    params = dict(**meta, signature="synthetic", conditions=len(ids))
    summary = {
        "signature": "synthetic",
        "mode": "production",
        "status": "complete",
        "failed_conditions": 0,
        "successful_conditions": len(ids),
        "matched_reads": int(m.matched_reads.sum()),
    }
    for name, obj in [("run_summary", summary), ("run_parameters", params), ("qc_config", config)]:
        (path / (name + ".json")).write_text(json.dumps(obj, indent=2))
    return config


if __name__ == "__main__":
    generate(Path(sys.argv[1]))
