#!/usr/bin/env python3
"""
Collect the scores of the best model of every complex of a screen into
OUTDIR/summary.tsv, best ipTM first. Complexes without a prediction are listed in
OUTDIR/missing.txt.
"""

import json
import sys
from pathlib import Path


def best(scores):
    """Scores given per chain pair: the highest one."""
    return max(scores.values()) if isinstance(scores, dict) and scores else scores


def fmt(value):
    return "" if value is None else f"{value:.3g}" if isinstance(value, float) else str(value)


def main():
    if len(sys.argv) != 2:
        sys.exit(f"Usage: {sys.argv[0]} OUTDIR")
    out = Path(sys.argv[1])
    rows = [line.split("\t") for line in out.joinpath("pairs.tsv").read_text().splitlines()[1:]]

    marker = "_scores_rank_001_"
    score_files = {f.name.split(marker)[0]: f for f in out.glob(f"predictions/chunk_*/*{marker}*.json")}

    results, missing = [], []
    for name, length, proteins in rows:
        file = score_files.get(name)
        if file is None:
            missing.append(name)
            continue
        scores = json.loads(file.read_text())
        plddt = scores.get("plddt")
        model = file.name.split(marker)[1][: -len(".json")]
        structures = [s for s in file.parent.glob(f"{name}_*rank_001_{model}.*") if s.suffix in (".pdb", ".cif")]
        results.append({
            "complex": name,
            "proteins": proteins,
            "length": length,
            "iptm": scores.get("iptm"),
            "ptm": scores.get("ptm"),
            "mean_plddt": sum(plddt) / len(plddt) if plddt else None,
            "ipsae": best(scores.get("ipsae")),
            "pdockq2": best(scores.get("pdockq2")),
            "model": model,
            "structure": str(structures[0].relative_to(out)) if structures else None,
        })
    results.sort(key=lambda r: -1 if r["iptm"] is None else r["iptm"], reverse=True)

    columns = ["complex", "proteins", "length", "iptm", "ptm", "mean_plddt", "ipsae", "pdockq2", "model", "structure"]
    with out.joinpath("summary.tsv").open("w") as f:
        f.write("\t".join(columns) + "\n")
        for r in results:
            f.write("\t".join(fmt(r[c]) for c in columns) + "\n")
    missing_file = out.joinpath("missing.txt")
    if missing:
        missing_file.write_text("\n".join(missing) + "\n")
    elif missing_file.exists():
        missing_file.unlink()

    print(f"{len(results)} of {len(rows)} complexes predicted: {out / 'summary.tsv'}")
    if missing:
        print(f"{len(missing)} without a prediction: {missing_file}")


if __name__ == "__main__":
    main()
