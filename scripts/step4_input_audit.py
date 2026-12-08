#!/usr/bin/env python3
"""Read-only audit of the existing aggregate pangenome summary."""
import hashlib
import json
import subprocess
from pathlib import Path

def main():
    root = Path(__file__).resolve().parent.parent
    src = root / "results/summary/step3a_pangenome_summary.json"
    raw = src.read_bytes()
    data = json.loads(raw)
    total = int(data["n_genomes"])
    groups = {k: int(v["n_genomes"]) for k,v in data["curves"].items() if k != "ALL"}
    if total <= 0 or any(v < 0 for v in groups.values()):
        raise ValueError("Invalid sample counts")
    report = {
        "status": "PENDING_REVIEW",
        "source": str(src.relative_to(root)),
        "sha256": hashlib.sha256(raw).hexdigest(),
        "git_head": subprocess.check_output(["git","rev-parse","HEAD"], cwd=root, text=True).strip(),
        "total_genomes": total,
        "all_curve_count": data["curves"]["ALL"]["n_genomes"],
        "reported_groups": groups,
        "reported_group_sum": sum(groups.values()),
        "arithmetic_remainder": total-sum(groups.values()),
        "total_pan_genes": data["n_genes_total"],
        "limitations": ["Group membership and overlap not verified", "No sequence analysis performed"]
    }
    out = root / "results/step4/audit/input_audit.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".tmp")
    tmp.write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    tmp.replace(out)
    print(json.dumps(report, indent=2))

if __name__ == "__main__":
    main()
