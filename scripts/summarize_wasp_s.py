#!/usr/bin/env python3

"""Convert a Wasp-S benchmark log to CSV."""

import argparse
import csv
import re
from pathlib import Path


HEADER = re.compile(r"poly_deg\s*=\s*(\d+),\s*log_poly_num\s*=\s*(\d+)")
PATTERNS = {
    "pcs_setup_seconds": re.compile(r"^(?:PCS )?setup time:\s*([\d.eE+-]+)\s*s", re.I),
    "mult_compute_q_seconds": re.compile(r"^(?:Mult compute q|mult quotient compute) time:\s*([\d.eE+-]+)\s*s", re.I),
    "prover_seconds": re.compile(r"^Prover time \(mult\s*\+\s*PCS\):\s*([\d.eE+-]+)\s*s", re.I),
    "verifier_seconds": re.compile(r"^Verif(?:y|ier) time:\s*([\d.eE+-]+)\s*s", re.I),
    "ciphertext_bytes": re.compile(r"total ciphertext size = (\d+) bytes"),
}

FIELDS = [
    "poly_deg",
    "log_poly_num",
    "pcs_setup_seconds",
    "mult_compute_q_seconds",
    "prover_seconds",
    "verifier_seconds",
    "ciphertext_kib",
]


def parse_log(path: Path) -> list[dict[str, object]]:
    if not path.is_file():
        raise FileNotFoundError(f"benchmark log not found: {path}")

    rows = []
    current = None
    for line in path.read_text(encoding="utf-8").splitlines():
        header = HEADER.search(line)
        if header:
            if current:
                rows.append(current)
            current = {
                "poly_deg": int(header.group(1)),
                "log_poly_num": int(header.group(2)),
            }
            continue
        if current is None:
            continue
        for name, pattern in PATTERNS.items():
            match = pattern.search(line)
            if not match:
                continue
            if name == "ciphertext_bytes":
                current["ciphertext_kib"] = int(match.group(1)) / 1024
            else:
                current[name] = float(match.group(1))
            break

    if current:
        rows.append(current)
    return sorted(rows, key=lambda row: (row["poly_deg"], row["log_poly_num"]))


def main() -> None:
    project_root = Path(__file__).resolve().parent.parent
    default_dir = project_root / "results" / "wasp_s"
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, default=default_dir / "all.log")
    parser.add_argument("--output", type=Path, default=default_dir / "summary.csv")
    args = parser.parse_args()

    rows = parse_log(args.input)
    if not rows:
        raise SystemExit("no benchmark records were found")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=FIELDS, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)

    print(f"Wrote {len(rows)} records to {args.output}")


if __name__ == "__main__":
    main()
