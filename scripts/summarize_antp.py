#!/usr/bin/env python3

"""Convert the two-party Ant+ benchmark logs to one CSV file."""

import argparse
import csv
import re
from pathlib import Path


PATTERNS = {
    "log_batch": r"LOG_BATCH=(\d+)",
    "log_gate": r"LOG_GATE=(\d+)",
    "input_gates": r"input gate:\s*(\d+)",
    "mult_gates": r"mult gate:\s*(\d+)",
    "online_us": r"online \(.*?\):\s*([\d.eE+-]+)",
    "end_to_end_us": r"end-to-end \(.*?\):\s*([\d.eE+-]+)",
    "throughput_mgps": r"end-to-end .*? throughput \(mgps\):\s*([\d.eE+-]+)",
    "communication_bytes": r"online network communication \(bytes\):\s*(\d+)",
    "peak_rss_kb": r"Peak resident set size:\s*(\d+)",
}

FIELDS = [
    "party",
    "log_batch",
    "log_gate",
    "total_gates",
    "online_seconds",
    "end_to_end_seconds",
    "throughput_mgps",
    "communication_kib",
    "peak_memory_mib",
]


def parse_log(path: Path, party: str) -> list[dict[str, object]]:
    if not path.is_file():
        raise FileNotFoundError(f"benchmark log not found: {path}")

    rows = []
    for section in path.read_text(encoding="utf-8").split("-------------------------------------------"):
        if "START" not in section:
            continue

        values = {}
        for name, pattern in PATTERNS.items():
            match = re.search(pattern, section, re.IGNORECASE)
            values[name] = float(match.group(1)) if match else 0.0

        total_gates = int(values["input_gates"] + values["mult_gates"])
        if total_gates == 0:
            continue

        rows.append(
            {
                "party": party,
                "log_batch": int(values["log_batch"]),
                "log_gate": int(values["log_gate"]),
                "total_gates": total_gates,
                "online_seconds": round(values["online_us"] / 1_000_000, 6),
                "end_to_end_seconds": round(values["end_to_end_us"] / 1_000_000, 6),
                "throughput_mgps": values["throughput_mgps"],
                "communication_kib": round(values["communication_bytes"] / 1024, 3),
                "peak_memory_mib": round(values["peak_rss_kb"] / 1024, 3),
            }
        )
    return rows


def main() -> None:
    project_root = Path(__file__).resolve().parent.parent
    default_dir = project_root / "results" / "antp"
    parser = argparse.ArgumentParser()
    parser.add_argument("--alice", type=Path, default=default_dir / "Alice.log")
    parser.add_argument("--bob", type=Path, default=default_dir / "Bob.log")
    parser.add_argument("--output", type=Path, default=default_dir / "summary.csv")
    args = parser.parse_args()

    rows = parse_log(args.alice, "Alice") + parse_log(args.bob, "Bob")
    if not rows:
        raise SystemExit("no benchmark records were found")

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open("w", newline="", encoding="utf-8") as output:
        writer = csv.DictWriter(output, fieldnames=FIELDS)
        writer.writeheader()
        writer.writerows(rows)

    print(f"Wrote {len(rows)} records to {args.output}")


if __name__ == "__main__":
    main()
