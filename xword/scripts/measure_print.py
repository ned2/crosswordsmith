#!/usr/bin/env python3
"""Measure the stable Phase-4 delivery metrics on the active native stack."""

from __future__ import annotations

import argparse
import json
import os
import subprocess
import sys
import tempfile
import time
from pathlib import Path
from statistics import mean


def _subprocess_seconds(command: list[str], repeats: int = 5) -> list[float]:
    samples = []
    for _ in range(repeats):
        started = time.perf_counter()
        subprocess.run(command, check=True, stdout=subprocess.DEVNULL)
        samples.append(time.perf_counter() - started)
    return samples


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()

    cli_seconds = _subprocess_seconds([sys.executable, "-m", "xword.cli", "--version"])
    import_seconds = _subprocess_seconds(
        [
            sys.executable,
            "-c",
            "from xword.printing._backend import weasyprint; weasyprint()",
        ]
    )

    from xword.board import ACROSS, DOWN, Board, Cell, Word
    from xword.printing import print_pdf

    grid = [[Cell(letter="A") for _ in range(15)] for _ in range(15)]
    words = []
    for direction, prefix in ((ACROSS, "A"), (DOWN, "D")):
        for number in range(1, 55):
            words.append(
                Word(
                    number=number,
                    direction=direction,
                    cells=[(0, 0), (0, 1)],
                    enumeration="(2)",
                    clue=(
                        f"P{prefix}{number:03d}S A deliberately long clue "
                        "testing stable wrapping, curly punctuation, "
                        "keep-together behavior, and an "
                        f"unbreakable-token-{number:03d}-abcdefghijklmnop "
                        f"P{prefix}{number:03d}E"
                    ),
                )
            )
    board = Board(
        15,
        15,
        grid,
        words,
        {"title": "Flow Sample", "author": "Self Made"},
    )
    compose_seconds = []
    filesystem_write_seconds = []
    sizes = []
    with tempfile.TemporaryDirectory() as temp_dir:
        output = Path(temp_dir) / "measurement.pdf"
        for _ in range(5):
            started = time.perf_counter()
            pdf = print_pdf(board)
            compose_seconds.append(time.perf_counter() - started)
            started = time.perf_counter()
            output.write_bytes(pdf)
            filesystem_write_seconds.append(time.perf_counter() - started)
            sizes.append(len(pdf))

    metrics = {
        "backend_import_seconds": {
            "maximum": max(import_seconds),
            "mean": mean(import_seconds),
            "minimum": min(import_seconds),
        },
        "base_cli_seconds": {
            "maximum": max(cli_seconds),
            "mean": mean(cli_seconds),
            "minimum": min(cli_seconds),
        },
        "environment": os.environ.get("XWORD_PRINT_MEASUREMENT_ENV", "host"),
        "pdf_bytes": {"maximum": max(sizes), "minimum": min(sizes)},
        "compose_seconds": {
            "maximum": max(compose_seconds),
            "mean": mean(compose_seconds),
            "minimum": min(compose_seconds),
        },
        "filesystem_write_seconds": {
            "maximum": max(filesystem_write_seconds),
            "mean": mean(filesystem_write_seconds),
            "minimum": min(filesystem_write_seconds),
        },
    }
    output = json.dumps(metrics, indent=2, sort_keys=True) + "\n"
    if args.out is None:
        print(output, end="")
    else:
        args.out.write_text(output, encoding="utf-8")


if __name__ == "__main__":
    main()
