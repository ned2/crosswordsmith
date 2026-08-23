#!/usr/bin/env python3
"""Emit a stable structural signature for an xword print PDF."""

from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path

from pypdf import PdfReader


def _fonts(page) -> list[str]:
    resources = page.get("/Resources", {})
    return sorted(
        str(reference.get_object().get("/BaseFont", ""))
        for reference in resources.get("/Font", {}).values()
    )


def _image_count(page) -> int:
    resources = page.get("/Resources", {})
    return sum(
        reference.get_object().get("/Subtype") == "/Image"
        for reference in resources.get("/XObject", {}).values()
    )


def _vector_operator_count(page) -> int:
    return sum(
        operator in {b"m", b"l", b"re", b"c"}
        for _operands, operator in page.get_contents().operations
    )


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument("pdf", type=Path)
    parser.add_argument("--out", type=Path)
    args = parser.parse_args()

    data = args.pdf.read_bytes()
    reader = PdfReader(args.pdf)
    texts = [page.extract_text() or "" for page in reader.pages]
    signature = {
        "fonts": [_fonts(page) for page in reader.pages],
        "image_counts": [_image_count(page) for page in reader.pages],
        "media_boxes": [
            [round(float(page.mediabox.width), 6), round(float(page.mediabox.height), 6)]
            for page in reader.pages
        ],
        "metadata": dict(sorted(dict(reader.metadata).items())),
        "page_count": len(reader.pages),
        "pdf_sha256": hashlib.sha256(data).hexdigest(),
        "text_sha256": hashlib.sha256("\f".join(texts).encode()).hexdigest(),
        "vector_operator_counts": [_vector_operator_count(page) for page in reader.pages],
    }
    output = json.dumps(signature, indent=2, sort_keys=True) + "\n"
    if args.out is None:
        print(output, end="")
    else:
        args.out.write_text(output, encoding="utf-8")


if __name__ == "__main__":
    main()
