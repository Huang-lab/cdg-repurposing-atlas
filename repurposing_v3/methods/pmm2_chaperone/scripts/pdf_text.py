#!/usr/bin/env python3
"""Extract text from a PDF (one block per page) and optionally render pages to PNG.
Usage:
    python3 -I scripts/pdf_text.py PDF OUT_TXT
    python3 -I scripts/pdf_text.py PDF OUT_PNG_PREFIX --render PAGE[,PAGE...] [--zoom 2.0]
Pages are 1-based.
"""
import argparse
import sys

import pymupdf


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pdf")
    ap.add_argument("out")
    ap.add_argument("--render")
    ap.add_argument("--zoom", type=float, default=2.0)
    args = ap.parse_args()
    doc = pymupdf.open(args.pdf)
    if args.render:
        for p in args.render.split(","):
            page = doc[int(p) - 1]
            pix = page.get_pixmap(matrix=pymupdf.Matrix(args.zoom, args.zoom))
            path = f"{args.out}_p{int(p):02d}.png"
            pix.save(path)
            print("wrote", path, pix.width, pix.height)
    else:
        with open(args.out, "w") as fh:
            for i, page in enumerate(doc, start=1):
                fh.write(f"\n===== PAGE {i} =====\n")
                fh.write(page.get_text())
        print("pages:", len(doc), "->", args.out)


if __name__ == "__main__":
    sys.exit(main())
