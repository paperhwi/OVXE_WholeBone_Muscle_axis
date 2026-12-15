#!/usr/bin/env bash
# Render JCSM figure files from the edited vector PDFs (run on the device; poppler + ImageMagick).
# TIFF: RGB, LZW, 600 dpi at 174 mm (6.85 in) print width = 4110 px wide. EPS: vector, fonts embedded.
set -euo pipefail
FIG="$1"                      # .../JCSM_Manuscript_2026-12-10/figures
export TMPDIR="$FIG/.tmp"; mkdir -p "$TMPDIR"
for i in 1 2 3 4 5 6 7 8; do
  src="$FIG/source_pdf/Fig$i.pdf"
  pdftoppm -tiff -tiffcompression lzw -scale-to-x 4110 -scale-to-y -1 -singlefile "$src" "$TMPDIR/Fig$i"
  convert "$TMPDIR/Fig$i.tif" -units PixelsPerInch -density 600 -colorspace sRGB -type TrueColor -compress lzw "$FIG/Fig$i.tif"
  pdftops -eps "$src" "$FIG/Fig$i.eps"
done
rm -rf "$TMPDIR"
for i in 1 2 3 4 5 6 7 8; do identify -format "%f %wx%h px, %x x %y %U, %[colorspace], %[compression]\n" "$FIG/Fig$i.tif"; done
ls -la "$FIG"
