#!/usr/bin/env python3
"""Create a visual comparison with Pillow (available in the system Python)."""
import argparse
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont

PANELS = [
    "fig1b_recombination_histogram", "fig1c_recombination_genotype_ratio",
    "fig2a_eqtl_scatter", "fig2b_trans_eqtl_significance", "fig2c_trans_eqtl_hotspots",
    "fig3c_hs1_log2fc", "fig4a_circle_links", "fig4b_epistasis_boxplot",
]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--ours", type=Path, required=True)
    parser.add_argument("--paper", type=Path, required=True)
    parser.add_argument("--outdir", type=Path, required=True)
    args = parser.parse_args()
    args.outdir.mkdir(parents=True, exist_ok=True)
    font = ImageFont.truetype("DejaVuSans.ttf", 24)
    for panel in PANELS:
        canvas = Image.new("RGB", (1800, 960), "white")
        draw = ImageDraw.Draw(canvas)
        for x, label, directory in [(0, "Our re-analysis", args.ours),
                                    (900, "Paper Source Data (redrawn)", args.paper)]:
            draw.text((x + 25, 15), label, fill="#243044", font=font)
            image = Image.open(directory / f"{panel}.png").convert("RGB")
            image.thumbnail((880, 875), Image.Resampling.LANCZOS)
            canvas.paste(image, (x + (900 - image.width) // 2, 65 + (875 - image.height) // 2))
        canvas.save(args.outdir / f"{panel}_comparison.png", dpi=(150, 150))
    canvas = Image.new("RGB", (1800, 1500), "#f1f3f5")
    for i, panel in enumerate(PANELS):
        image = Image.open(args.ours / f"{panel}.png").convert("RGB")
        image.thumbnail((575, 450), Image.Resampling.LANCZOS)
        x, y = (i % 3) * 600, (i // 3) * 500
        canvas.paste(image, (x + (600 - image.width) // 2, y + 40 + (450 - image.height) // 2))
        ImageDraw.Draw(canvas).text((x + 20, y + 10), panel.split("_")[0], font=font, fill="#243044")
    canvas.save(args.outdir / "overview.png", dpi=(150, 150))


if __name__ == "__main__":
    main()
