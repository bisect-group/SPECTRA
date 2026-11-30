#!/usr/bin/env python3
"""clean_toy_nets_2.py
Runs on `fir` via SLURM to produce an updated 4-formulation version of
`toy_nets_2.png` (`toy_nets_2.png` & `toy_nets_2.pdf`) removing the deprecated
`minNetDC` middle column so the figure matches `Supplementary.tex` ("SPECTRA
provides four optimization formulations: minNetLP, minNetMILP, tradeOff,
optimBiomass") and commit 69d2281.
"""

import os
import numpy as np
from PIL import Image

SRC = "/scratch/pavan/fig2_v2_paper/ms_build/Figures/toy_nets_2.png"
OUT_DIR = "/scratch/pavan/fig2_v2_paper/figures"


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    img = Image.open(SRC).convert("RGBA")
    w, h = img.size
    rgb = Image.new("RGB", (w, h), (255, 255, 255))
    rgb.paste(img, mask=img.split()[3])
    arr = np.array(rgb)

    row_white = np.all(arr >= 248, axis=2).mean(axis=1)
    y_top_candidates = np.where((np.arange(h) > int(0.35 * h)) & (np.arange(h) < int(0.45 * h)) & (row_white > 0.999))[0]
    y_bot_candidates = np.where((np.arange(h) > int(0.91 * h)) & (np.arange(h) < int(0.97 * h)) & (row_white > 0.999))[0]
    y_mid_start = int(np.median(y_top_candidates))
    y_mid_end = int(np.median(y_bot_candidates))

    mid = arr[y_mid_start:y_mid_end, :, :]
    col_nonwhite = (np.any(mid < 245, axis=2)).sum(axis=0)

    # Find exact pure-white divider x positions near x = 0.2*w, 0.4*w, 0.6*w, 0.8*w
    cuts = [0]
    for k in range(1, 5):
        center = int(k * w / 5)
        win = col_nonwhite[center - 120:center + 120]
        zero_xs = np.where(win == 0)[0]
        if len(zero_xs) == 0:
            cut_x = center - 120 + int(np.argmin(win))
        else:
            cut_x = center - 120 + int(np.median(zero_xs))
        cuts.append(cut_x)
    cuts.append(w)
    print(f"Detected 5 column cut boundaries: {cuts}")

    # Keep columns 0 (minNetLP), 1 (minNetMILP), 3 (tradeOff), 4 (optimBiomass); drop 2 (minNetDC)
    keep_indices = [0, 1, 3, 4]
    kept_crops = []
    for idx in keep_indices:
        x0, x1 = cuts[idx], cuts[idx + 1]
        nz = np.where(col_nonwhite[x0:x1] > 0)[0]
        cx0 = max(x0, x0 + int(nz[0]) - 6)
        cx1 = min(x1, x0 + int(nz[-1]) + 7)
        kept_crops.append(rgb.crop((cx0, y_mid_start, cx1, y_mid_end)))
        print(f"  Col {idx}: [{cx0}, {cx1}] (width={cx1 - cx0})")

    total_crops_w = sum(c.width for c in kept_crops)
    pad_lr = 40
    usable_w = w - 2 * pad_lr
    gap = max(20, int((usable_w - total_crops_w) / 3))
    actual_span = total_crops_w + 3 * gap
    start_x = int((w - actual_span) / 2)

    out_img = rgb.copy()
    out_img.paste(Image.new("RGB", (w, y_mid_end - y_mid_start), (255, 255, 255)), (0, y_mid_start))

    cur_x = start_x
    for c in kept_crops:
        out_img.paste(c, (cur_x, y_mid_start))
        cur_x += c.width + gap

    out_png = os.path.join(OUT_DIR, "toy_nets_2.png")
    out_pdf = os.path.join(OUT_DIR, "toy_nets_2.pdf")
    out_img.save(out_png)
    out_img.save(out_pdf, "PDF", resolution=300.0)
    print(f"Saved cleaned 4-formulation Toy Demo 4 figure: {out_png} & {out_pdf}")


if __name__ == "__main__":
    main()
