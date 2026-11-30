#!/usr/bin/env python3
"""
render_fig3b_phylo_fir.py
Programmatically regenerates Figure 3b (gapFillAGORA.svg -> .pdf & .png) on fir
from the exact vector iTOL tree (`tree1 (1).svg`) and our new 7,302-model
CLEAN-weighted minNetMILP gap-filled AGORA2 database (`summary_agora2_db_gapfill_7302.csv`).
Also exports:
  - Data_S9_AGORA2_GapFilling_7302.csv (all 7,302 strains with sequence/weighting regime)
  - dataset_simplebar_ag2_clean.txt & dataset_simplebar_ag3_clean.txt (updated iTOL files)
"""
import csv
import math
import os
import re
import subprocess
import xml.etree.ElementTree as ET

SVG_NS = "http://www.w3.org/2000/svg"
ET.register_namespace("", SVG_NS)

# Exact manuscript colors matching gapFillAGORA.png & color_changer.ipynb
COL_AG2_HEX = "#5b84ad"     # Steel-navy (#004080 blended over white, matching original Fig. 3b)
COL_AG2_RING = "#004080"    # Deep navy reference line for 400 scale
COL_AG3_HEX = "#80c080"     # Exact sage green from color_changer.ipynb (128, 192, 128)
COL_AG3_TEXT = "#5ca65c"    # Crisp readable sage green for outer 0 / 400 scale labels
COL_INK = "#111827"

SCALE_PER_RXN = 525.27906 / 400.0   # Exact iTOL scale: 1.31319765 SVG units per reaction
R_INNER_0 = 4517.78613
R_INNER_400 = R_INNER_0 + 400.0 * SCALE_PER_RXN   # 5043.06519
R_OUTER_0 = 5819.16499
R_OUTER_400 = R_OUTER_0 + 400.0 * SCALE_PER_RXN   # 6344.44405
R_OUTER_BORDER = 6690.0


def parse_wedge_midpoint(d_str, rot_deg=-150.0):
    """Find the inner-arc midpoint & root radius of a rangeHolder wedge path in screen coords."""
    # Path format: M x1,y1 l dx1,dy1 c ... c ... l dx2,dy2 c ... (last inner arc returns to x1,y1)
    # Easier: sample all absolute points along the path or parse M (start inner) and inner arc end.
    tokens = re.findall(r"[MmLlCc]|[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", d_str)
    cx, cy = 0.0, 0.0
    pts = []
    i = 0
    cmd = None
    while i < len(tokens):
        t = tokens[i]
        if t.isalpha():
            cmd = t
            i += 1
            continue
        if cmd == "M":
            cx, cy = float(tokens[i]), float(tokens[i + 1])
            pts.append((cx, cy))
            i += 2
        elif cmd == "l":
            cx += float(tokens[i])
            cy += float(tokens[i + 1])
            pts.append((cx, cy))
            i += 2
        elif cmd == "c":
            # relative cubic bezier: dx1,dy1 dx2,dy2 dx,dy
            cx += float(tokens[i + 4])
            cy += float(tokens[i + 5])
            pts.append((cx, cy))
            i += 6
        else:
            i += 1

    # Inner corners have minimum radius (~2100..3300); outer corners have ~4500
    r0 = math.hypot(pts[0][0], pts[0][1])
    inner_pts = [p for p in pts if abs(math.hypot(p[0], p[1]) - r0) < 25.0]
    rad = math.radians(rot_deg)
    ca, sa = math.cos(rad), math.sin(rad)

    angles = []
    for px, py in inner_pts:
        rx = px * ca - py * sa
        ry = px * sa + py * ca
        angles.append(math.atan2(ry, rx))

    if len(angles) >= 2:
        a1, a2 = angles[0], angles[-1]
        # shortest angular midpoint
        diff = (a2 - a1 + math.pi) % (2 * math.pi) - math.pi
        amid = a1 + 0.5 * diff
    else:
        amid = angles[0]

    return r0, amid


def export_data_s9_and_itol(tax_csv, sum_csv, out_dir):
    with open(tax_csv, newline="") as f:
        tax_rows = list(csv.DictReader(f))
    with open(sum_csv, newline="") as f:
        sum_map = {r["model"]: r for r in csv.DictReader(f)}

    s9_path = os.path.join(out_dir, "Data_S9_AGORA2_GapFilling_7302.csv")
    ag2_itol = os.path.join(out_dir, "dataset_simplebar_ag2_clean.txt")
    ag3_itol = os.path.join(out_dir, "dataset_simplebar_ag3_clean.txt")

    fieldnames = [
        "MicrobeID",
        "NCBITaxonomyID",
        "Kingdom",
        "Phylum",
        "Class",
        "Order",
        "Family",
        "Genus",
        "Species",
        "RefSeqID",
        "GCFID",
        "Protein_Sequence_Available",
        "GapFilling_Weight_Regime",
        "No_of_rxns_AGORA2",
        "No_of_blocked_rxns_AGORA2",
        "No_of_blocked_rxns_post_gapfilling",
        "No_of_unblocked_rxns",
        "No_of_newly_added_rxns",
        "No_of_rxns_post_gapfilling",
    ]

    taxid_to_counts = {}
    n_seq, n_unseq = 0, 0
    unseq_has_gcf = 0

    with open(s9_path, "w", newline="") as fs9:
        writer = csv.DictWriter(fs9, fieldnames=fieldnames)
        writer.writeheader()
        for tr in tax_rows:
            mid = tr["MicrobeID"]
            sr = sum_map[mid]
            tid = str(tr["NCBITaxonomyID"]).strip()
            has_clean = int(sr["has_clean"]) == 1
            if has_clean:
                n_seq += 1
            else:
                n_unseq += 1
                if str(tr.get("GCFID", "")).strip() not in ("", "NaN", "nan"):
                    unseq_has_gcf += 1

            ag2_blk = int(sr["n_blkd_ag2"])
            ag3_blk = int(sr["n_blkd_ag3"])
            taxid_to_counts[tid] = (ag2_blk, ag3_blk)

            writer.writerow({
                "MicrobeID": mid,
                "NCBITaxonomyID": tid,
                "Kingdom": tr.get("Kingdom", ""),
                "Phylum": tr.get("Phylum", ""),
                "Class": tr.get("Class", ""),
                "Order": tr.get("Order", ""),
                "Family": tr.get("Family", ""),
                "Genus": tr.get("Genus", ""),
                "Species": tr.get("Species", ""),
                "RefSeqID": "" if str(tr.get("RefSeqID", "")) in ("NaN", "nan") else tr.get("RefSeqID", ""),
                "GCFID": "" if str(tr.get("GCFID", "")) in ("NaN", "nan") else tr.get("GCFID", ""),
                "Protein_Sequence_Available": "Yes" if has_clean else "No",
                "GapFilling_Weight_Regime": "CLEAN_2tier_weighted" if has_clean else "Unweighted_w1_fallback",
                "No_of_rxns_AGORA2": int(sr["n_rxns_ag2"]),
                "No_of_blocked_rxns_AGORA2": ag2_blk,
                "No_of_blocked_rxns_post_gapfilling": ag3_blk,
                "No_of_unblocked_rxns": int(sr["n_unblocked"]),
                "No_of_newly_added_rxns": int(sr["n_added"]),
                "No_of_rxns_post_gapfilling": int(sr["n_rxns_ag3"]),
            })

    for path, label, col, idx in [
        (ag2_itol, "Blkd_AG2", COL_AG2_HEX, 0),
        (ag3_itol, "Blkd_AG3", COL_AG3_HEX, 1),
    ]:
        with open(path, "w") as fi:
            fi.write(f"DATASET_SIMPLEBAR\nSEPARATOR COMMA\nDATASET_LABEL,{label}\nCOLOR,{col}\n")
            fi.write("DATASET_SCALE,0,400,800\nDASHED_LINES,0\nDATA\n")
            for tr in tax_rows:
                tid = str(tr["NCBITaxonomyID"]).strip()
                sr = sum_map[tr["MicrobeID"]]
                val = int(sr["n_blkd_ag2"]) if idx == 0 else int(sr["n_blkd_ag3"])
                fi.write(f"{tid},{val}\n")

    print(f"Exported Data_S9 ({n_seq} CLEAN-weighted, {n_unseq} unweighted fallback; unseq with GCF={unseq_has_gcf}): {s9_path}")
    return taxid_to_counts


def build_fig3b_svg(svg_in, taxid_to_counts, out_dir):
    tree = ET.parse(svg_in)
    root = tree.getroot()
    mh = [el for el in root if el.attrib.get("id") == "mainHolder"][0]
    rh = [el for el in mh if el.attrib.get("id") == "rangeHolder"][0]
    th = [el for el in mh if el.attrib.get("id") == "treeHolder"][0]
    dh = [el for el in mh if el.attrib.get("id") == "datasetHolder"][0]

    # 1. Map every leaf ray angle -> NCBITaxonomyID and remove tiny leaf TaxID texts
    leaf_angles = {}
    for g in th:
        to_remove = []
        for c in g:
            if c.tag.endswith("text"):
                tr_str = c.attrib.get("transform", "rotate(0)")
                m = re.search(r"rotate\(([-0-9.]+)\)", tr_str)
                ang = float(m.group(1)) if m else 0.0
                x = float(c.attrib.get("x", "0"))
                ray = ang + 180.0 if x < 0 else ang
                while ray > 180.0:
                    ray -= 360.0
                while ray <= -180.0:
                    ray += 360.0
                leaf_angles[round(ray, 2)] = (c.text or "").strip()
                to_remove.append(c)
        for c in to_remove:
            g.remove(c)

    # 2. Update every <rect> bar in datasetHolder with new 7,302-DB counts & manuscript colors
    # Also remove old default iTOL text/path elements in dh so we draw crisp custom concentric arcs
    rects_only = [el for el in dh if el.tag.endswith("rect")]
    for el in list(dh):
        if not el.tag.endswith("rect"):
            dh.remove(el)

    updated_inner, updated_outer = 0, 0
    for r in rects_only:
        tr_str = r.attrib.get("transform", "rotate(0)")
        m = re.search(r"rotate\(([-0-9.]+)\)", tr_str)
        ang = float(m.group(1)) if m else 0.0
        while ang > 180.0:
            ang -= 360.0
        while ang <= -180.0:
            ang += 360.0
        tid = leaf_angles.get(round(ang, 2))
        x_pos = float(r.attrib.get("x", "0"))
        is_inner = abs(x_pos - R_INNER_0) < 100.0

        if tid and tid in taxid_to_counts:
            ag2_blk, ag3_blk = taxid_to_counts[tid]
            if is_inner:
                r.attrib["width"] = f"{ag2_blk * SCALE_PER_RXN:.5f}"
                updated_inner += 1
            else:
                r.attrib["width"] = f"{ag3_blk * SCALE_PER_RXN:.5f}"
                updated_outer += 1

        if is_inner:
            r.attrib["fill"] = COL_AG2_HEX
            r.attrib["fill-opacity"] = "0.92"
        else:
            r.attrib["fill"] = COL_AG3_HEX
            r.attrib["fill-opacity"] = "1.0"

    print(f"Updated datasetHolder bars: inner={updated_inner}, outer={updated_outer}")

    # 3. Set full square-plus-legend canvas geometry
    # Canvas: 2280 x 2400; tree center at (1140, 1135); scale = 0.1585 -> outer border r=6690*0.1585 = 1060.4 px
    W, H = 2280, 2400
    CX, CY = 1140.0, 1135.0
    S = 0.1585

    root.attrib["width"] = str(W)
    root.attrib["height"] = str(H)
    root.attrib["viewBox"] = f"0 0 {W} {H}"

    # Add solid white background rectangle at index 0
    bg = ET.Element(f"{{{SVG_NS}}}rect", {
        "x": "0", "y": "0", "width": str(W), "height": str(H), "fill": "#ffffff"
    })
    root.insert(0, bg)

    mh.attrib["transform"] = f"translate({CX},{CY}) rotate(-150) scale({S},{S})"

    # 4. Draw crisp concentric reference circles/arcs in screen-space overlay group
    overlay = ET.SubElement(root, f"{{{SVG_NS}}}g", {"id": "publicationOverlay"})

    def arc_path(cx, cy, radius_svg, deg_start, deg_end):
        """SVG arc in screen degrees (0=right, 90=down, -90=up, -180/180=left)."""
        R = radius_svg * S
        a1, a2 = math.radians(deg_start), math.radians(deg_end)
        x1, y1 = cx + R * math.cos(a1), cy + R * math.sin(a1)
        x2, y2 = cx + R * math.cos(a2), cy + R * math.sin(a2)
        span = (deg_end - deg_start) % 360.0
        large = 1 if span > 180.0 else 0
        return f"M {x1:.2f} {y1:.2f} A {R:.2f} {R:.2f} 0 {large} 1 {x2:.2f} {y2:.2f}"

    # Notice the open wedge gap in screen degrees is between -160.2 deg (top of Lactobacillales)
    # and -149.8 deg (Archaea). Bars run clockwise from -149.8 deg around through 0, +90, +180/-180 to -160.2 deg!
    GAP_START = -149.8   # clockwise start of tree
    GAP_END = 199.8      # -160.2 + 360 = 199.8 (349.6 deg span!)

    # Inner 0 baseline arc & Inner 400 scale arc (matching original gapFillAGORA.png)
    ET.SubElement(overlay, f"{{{SVG_NS}}}path", {
        "d": arc_path(CX, CY, R_INNER_0, GAP_START, GAP_END),
        "fill": "none", "stroke": COL_INK, "stroke-width": "3.0"
    })
    ET.SubElement(overlay, f"{{{SVG_NS}}}path", {
        "d": arc_path(CX, CY, R_INNER_400, GAP_START, GAP_END),
        "fill": "none", "stroke": COL_AG2_RING, "stroke-width": "4.2"
    })

    # Outer 0 full circle & Outer border full circle (matching original gapFillAGORA.png)
    ET.SubElement(overlay, f"{{{SVG_NS}}}circle", {
        "cx": f"{CX}", "cy": f"{CY}", "r": f"{R_OUTER_0 * S:.2f}",
        "fill": "none", "stroke": COL_INK, "stroke-width": "3.6"
    })
    ET.SubElement(overlay, f"{{{SVG_NS}}}circle", {
        "cx": f"{CX}", "cy": f"{CY}", "r": f"{R_OUTER_BORDER * S:.2f}",
        "fill": "none", "stroke": COL_INK, "stroke-width": "4.2"
    })

    # Scale labels "0" and "400" inside the 10-o'clock wedge opening (around -155.2 deg)
    ang_lbl = math.radians(-155.2)
    rot_lbl = -155.2 + 90.0   # tangential tilt (-65.2 deg, reading upright from bottom-left to top-right)
    for r_svg, txt, col in [
        (R_INNER_0 + 40, "0", "#3d6a99"),
        (R_INNER_400 + 35, "400", "#3d6a99"),
        (R_OUTER_0 + 45, "0", COL_AG3_TEXT),
        (R_OUTER_400 + 35, "400", COL_AG3_TEXT),
    ]:
        R = r_svg * S
        lx = CX + R * math.cos(ang_lbl)
        ly = CY + R * math.sin(ang_lbl)
        ET.SubElement(overlay, f"{{{SVG_NS}}}text", {
            "x": f"{lx:.2f}", "y": f"{ly:.2f}",
            "transform": f"rotate({rot_lbl:.2f},{lx:.2f},{ly:.2f})",
            "font-family": "DejaVu Sans, Arial, Helvetica, sans-serif",
            "font-size": "35",
            "font-weight": "bold",
            "fill": col,
            "text-anchor": "middle",
            "dominant-baseline": "central",
        }).text = txt

    # 5. Add all 20 clade labels at their exact inner wedge root positions (matching gapFillAGORA.png)
    # Map rangeHolder index -> (Label, dx_px, dy_px, anchor) fine-tuned to avoid any overlap
    clade_specs = {
        0:  ("Gammaproteobacteria",     -55, -185, "start"),
        8:  ("Betaproteobacteria",       12,   12, "start"),
        11: ("Alphaproteobacteria",      10,   38, "start"),
        5:  ("Campylobacterota",       -125,  -62, "start"),
        6:  ("Bacteroidota",             18,   28, "start"),
        19: ("Synergistota",            -95,  -18, "start"),
        18: ("Thermodesulfobacteriota", -32,   -2, "start"),
        17: ("Spirochaeta",            -135,   26, "start"),
        10: ("Fusobacteriota",           36,   54, "start"),
        20: ("Archaea",                  18,   22, "start"),
        1:  ("Lactobacillales",        -140,  220, "start"),
        2:  ("Staphylococcaceae",        25,   55, "end"),
        7:  ("Bacillaceae",              -8,   38, "start"),
        12: ("Listeriaceae",              6,    0, "start"),
        16: ("Paenibacillaceae",         12,   44, "start"),
        4:  ("Clostridia",               12,   22, "start"),
        9:  ("Negativicutes",            10,   -2, "start"),
        13: ("Erysipelotrichia",         14,   22, "start"),
        15: ("Tissierellia",             16,   46, "start"),
        3:  ("Actinomycetota",           45,   45, "start"),
        14: ("Mycoplasmatota",           45,   16, "start"),
    }

    rad_mh = math.radians(-150.0)
    ca_mh, sa_mh = math.cos(rad_mh), math.sin(rad_mh)

    for idx, (name, dx, dy, anchor) in clade_specs.items():
        p = rh[idx]
        m = re.match(r"M([-0-9.]+),([-0-9.]+)", p.attrib["d"])
        x0, y0 = float(m.group(1)), float(m.group(2))
        # Screen position of first inner corner
        sx = CX + (x0 * ca_mh - y0 * sa_mh) * S + dx
        sy = CY + (x0 * sa_mh + y0 * ca_mh) * S + dy

        t_el = ET.SubElement(overlay, f"{{{SVG_NS}}}text", {
            "x": f"{sx:.2f}",
            "y": f"{sy:.2f}",
            "font-family": "DejaVu Sans, Arial, Helvetica, sans-serif",
            "font-size": "28",
            "font-weight": "500",
            "text-anchor": anchor,
            "paint-order": "stroke",
            "stroke": "#ffffff",
            "stroke-width": "4.5",
            "stroke-linejoin": "round",
        })
        sp_star = ET.SubElement(t_el, f"{{{SVG_NS}}}tspan", {"fill": "#dc2626", "font-weight": "bold"})
        sp_star.text = "*"
        sp_name = ET.SubElement(t_el, f"{{{SVG_NS}}}tspan", {"fill": "#111827"})
        sp_name.text = name

    # 6. Bottom Legend matching original gapFillAGORA.png
    leg_y = 2318
    # Left item: Steel-Navy square + "# of blocked reactions in AGORA2"
    ET.SubElement(overlay, f"{{{SVG_NS}}}rect", {
        "x": "125", "y": str(leg_y - 38), "width": "64", "height": "50",
        "fill": COL_AG2_HEX, "fill-opacity": "0.92"
    })
    ET.SubElement(overlay, f"{{{SVG_NS}}}text", {
        "x": "204", "y": str(leg_y),
        "font-family": "DejaVu Sans, Arial, Helvetica, sans-serif",
        "font-size": "42", "font-weight": "bold", "fill": COL_INK
    }).text = "# of blocked reactions in AGORA2"

    # Right item: Sage-Green square + "# of blocked reactions post gap filling"
    ET.SubElement(overlay, f"{{{SVG_NS}}}rect", {
        "x": "1165", "y": str(leg_y - 38), "width": "64", "height": "50",
        "fill": COL_AG3_HEX
    })
    ET.SubElement(overlay, f"{{{SVG_NS}}}text", {
        "x": "1244", "y": str(leg_y),
        "font-family": "DejaVu Sans, Arial, Helvetica, sans-serif",
        "font-size": "42", "font-weight": "bold", "fill": COL_INK
    }).text = "# of blocked reactions post gap filling"

    svg_out = os.path.join(out_dir, "gapFillAGORA.svg")
    pdf_out = os.path.join(out_dir, "gapFillAGORA.pdf")
    png_out = os.path.join(out_dir, "gapFillAGORA.png")

    tree.write(svg_out, encoding="utf-8", xml_declaration=True)
    subprocess.run(["rsvg-convert", "-f", "pdf", "-o", pdf_out, svg_out], check=True)
    subprocess.run(["rsvg-convert", "-f", "png", "-w", "2400", "-o", png_out, svg_out], check=True)
    print("Saved Fig 3b:", pdf_out, png_out)


if __name__ == "__main__":
    base = "/home/pavan/scratch/q_4_2"
    tax_csv = f"{base}/results_agora_db/agora2_taxonomy_7302.csv"
    sum_csv = f"{base}/results_agora_db/summary_agora2_db_gapfill_7302.csv"
    svg_in = f"{base}/phylo_assets/tree1 (1).svg"
    out_dir = f"{base}/figs_final"
    os.makedirs(out_dir, exist_ok=True)

    taxid_to_counts = export_data_s9_and_itol(tax_csv, sum_csv, out_dir)
    build_fig3b_svg(svg_in, taxid_to_counts, out_dir)
