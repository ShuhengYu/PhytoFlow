"""Small vector glyphs for the catalogue, independent of the full case previews."""

import math

from .studio_catalog import COLORS


def thumbnail(key):
    out = []
    teal, orange, blue, plum, _gold = COLORS
    ink, grey = "#486174", "#DAE4EA"

    def path(d, color=ink, width=1.5, fill="none", opacity=1):
        out.append(
            f'<path d="{d}" stroke="{color}" stroke-width="{width}" fill="{fill}" '
            f'opacity="{opacity}" stroke-linejoin="round" stroke-linecap="round"/>'
        )

    def tile(x, y, w, h, c, a=1):
        out.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{c}" opacity="{a}" rx="1"/>')

    def dot(x, y, r, c):
        out.append(f'<circle cx="{x}" cy="{y}" r="{r}" fill="{c}"/>')

    def point(x, y, a, r):
        return round(x + r * math.cos(a), 2), round(y + r * math.sin(a), 2)

    if key in {"cis_track", "locus_arrows", "genome_windows"}:
        for i in range(4):
            y = 20 + 19 * i
            path(f"M17 {y}h126", grey, 2)
            for j in range(6 if key == "cis_track" else 4 if key == "locus_arrows" else 20):
                c = COLORS[(j * 7 + i) % 5]
                if key == "cis_track":
                    tile(20 + j * 20 + (i * 7 + j * 3) % 13, y - 6, 4, 12, c)
                elif key == "locus_arrows":
                    d = (-1) ** (i + j)
                    path(
                        f"M{35 + 31 * j - d * 11} {y - 4}h{17 * d}v-3l{7 * d} 7l{-7 * d} 7v-3h{-17 * d}Z",
                        c,
                        0.3,
                        c,
                    )
                else:
                    h = (i * 9 + j * 5) % 13 + 1
                    tile(18 + j * 6, y - h + 1, 5, h, COLORS[i], 0.9)
    elif key == "annotated_tree":
        path("M16 46H38V24H63V15H110 M63 24V34H110 M38 46V64H72V54H110 M72 64V78H110")
        for i, y in enumerate((15, 34, 54, 78)):
            dot(110, y, 4, COLORS[i // 2])
            tile(121, y - 6, (13, 19, 10, 22)[i], 12, COLORS[i // 2])
    elif key == "variant_lollipop":
        tile(16, 70, 128, 8, grey)
        for i, h in enumerate((21, 39, 18, 51, 14, 34, 23)):
            x = 22 + i * 19
            path(f"M{x} 70v-{h}", ink)
            dot(x, 70 - h, 5, COLORS[i % 3])
    elif key == "sequence_logo":
        for i in range(7):
            for j in range(2):
                h = (45, 32, 58, 25, 62, 41, 53)[i] if j == 0 else 12
                out.append(
                    f'<text x="{18 + i * 18}" y="{68 if not j else 81}" font-size="{h}" '
                    f'font-weight="bold" fill="{COLORS[(i + j) % 4]}" textLength="16" lengthAdjust="spacingAndGlyphs">'
                    f"{'ACGT'[(i + j) % 4]}</text>"
                )
    elif key in {
        "matrix_bubble",
        "annotated_matrix",
        "haplotype_tile",
        "field_layout",
        "ld_triangle",
        "corr_links",
    }:
        tri = key in ("ld_triangle", "corr_links")
        for i in range(5 if not tri else 6):
            for j in range(7 if not tri else 6 - i):
                x = 21 + j * 17 + (i * 8 if key == "ld_triangle" else 27 if tri else 0)
                y = 14 + 13 * i
                c = COLORS[(i // 2 + j // 2 if key in {"field_layout", "haplotype_tile"} else i + 2 * j) % 4]
                if key == "matrix_bubble":
                    dot(x + 7, y + 7, 2 + (i * 3 + j * 7) % 5, c)
                else:
                    tile(x, y, 15, 11, c, 0.42 + 0.11 * ((i + j * 3) % 6))
        if key == "annotated_matrix":
            tile(13, 14, 5, 24, blue)
            tile(13, 40, 5, 37, orange)
            tile(21, 7, 66, 4, plum)
            tile(89, 7, 49, 4, teal)
        if key == "field_layout":
            path("M19 38H139 M52 12V78 M87 12V78 M120 12V78", ink, 1)
        if key == "corr_links":
            for j in range(6):
                path(f"M45 {19 + j * 13}Q30 45 17 {28 + 32 * (j % 2)}", COLORS[j % 2], 1.7)
            dot(17, 28, 5, teal)
            dot(17, 60, 5, orange)
    elif key == "ancestry_q":
        for i in range(24):
            h = (i * 7) % 15 + 6 + (29 if i < 10 else 0)
            k = 9 + i % 4 * 3 if i < 15 else 32
            x = 16 + i * 5 + (7 if i > 10 else 0)
            tile(x, 15, 4, h, teal)
            tile(x, 15 + h, 4, k, orange)
            tile(x, 15 + h + k, 4, 66 - h - k, blue)
    elif key in {"assembly_nx", "pan_core_curve", "reaction_norm", "ecdf"}:
        path("M18 13V79H146", grey)
        lines = {
            "assembly_nx": ["M20 14H45V32H73V48H91V58H119V70H144", "M20 29H35V42H56V56H82V69H108V76H144"],
            "pan_core_curve": ["M20 54Q43 19 144 13", "M20 54Q57 77 144 74"],
            "ecdf": ["M20 75H44V61H61V45H74V21H93V13H144", "M20 75H65V68H86V52H109V32H129V13H144"],
            "reaction_norm": [
                "M27 63L64 42L103 39L140 16",
                "M27 36L64 28L103 53L140 64",
                "M27 54L64 71L103 24L140 35",
            ],
        }
        for i, line in enumerate(lines[key]):
            path(line, COLORS[i], 3.1)
            if key == "reaction_norm":
                for xy in line[1:].split("L"):
                    dot(*xy.split(), 4, COLORS[i])
    elif key in {"regional_assoc", "effect_concordance", "joint_marginal"}:
        if key == "joint_marginal":
            for j in range(12):
                h = 3 + int(13 * math.sin(j / 4))
                tile(18 + j * 9, 23 - h, 8, h, blue, 0.7)
                tile(129, 25 + j * 5, h, 4, teal, 0.7)
        elif key == "effect_concordance":
            path("M80 10V86 M18 48H143", grey)
        else:
            path("M17 79H145 M17 63Q52 30 80 61T144 30", orange)
        for j in range(51):
            x = 21 + (j * 41) % 102
            y = 73 - (x - 20) * 0.39 + (j * 7) % 20 - 10
            if key == "regional_assoc":
                y = 18 + abs(x - 77) * 0.8 + j % 6 * 3
            dot(x, y, 2.3, orange if x > 81 and key != "joint_marginal" else teal)
    elif key in {"network_comparison", "enrichment_map", "categorical_chord"}:
        for n, cx in enumerate([44, 116] if key == "network_comparison" else [80]):
            radius = 26 if key == "network_comparison" else 33
            for i in range(7):
                a, b = point(cx, 48, 2 * math.pi * i / 7, radius)
                x, y = point(cx, 48, 2 * math.pi * (i + 2 + n) / 7, radius)
                if key == "categorical_chord":
                    path(f"M{a} {b}Q80 48 {x} {y}", COLORS[i % 5], 6, opacity=0.5)
                    e, f = point(cx, 48, 2 * math.pi * (i + 0.84) / 7, radius)
                    path(f"M{a} {b}A33 33 0 0 1 {e} {f}", COLORS[i % 5], 6)
                else:
                    path(f"M{a} {b}L{x} {y}", grey, 2)
            if key != "categorical_chord":
                for i in range(7):
                    dot(*point(cx, 48, 2 * math.pi * i / 7, radius), 4 + i % 3, COLORS[i % 4])
    elif key == "rank_enrichment":
        path("M15 54H145", grey)
        path("M17 54L28 34L33 37L41 17L48 27L56 14L83 37L88 33L106 48L112 43L137 60L143 54", teal, 2.7)
        for j in (22, 26, 28, 35, 40, 46, 50, 56, 62, 77, 86, 110, 135):
            path(f"M{j} 65v13", ink, 2)
    elif key == "nested_treemap":
        for i, coords in enumerate(
            (
                (18, 14, 64, 41),
                (18, 57, 30, 25),
                (50, 57, 32, 25),
                (84, 14, 33, 68),
                (119, 14, 23, 24),
                (119, 40, 23, 42),
            )
        ):
            tile(*coords, COLORS[i % 5])
    elif key == "forest_interval":
        path("M80 10V85", grey, 2)
        for i, x in enumerate((48, 65, 107, 92, 119)):
            path(f"M{x - 22} {16 + i * 16}h44", COLORS[i % 2], 2)
            tile(x - 4, 12 + i * 16, 8, 8, COLORS[i % 2])
    elif key == "paired_change":
        for i in range(7):
            j = i * 17 % 56
            path(f"M32 {30 + i * 8}L92 {12 + j}", grey)
            dot(32, 30 + i * 8, 3, teal)
            dot(92, 12 + j, 3, orange)
            dot(119 + i % 3 * 5, 22 + j * 0.8, 3, blue)
    elif key == "ridge_density":
        for i in range(4):
            y = 34 + i * 16
            x = 36 + i * 15
            path(
                f"M16 {y}C{x} {y} {x} {y - 55} {x + 24} {y - 22}S128 {y - 4} 144 {y}Z",
                COLORS[i],
                1,
                COLORS[i],
                0.84,
            )
    elif key == "ternary":
        path("M80 9L22 82H138Z M51 46H109L80 82Z", grey)
        for i in range(21):
            dot(44 + i * 13 % 75, 33 + abs(i * 13 % 75 - 35) + i % 5 * 3, 3, COLORS[i % 3])
    else:
        raise KeyError(key)
    return "".join(out)
