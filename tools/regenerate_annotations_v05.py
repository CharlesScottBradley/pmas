"""
Regenerate release/canonical_amyloids/ANNOTATIONS.md scores in place
under PMAS v0.5.

Strategy: walk the existing markdown, parse each score-table row by
(hex_sequence, position) to look up the new score in the regenerated
per-residue CSV, and rewrite the score + amyloid call columns. Header
labels and threshold values get a global v0.4 -> v0.5 / 1.987 -> 1.686
update.

The literature notes and section structure are preserved verbatim;
nothing in the prose changes.
"""

from __future__ import annotations

import csv
import re
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
CAN_DIR = REPO_ROOT / "release" / "canonical_amyloids"
ANNO = CAN_DIR / "ANNOTATIONS.md"
THRESHOLD_V05 = 1.686


def load_scores(slug: str) -> dict[tuple[str, int], float]:
    path = CAN_DIR / f"{slug}.csv"
    out: dict[tuple[str, int], float] = {}
    with open(path) as f:
        reader = csv.DictReader(f)
        for row in reader:
            hex_seq = row["hex_window"]
            pos = int(row["position"])
            score = float(row["score_v05"])
            out[(hex_seq, pos)] = score
    return out


def main() -> int:
    text = ANNO.read_text()

    # Build score lookup tables for every section we know about.
    proteins = [
        "abeta42", "iapp_mature_human", "alpha_synuclein_human",
        "tau_2n4r_human", "ttr_mature_human", "prp_human_23-230",
        "beta2m_mature_human", "huntingtin_exon1_q21_canonical",
        "sup35_nm_yeast", "lysozyme_d67h_human",
    ]
    scores_by_section = {p: load_scores(p) for p in proteins}

    # Walk the file line by line, track active protein section, rewrite
    # score + call columns.
    out_lines: list[str] = []
    current_section: str | None = None
    section_re = re.compile(r"^##\s+(\S+)\s*$")
    # Two table-row formats:
    #   | rank | pos | hex | score | call | note |
    #   | pos  | hex | score | call | uniprot_range | note |
    rank_row_re = re.compile(
        r"^(\|\s*\d+\s*\|\s*)(\d+)(\s*\|\s*)([A-Z]{6})(\s*\|\s*)([\d.]+)(\s*\|\s*)(amyloid|not_amyloid)(\s*\|.*)$"
    )
    lit_row_re = re.compile(
        r"^(\|\s*)(\d+)(\s*\|\s*)([A-Z]{6})(\s*\|\s*)([\d.]+)(\s*\|\s*)(amyloid|not_amyloid)(\s*\|.*)$"
    )

    rewritten = 0
    for line in text.splitlines():
        m = section_re.match(line)
        if m:
            cand = m.group(1)
            if cand in scores_by_section:
                current_section = cand
            else:
                current_section = None
            out_lines.append(line)
            continue

        # Header / table-header substitutions, applied globally.
        new_line = line
        new_line = new_line.replace("PMAS v0.4", "PMAS v0.5")
        new_line = new_line.replace("v0.4 amyloid_v1", "v0.5 amyloid_v1")
        new_line = new_line.replace("Score v0.4", "Score v0.5")
        new_line = new_line.replace("score v0.4", "score v0.5")
        new_line = new_line.replace("score_v04", "score_v05")
        new_line = new_line.replace(
            "(Youden-J on WaltzDB 2.0, n=1416 hexapeptides): **1.987**",
            "(Youden-J on WaltzDB 2.0, n=1415 hexapeptides): **1.686**"
        )

        if current_section is None:
            out_lines.append(new_line)
            continue

        scores = scores_by_section[current_section]

        m_rank = rank_row_re.match(new_line)
        m_lit = lit_row_re.match(new_line)
        m = m_rank or m_lit
        if not m:
            out_lines.append(new_line)
            continue

        if m_rank:
            prefix1, pos_str, sep1, hex_seq, sep2, _old_score, sep3, _old_call, suffix = m_rank.groups()
        else:
            prefix1, pos_str, sep1, hex_seq, sep2, _old_score, sep3, _old_call, suffix = m_lit.groups()

        pos = int(pos_str)
        new_score = scores.get((hex_seq, pos))
        if new_score is None:
            # Sequence-position pair not in CSV (likely typo or stale annotation).
            # Keep line unchanged.
            out_lines.append(new_line)
            continue

        new_call = "amyloid" if new_score >= THRESHOLD_V05 else "not_amyloid"
        new_score_str = f"{new_score:.4f}"
        rebuilt = f"{prefix1}{pos_str}{sep1}{hex_seq}{sep2}{new_score_str}{sep3}{new_call}{suffix}"
        out_lines.append(rebuilt)
        rewritten += 1

    ANNO.write_text("\n".join(out_lines) + "\n")
    print(f"Rewrote {rewritten} score rows under v0.5.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
