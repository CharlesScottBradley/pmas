"""
Unit tests for tools/visualize.py.

We do not validate pixel content; we validate that the function path
runs end-to-end, returns a Path, writes a non-empty file with the
expected MIME magic bytes, and surfaces sensible errors at the
boundary (empty CSV, short sequence, etc). The CLI is exercised via
subprocess.
"""

from __future__ import annotations

import csv
import json
import subprocess
import sys
import tempfile
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT))

# matplotlib backend pinning happens inside visualize.py; importing it
# here is sufficient.
from tools.visualize import (  # noqa: E402
    plot_fasta_batch,
    plot_from_csv,
    plot_mutation_comparison,
    plot_single_profile,
)
from tools.score_engine import load_parameters  # noqa: E402

PNG_MAGIC = b"\x89PNG\r\n\x1a\n"

ABETA42 = "DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA"
ALPHA_SYN = (
    "MDVFMKGLSKAKEGVVAAAEKTKQGVAEAAGKTKEGVLYVGSKTKEGVVHGVATVAEKTKEQVTNVGGAVVTGVTAVAQKTVEGAGSIAAATGFVKKDQLGKNEEGAPQEGILEDMPVDPDNEAYEMPSEEGYQDYEPEA"
)
IAPP_MATURE = "KCNTATCATQRLANFLVHSSNNFGAILSSTNVGSNTY"


def _is_png(path: Path) -> bool:
    with open(path, "rb") as f:
        head = f.read(8)
    return head == PNG_MAGIC


def test_plot_single_short_sequence_writes_png() -> None:
    params = load_parameters()
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "klvffaedv.png"
        result = plot_single_profile("KLVFFAEDVGSNKGAII", params, out)
        assert result == out
        assert out.exists()
        assert out.stat().st_size > 5_000  # rough sanity
        assert _is_png(out)
    print(f"test_plot_single_short_sequence_writes_png: PASS")


def test_plot_single_long_sequence_writes_png() -> None:
    """Alpha-synuclein at 140 aa is over the residue-strip cutoff (80)
    so default integer ticks are used. Plot must still render."""
    params = load_parameters()
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "alphasyn.png"
        plot_single_profile(ALPHA_SYN, params, out, title="α-synuclein")
        assert out.stat().st_size > 5_000
        assert _is_png(out)
    print("test_plot_single_long_sequence_writes_png: PASS")


def test_plot_components_panel_writes_png() -> None:
    params = load_parameters()
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "abeta_components.png"
        plot_single_profile(ABETA42, params, out,
                            with_components=True,
                            title="Aβ42 + components")
        assert out.stat().st_size > 10_000
        assert _is_png(out)
    print("test_plot_components_panel_writes_png: PASS")


def test_plot_mutation_comparison_writes_png() -> None:
    params = load_parameters()
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "abeta_E22Q.png"
        plot_mutation_comparison(ABETA42, "E22Q", params, out)
        assert out.stat().st_size > 10_000
        assert _is_png(out)
    print("test_plot_mutation_comparison_writes_png: PASS")


def test_plot_mutation_comparison_multi_mutation() -> None:
    params = load_parameters()
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "abeta_E22Q_D23N.png"
        plot_mutation_comparison(ABETA42, "E22Q,D23N", params, out)
        assert out.stat().st_size > 10_000
        assert _is_png(out)
    print("test_plot_mutation_comparison_multi_mutation: PASS")


def test_plot_short_sequence_raises() -> None:
    """Sequence below HEX cannot have a hex-window plot."""
    params = load_parameters()
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "tiny.png"
        try:
            plot_single_profile("KLVFF", params, out)
        except ValueError as e:
            assert "too short" in str(e).lower()
            print(f"test_plot_short_sequence_raises: PASS ({e})")
            return
    raise AssertionError("expected ValueError on length < HEX")


def test_plot_from_csv_roundtrip() -> None:
    """Build a per-residue CSV via proteome_scorer, then read it back
    via plot_from_csv. Schema must round-trip without modification."""
    from tools.proteome_scorer import per_residue_to_csv, FastaRecord
    params = load_parameters()
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        rec = FastaRecord("TEST", "ABETA42_TEST", "Abeta42 test",
                          "APP", "Homo sapiens", ABETA42)
        csv_path = td / "abeta42.csv"
        n = per_residue_to_csv(rec, csv_path, params)
        assert n == 37  # 42 - 6 + 1
        out = td / "abeta42_from_csv.png"
        plot_from_csv(csv_path, out, title="Aβ42 from CSV")
        assert out.stat().st_size > 5_000
        assert _is_png(out)
    print("test_plot_from_csv_roundtrip: PASS")


def test_plot_from_csv_empty_raises() -> None:
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        csv_path = td / "empty.csv"
        with open(csv_path, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=["position", "score_v05"])
            writer.writeheader()
        try:
            plot_from_csv(csv_path, td / "empty.png")
        except ValueError as e:
            assert "empty" in str(e).lower()
            print(f"test_plot_from_csv_empty_raises: PASS ({e})")
            return
    raise AssertionError("expected ValueError on empty CSV")


def test_plot_from_csv_missing_score_column_raises() -> None:
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        csv_path = td / "bad.csv"
        with open(csv_path, "w", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=["position", "weird_col"])
            writer.writeheader()
            writer.writerow({"position": "1", "weird_col": "0.5"})
        try:
            plot_from_csv(csv_path, td / "out.png")
        except ValueError as e:
            assert "score" in str(e).lower()
            print(f"test_plot_from_csv_missing_score_column_raises: PASS ({e})")
            return
    raise AssertionError("expected ValueError when no score column present")


def test_plot_fasta_batch_writes_per_record() -> None:
    """Two-record FASTA must produce two PNGs in the output directory."""
    params = load_parameters()
    fasta_text = (
        ">sp|TEST1|ABETA42 Abeta42 test\n"
        f"{ABETA42}\n"
        ">sp|TEST2|IAPP Mature human IAPP\n"
        f"{IAPP_MATURE}\n"
    )
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        fasta = td / "in.fasta"
        fasta.write_text(fasta_text)
        out_dir = td / "plots"
        files = plot_fasta_batch(fasta, out_dir, params)
        assert len(files) == 2
        for f in files:
            assert f.exists()
            assert _is_png(f)
            assert f.stat().st_size > 5_000
    print(f"test_plot_fasta_batch_writes_per_record: PASS")


def test_plot_fasta_batch_skips_short_records() -> None:
    """Records below HEX length are silently skipped, not errored."""
    params = load_parameters()
    fasta_text = (
        ">sp|TEST1|ABETA42 Abeta42\n"
        f"{ABETA42}\n"
        ">sp|TEST2|TOOSHORT Tiny peptide\n"
        "KLVFF\n"
    )
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        fasta = td / "in.fasta"
        fasta.write_text(fasta_text)
        out_dir = td / "plots"
        files = plot_fasta_batch(fasta, out_dir, params)
        assert len(files) == 1
        assert files[0].name.startswith("abeta42")
    print("test_plot_fasta_batch_skips_short_records: PASS")


def test_plot_invalid_residue_handled() -> None:
    """Non-standard residues are silently dropped via _clean_sequence
    upstream; the cleaned result must still be long enough."""
    params = load_parameters()
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "abeta_with_X.png"
        # Insert an X that gets cleaned out; remaining length is still 17.
        plot_single_profile("KLVFFAEDXVGSNKGAII", params, out)
        assert out.stat().st_size > 5_000
    print("test_plot_invalid_residue_handled: PASS")


# ---------------------------------------------------------------------------
# CLI smoke tests
# ---------------------------------------------------------------------------


def test_cli_single_sequence_positional() -> None:
    cli = REPO_ROOT / "tools" / "visualize.py"
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "cli_single.png"
        res = subprocess.run(
            [sys.executable, str(cli), "KLVFFAEDVGSNKGAII",
             "--output", str(out)],
            capture_output=True, text=True, timeout=120,
        )
        assert res.returncode == 0, res.stderr
        assert out.exists()
        assert _is_png(out)
    print("test_cli_single_sequence_positional: PASS")


def test_cli_mutation_overlay() -> None:
    cli = REPO_ROOT / "tools" / "visualize.py"
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "cli_mutation.png"
        res = subprocess.run(
            [sys.executable, str(cli), ABETA42,
             "--mutations", "E22Q",
             "--output", str(out)],
            capture_output=True, text=True, timeout=120,
        )
        assert res.returncode == 0, res.stderr
        assert _is_png(out)
    print("test_cli_mutation_overlay: PASS")


def test_cli_components_mode() -> None:
    cli = REPO_ROOT / "tools" / "visualize.py"
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "cli_components.png"
        res = subprocess.run(
            [sys.executable, str(cli), "KLVFFAEDVGSNKGAII",
             "--components", "--output", str(out)],
            capture_output=True, text=True, timeout=120,
        )
        assert res.returncode == 0, res.stderr
        assert _is_png(out)
    print("test_cli_components_mode: PASS")


def test_cli_fasta_batch() -> None:
    cli = REPO_ROOT / "tools" / "visualize.py"
    fasta_text = f">sp|TEST1|ABETA42 Abeta\n{ABETA42}\n"
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        fasta = td / "in.fasta"
        fasta.write_text(fasta_text)
        out_dir = td / "plots"
        res = subprocess.run(
            [sys.executable, str(cli),
             "--fasta", str(fasta),
             "--output-dir", str(out_dir)],
            capture_output=True, text=True, timeout=120,
        )
        assert res.returncode == 0, res.stderr
        files = list(out_dir.glob("*.png"))
        assert len(files) == 1
    print("test_cli_fasta_batch: PASS")


def test_cli_missing_args_errors() -> None:
    cli = REPO_ROOT / "tools" / "visualize.py"
    res = subprocess.run(
        [sys.executable, str(cli)],
        capture_output=True, text=True, timeout=30,
    )
    assert res.returncode != 0
    print("test_cli_missing_args_errors: PASS")


def test_cli_csv_mode() -> None:
    """End-to-end CLI for --csv mode using a freshly-built per-residue CSV."""
    from tools.proteome_scorer import per_residue_to_csv, FastaRecord
    params = load_parameters()
    cli = REPO_ROOT / "tools" / "visualize.py"
    with tempfile.TemporaryDirectory() as td:
        td = Path(td)
        rec = FastaRecord("TEST", "ABETA42_TEST", "Abeta42",
                          "APP", "Homo sapiens", ABETA42)
        csv_path = td / "abeta42.csv"
        per_residue_to_csv(rec, csv_path, params)
        out = td / "abeta_csv.png"
        res = subprocess.run(
            [sys.executable, str(cli),
             "--csv", str(csv_path),
             "--output", str(out)],
            capture_output=True, text=True, timeout=60,
        )
        assert res.returncode == 0, res.stderr
        assert _is_png(out)
    print("test_cli_csv_mode: PASS")


# ---------------------------------------------------------------------------
# Structural-context integration (Layer 3 slot 3).
# ---------------------------------------------------------------------------


def test_plot_single_with_anchor_shading() -> None:
    params = load_parameters()
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "abeta_anchor.png"
        plot_single_profile(ABETA42, params, out, with_anchor_shading=True,
                            title="Aβ42 + anchor shading")
        assert _is_png(out)
        assert out.stat().st_size > 5_000
    print("test_plot_single_with_anchor_shading: PASS")


def test_plot_single_with_z_impedance() -> None:
    params = load_parameters()
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "abeta_z.png"
        plot_single_profile(ABETA42, params, out, with_z_impedance=True,
                            title="Aβ42 + Z panel")
        assert _is_png(out)
        # Two-panel figure should be larger than one-panel.
        assert out.stat().st_size > 8_000
    print("test_plot_single_with_z_impedance: PASS")


def test_plot_single_with_anchor_and_z() -> None:
    params = load_parameters()
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "abeta_full.png"
        plot_single_profile(ABETA42, params, out,
                            with_anchor_shading=True,
                            with_z_impedance=True,
                            title="Aβ42 + anchor + Z")
        assert _is_png(out)
    print("test_plot_single_with_anchor_and_z: PASS")


def test_plot_single_with_classes_disabled() -> None:
    """with_classes=False must still render without error (uncolored ticks)."""
    params = load_parameters()
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "abeta_no_classes.png"
        plot_single_profile(ABETA42, params, out, with_classes=False)
        assert _is_png(out)
    print("test_plot_single_with_classes_disabled: PASS")


def test_plot_components_with_z_impedance() -> None:
    """Components mode + Z panel produces six-panel figure."""
    params = load_parameters()
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "abeta_components_z.png"
        plot_single_profile(ABETA42, params, out,
                            with_components=True,
                            with_z_impedance=True,
                            with_anchor_shading=True)
        assert _is_png(out)
        assert out.stat().st_size > 12_000
    print("test_plot_components_with_z_impedance: PASS")


def test_plot_mutation_with_z_impedance() -> None:
    """WT/MT overlay with Z-impedance panel."""
    params = load_parameters()
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "abeta_dutch_z.png"
        plot_mutation_comparison(ABETA42, "E22Q", params, out,
                                 with_z_impedance=True,
                                 with_anchor_shading=True,
                                 title="Aβ42 Dutch (E22Q)")
        assert _is_png(out)
    print("test_plot_mutation_with_z_impedance: PASS")


def test_plot_mutation_flemish_a21g_renders() -> None:
    """Flemish A21G ALPHA->BREAK should render without error
    (smoke test that class-coloring of new G tick does not crash)."""
    params = load_parameters()
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "abeta_flemish.png"
        plot_mutation_comparison(ABETA42, "A21G", params, out,
                                 with_anchor_shading=True,
                                 title="Aβ42 Flemish (A21G)")
        assert _is_png(out)
    print("test_plot_mutation_flemish_a21g_renders: PASS")


def test_cli_anchor_shading_flag() -> None:
    cli = REPO_ROOT / "tools" / "visualize.py"
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "anchor.png"
        res = subprocess.run(
            [sys.executable, str(cli), ABETA42,
             "--anchor-shading", "--output", str(out)],
            capture_output=True, text=True, timeout=60,
        )
        assert res.returncode == 0, res.stderr
        assert _is_png(out)
    print("test_cli_anchor_shading_flag: PASS")


def test_cli_z_impedance_flag() -> None:
    cli = REPO_ROOT / "tools" / "visualize.py"
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "zpanel.png"
        res = subprocess.run(
            [sys.executable, str(cli), ABETA42,
             "--z-impedance", "--output", str(out)],
            capture_output=True, text=True, timeout=60,
        )
        assert res.returncode == 0, res.stderr
        assert _is_png(out)
    print("test_cli_z_impedance_flag: PASS")


def test_cli_no_classes_flag() -> None:
    cli = REPO_ROOT / "tools" / "visualize.py"
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "noclass.png"
        res = subprocess.run(
            [sys.executable, str(cli), ABETA42,
             "--no-classes", "--output", str(out)],
            capture_output=True, text=True, timeout=60,
        )
        assert res.returncode == 0, res.stderr
        assert _is_png(out)
    print("test_cli_no_classes_flag: PASS")


def test_cli_combined_structural_flags() -> None:
    """--anchor-shading + --z-impedance + --mutations flow through the CLI."""
    cli = REPO_ROOT / "tools" / "visualize.py"
    with tempfile.TemporaryDirectory() as td:
        out = Path(td) / "combined.png"
        res = subprocess.run(
            [sys.executable, str(cli), ABETA42,
             "--mutations", "E22Q",
             "--anchor-shading", "--z-impedance",
             "--output", str(out)],
            capture_output=True, text=True, timeout=60,
        )
        assert res.returncode == 0, res.stderr
        assert _is_png(out)
    print("test_cli_combined_structural_flags: PASS")


def main() -> int:
    tests = [
        test_plot_single_short_sequence_writes_png,
        test_plot_single_long_sequence_writes_png,
        test_plot_components_panel_writes_png,
        test_plot_mutation_comparison_writes_png,
        test_plot_mutation_comparison_multi_mutation,
        test_plot_short_sequence_raises,
        test_plot_from_csv_roundtrip,
        test_plot_from_csv_empty_raises,
        test_plot_from_csv_missing_score_column_raises,
        test_plot_fasta_batch_writes_per_record,
        test_plot_fasta_batch_skips_short_records,
        test_plot_invalid_residue_handled,
        test_cli_single_sequence_positional,
        test_cli_mutation_overlay,
        test_cli_components_mode,
        test_cli_fasta_batch,
        test_cli_missing_args_errors,
        test_cli_csv_mode,
        test_plot_single_with_anchor_shading,
        test_plot_single_with_z_impedance,
        test_plot_single_with_anchor_and_z,
        test_plot_single_with_classes_disabled,
        test_plot_components_with_z_impedance,
        test_plot_mutation_with_z_impedance,
        test_plot_mutation_flemish_a21g_renders,
        test_cli_anchor_shading_flag,
        test_cli_z_impedance_flag,
        test_cli_no_classes_flag,
        test_cli_combined_structural_flags,
    ]
    failures = 0
    for t in tests:
        try:
            t()
        except AssertionError as e:
            print(f"{t.__name__}: FAIL - {e}")
            failures += 1
        except Exception as e:
            print(f"{t.__name__}: ERROR - {type(e).__name__}: {e}")
            failures += 1
    print(f"\n{len(tests) - failures}/{len(tests)} passed")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
