#!/usr/bin/env bash
# PMAS container entrypoint dispatcher.
# Subcommands:
#   score                single-sequence or FASTA scoring (wraps tools/score_engine.py)
#   proteome             per-protein summary CSV (wraps tools/proteome_scorer.py --mode proteome)
#   per-residue          per-position CSV per FASTA record
#                        (wraps tools/proteome_scorer.py --mode per-residue)
#   mutate               wildtype-vs-mutant comparison (wraps tools/mutation_scorer.py)
#   visualize            per-residue PMAS profile plot (wraps tools/visualize.py)
#   structural-context   Chou-Fasman / Hovmöller class + Z + anchor sidecar
#                        (wraps tools/structural_context.py)
#   coaggregate          two-sequence co-aggregation compatibility scorer
#                        (wraps tools/coaggregation_scorer.py)
#   test                 run the unit-test suite (all five test files)
#   help                 this message

set -euo pipefail

cmd="${1:-help}"
shift || true

case "$cmd" in
  score)
    exec python /opt/pmas/tools/score_engine.py "$@"
    ;;
  proteome)
    exec python /opt/pmas/tools/proteome_scorer.py --mode proteome "$@"
    ;;
  per-residue)
    exec python /opt/pmas/tools/proteome_scorer.py --mode per-residue "$@"
    ;;
  mutate)
    exec python /opt/pmas/tools/mutation_scorer.py "$@"
    ;;
  visualize)
    exec python /opt/pmas/tools/visualize.py "$@"
    ;;
  structural-context)
    exec python /opt/pmas/tools/structural_context.py "$@"
    ;;
  coaggregate)
    exec python /opt/pmas/tools/coaggregation_scorer.py "$@"
    ;;
  test)
    python /opt/pmas/tests/test_score_engine.py
    python /opt/pmas/tests/test_mutation_scorer.py
    python /opt/pmas/tests/test_visualize.py
    python /opt/pmas/tests/test_structural_context.py
    exec python /opt/pmas/tests/test_coaggregation_scorer.py
    ;;
  help|--help|-h|"")
    cat <<'EOF'
PMAS - Polar-Multipole Amyloid Scoring

Subcommands:
  score        Single-sequence / FASTA scoring.
                 pmas score --sequence KLVFFAE
                 pmas score --fasta /work/in.fasta --score-fn amyloid_v1
                 pmas score --sequence VVPVVV --score-fn amyloid_v1_simple
                 pmas score --sequence VIGIAQ --score-fn amyloid_v1_legacy
  proteome     Per-protein summary CSV (sliding hex window).
                 pmas proteome --input /work/in.fasta --output /work/out.csv
  per-residue  Per-position CSV per FASTA record.
                 pmas per-residue --input /work/in.fasta --output /work/out_dir/
  mutate       Wildtype vs mutant comparison.
                 pmas mutate KLVFFAE F4A
                 pmas mutate KLVFFAE F4A,V3I --json
                 pmas mutate DAEFRHDSGYEVHHQKLVFFAEDVGSNKGAIIGLMVGGVVIA E22Q
  visualize    Render a per-residue PMAS profile plot (PNG/SVG/PDF).
                 pmas visualize KLVFFAEDVGSNKGAII --output /work/abeta.png
                 pmas visualize ABETA42_SEQ --mutations E22Q --output /work/dutch.png
                 pmas visualize ABETA42_SEQ --components --output /work/abeta_full.png
                 pmas visualize ABETA42_SEQ --z-impedance --anchor-shading --output /work/full.png
                 pmas visualize --fasta /work/in.fasta --output-dir /work/plots/
  structural-context   Chou-Fasman / Hovmöller annotation sidecar.
                 pmas structural-context KLVFFAEDVGSNKGAII
                 pmas structural-context ABETA42_SEQ E22Q --hex-delta 0.041
                 pmas structural-context ABETA42_SEQ A21G --json
  coaggregate  Two-sequence co-aggregation compatibility scorer.
                 pmas coaggregate ABETA42_SEQ SYNUCLEIN_SEQ
                 pmas coaggregate --fasta-pair /work/pair.fasta --json
  test         Run the unit-test suite (engine + mutation + visualize + structural + coaggregate).
                 pmas test
  help         This message.

Mount your work directory at /work. Example:
  docker run --rm -v "$(pwd)":/work pmas score --sequence KLVFFAE

Parameters live at /opt/pmas/release/parameters.yml. Override with
--params /your/path.yml on the score, proteome, per-residue, mutate,
visualize, and coaggregate subcommands. The structural-context
subcommand has no parameter file (it reads only the standard 20-aa
class assignment and the canonical Z table).
EOF
    exit 0
    ;;
  *)
    echo "pmas: unknown subcommand '$cmd' (try 'help')" >&2
    exit 64
    ;;
esac
