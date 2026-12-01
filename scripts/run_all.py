"""Regenerate every number, table and figure of the manuscript, in order.

This is the single command that the Availability of data and materials section
of the manuscript refers to. The chain has eleven steps with dependencies
between them, and running one of them on its own leaves the outputs of the
others stale.

The chain starts with three GEARS scripts that read only files in the
repository: gears/14 (trivial reference and specificity tests), gears/16
(neighbours of SP1 in the GEARS GO graph, which needs the output of gears/14)
and gears/12 (drug against knockout on the common universe, once with each
comparator). They write the v3 aligned tables, the normalised TSVs and the JSON
files that paper_statistics.py reads next. The cluster scripts gears/13 and
gears/15 are not part of the chain: their compact outputs are versioned in
results/trivial_references/ and gears/14 checks them.

All eleven steps always run. There is deliberately no incremental rebuild: the
whole chain takes about a minute, most of it in the bootstrap of gears/14, and
the failure it guards against is precisely regenerating one part and leaving
the rest stale.

    python scripts/run_all.py

Stops at the first error and returns its exit code.
"""
import subprocess
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent

# (script and arguments relative to scripts/, what it produces)
STEPS = [
    (["gears/14_trivial_reference_tests.py"],
     "trivial reference, specificity, v3 tables and normalised TSVs"),
    (["gears/16_sp1_go_neighbours.py"], "SP1 neighbours in the GEARS GO graph, needs gears/14"),
    (["gears/12_drug_vs_ko_common_universe.py"],
     "drug against KO on the common universe, unnormalised comparator"),
    (["gears/12_drug_vs_ko_common_universe.py", "--aligned",
      "results/gears_pilot/gears_vs_gwps_aligned_v3.csv", "--ko-col", "real_log_norm", "--suffix", "_norm"],
     "the same with the normalised comparator"),
    (["paper_statistics.py"], "primary CSV/TSV files -> paper_statistics.json"),
    (["heterogeneity_and_mapping.py"], "Cochran Q, I2 and identifier mapping"),
    (["power_analysis.py"], "power per pilot, needs paper_statistics.json"),
    (["multiplicity_and_ci.py"], "global FDR and intervals, needs the same JSON"),
    (["make_supplementary.py"], "Additional files 1 to 4, needs power and multiplicity"),
    (["make_figures.py"], "the four figures, from the JSON files"),
    (["check_manuscript_numbers.py"], "checks the .tex against the data and fails on any mismatch"),
]


def main():
    names = [" ".join(c[:1] + (["(normalised)"] if "--suffix" in c else [])) for c, _ in STEPS]
    width = max(len(n) for n in names)
    t0 = time.time()
    for i, ((cmd, what), name) in enumerate(zip(STEPS, names), 1):
        print(f"[{i}/{len(STEPS)}] {name:<{width}}  {what}", flush=True)
        # Paths in the arguments are relative to the repository root, so each
        # step runs from there.
        r = subprocess.run([sys.executable, str(HERE / cmd[0]), *cmd[1:]], cwd=HERE.parent)
        if r.returncode != 0:
            print(f"\nFAILED at {name} (exit code {r.returncode}). Chain stopped.")
            return r.returncode
    print(f"\nAll {len(STEPS)} steps passed in {time.time() - t0:.1f} s.")
    print("Numbers, supplementary material and figures are consistent with the versioned results.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
