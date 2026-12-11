"""Per-solver gaps to the checked lower bound on the SNAP development graphs.

For each development graph with an archived clustering (the 11 rows of
paper_dmkd/tables/snap_bounds.tex with a gap value), and for each solver run in
results/snap.csv, the gap is (cost - LB) / LB in percent, where
  cost = the smallest cost of that solver over its archived seeds
         (cost computed by experiments/run_bench.py from the solver's labels;
         these clusterings are not archived for every solver, see the paper), and
  LB   = the best checked lower bound of the paper (column "best checked LB" of
         paper_dmkd/tables/snap_bounds.tex).
The LB is cross-checked against the largest archived "certified" value in
results/colab/*.json for the same graph; mismatches are printed.

Output: results/dmkd_solver_gaps.csv
"""
import csv
import glob
import json
import os
import re
import statistics
import sys

ROOT = "/home/user/correlation_clustering"
SNAP = os.path.join(ROOT, "results", "snap.csv")
TABLE = os.path.join(ROOT, "paper_dmkd", "tables", "snap_bounds.tex")
COLAB = os.path.join(ROOT, "results", "colab")
OUT = os.path.join(ROOT, "results", "dmkd_solver_gaps.csv")


def num(cell):
    """Strip LaTeX markup and return the float value, or None for '--'."""
    cell = re.sub(r"\\textbf\{|\\num\{|\}|\\texttt\{|\\ensuremath\{|\$\^[^$]*\$|\^[^ ]*", "", cell)
    cell = cell.replace("\\", "").strip()
    cell = re.sub(r"\$.*?\$", "", cell).strip()
    if cell in ("--", "", "t.o.", "mem."):
        return None
    return float(cell)


def read_table():
    out = {}
    for line in open(TABLE, encoding="utf-8"):
        if "\\texttt{" not in line or "&" not in line:
            continue
        cells = [c.strip() for c in line.rstrip().rstrip("\\").split("&")]
        name = re.search(r"texttt\{([^}]*)\}", cells[0]).group(1)
        ub = num(cells[1])
        lb = num(cells[7])           # best checked LB
        gap = num(cells[9])          # gap with best checked LB (percent)
        out[name] = {"ub": ub, "lb": lb, "gap": gap}
    return out


def archived_certified_max():
    best = {}
    for f in glob.glob(os.path.join(COLAB, "*.json")):
        try:
            d = json.load(open(f, encoding="utf-8"))
        except Exception:
            continue
        if not isinstance(d, dict):
            continue
        g = d.get("graph")
        v = d.get("certified")
        if g and isinstance(v, (int, float)):
            if g not in best or v > best[g][0]:
                best[g] = (v, os.path.basename(f))
    return best


def main():
    table = read_table()
    certmax = archived_certified_max()
    rows = list(csv.DictReader(open(SNAP, encoding="utf-8")))
    snap_graphs = {r["instance"] for r in rows}
    graphs = [g for g, r in table.items() if r["gap"] is not None and g in snap_graphs]
    print(f"graphs with an archived clustering and solver runs: {len(graphs)}")
    out_rows = []
    for g in graphs:
        lb = table[g]["lb"]
        if g in certmax and certmax[g][0] != lb:
            print(f"NOTE {g}: paper best checked LB {lb:g}, largest archived certified value "
                  f"{certmax[g][0]} ({certmax[g][1]}); kept the paper value")
        out_rows.append({
            "graph": g,
            "solver": "archived_best",
            "seeds": 1,
            "lb_checked": f"{lb:g}",
            "ub_archived_cert_clustering": f"{table[g]['ub']:g}",
            "best_cost": f"{table[g]['ub']:g}",
            "gap_percent": f"{100.0 * (table[g]['ub'] - lb) / lb:.2f}",
        })
        runs = [r for r in rows if r["instance"] == g and r["cost"] not in ("", None)]
        algos = sorted({r["algo"] for r in runs})
        for a in algos:
            costs = [float(r["cost"]) for r in runs if r["algo"] == a]
            best = min(costs)
            out_rows.append({
                "graph": g,
                "solver": a,
                "seeds": len(costs),
                "lb_checked": f"{lb:g}",
                "ub_archived_cert_clustering": f"{table[g]['ub']:g}",
                "best_cost": f"{best:g}",
                "gap_percent": f"{100.0 * (best - lb) / lb:.2f}",
            })
    with open(OUT, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()))
        w.writeheader()
        w.writerows(out_rows)
    print(f"wrote {OUT} ({len(out_rows)} rows)")
    # summary per solver over the graphs
    by = {}
    for r in out_rows:
        by.setdefault(r["solver"], []).append(float(r["gap_percent"]))
    print(f"{'solver':14s} {'graphs':>6s} {'min':>7s} {'median':>7s} {'max':>7s} {'<=1%':>5s} {'<=5%':>5s}")
    for a in sorted(by):
        v = by[a]
        print(f"{a:14s} {len(v):6d} {min(v):7.2f} {statistics.median(v):7.2f} {max(v):7.2f} "
              f"{sum(x <= 1 for x in v):5d} {sum(x <= 5 for x in v):5d}")


if __name__ == "__main__":
    sys.exit(main())
