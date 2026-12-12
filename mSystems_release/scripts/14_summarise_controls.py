#!/usr/bin/env python3
"""
14_summarise_controls.py

Summarise Kraken2 reports from the simulated-read controls into one table.

For every report it records: the number of database species that received at
least one read, the total number of reads assigned at species rank, the largest
number of reads any single species received, the share of reads given to the top
species, and the unclassified fraction.

Usage:
    python3 14_summarise_controls.py <report_dir> <output.tsv>

The test panel used in the manuscript (5 species present in the database,
5 absent) is listed in PANEL below; rename or edit to match your own files.
"""

import csv
import glob
import os
import sys

# stem of the Kraken2 report -> (name, in-database?)
PANEL = {
    "Tislandicus":                       ("Talaromyces islandicus",    "in"),
    "GCA_002369805.1":                   ("Penicillium janthinellum", "in"),
    "GCA_014839975.1":                   ("Penicillium camemberti",   "in"),
    "GCA_000950595.1":                   ("Mucor ambiguus",           "in"),
    "GCA_040807125.1":                   ("Rhizomucor miehei",        "in"),
    "GCA_003706265.2":                   ("Nakazawaea holstii",       "out"),
    "GCA_910890315.1":                   ("Serendipita indica",       "out"),
    "GCA_050403505.1":                   ("Sporidiobolus salmonicolor", "out"),
    "GCA_027248345.1_ASM2724834v1":      ("Neocallimastix californiae", "out"),
    "GCA_003313675.1_ASM331367v1":       ("Termitomyces heimii",      "out"),
}


def summarise(path):
    """Return a dict describing one Kraken2 report (tab-separated)."""
    species, total_species_reads, unclassified = [], 0, 0.0
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 6:
                continue
            pct, n_reads, rank, name = float(p[0]), int(p[1]), p[3], p[5].strip()
            if rank == "S":
                species.append((n_reads, pct, name))
                total_species_reads += n_reads
            if name == "unclassified":
                unclassified = pct
    species.sort(reverse=True)
    return {
        "n_species_hit": len(species),
        "n_assigned": total_species_reads,
        "max_reads": species[0][0] if species else 0,
        "top_pct": round(species[0][1], 2) if species else 0.0,
        "top_species": species[0][2] if species else "none",
        "unclassified_pct": round(unclassified, 1),
    }


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)

    report_dir, out_path = sys.argv[1], sys.argv[2]
    rows = []
    for path in sorted(glob.glob(os.path.join(report_dir, "*.report"))):
        stem = os.path.basename(path).replace(".report", "")
        if stem not in PANEL:
            continue
        name, group = PANEL[stem]
        row = {"species": name, "group": group}
        row.update(summarise(path))
        rows.append(row)

    if not rows:
        sys.exit("No matching reports found in %s" % report_dir)

    rows.sort(key=lambda r: (r["group"], -r["n_species_hit"]))
    with open(out_path, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), delimiter="\t")
        w.writeheader()
        w.writerows(rows)

    for r in rows:
        print("  %-4s %-30s %4d species  max %5d reads  %5.1f%% unclassified"
              % (r["group"], r["species"], r["n_species_hit"],
                 r["max_reads"], r["unclassified_pct"]))


if __name__ == "__main__":
    main()
