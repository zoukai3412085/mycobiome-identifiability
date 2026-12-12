#!/usr/bin/env python3
import os, glob, csv
from collections import defaultdict

BASE = '.'
OUT = os.path.join(BASE, '08_matrix')
os.makedirs(OUT, exist_ok=True)
HOSTS = ['pig', 'chicken', 'duck', 'dog', 'cat']
RANKS = {'P': 'phylum', 'C': 'class', 'O': 'order', 'F': 'family', 'G': 'genus', 'S': 'species'}
FUNGI = '4751'

def parse(fn):
    res = {r: {} for r in RANKS.values()}
    total = 0
    fungi = 0
    with open(fn) as fh:
        for line in fh:
            parts = line.rstrip('\n').split('\t')
            if len(parts) < 6:
                continue
            clade, rank, taxid, name = parts[1], parts[3], parts[4], parts[5].strip()
            if rank == 'U':
                total += int(clade)
            if rank == 'R' and taxid == '1':
                total += int(clade)
            if taxid == FUNGI:
                fungi = int(clade)
            if rank in RANKS:
                res[RANKS[rank]][name] = int(clade)
    return res, total, fungi

matrices = {v: defaultdict(dict) for v in RANKS.values()}
meta = []
for h in HOSTS:
    for fn in sorted(glob.glob(os.path.join(BASE, '07_mycobiome', h, '*.kreport'))):
        sample = os.path.basename(fn).replace('.kreport', '')
        res, tot, fun = parse(fn)
        pct = (fun / tot * 100) if tot else 0
        meta.append([sample, h, tot, fun, f'{pct:.4f}'])
        for rank, data in res.items():
            for name, cnt in data.items():
                matrices[rank][name][sample] = cnt

samples = [m[0] for m in meta]
with open(os.path.join(OUT, 'metadata.tsv'), 'w', newline='') as fh:
    w = csv.writer(fh, delimiter='\t')
    w.writerow(['sample', 'host', 'total_reads', 'fungal_reads', 'fungal_pct'])
    w.writerows(meta)

for rank, mat in matrices.items():
    taxa = sorted(mat.keys())
    if not taxa:
        continue
    with open(os.path.join(OUT, f'{rank}_counts.tsv'), 'w', newline='') as fh:
        w = csv.writer(fh, delimiter='\t')
        w.writerow(['taxon'] + samples)
        for t in taxa:
            w.writerow([t] + [mat[t].get(s, 0) for s in samples])
    print(f'{rank}: {len(taxa)} taxa x {len(samples)} samples')

print('samples:', len(samples))
