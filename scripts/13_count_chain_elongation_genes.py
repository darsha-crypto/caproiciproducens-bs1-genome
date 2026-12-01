#!/usr/bin/env python3
"""Count genes per genome whose RASTtk function matches each role in data/chain_elongation_roles.tsv.
Input: data/chain_elongation/RAST_functions_18_chain_elongators.tsv.gz (exported from the KBase RASTtk genomes).
Output: results/chain_elongation/Chain_elongation_gene_counts_18_genomes.tsv and a JSON for Fig. 6."""
import csv, re, gzip, json, collections
roles = list(csv.DictReader(open("data/chain_elongation_roles.tsv"), delimiter="\t"))
F = list(csv.DictReader(gzip.open("data/chain_elongation/RAST_functions_18_chain_elongators.tsv.gz", "rt"), delimiter="\t"))
genomes = list(dict.fromkeys(f["genome"] for f in F))
cnt = {g: collections.Counter() for g in genomes}; hits = collections.defaultdict(list)
for f in F:
    for r in roles:
        if re.search(r["regex"], f["function"]) and not (r.get("exclude") and re.search(r["exclude"], f["function"])):
            cnt[f["genome"]][r["gene"]] += 1; hits[(f["genome"], r["gene"])].append(f"{f['feature_id']}:{f['contig']}:{f['start']}")
with open("results/chain_elongation/Chain_elongation_gene_counts_18_genomes.tsv", "w") as o:
    o.write("genome\t" + "\t".join(r["gene"] for r in roles) + "\n")
    for g in genomes: o.write(g + "\t" + "\t".join(str(cnt[g][r["gene"]]) for r in roles) + "\n")
json.dump({"genomes": genomes, "roles": roles, "counts": {g: dict(cnt[g]) for g in genomes}, "features": {f"{g}|{k}": v for (g, k), v in hits.items()}},
          open("results/chain_elongation/Chain_elongation_gene_counts_18_genomes.json", "w"), indent=0)
for g in genomes: print(g[:45].ljust(46), " ".join(f"{r['gene']}={cnt[g][r['gene']]}" for r in roles if cnt[g][r['gene']]))
