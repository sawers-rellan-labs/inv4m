"""Refresh the statistics of the S1 File gene list with the reanalysis model.

Usage: python3 -I refresh_s1.py <S1_File.csv> <predictor_effects csv> <hub list .tab> <out csv>

The gene list itself (which genes count as senescence associated, and the
source in publication_SAG) was curated by hand and is kept as it is. Each row
gets the statistics of the same gene and predictor from the reanalysis model.
"""
import csv, sys, collections

s1, eff, hubs, out = sys.argv[1:5]
rows = list(csv.DictReader(open(s1, newline="")))
want = {(r["predictor"], r["gene"]) for r in rows}
stat = {}
for r in csv.DictReader(open(eff, newline="")):
    k = (r["predictor"], r["gene"])
    if k in want:
        stat[k] = r
hub = set()
with open(hubs) as fh:
    rd = csv.reader(fh, delimiter="\t")
    header = next(rd)
    gi = next((i for i, h in enumerate(header) if h.lower() in ("gene", "gene_id", "v5", "zm")), 0)
    for r in rd:
        if r:
            hub.add(r[gi])

def direction(pred, lfc, strong):
    if not strong:
        return "not a strong DEG"
    return "Upregulated" if lfc > 0 else "Downregulated"

fields = list(rows[0].keys()) + ["logFC_reanalysis", "std_err_reanalysis", "adj.P.Val_reanalysis",
                                 "FDR_below_0.05_reanalysis", "strong_DEG_reanalysis",
                                 "regulation_reanalysis", "is_hub_top40_m2_blue"]
tally = collections.Counter()
with open(out, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=fields)
    w.writeheader()
    for r in rows:
        k = (r["predictor"], r["gene"])
        s = stat.get(k)
        if s is None:
            r.update({"logFC_reanalysis": "", "std_err_reanalysis": "", "adj.P.Val_reanalysis": "",
                      "FDR_below_0.05_reanalysis": "", "strong_DEG_reanalysis": "not in the model table",
                      "regulation_reanalysis": ""})
            tally["missing"] += 1
        else:
            lfc = float(s["logFC"]); fdr = float(s["adj.P.Val"])
            strong = s["is_strong_DEG"] == "TRUE"
            reg = direction(r["predictor"], lfc, strong)
            r.update({"logFC_reanalysis": s["logFC"], "std_err_reanalysis": s["std_err"],
                      "adj.P.Val_reanalysis": s["adj.P.Val"],
                      "FDR_below_0.05_reanalysis": "TRUE" if fdr < 0.05 else "FALSE",
                      "strong_DEG_reanalysis": "TRUE" if strong else "FALSE",
                      "regulation_reanalysis": reg})
            tally["strong" if strong else ("fdr only" if fdr < 0.05 else "not significant")] += 1
            if strong and reg != r["regulation"]:
                tally["strong, direction changed"] += 1
            same_sign = (lfc > 0) == (float(r["logFC"]) > 0)
            tally["same sign" if same_sign else "sign changed"] += 1
        r["is_hub_top40_m2_blue"] = "TRUE" if r["gene"] in hub else "FALSE"
        tally["hub (new list)"] += r["gene"] in hub
        tally["hub (old flag)"] += r["is_hub"] == "TRUE"
        w.writerow(r)
print(len(rows), "rows;", dict(tally))
print("by predictor:", dict(collections.Counter(r["predictor"] for r in rows)))
