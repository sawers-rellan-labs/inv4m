import sys, csv, openpyxl, re
src, outdir, prefix = sys.argv[1], sys.argv[2], sys.argv[3]
wb = openpyxl.load_workbook(src, read_only=True, data_only=True)
for ws in wb.worksheets:
    n = 0
    name = re.sub(r"[^A-Za-z0-9]+", "_", ws.title).strip("_")
    with open(f"{outdir}/{prefix}_{name}.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        for r in ws.iter_rows(values_only=True):
            w.writerow(["" if x is None else str(x).replace("\t", " ").replace("\n", " ") for x in r]); n += 1
    print(prefix, ws.title, n)
