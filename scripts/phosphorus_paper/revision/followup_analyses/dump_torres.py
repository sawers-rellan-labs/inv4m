import sys, csv, openpyxl
src, outdir = sys.argv[1], sys.argv[2]
wb = openpyxl.load_workbook(src, read_only=True, data_only=True)
for ws in wb.worksheets:
    rows = ws.iter_rows(values_only=True)
    n = 0
    with open(f"{outdir}/{ws.title}.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t")
        for r in rows:
            w.writerow(["" if x is None else x for x in r]); n += 1
    print(ws.title, n)
