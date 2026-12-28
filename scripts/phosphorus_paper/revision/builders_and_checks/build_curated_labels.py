"""Stand-in for the lab's selected_DEGs_curated_locus_label_2.csv.
Source: gene tables of the submitted manuscript (main_submitted.tex), rows of the form
  Zm00001eb... & label & description & ... \\
plus gene mentions in the text of the form \textit{label} (\textit{Zm00001eb...}).
Usage: python3 -I build_curated_labels.py main_submitted.tex out.csv
"""
import sys, re, csv
tex, out = sys.argv[1:3]
rows = {}
src = {}
txt = open(tex, encoding="utf8").read()
def clean(s):
    s = re.sub(r"\\textit\{([^}]*)\}", r"\1", s)
    s = re.sub(r"\\text\{([^}]*)\}", r"\1", s)
    s = s.replace("\\_", "_").replace("$", "").replace("\\%", "%").replace("\\&", "&")
    return s.strip()
for line in txt.splitlines():
    if line.lstrip().startswith("%"):
        continue
    m = re.match(r"\s*(Zm00001eb\d{6})\s*&\s*([^&]*)&\s*([^&]*)&", line)
    if m:
        g, lab, desc = m.group(1), clean(m.group(2)), clean(m.group(3))
        if g not in rows:
            rows[g] = [lab, desc]; src[g] = "table"
# text mentions: label immediately before the gene id
for m in re.finditer(r"\\textit\{([A-Za-z0-9;.\-]+)\}\$?\s*\(\\textit\{(Zm00001eb\d{6})\}", txt):
    lab, g = m.group(1), m.group(2)
    if g not in rows:
        rows[g] = [lab, ""]; src[g] = "text"
# labels that appear only in the submitted figures (gene id printed next to the label)
figure_labels = {"Zm00001eb161390": ("cab1", "", "Fig 5B")}
for g, (lab, desc, where) in figure_labels.items():
    rows[g] = [lab, desc]; src[g] = "figure"
with open(out, "w", newline="") as fh:
    w = csv.writer(fh)
    w.writerow(["gene", "locus_label", "desc_merged", "source"])
    for g in sorted(rows):
        lab, desc = rows[g]
        # empty fields are written as NA so that the notebooks keep their default label/description
        lab = lab if lab not in ("", "NA", "--", "-") else "NA"
        desc = desc if desc not in ("", "NA", "--", "-") else "NA"
        if lab == "NA" and desc == "NA":
            continue
        w.writerow([g, lab, desc, src[g]])
print(len(rows), "genes;", sum(1 for g in rows if src[g] == "table"), "from tables;",
      sum(1 for g in rows if rows[g][0] in ("", "NA", "--", "-")), "without a label")
