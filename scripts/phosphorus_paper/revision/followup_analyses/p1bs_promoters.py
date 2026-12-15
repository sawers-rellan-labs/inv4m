# Follow-up analysis 2, step 1: count PHR1 binding sites (P1BS, GNATATNC) and five control motifs with the same
# composition in the promoter of every gene on chromosomes 1 to 10 of B73 NAM 5.0.
#
# Promoter = the 1,000 bp upstream of the transcription start of the canonical transcript (Ensembl Plants 59),
# on the strand of the gene. Counts are also given for the proximal 500 bp and for 2,000 bp.
# Control motifs: G N w x y z N C with wxyz the other arrangements of two A and two T. All are counted on both
# strands (P1BS, TATA, AATT and TTAA cores are their own reverse complement; ATTA and TAAT are each other's).
#
# Usage: python3 -I p1bs_promoters.py <genome.fa.gz> <annotation.gff3.gz> <out.tsv>
import gzip, re, sys

fa, gff, out = sys.argv[1:4]
CORES = ["ATAT", "TATA", "AATT", "TTAA", "ATTA", "TAAT"]
COMP = str.maketrans("ACGTN", "TGCAN")


def revcomp(s):
    return s.translate(COMP)[::-1]


def motif_regex(core):
    fwd = "G[ACGT]" + core + "[ACGT]C"
    rc_core = revcomp(core)
    pats = {fwd, "G[ACGT]" + rc_core + "[ACGT]C"}       # reverse complement of GN core NC is GN rc(core) NC
    return re.compile("(?=(" + "|".join(sorted(pats)) + "))")


REGEX = {c: motif_regex(c) for c in CORES}

# canonical transcript start per gene
genes = {}
with gzip.open(gff, "rt") as f:
    for line in f:
        if line.startswith("#"):
            continue
        p = line.rstrip("\n").split("\t")
        if p[2] in ("mRNA", "transcript") and "tag=Ensembl_canonical" in p[8]:
            a = dict(x.split("=", 1) for x in p[8].split(";") if "=" in x)
            g = a["Parent"].replace("gene:", "")
            tss = int(p[3]) if p[6] == "+" else int(p[4])
            genes[g] = (p[0], p[6], tss)
print("genes with a canonical transcript on chromosomes:", len(genes), file=sys.stderr)
by_chr = {}
for g, (c, s, t) in genes.items():
    by_chr.setdefault(c, []).append((g, s, t))


def promoter(seq, strand, tss, up):
    # 1-based tss; upstream window of `up` bp, returned 5' to 3' on the gene strand (position -up .. -1)
    if strand == "+":
        a, b = tss - 1 - up, tss - 1
        if a < 0:
            return None
        return seq[a:b]
    a, b = tss, tss + up
    if b > len(seq):
        return None
    return revcomp(seq[a:b])


def handle(name, chunks, fo):
    if name not in by_chr:
        return
    seq = "".join(chunks).upper()
    for g, strand, tss in by_chr[name]:
        p2 = promoter(seq, strand, tss, 2000)
        if p2 is None:
            continue
        p1, p05 = p2[1000:], p2[1500:]
        row = [g, name, strand, str(tss)]
        n = p1.count("N")
        row += [str(n), "%.4f" % ((p1.count("G") + p1.count("C")) / max(1, 1000 - n))]
        for c in CORES:
            pos = [m.start() for m in REGEX[c].finditer(p2)]           # 0 = -2000, 1999 = -1
            c2 = len(pos); c1 = sum(1 for x in pos if x >= 1000); c05 = sum(1 for x in pos if x >= 1500)
            row += [str(c05), str(c1), str(c2)]
            if c == "ATAT":
                site_pos = ",".join(str(x - 2000) for x in pos)
        row.append(site_pos)
        fo.write("\t".join(row) + "\n")


with gzip.open(fa, "rt") as f, open(out, "w") as fo:
    hdr = ["gene", "chr", "strand", "tss", "n_N_1kb", "gc_1kb"]
    for c in CORES:
        hdr += [c + "_500", c + "_1kb", c + "_2kb"]
    fo.write("\t".join(hdr + ["P1BS_positions_2kb"]) + "\n")
    name, chunks = None, []
    for line in f:
        if line.startswith(">"):
            if name is not None:
                handle(name, chunks, fo)
            name = line[1:].split()[0]; chunks = []
            if name not in by_chr and len(by_chr) and all(k.isdigit() for k in by_chr) and not name.isdigit():
                break                                   # chromosomes come first; scaffolds carry no annotated gene here
        else:
            chunks.append(line.strip())
    else:
        if name is not None:
            handle(name, chunks, fo)
