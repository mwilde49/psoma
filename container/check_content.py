#!/usr/bin/env python3
"""Content checks for the synthetic-data pipeline test. Usage: check_content.py <output_dir> <test_data_dir>
Expected values come from the INPUTS (genome, GTF, reads), not from a previous pipeline run:
reads are exact substrings of the genome, so each pair's source gene and start position are known.
Duplicate removal keeps one pair per start position (all fragments have the same length)."""
import csv, gzip, os, re, sys
out, data = sys.argv[1], sys.argv[2]
fails = []; n = 0
def check(ok, msg):
    global n; n += 1
    if not ok: fails.append(msg)

genome = "".join(l.strip() for l in open(f"{data}/genome.fa") if l[0] != ">")
genes = {}
for l in open(f"{data}/genes.gtf"):
    p = l.split("\t")
    if p[2] == "gene":
        genes[re.search(r'gene_id "([^"]+)"', p[8])[1]] = (int(p[3]), int(p[4]), p[6])
with gzip.open(f"{data}/sample1_1.fastq.gz", "rt") as fh:
    seqs = fh.read().split("\n")[1::4]
starts = {g: set() for g in genes}
for s in seqs:
    pos = genome.find(s) + 1
    for g, (a, b, _) in genes.items():
        if pos and a <= pos <= b: starts[g].add(pos)
truth = {g: len(v) for g, v in starts.items()}
# R1 is on the forward strand, so in a reverse-stranded count only minus-strand genes receive reads
truth_rev = {g: (truth[g] if genes[g][2] == "-" else 0) for g in genes}

def table(path, delim):
    with open(path) as fh:
        r = csv.reader(fh, delimiter=delim); h = next(r); return h, {x[0]: x for x in r if x and not x[0].startswith("__")}
def guard(name, fn):
    try: fn()
    except Exception as e: check(False, f"{name}: {type(e).__name__}: {e}")

def alignment():
    t = open(f"{out}/3_hisat2_mapping_output/log/sample1_h2report.txt").read()
    total = int(re.search(r"(\d+) reads; of these", t)[1]); rate = float(re.search(r"([\d.]+)% overall", t)[1])
    check(total == len(seqs), f"read pairs into aligner: {total}, expected {len(seqs)} (trimming dropped reads)")
    check(rate >= 99, f"overall alignment {rate}%, expected >= 99")
def counts(name, path, expected, col):
    def f():
        h, rows = table(path, ",")
        check(set(rows) == set(genes), f"{name}: genes {sorted(rows)} do not match the annotation")
        i = next(k for k, c in enumerate(h) if c == col or c.startswith(col + "."))
        for g in genes:
            v = float(rows[g][i]) if g in rows else None
            check(v == expected[g], f"{name} {g}: counted {v}, expected {expected[g]}")
    guard(name, f)
def tpm():
    path = f"{out}/5_stringtie_counts_output/genes_tpm.txt"
    with open(path) as fh: lines = [l.split() for l in fh if l.strip()]
    h, rows = lines[0], {x[0]: x for x in lines[1:]}
    check(set(rows) == set(genes), f"TPM table: genes {sorted(rows)} do not match the annotation (genes dropped or added)")
    i = next(k for k, c in enumerate(h) if c.startswith("sample1"))
    vals = {g: float(r[i]) for g, r in rows.items()}
    check(abs(sum(vals.values()) - 1e6) < 2e3, f"TPM sum {sum(vals.values()):.0f}, expected 1,000,000")
    for g, v in vals.items():
        check((v > 0) == (truth_rev.get(g, 0) > 0), f"TPM {g}: {v}, expected {'above 0' if truth_rev.get(g) else '0'}")
def qc_and_logs():
    q = f"{out}/4_1_qualimap_filter_output_qc"
    check(any(os.path.getsize(os.path.join(d, f)) > 0 for d, _, fs in os.walk(q) for f in fs), "Qualimap produced no output")
    logs = f"{out}/0_nextflow_logs"
    for f in sorted(os.listdir(logs)):
        if f.endswith(".log"):
            bad = [l for l in open(f"{logs}/{f}", errors="replace") if re.search(r"\[ERROR\]|ERROR:|Unrecognized option|Traceback|command not found", l)]
            check(not bad, f"{f}: {bad[0].strip()[:120] if bad else ''}")

check(min(truth.values()) > 0, f"test data: a gene has no reads {truth}")
guard("alignment", alignment)
counts("featureCounts", f"{out}/6_raw_counts_output/raw_feature_counts.csv", truth, "sample1.filt.bam")
counts("HTSeq", f"{out}/6_raw_counts_output/raw_htseq_counts.csv", truth_rev, "sample1")
guard("TPM", tpm)
guard("QC and logs", qc_and_logs)
for m in fails: print("  FAIL", m)
print(f"Content checks: {n - len(fails)} passed, {len(fails)} failed (expected per gene: {truth})")
sys.exit(1 if fails else 0)
