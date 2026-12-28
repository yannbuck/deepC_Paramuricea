#!/usr/bin/env python3

# place the bait loci on the jaParBisc1.1 genome

# build queries, align them
# command: python place_loci_on_genome.py --ref 03-data/targetcapture/pbiscaya_reference.fasta --pep 03-data/targetcapture/pbiscaya_targets_21apr.fa.transdecoder.pep --sc_dir 03-data/superContigFasta/supercontigs_with_headers --metadata metadata_deepc_clean.csv --base 04-genome_mapping --steps queries
# command: bash align_to_genome.sh 04-genome_mapping/00-genome/jaParBisc1.1.fna 04-genome_mapping 8

# mapping, one table of placements and paralog flags per locus
# command: python place_loci_on_genome.py --base 04-genome_mapping --steps map

import argparse
import csv
import re
import shutil
from collections import defaultdict
from pathlib import Path

import pandas as pd
from Bio import SeqIO

####### HELPERS #######
# letters and digits only, upper case: key for matching supercontig names to reference labels
def norm(s):
    return re.sub(r"[^A-Za-z0-9]", "", s).upper()

# Par056_SC_LOCUS gives Par056 (also works on raw ">Par056 Joins..." headers)
def sample_id(header):
    return header.split("_")[0]

####### STEP 1: QUERIES #######
# STEP 1: write the three query files (CDS, best supercontig per locus, proteins) and the supercontig manifest
def build_queries(args, Q):
    # make the queries folder
    Q.mkdir(parents=True, exist_ok=True)
    # CDS query: an unchanged copy of the reference (the SNP coordinate system)
    shutil.copy(args.ref, Q / "pbis_ref_cds.fa")
    # protein query: an unchanged copy of the TransDecoder proteins
    shutil.copy(args.pep, Q / "pbis_targets.pep")

    # sample to clade
    with open(args.metadata, newline="") as fh:
        meta = {r["ARBOR #"]: r["CLADE"] for r in csv.DictReader(fh, delimiter=args.sep)}
    # preferred clades, in order
    pref = args.clades.split(",")

    # reference label key to contig ID
    refkey = {}
    # both the full label after _Pbis_ and its last part are used as keys
    for rec in SeqIO.parse(args.ref, "fasta"):
        label = rec.id.split("_Pbis_")[-1]
        refkey.setdefault(norm(label), rec.id)
        refkey.setdefault(norm(label.split("_")[-1]), rec.id)

    # one row per supercontig locus for the manifest
    rows = []
    with open(Q / "pbis_supercontigs.fa", "w") as fa:
        # one supercontig file per locus
        for f in sorted(Path(args.sc_dir).glob("*_SC.fa")):
            # locus name = file name without _SC.fa
            stem = f.name[:-len("_SC.fa")]
            # Paramuricea sequences only (no DW outgroups)
            recs = [r for r in SeqIO.parse(f, "fasta") if r.id.startswith("Par")]
            if not recs:
                rows.append([stem, "", "", "", 0, 0, "no_Par_seqs"])
                continue
            # rank of a supercontig: preferred clade order first, then longest non-N length
            def rank(r):
                c = meta.get(sample_id(r.id), "")
                tier = pref.index(c) if c in pref else len(pref)
                return (tier, -(len(r.seq) - str(r.seq).upper().count("N")))
            # the best-ranked sequence becomes the query for this locus
            best = min(recs, key=rank)
            # length without N
            nonN = len(best.seq) - str(best.seq).upper().count("N")
            # name the query by its reference contig ID, or keep the supercontig name if there is no match
            locus = refkey.get(norm(stem.split("_")[0]), stem)
            sid = sample_id(best.id)
            clade = meta.get(sid, "")
            # write the query, wrapped at 80 bases
            fa.write(f">{locus} sc_locus={stem} sample={sid} clade={clade} len={len(best.seq)} nonN={nonN}\n")
            seq = str(best.seq)
            fa.write("\n".join(seq[i:i + 80] for i in range(0, len(seq), 80)) + "\n")
            # note where the query came from
            rows.append([stem, locus, sid, clade, len(best.seq), nonN, "matched" if locus != stem else "no_ref_match"])

    # manifest: which sample and clade each supercontig query came from
    with open(Q / "supercontig_query_manifest.tsv", "w") as fh:
        fh.write("sc_locus\tquery_id\tsample\tclade\tlen\tnonN\tstatus\n")
        for r in rows:
            fh.write("\t".join(map(str, r)) + "\n")

    # counts for the log
    n_match = sum(r[6] == "matched" for r in rows)
    n_pref = sum(r[3] in pref for r in rows)
    print(f"supercontig loci: {len(rows)}, matched to reference IDs: {n_match}, from preferred clades: {n_pref} ✅")
    no_par = sum(r[6] == "no_Par_seqs" for r in rows)
    if no_par:
        print(f"supercontig loci with no Paramuricea sequence: {no_par} ⚠️")

####### STEP 2: LOCUS MAP #######
# query to its list of hits (with tp = P/S/I and AS score)
def read_paf(path):
    hits = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            # PAF columns: query, length, start, end, strand, target, ..., then SAM-style tags
            f = line.rstrip("\n").split("\t")
            # optional tags (tp = primary/secondary/inversion, AS = alignment score)
            tags = dict((t[:2], t[5:]) for t in f[12:])
            hits[f[0]].append(dict(
                qlen=int(f[1]), qs=int(f[2]), qe=int(f[3]), strand=f[4], chrom=f[5],
                ts=int(f[7]), te=int(f[8]), match=int(f[9]), alen=int(f[10]),
                tp=tags.get("tp", "P"), AS=int(tags.get("AS", 0)),
            ))
    return hits

# per query: best placement, query coverage, identity and number of paralog hits
def summarise(hits, prefix, para_ratio):
    rows = []
    # one row per query
    for q, hs in hits.items():
        # best hit = highest-scoring primary hit
        prim = [h for h in hs if h["tp"] == "P"] or hs
        best = max(prim, key=lambda h: h["AS"])
        # query coverage from all primary / supplementary blocks on the best contig (split alignments)
        blocks = sorted((h["qs"], h["qe"]) for h in hs if h["tp"] in ("P", "I") and h["chrom"] == best["chrom"]) or [(best["qs"], best["qe"])]
        # merge overlapping blocks and add up the covered query length
        cov, cur_s, cur_e = 0, *blocks[0]
        for s, e in blocks[1:]:
            if s > cur_e:
                cov += cur_e - cur_s
                cur_s, cur_e = s, e
            else:
                cur_e = max(cur_e, e)
        cov += cur_e - cur_s
        # secondary hits scoring para_ratio or more of the best count as paralog evidence
        n_sec = sum(h["tp"] == "S" and h["AS"] >= para_ratio * best["AS"] for h in hs)
        # best placement, coverage, identity and number of paralog hits
        rows.append({
            "query_id": q,
            f"{prefix}_chrom": best["chrom"], f"{prefix}_start": best["ts"], f"{prefix}_end": best["te"],
            f"{prefix}_strand": best["strand"], f"{prefix}_qcov": round(cov / best["qlen"], 3),
            f"{prefix}_ident": round(best["match"] / best["alen"], 3) if best["alen"] else 0,
            f"{prefix}_n_secondary": n_sec,
        })
    return pd.DataFrame(rows)

# STEP 2: join the CDS and supercontig placements per locus, call concordance and paralog flags, write locus_genome_map.tsv
def locus_map(args, A, out):
    out.parent.mkdir(parents=True, exist_ok=True)
    # summarise the CDS and the supercontig alignments separately
    cds = summarise(read_paf(A / "cds_splice.paf"), "cds", args.para_ratio)
    sc = summarise(read_paf(A / "sc_asm20.paf"), "sc", args.para_ratio)
    # join them per locus (loci placed by only one of the two are kept)
    m = cds.merge(sc, on="query_id", how="outer")
    # concordant = CDS and supercontig on the same contig and within concord_bp
    both = m.cds_chrom.notna() & m.sc_chrom.notna()
    m["concordant"] = pd.NA
    m.loc[both, "concordant"] = (
        (m.cds_chrom == m.sc_chrom)
        & (m.cds_start <= m.sc_end + args.concord_bp)
        & (m.sc_start <= m.cds_end + args.concord_bp)
    )[both]
    # paralog_flag if either alignment has a paralog hit
    m["paralog_flag"] = (m.cds_n_secondary.fillna(0) > 0) | (m.sc_n_secondary.fillna(0) > 0)
    # write the locus map, sorted by genome position
    m.sort_values(["cds_chrom", "cds_start"]).to_csv(out, sep="\t", index=False)

    # summary for the log
    print(f"loci: {len(m)}, cds placed: {m.cds_chrom.notna().sum()}, supercontigs placed: {m.sc_chrom.notna().sum()} ✅")
    print(f"cds query coverage 0.8 or more: {(m.cds_qcov >= 0.8).sum()}, median cds identity: {m.cds_ident.median():.3f} ✅")
    print(f"concordant cds/supercontig: {(m.concordant == True).sum()} of {both.sum()}, paralog_flag: {m.paralog_flag.sum()} ✅")
    print(f"wrote {out} ✅")

####### ARGUMENTS #######
# read the arguments and run the steps given with --steps
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ref", help="pbiscaya_reference.fasta (VCF coordinate system); queries step only")
    ap.add_argument("--pep", help="TransDecoder .pep for the miniprot alignment; queries step only")
    ap.add_argument("--sc_dir", help="per-locus supercontig fastas (*_SC.fa), e.g. supercontigs_with_headers; queries step only")
    ap.add_argument("--metadata", help="sample metadata with ARBOR # and CLADE columns; queries step only")
    ap.add_argument("--sep", default=";", help="metadata CSV delimiter")
    ap.add_argument("--clades", default="CLADE1,CLADE2,CLADE3", help="preferred clades for the supercontig query, in order; falls back to any Par sample")
    ap.add_argument("--base", default="04-genome_mapping", help="genome-mapping folder (01-queries, 02-alignments, 03-locus_map inside)")
    ap.add_argument("--para_ratio", type=float, default=0.9, help="secondary AS / best AS to count as a paralog hit")
    ap.add_argument("--concord_bp", type=int, default=50000, help="max distance between CDS and supercontig hits to call them concordant")
    ap.add_argument("--steps", default="queries", help="queries (before align_to_genome.sh) or map (after it)")
    args = ap.parse_args()

    # the three sub-folders inside the genome-mapping folder
    base = Path(args.base)
    Q, A, out = base / "01-queries", base / "02-alignments", base / "03-locus_map" / "locus_genome_map.tsv"
    # steps to run
    steps = args.steps.split(",")

    # what this run uses
    print(f"reference: {args.ref} | proteins: {args.pep} | supercontigs: {args.sc_dir} | metadata: {args.metadata} | output: {base} | steps: {args.steps}")

    # queries before align_to_genome.sh, map after it
    if "queries" in steps:
        # the queries step needs the reference, proteins, supercontigs and metadata; the map step only reads the alignments
        missing = [k for k in ("ref", "pep", "sc_dir", "metadata") if getattr(args, k) is None]
        if missing:
            raise SystemExit(f"--steps queries needs --{', --'.join(missing)} ❌")
        build_queries(args, Q)
    if "map" in steps:
        locus_map(args, A, out)

if __name__ == "__main__":
    main()
