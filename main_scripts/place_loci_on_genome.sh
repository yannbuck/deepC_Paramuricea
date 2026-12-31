#!/usr/bin/env bash
set -euo pipefail

# place bait loci on jaParBisc1.1 genome

# build queries then align them w/ align_to_genome.sh
# command: bash place_loci_on_genome.sh queries (then: bash align_to_genome.sh)

# one table of placements and paralog flags per locus from alignments
# command: bash place_loci_on_genome.sh map

####### STATIC PARAMETERS #######
TRACKER_LOG=03-data_rerun_2027/paramuricea_tracker_log.txt

# queries or map typed after script name
STEP="${1:-}"
if [ "$STEP" != "queries" ] && [ "$STEP" != "map" ]
then
    echo "$(date): type queries or map after the script name ❌" | tee -a "$TRACKER_LOG" >&2
    exit 1
fi

BASE=03-data_rerun_2027/02-alignments_loci/04-genome_mapping
REF=03-data_rerun_2027/01-reference_genotyping/pbiscaya_reference.fasta
PEP=03-data/targetcapture/pbiscaya_targets_21apr.fa.transdecoder.pep
SC_DIR=03-data_rerun_2027/02-alignments_loci/02-supercontigs_renamed
METADATA=metadata_deepc_clean.csv

####### TRACKER LOG #######
echo "" >> "$TRACKER_LOG"
echo "##### $(basename "$0")${*:+ $*} #####" >> "$TRACKER_LOG"
echo "script started: $(date)" >> "$TRACKER_LOG"

# paths for this run on screen and in the log
echo "step: $STEP / folder: $BASE / reference: $REF / proteins: $PEP / supercontigs: $SC_DIR / metadata: $METADATA" | tee -a "$TRACKER_LOG"

# stop if an input is missing
if [ "$STEP" = "queries" ] && [ ! -f "${REF}" ]
then
    echo "reference ${REF} doesn't exist ❌" | tee -a "$TRACKER_LOG"
    exit 1
fi
if [ "$STEP" = "queries" ] && [ ! -f "${PEP}" ]
then
    echo "bait proteins ${PEP} doesn't exist ❌" | tee -a "$TRACKER_LOG"
    exit 1
fi
if [ "$STEP" = "queries" ] && [ ! -d "${SC_DIR}" ]
then
    echo "supercontig folder ${SC_DIR} doesn't exist ❌" | tee -a "$TRACKER_LOG"
    exit 1
fi
if [ "$STEP" = "queries" ] && [ ! -f "${METADATA}" ]
then
    echo "metadata ${METADATA} doesn't exist ❌" | tee -a "$TRACKER_LOG"
    exit 1
fi
if [ "$STEP" = "map" ] && [ ! -d "${BASE}/02-alignments" ]
then
    echo "alignment folder ${BASE}/02-alignments doesn't exist ❌" | tee -a "$TRACKER_LOG"
    exit 1
fi

# holler the error
trap 'echo "$(date): stopped at line $LINENO ❌" >> "$TRACKER_LOG"' ERR

# preferred clades for supercontig query (order), all other Par come after
CLADES="CLADE1,CLADE2,CLADE3"

# second hit scoring at least 0.9 of best counts as paralog hit
PARA_RATIO=0.9

# cds and supercontig hits up to 50 kb apart on one contig count as same place, clean_loci.py uses this too
CONCORD_BP=50000
Q="$BASE/01-queries"
A="$BASE/02-alignments"
OUT="$BASE/03-locus_map/locus_genome_map.tsv"

# same sort order on mac and linux
export LC_ALL=C
# keep in-between files in tmp to check them
WORK="$BASE/tmp_place_loci"
mkdir -p "$WORK"

####### CHUNK 1 - QUERIES #######
if [ "$STEP" = "queries" ]
then
    # folder for query files
    mkdir -p "$Q"
    # cds query is just ref so same coordinates as SNPs
    cp "$REF" "$Q/pbis_ref_cds.fa"
    # protein query is just TD proteins for miniprot
    cp "$PEP" "$Q/pbis_targets.pep"

    # sample and clade from metadata
    awk -F';' '
        NR == 1 {
            for (i = 1; i <= NF; i++) {
                if ($i == "ARBOR #") s = i
                if ($i == "CLADE") c = i
            }
            next
        }
        {
            print $s "\t" $c
        }
    ' "$METADATA" > "$WORK/clades.tsv"

    # ref labels after _Pbis_ 
    seqkit seq -n -i "$REF" | awk '
        {
            n = split($1, a, "_Pbis_")
            m = split(a[n], b, "_")
            print toupper(a[n]) "\t" $1
            print toupper(b[m]) "\t" $1
        }
    ' > "$WORK/labels.tsv"

    # letters and digits only, first contig per label
    awk -F'\t' '
        {
            gsub(/[^A-Z0-9]/, "", $1)
            if (!($1 in seen)) print $1 "\t" $2
            seen[$1]
        }
    ' "$WORK/labels.tsv" > "$WORK/ref_keys.tsv"

    # empty file the loop adds to
    echo -n "" > "$Q/pbis_supercontigs.fa"
    # header for log of which sample each supercontig query came from
    echo -e "sc_locus\tquery_id\tsample\tclade\tlen\tnonN\tstatus" > "$Q/supercontig_query_manifest.tsv"

    # supercontig file per locus
    for f in "$SC_DIR"/*_SC.fa
    do
        stem=$(basename "$f" _SC.fa)

        # paramuricea only with length and number of Ns
        seqkit grep -r -p '^Par' "$f" | seqkit fx2tab -n -i -l -C N > "$WORK/par.tsv"
        if [ ! -s "$WORK/par.tsv" ]
        then
            echo -e "$stem\t\t\t\t0\t0\tno_Par_seqs" >> "$Q/supercontig_query_manifest.tsv"
            continue
        fi

        # add clade, preferred order and length without Ns
        awk -F'\t' -v pref="$CLADES" '
            NR == FNR {
                clade[$1] = $2
                next
            }
            {
                split($1, s, "_")
                c = clade[s[1]]
                n = split(pref, p, ",")
                tier = n
                for (i = n; i >= 1; i--) if (p[i] == c) tier = i - 1
                print $1 "\t" s[1] "\t" c "\t" tier "\t" $2 "\t" $2 - $3
            }
        ' "$WORK/clades.tsv" "$WORK/par.tsv" > "$WORK/ranked.tsv"

        # earliest preferred clade w/ fewest Ns
        sort -t$'\t' -s -k4,4n -k6,6nr "$WORK/ranked.tsv" > "$WORK/sorted.tsv"
        head -1 "$WORK/sorted.tsv" > "$WORK/best.tsv"

        # cut instead of read since empty clade would shift columns
        id=$(cut -f1 "$WORK/best.tsv")
        sample=$(cut -f2 "$WORK/best.tsv")
        clade=$(cut -f3 "$WORK/best.tsv")
        len=$(cut -f5 "$WORK/best.tsv")
        nonN=$(cut -f6 "$WORK/best.tsv")

        # locus part of file name in upper case letters and digits to look up its contig ID
        key=$(echo "${stem%%_*}" | tr 'a-z' 'A-Z' | tr -cd 'A-Z0-9')
        locus=$(awk -F'\t' -v k="$key" '$1 == k {print $2; exit}' "$WORK/ref_keys.tsv")

        # no contig ID found, keeping supercontig name
        status="matched"
        if [ -z "$locus" ]
        then
                locus="$stem"
                status="no_ref_match"
        fi

        # write query under its contig ID at 80 bases per line
        seqkit grep -p "$id" "$f" | seqkit replace -p '.*' -r "$locus sc_locus=$stem sample=$sample clade=$clade len=$len nonN=$nonN" | seqkit seq -w 80 >> "$Q/pbis_supercontigs.fa"
        # one manifest line per locus
        echo -e "$stem\t$locus\t$sample\t$clade\t$len\t$nonN\t$status" >> "$Q/supercontig_query_manifest.tsv"
    done

    # log
    n_all=$(tail -n +2 "$Q/supercontig_query_manifest.tsv" | wc -l | tr -d ' ')
    # loci whose supercontig matched a ref contig ID
    n_match=$(cut -f7 "$Q/supercontig_query_manifest.tsv" | grep -c -x 'matched' || true)

    # same three clades as CLADES above
    n_pref=$(cut -f4 "$Q/supercontig_query_manifest.tsv" | grep -c -x -e CLADE1 -e CLADE2 -e CLADE3 || true)
    echo "$(date): supercontig loci: $n_all, matched to reference IDs: $n_match, from preferred clades: $n_pref ✅" | tee -a "$TRACKER_LOG"
    # loci with no Paramuricea supercontig at all get warning
    n_none=$(cut -f7 "$Q/supercontig_query_manifest.tsv" | grep -c -x 'no_Par_seqs' || true)
    if [ "$n_none" -gt 0 ]
    then
        echo "$(date): supercontig loci with no Paramuricea sequence: $n_none ⚠️" | tee -a "$TRACKER_LOG"
    fi
fi

####### CHUNK 2 - LOCUS MAP #######
# find best place for each query in one PAF w/ coverage identity and paralog hits
summarise() {
    # PAF file and short name for in-between files
    paf="$1"
    name="$2"

    # PAF columns we need plus hit type (P primary S secondary I inversion) and score
    awk -F'\t' -v OFS='\t' '
        {
            tp = "P"
            as = 0
            for (i = 13; i <= NF; i++) {
                if ($i ~ /^tp:A:/) tp = substr($i, 6)
                if ($i ~ /^AS:i:/) as = substr($i, 6)
            }
            print $1, $2, $3, $4, $5, $6, $8, $9, $10, $11, tp, as
        }
    ' "$paf" > "$WORK/$name.hits"

    # best hit is top scoring primary hit, first one wins a tie
    awk -F'\t' '$11 == "P"' "$WORK/$name.hits" | sort -t$'\t' -s -k1,1 -k12,12nr | awk -F'\t' '!seen[$1]++' > "$WORK/$name.best"

    # pieces of query on best hits contig since split alignments have several
    awk -F'\t' -v OFS='\t' '
        NR == FNR {
            chrom[$1] = $6
            next
        }
        ($11 == "P" || $11 == "I") && $6 == chrom[$1] {
            print $1, $3, $4
        }
    ' "$WORK/$name.best" "$WORK/$name.hits" | sort -k1,1 -k2,2n > "$WORK/$name.blocks"

    # merge overlapping pieces and add up query coverage
    bedtools merge -i "$WORK/$name.blocks" | awk -F'\t' '
        {
            cov[$1] += $3 - $2
        }
        END {
            for (q in cov) print q "\t" cov[q]
        }
    ' > "$WORK/$name.cov"

    # count secondary hits scoring at least 0.9 of best, these are paralog hits
    awk -F'\t' -v r="$PARA_RATIO" '
        NR == FNR {
            best[$1] = $12
            n[$1] = 0
            next
        }
        $11 == "S" && $12 >= r * best[$1] {
            n[$1]++
        }
        END {
            for (q in n) print q "\t" n[q]
        }
    ' "$WORK/$name.best" "$WORK/$name.hits" > "$WORK/$name.nsec"

    # one line per query, identity is matching bases over alignment length to 3 decimals
    awk -F'\t' -v OFS='\t' '
        FILENAME ~ /cov$/ {
            cov[$1] = $2
            next
        }
        FILENAME ~ /nsec$/ {
            nsec[$1] = $2
            next
        }
        {
            ident = ($10 > 0) ? $9 / $10 : 0
            printf "%s\t%s\t%s\t%s\t%s\t%.3f\t%.3f\t%s\n", $1, $6, $7, $8, $5, cov[$1] / $2, ident, nsec[$1]
        }
    ' "$WORK/$name.cov" "$WORK/$name.nsec" "$WORK/$name.best" > "$WORK/$name.summary"
}

if [ "$STEP" = "map" ]
then
    # folder for locus map
    mkdir -p "$(dirname "$OUT")"
    # best placement per cds query from minimap2 splice run
    summarise "$A/cds_splice.paf" cds
    # same for supercontigs from asm20 run
    summarise "$A/sc_asm20.paf" sc

    # cds and supercontig side by side, concordant if same contig/within 50 kb, paralog if either has paralog hit
    awk -F'\t' -v OFS='\t' -v bp="$CONCORD_BP" '
        NR == FNR {
            cds[$1] = $0
            order[++n] = $1
            next
        }
        {
            sc[$1] = $0
            if (!($1 in cds)) order[++n] = $1
        }
        END {
            for (i = 1; i <= n; i++) {
                q = order[i]
                both = (q in cds) && (q in sc)
                split(cds[q], c, "\t")
                split(sc[q], s, "\t")
                conc = ""
                if (both) conc = (c[2] == s[2] && c[3] <= s[4] + bp && s[3] <= c[4] + bp) ? "True" : "False"
                flag = (c[8] > 0 || s[8] > 0) ? "True" : "False"
                print q, c[2], c[3], c[4], c[5], c[6], c[7], c[8], s[2], s[3], s[4], s[5], s[6], s[7], s[8], conc, flag
            }
        }
    ' "$WORK/cds.summary" "$WORK/sc.summary" > "$WORK/joined.tsv"

    # sort by cds position with loci w/o cds hit last
    echo -e "query_id\tcds_chrom\tcds_start\tcds_end\tcds_strand\tcds_qcov\tcds_ident\tcds_n_secondary\tsc_chrom\tsc_start\tsc_end\tsc_strand\tsc_qcov\tsc_ident\tsc_n_secondary\tconcordant\tparalog_flag" > "$OUT"
    awk -F'\t' '$2 != ""' "$WORK/joined.tsv" | sort -t$'\t' -k2,2 -k3,3n >> "$OUT"
    # loci without a cds hit
    awk -F'\t' '$2 == ""' "$WORK/joined.tsv" >> "$OUT"

    # summary
    n_loci=$(tail -n +2 "$OUT" | wc -l | tr -d ' ')
    # loci w/ a cds placement
    n_cds=$(awk -F'\t' 'NR > 1 && $2 != ""' "$OUT" | wc -l | tr -d ' ')
    # loci w/ supercontig placement
    n_sc=$(awk -F'\t' 'NR > 1 && $9 != ""' "$OUT" | wc -l | tr -d ' ')
    echo "$(date): loci: $n_loci, cds placed: $n_cds, supercontigs placed: $n_sc ✅" | tee -a "$TRACKER_LOG"
    # concordant loci out of those placed both ways
    n_conc=$(cut -f16 "$OUT" | grep -c -x 'True' || true)
    n_both=$(cut -f16 "$OUT" | grep -c -x -e 'True' -e 'False' || true)
    # loci w/ paralog flag
    n_para=$(cut -f17 "$OUT" | grep -c -x 'True' || true)
    echo "$(date): concordant cds/supercontig: $n_conc of $n_both, paralog_flag: $n_para ✅" | tee -a "$TRACKER_LOG"
    echo "$(date): wrote $OUT ✅" | tee -a "$TRACKER_LOG"
fi

echo "$(date): script finished ✅" >> "$TRACKER_LOG"
