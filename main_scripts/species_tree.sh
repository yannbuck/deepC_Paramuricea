#!/usr/bin/env bash
set -euo pipefail

# species tree: IQ-TREE gene trees then ASTRAL-IV on individuals and species plus concatenated cross-check

# deep species
# command: bash species_tree.sh deep

# w/ shallow species (paths in species_tree.py still to fill in)
# command: bash species_tree.sh shallow

####### STATIC PARAMETERS #######
TRACKER_LOG=03-data_rerun_2027/paramuricea_tracker_log.txt

# deep or shallow is the one word typed after script name
SET="${1:-}"

# full paths here if iqtree and astral4 aren't on PATH
IQTREE=iqtree
ASTRAL=astral4

# gene trees run this many at a time
JOBS=8
if [ "$SET" = "deep" ]
then
    OUT=03-data_rerun_2027/04-deep_analyses/01-species_tree
elif [ "$SET" = "shallow" ]
then
    OUT=03-data_rerun_2027/05-shallow/04-species_tree
else
    echo "$(date): type deep or shallow after the script name ❌" | tee -a "$TRACKER_LOG" >&2
    exit 1
fi

# species_tree.py sits next to this script and holds alignment and locus paths
HERE="$(dirname "$0")"

####### TRACKER LOG #######
echo "" >> "$TRACKER_LOG"
echo "##### $(basename "$0")${*:+ $*} #####" >> "$TRACKER_LOG"
echo "script started: $(date)" >> "$TRACKER_LOG"

# paths for this run on screen and in the log
echo "set: $SET / output: $OUT / parallel jobs: $JOBS / iqtree: $IQTREE / astral: $ASTRAL" | tee -a "$TRACKER_LOG"

# holler the error
trap 'echo "$(date): stopped at line $LINENO ❌" >> "$TRACKER_LOG"' ERR
# folder for gene trees
mkdir -p "$OUT/genetrees"

####### PREP #######
# stops here if alignments or locus list are missing
python3 "$HERE/species_tree.py" prep "$SET"

####### GENE TREES #######
# one locus, skipped if done or marked uninformative under 4 distinct sequences so one bad locus never stops the run
one() {
    # locus name and IQ-TREE prefix for this locus
    local locus="$1"
    local prefix="$OUT/genetrees/$locus"
    # already done so skip it
    if [ -s "$prefix.iqtree" ] && grep -q 'Total wall-clock' "$prefix.iqtree" && [ -s "$prefix.treefile" ]
    then
        return 0
    fi
    # already marked blah so skip it
    if [ -e "$prefix.uninformative" ]
    then
        return 0
    fi

    # no -redo so an interrupted run resumes from checkpoint
    if ! "$IQTREE" -s "$OUT/aln/$locus.fa" -st DNA -m GTR+G -B 1000 -T 1 --prefix "$prefix" -quiet -seed 42 > /dev/null 2>&1
    then
        if grep -q 'less than 4 sequences' "$prefix.log" 2>/dev/null
        then
            echo "fewer than 4 distinct sequences" > "$prefix.uninformative"
            echo "$(date): [gene tree] $locus uninformative (fewer than 4 distinct sequences) ⚠️" | tee -a "$TRACKER_LOG"
        else
            echo "$(date): [gene tree] $locus failed ❌" | tee -a "$TRACKER_LOG"
        fi
    fi
    return 0
}
# make function and paths available to xargs
export -f one
export IQTREE OUT TRACKER_LOG
# number of loci for screen
n_loci=$(wc -l < "$OUT/loci_for_trees.txt" | tr -d ' ')
echo "gene trees: $n_loci loci / $JOBS in parallel"

# locus names can hold shell symbols so they go in as arg
if ! xargs -P "$JOBS" -I{} bash -c 'one "$1"' _ {} < "$OUT/loci_for_trees.txt"
then
    echo "$(date): some gene trees stopped early, continuing ⚠️" | tee -a "$TRACKER_LOG"
fi

####### COLLECT #######
# gather gene trees and write species mapping
python3 "$HERE/species_tree.py" collect "$SET"

####### ASTRAL #######
# individuals and species (w/ sample to species mapping) skipped if newer than gene trees
for kind in individuals species
do
    # ASTRAL output for this kind
    tree="$OUT/astral_$kind.tre"
    if [ -s "$tree" ] && [ "$tree" -nt "$OUT/genetrees.tre" ]
    then
        echo "$(date): astral $kind: done ✅" | tee -a "$TRACKER_LOG"
        continue
    fi
    # species tree needs sample to species mapping
    if [ "$kind" = species ]
    then
        "$ASTRAL" -t "$JOBS" -u 1 -a "$OUT/species_mapping.txt" -i "$OUT/genetrees.tre" -o "$tree.tmp" > "$OUT/astral_$kind.log" 2>&1
    else
        "$ASTRAL" -t "$JOBS" -u 1 -i "$OUT/genetrees.tre" -o "$tree.tmp" > "$OUT/astral_$kind.log" 2>&1
    fi
    # rename once ASTRAL finishes so a half-written tree never counts
    mv "$tree.tmp" "$tree"
    echo "$(date): astral $kind ✅" | tee -a "$TRACKER_LOG"
done

####### CONCATENATED TREE #######
# one IQ-TREE run with GTR+G and 1000 UFBoot
concat="$OUT/concat"
if [ -s "$concat.iqtree" ] && grep -q 'Total wall-clock' "$concat.iqtree"
then
    echo "$(date): concatenated tree: done ✅" | tee -a "$TRACKER_LOG"
else
    # build supermatrix if it isn't there
    if [ ! -s "$concat.fa" ]
    then
        python3 "$HERE/species_tree.py" concat "$SET"
    fi
    if "$IQTREE" -s "$concat.fa" -st DNA -m GTR+G -B 1000 -T "$JOBS" --prefix "$concat" -quiet -seed 42 > /dev/null 2>&1
    then
        echo "$(date): concatenated tree ✅" | tee -a "$TRACKER_LOG"
    else
        echo "$(date): concatenated tree failed, see $concat.log ❌" | tee -a "$TRACKER_LOG"
    fi
fi

####### SUMMARY #######
# table, rooted trees, figures and summary
python3 "$HERE/species_tree.py" summarize "$SET"
echo "$(date): done, species tree in $OUT/ ✅" | tee -a "$TRACKER_LOG"

# last line in the log for this run
echo "$(date): script finished ✅" >> "$TRACKER_LOG"
