#!/usr/bin/env python3

# helper steps for species tree: prep then collect then concat then summarize

# normally run by species_tree.sh w/ step and set
# command: python3 species_tree.py prep deep

import json
import os
import sys
from datetime import datetime
from io import StringIO

import pandas as pd
from Bio import Phylo, SeqIO

####### STYLE #######
# same species colours in every figure (no purple) w/ B2 teal and sp.F light green so B1 B2 and sp.E stay apart
SPECIES_COLOUR = {"Paramuricea_biscaya_B1": "#f7af00", "Paramuricea_biscaya_B2": "#22a5a8", "Paramuricea_B3": "#0a5c31", "Paramuricea_sp._A1": "#3f6fd1", "Paramuricea_sp.E": "#a8460a", "Paramuricea_sp._F": "#84cc9b"}
# outgroups in greys so they don't pull attention from Paramuricea
OUTGROUP_COLOURS = ["#56554f", "#9a9994", "#c3c2bc"]
# extra colours for Paramuricea not listed above (shallow RNA-Seq species)
EXTRA_COLOURS = ["#2f9e5b", "#e26c15", "#c3e8cd"]
# thinner branches since default looked too heavy
BRANCH_WIDTH = {"species_tree": 0.7, "individual_tree": 0.4}
# tip name sizes w/ species tree a bit smaller so names don't crowd
TIP_SIZE = {"species_tree": 7, "individual_tree": 6}
# support value sizes on nodes
SUPPORT_SIZE = {"species_tree": 6, "individual_tree": 5}
# axis label and tick sizes w/ species tree smaller to match its tips
AXIS_SIZE = {"species_tree": 7, "individual_tree": 10}
# titles bold and small at far left like every figure
TITLE_SIZE = 9
# legend text small and light so key doesn't compete w/ data
LEGEND_FONT = {"size": 7, "weight": "light"}
# species key on individual tree top right just under outgroup branches
LEGEND_ANCHOR = (0.97, 0.93)

####### SETTINGS #######
OUTGROUPS = ["DW013", "DW023", "DW017"]
# a sequence needs 50 or more non-gap non-N bases to go in a gene tree
MIN_BASES = 50
# a gene tree needs 8 or more sequences
MIN_TAXA = 8
# UFBoot below this gets collapsed before ASTRAL
MIN_SUPPORT = 10
# only first N loci for a test (0 runs all)
TEST_N = 0

####### STATIC PARAMETERS #######
TRACKER_LOG = "03-data_rerun_2027/paramuricea_tracker_log.txt"
SAMPLES = "03-data_rerun_2027/03-samples_paralogs/01-sample_qc/keep_samples_noclones.txt"
METADATA = "metadata_deepc_clean.csv"
DW_SPECIES = "05-nov26/00-data_prep/nov2026_DW_samples_species.tsv"

# step and set are the two words typed after script name
STEP = ""
SET = ""
if len(sys.argv) > 2:
    STEP = sys.argv[1]
    SET = sys.argv[2]
if SET == "deep":
    ALN = "03-data_rerun_2027/03-samples_paralogs/05-realign"
    LOCI = "03-data_rerun_2027/03-samples_paralogs/04-final_gene_list/keep_loci_v4_strict.txt"
    EXTRA_SAMPLES = ""
    EXTRA_LABELS = ""
    OUT = "03-data_rerun_2027/04-deep_analyses/01-species_tree"
elif SET == "shallow":
    # still to fill in once section 5 is merged
    ALN = "SHALLOW_ALIGNMENTS"
    LOCI = "SHALLOW_LOCI.txt"
    EXTRA_SAMPLES = "EXTRA_SAMPLES.txt"
    EXTRA_LABELS = "EXTRA_LABELS.tsv"
    OUT = "03-data_rerun_2027/05-shallow/04-species_tree"
else:
    print("type the step (prep collect concat summarize) and the set (deep shallow) after the script name ❌")
    raise SystemExit(1)

####### HELPERS #######
# print on screen and add the line to the tracker log
def log(msg):
    print(msg)
    with open(TRACKER_LOG, "a") as fh:
        fh.write(msg + "\n")

# time in front for step lines
def log_step(msg):
    log(f"{datetime.now():%a %b %d %H:%M:%S %Y}: {msg}")

# write to .tmp first then rename
def write_text(path, text):
    with open(path + ".tmp", "w") as fh:
        fh.write(text)
    os.replace(path + ".tmp", path)

# table
def write_tsv(df, path):
    df.to_csv(path + ".tmp", sep="\t", index=False)
    os.replace(path + ".tmp", path)

# newick tree
def write_tree(tree, path):
    Phylo.write(tree, path + ".tmp", "newick")
    os.replace(path + ".tmp", path)

# one item per line (empty list if missing)
def read_list(path):
    items = []
    if not os.path.exists(path):
        return items
    with open(path) as fh:
        for line in fh:
            if line.strip():
                items.append(line.strip())
    return items

# lines w/ a newline at the end of each
def lines(items):
    text = ""
    for x in items:
        text = text + x + "\n"
    return text

# sample to species label with spaces as _
def labels():
    sp = {}
    meta = pd.read_csv(METADATA, sep=";")
    for k, v in zip(meta["ARBOR #"], meta["SPECIES"]):
        sp[k] = v
    dw = pd.read_csv(DW_SPECIES, sep="\t")
    for k, v in zip(dw["Arbor #"], dw["Species"]):
        sp[k] = v
    if EXTRA_LABELS:
        extra = pd.read_csv(EXTRA_LABELS, sep="\t")
        for k, v in zip(extra["sample"], extra["label"]):
            sp[k] = v
    lab = {}
    for k in sp:
        lab[k] = str(sp[k]).replace(" ", "_")
    return lab

# bases that aren't gaps or N or ?
def n_bases(seq):
    n = 0
    for c in seq.upper():
        if c not in "-N?":
            n += 1
    return n

####### PREP #######
# make per-locus alignments for gene trees plus loci status table and list of loci
def prep():
    # stop if an input is missing
    for path in (ALN, LOCI, SAMPLES):
        if not os.path.exists(path):
            log(f"{path} doesn't exist ❌")
            raise SystemExit(1)
    # kept samples plus outgroups
    keep = set(read_list(SAMPLES) + OUTGROUPS)
    if EXTRA_SAMPLES:
        keep = keep | set(read_list(EXTRA_SAMPLES))
    # loci from final gene list
    loci = read_list(LOCI)
    if TEST_N:
        loci = loci[:TEST_N]
    # folder for per-locus alignments
    os.makedirs(f"{OUT}/aln", exist_ok=True)
    rows = []
    for locus in loci:
        # output and input alignment for this locus
        dst = f"{OUT}/aln/{locus}.fa"
        src = f"{ALN}/{locus}_trimmed.fa"
        if not os.path.exists(src):
            rows.append((locus, 0, 0, "no alignment"))
            continue
        # kept samples w/ enough bases renamed to sample ID
        recs = []
        ids = set()
        for r in SeqIO.parse(src, "fasta"):
            sample = r.id.split("_")[0]
            if sample in keep and n_bases(str(r.seq)) >= MIN_BASES:
                r.id = sample
                r.description = ""
                r.name = sample
                recs.append(r)
                ids.add(sample)
        # skip loci where a sample shows up twice
        if len(ids) != len(recs):
            rows.append((locus, len(recs), 0, "duplicate sample ids"))
            continue
        # skip loci with few samples for a gene tree
        if len(recs) < MIN_TAXA:
            rows.append((locus, len(recs), 0, f"< {MIN_TAXA} taxa"))
            continue
        # only write alignment if not there yet
        if not os.path.exists(dst):
            SeqIO.write(recs, dst + ".tmp", "fasta")
            os.replace(dst + ".tmp", dst)
        rows.append((locus, len(recs), len(recs[0].seq), "ok"))
    # one status row per locus for table
    df = pd.DataFrame(rows, columns=["locus", "n_taxa", "aln_len", "status"])
    write_tsv(df, f"{OUT}/loci_status.tsv")
    # loci that passed go to gene trees
    ok = []
    for locus, status in zip(df["locus"], df["status"]):
        if status == "ok":
            ok.append(locus)
    write_text(f"{OUT}/loci_for_trees.txt", lines(ok))
    # loci per status on screen and in log
    counts = df["status"].value_counts()
    for status in counts.index:
        log(f"    {status}: {counts[status]}")
    log_step(f"prep: {len(ok)} of {len(loci)} loci go to the gene trees ✅")

####### COLLECT #######
# true for inner clades with UFBoot below MIN_SUPPORT
def weak(tree, c):
    if c is tree.root:
        return False
    if c.confidence is None:
        return False
    return c.confidence < MIN_SUPPORT

# gather finished gene trees, collapse weak clades then write gene-tree & species map
def collect():
    # loci sent to gene trees in prep
    loci = read_list(f"{OUT}/loci_for_trees.txt")
    trees = []
    missing = []
    uninformative = []
    taxa = set()
    for locus in loci:
        prefix = f"{OUT}/genetrees/{locus}"
        # fewer than 4 distinct sequences means no tree but not failure
        if os.path.exists(prefix + ".uninformative"):
            uninformative.append(locus)
            continue
        # gene tree only done if IQ-TREE finished
        done = False
        if os.path.exists(prefix + ".treefile") and os.path.exists(prefix + ".iqtree"):
            with open(prefix + ".iqtree") as fh:
                if "Total wall-clock" in fh.read():
                    done = True
        if not done:
            missing.append(locus)
            continue
        tree = Phylo.read(prefix + ".treefile", "newick")
        # set weak clades to length 0 then collapse
        for c in tree.get_nonterminals():
            if weak(tree, c):
                c.branch_length = 0.0
        to_collapse = []
        for c in tree.get_nonterminals():
            if weak(tree, c):
                to_collapse.append(c)
        for c in to_collapse:
            try:
                tree.collapse(c)
            except ValueError:
                pass
        # ASTRAL ignores gene-tree support once collapsed
        for c in tree.get_nonterminals():
            c.confidence = None
        # tree as newick text for gene-tree file
        text = StringIO()
        Phylo.write(tree, text, "newick")
        trees.append(text.getvalue().strip())
        # every sample in a gene tree
        for x in tree.get_terminals():
            taxa.add(x.name)
    # all gene trees in one file for ASTRAL
    write_text(f"{OUT}/genetrees.tre", "\n".join(trees) + "\n")
    # sample to species for ASTRAL species tree
    lab = labels()
    mapping = []
    for x in sorted(taxa):
        mapping.append(f"{x}\t{lab[x]}")
    write_text(f"{OUT}/species_mapping.txt", lines(mapping))
    # lists of uninformative and missing loci for checking
    write_text(f"{OUT}/genetrees_uninformative.txt", lines(uninformative))
    write_text(f"{OUT}/genetrees_missing.txt", lines(missing))
    log_step(f"gene trees collected: {len(trees)} / uninformative (fewer than 4 distinct sequences): {len(uninformative)} / missing or failed: {len(missing)} ✅")

####### CONCAT #######
# build supermatrix of gene-tree loci for concatenated tree
def concat():
    loci = read_list(f"{OUT}/loci_for_trees.txt")
    alns = []
    taxa = set()
    # each locus alignment as sample to sequence
    for locus in loci:
        recs = {}
        for r in SeqIO.parse(f"{OUT}/aln/{locus}.fa", "fasta"):
            recs[r.id] = str(r.seq)
            taxa.add(r.id)
        first = list(recs.keys())[0]
        alns.append((len(recs[first]), recs))
    # every sample seen in any locus
    taxa = sorted(taxa)
    seqs = {}
    for t in taxa:
        seqs[t] = []
    total = 0
    # gaps for samples missing from a locus so every row is same length
    for length, recs in alns:
        for t in taxa:
            if t in recs:
                seqs[t].append(recs[t])
            else:
                seqs[t].append("-" * length)
        total += length
    # one sequence per sample across all loci
    text = ""
    for t in taxa:
        text = text + f">{t}\n{''.join(seqs[t])}\n"
    write_text(f"{OUT}/concat.fa", text)
    log_step(f"supermatrix: {len(taxa)} taxa x {total} bp from {len(loci)} loci ✅")

####### SUMMARIZE #######
# Fitch parsimony count on a rooted tree where state maps tip name to a set of states
def fitch(tree, state):
    cost = 0

    # states of a clade w/ a change counted where children share none
    def walk(clade):
        nonlocal cost
        if clade.is_terminal():
            return set(state[clade.name])
        sets = []
        for k in clade.clades:
            sets.append(walk(k))
        common = set.intersection(*sets)
        if common:
            return common
        if len(sets) > 2:
            cost += len(sets) - 1
        else:
            cost += 1
        return set.union(*sets)

    walk(tree.root)
    return cost

# true if every tip of clade is this species
def pure(clade, sp, lab):
    for x in clade.get_terminals():
        if lab[x.name] != sp:
            return False
    return True

# per Paramuricea species: monophyletic or not plus clade support, intruders and share in largest pure clade
def monophyly(tree, method, lab):
    rows = []
    by_species = {}
    for t in tree.get_terminals():
        sp = lab[t.name]
        if sp not in by_species:
            by_species[sp] = []
        by_species[sp].append(t.name)
    for sp in sorted(by_species):
        members = by_species[sp]
        if not sp.startswith("Paramuricea"):
            continue
        if len(members) == 1:
            rows.append((method, sp, 1, "single sample", "", "", 1.0))
            continue
        ancestor = tree.common_ancestor(members)
        inside = []
        for x in ancestor.get_terminals():
            inside.append(x.name)
        # other species inside clade w/ counts (most first, ties in order met)
        intruders = {}
        for x in inside:
            if lab[x] != sp:
                if lab[x] not in intruders:
                    intruders[lab[x]] = 0
                intruders[lab[x]] += 1
        ok = len(inside) == len(members)
        largest = 1
        for c in tree.find_clades():
            if pure(c, sp, lab):
                largest = max(largest, len(c.get_terminals()))
        if ok:
            rows.append((method, sp, len(members), "yes", ancestor.confidence, "", round(largest / len(members), 3)))
        else:
            parts = []
            for k in sorted(intruders, key=intruders.get, reverse=True):
                parts.append(f"{k} x{intruders[k]}")
            rows.append((method, sp, len(members), "no", "", "; ".join(parts), round(largest / len(members), 3)))
    return rows

# support on inner branches w/ 2 decimals
def branch_label(c):
    if c.confidence is None:
        return None
    if c.is_terminal():
        return None
    return f"{c.confidence:.2f}"

# monophyly, rooted trees, depth transitions, figures and summary.json
def summarize():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch

    lab = labels()
    res = {}

    # individual-level trees: monophyly of each species (ASTRAL localPP w/ concatenated IQ-TREE UFBoot as cross-check)
    ind_tree = Phylo.read(f"{OUT}/astral_individuals.tre", "newick")
    ind_tree.root_with_outgroup("DW013")
    tips = []
    for x in ind_tree.get_terminals():
        tips.append(x.name)
    mono = monophyly(ind_tree, "ASTRAL-IV individuals", lab)
    # concatenated tree as cross-check if it's there
    concat_file = f"{OUT}/concat.treefile"
    if os.path.exists(concat_file):
        concat_tree = Phylo.read(concat_file, "newick")
        concat_tree.root_with_outgroup("DW013")
        mono += monophyly(concat_tree, "concatenated IQ-TREE GTR+G", lab)
        write_tree(concat_tree, f"{OUT}/concat_rooted.nwk")
    # one row per species and tree
    md = pd.DataFrame(mono, columns=["tree", "species", "n_samples", "monophyletic", "support_of_species_clade", "intruders_in_MRCA_clade", "frac_in_largest_pure_clade"])
    res["support_note"] = "support = ASTRAL local posterior probability (0-1) for ASTRAL rows, UFBoot (0-100) for concatenated rows"
    write_tsv(md, f"{OUT}/monophyly.tsv")
    res["monophyly"] = md.to_dict("records")

    # species-level tree rooted on DW013
    sp_tree = Phylo.read(f"{OUT}/astral_species.tre", "newick")
    sp_tree.root_with_outgroup(lab["DW013"])
    write_tree(sp_tree, f"{OUT}/species_tree_rooted.nwk")
    write_tree(ind_tree, f"{OUT}/individual_tree_rooted.nwk")
    with open(f"{OUT}/species_tree_rooted.nwk") as fh:
        res["species_tree_newick"] = fh.read().strip()

    # depth transitions (Fitch) on ingroup only
    ingroup = Phylo.read(f"{OUT}/species_tree_rooted.nwk", "newick")
    for x in ingroup.get_terminals():
        if not x.name.startswith("Paramuricea"):
            ingroup.prune(x)
    base = {}
    E = []
    A1 = []
    # shallow RNA-Seq species are always shallow
    SH = []
    for x in ingroup.get_terminals():
        base[x.name] = {"deep"}
        if "sp.E" in x.name:
            E.append(x.name)
        if "sp._A1" in x.name:
            A1.append(x.name)
        if "clavata" in x.name:
            SH.append(x.name)
        elif "grayi" in x.name:
            SH.append(x.name)
    transitions = {}
    # count transitions w/ A1 shallow or deep or both since its depth isn't clear
    for name, a1_state in (("A1_shallow", {"shallow"}), ("A1_deep", {"deep"}), ("A1_both", {"shallow", "deep"})):
        states = dict(base)
        for e in E + SH:
            states[e] = {"shallow"}
        for a in A1:
            states[a] = a1_state
        transitions[name] = fitch(ingroup, states)
    res["depth_transitions_fitch"] = transitions
    res["E_A1_sister"] = None
    if E and A1:
        res["E_A1_sister"] = len(ingroup.common_ancestor(E + A1).get_terminals()) == 2

    ####### FIGURES #######
    # species names in individual tree
    species = set()
    for x in tips:
        species.add(lab[x])
    species = sorted(species)
    # use STYLE block colours then extra colours for other Paramuricea and greys for outgroups
    colour = dict(SPECIES_COLOUR)
    n_extra = 0
    n_out = 0
    for s in species:
        if s in SPECIES_COLOUR:
            continue
        if s.startswith("Paramuricea"):
            colour[s] = EXTRA_COLOURS[n_extra % len(EXTRA_COLOURS)]
            n_extra += 1
        else:
            colour[s] = OUTGROUP_COLOURS[n_out % len(OUTGROUP_COLOURS)]
            n_out += 1
    # tip colours for species tree
    sp_colours = {}
    for x in sp_tree.get_terminals():
        sp_colours[x.name] = colour.get(x.name, "k")
    # tip colours for individual tree by species
    ind_colours = {}
    for x in tips:
        ind_colours[x] = colour[lab[x]]
    # both trees w/ file name height and tip colours
    figures = [(sp_tree, "species_tree", 4, sp_colours), (ind_tree, "individual_tree", 16, ind_colours)]
    for tree, name, height, label_colours in figures:
        plt.rcParams["lines.linewidth"] = BRANCH_WIDTH[name]
        fig = plt.figure(figsize=(8, height))
        ax = fig.add_subplot(1, 1, 1)
        tree.ladderize()
        Phylo.draw(tree, axes=ax, do_show=False, label_colors=label_colours, branch_labels=branch_label)
        ax.set_title(f"{name.replace('_', ' ')} (ASTRAL-IV, localPP; rooted on DW013)", fontsize=TITLE_SIZE, fontweight="bold", loc="left")
        if name == "individual_tree":
            handles = []
            for s in species:
                handles.append(Patch(color=colour[s], label=s.replace("_", " ")))
            ax.legend(handles=handles, loc="upper right", bbox_to_anchor=LEGEND_ANCHOR, prop=LEGEND_FONT)
        # tip and support value sizes from STYLE block
        for t in ax.texts:
            if t.get_text().strip() in label_colours:
                t.set_fontsize(TIP_SIZE[name])
            else:
                t.set_fontsize(SUPPORT_SIZE[name])
        # axis labels and ticks at the STYLE block size
        ax.tick_params(labelsize=AXIS_SIZE[name])
        ax.xaxis.label.set_size(AXIS_SIZE[name])
        ax.yaxis.label.set_size(AXIS_SIZE[name])
        fig.tight_layout()
        fig.savefig(f"{OUT}/{name}.png.tmp.png", dpi=200)
        os.replace(f"{OUT}/{name}.png.tmp.png", f"{OUT}/{name}.png")
        plt.close(fig)
    log_step(f"figures: {OUT}/species_tree.png and individual_tree.png ✅")

    # number of gene trees for summary
    n_trees = 0
    with open(f"{OUT}/genetrees.tre") as fh:
        for line in fh:
            n_trees += 1
    res["n_gene_trees"] = n_trees
    res["uninformative_loci"] = read_list(f"{OUT}/genetrees_uninformative.txt")
    res["failed_loci"] = read_list(f"{OUT}/genetrees_missing.txt")
    write_text(f"{OUT}/summary.json", json.dumps(res, indent=1, default=str))
    print(json.dumps(res, indent=1, default=str))
    log_step(f"wrote {OUT}/monophyly.tsv / species_tree_rooted.nwk / individual_tree_rooted.nwk / summary.json ✅")

####### TRACKER LOG #######
with open(TRACKER_LOG, "a") as fh:
    fh.write(f"\n##### species_tree.py {STEP} {SET} #####\nscript started: {datetime.now():%a %b %d %H:%M:%S %Y}\n")
# paths for this run on screen and in the log
log(f"step: {STEP} / set: {SET} / alignments: {ALN} / loci: {LOCI} / samples: {SAMPLES} / extra samples: {EXTRA_SAMPLES} / extra labels: {EXTRA_LABELS} / output: {OUT}")
# run step typed after script name
if STEP == "prep":
    prep()
elif STEP == "collect":
    collect()
elif STEP == "concat":
    concat()
elif STEP == "summarize":
    summarize()
else:
    log("type prep collect concat or summarize as the step ❌")
    raise SystemExit(1)
# last line in the log for this run
with open(TRACKER_LOG, "a") as fh:
    fh.write(f"{datetime.now():%a %b %d %H:%M:%S %Y}: script finished ✅\n")
