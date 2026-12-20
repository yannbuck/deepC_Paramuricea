#!/usr/bin/env python3

# pairwise p-distance matrix from supermatrix, tests how much distance between samples is explained by depth group, clade, region, geography and depth
# uses PERMANOVA, Mantel tests and PCoA plots with a within-group dispersion check

# note: change separator for whatever file is input
# note: can use headers like "ARBOR #", "DEPTH GROUP", "LATITUDE", column names normalized automatically (lowercased, spaces/# replaced with underscores)
# command python popgen_stats.py supermatrix.fasta metadata.csv

import argparse
import re
from pathlib import Path
import numpy as np
import pandas as pd
from Bio import AlignIO
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from skbio import DistanceMatrix
from skbio.stats.distance import permanova, mantel
from skbio.stats.ordination import pcoa
import plotly.express as px

# sample-ID column name after normalization, adjust if needed
ID_COL = "arbor"

def sample_id(header):
    # sample ID always first field before _
    return header.split("_")[0]

def normalize_col(c):
    # convert column names to lowercase
    c = c.strip().lower()
    # replace spaces/special chars. w/ underscores
    c = re.sub(r"[^\w]+", "_", c)
    return c.strip("_")

# calc. p-distance (# of differing sites/ # comparable sites)
def p_distance_matrix(aln):
    # pull sample IDs from .fa headers, become row/column names
    ids = [sample_id(rec.id) for rec in aln]
    # convert seqs. to uppercase strings for comp.
    seqs = [str(rec.seq).upper() for rec in aln]
    n = len(seqs)
    # empty square matrix for p-distance
    mat = np.zeros((n, n))
    # compare every unique pair of samples
    for i in range(n):
        for j in range(i + 1, n):
            # count differing/comparable sites
            diffs = valid = 0
            # compare aligned positions between 2x samples
            for a, b in zip(seqs[i], seqs[j]):
                # ignore missing data positions
                if a in "-N" or b in "-N":
                    continue
                valid += 1
                # count nucleotide differences
                if a != b:
                    diffs += 1
            # calc. # of differing sites, return missing value if nothing
            d = diffs / valid if valid else np.nan
            # fill both halves so the matrix is symmetrical
            mat[i, j] = mat[j, i] = d
    return ids, mat

# calc. geographic distance between two coordinates in km (haversine)
def haversine_km(lat1, lon1, lat2, lon2):
    # earth radius in km
    R = 6371.0
    # convert degrees to rad.
    lat1, lon1, lat2, lon2 = map(np.radians, [lat1, lon1, lat2, lon2])
    # calc. coord. differences
    dlat, dlon = lat2 - lat1, lon2 - lon1
    # haversine formula
    a = np.sin(dlat / 2) ** 2 + np.cos(lat1) * np.cos(lat2) * np.sin(dlon / 2) ** 2
    return R * 2 * np.arcsin(np.sqrt(a))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("supermatrix", help="concatenated .fa supermatrix")
    ap.add_argument("metadata_csv", help="sample metadata")
    ap.add_argument("--permutations", type=int, default=999, help="number of random permutations for stats")
    args = ap.parse_args()

    # CHUNK: P-DISTANCE
    # read in concat. seq. alignment
    aln = AlignIO.read(args.supermatrix, "fasta")
    # convert into p-distance
    ids, gen_mat = p_distance_matrix(aln)
    gen_dm = DistanceMatrix(gen_mat, ids=ids)
    print(f"p-distance matrix: {len(ids)} samples ✅")

    # note: change separator for whatever file is input
    meta = pd.read_csv(args.metadata_csv, sep=";")
    meta.columns = [normalize_col(c) for c in meta.columns]

    # stop show if expected sample ID column missing
    if ID_COL not in meta.columns:
        raise SystemExit(f"Expected sample-ID column '{ID_COL}' not found. Available columns: {list(meta.columns)} ❌")

    # convert environmental variables to numeric values, whatever can't be is converted to NaN
    for col in ["latitude", "longitude", "depth"]:
        if col in meta.columns:
            # keep original values so failed chunks can be ID'd
            original = meta[col].copy()
            # convert column to numeric format
            meta[col] = pd.to_numeric(meta[col], errors="coerce")
            # ID values at failed chunk
            bad_rows = meta[meta[col].isna() & original.notna()]
            if not bad_rows.empty:
                print(f"\nCould not convert these '{col}' values to numbers (set to missing) ⚠️")
                print(bad_rows[[ID_COL, col]])

    # every sample in the supermatrix needs a metadata row
    missing = [i for i in ids if i not in set(meta[ID_COL])]
    if missing:
        raise SystemExit(f"Samples in the supermatrix but not in the metadata: {missing} ❌")
    # set sample ID as metadata index, reorder for genetic distance matrix
    meta = meta.set_index(ID_COL).loc[ids]

    # CHUNK: PERMANOVA
    print("=" * 60)
    print("PERMANOVA: how much genetic variance does each factor explain?")
    print("=" * 60)

    # test whether genetic distance differs amongst groups, sig. results means grouping factor explains some var.
    for factor in ["depth_group", "clade", "region", "site"]:
        # only test factors in metadata columns
        if factor in meta.columns and meta[factor].notna().any():
            res = permanova(gen_dm, meta, column=factor, permutations=args.permutations)
            print(f"\n--- {factor} ---")
            print(res)
        else:
            print(f"\n--- {factor} --- not in metadata, skipped ⚠️")

    # CHUNK: MANTEL
    print("\n" + "=" * 60)
    print("Mantel tests: genetic distance vs. geography / depth")
    print("=" * 60)

    # geographic mantel tests need lat/long
    if {"latitude", "longitude"}.issubset(meta.columns):
        # remove samples w/o geographic coordinates
        geo_meta = meta.dropna(subset=["latitude", "longitude"])
        # ID samples that were rm'd b/c coords. were missing
        dropped = set(meta.index) - set(geo_meta.index)
        if dropped:
            print(f"Skipping geography tests for samples missing lat/lon: {sorted(dropped)} ⚠️")

        # keep samples w/ geo. info.
        geo_ids = [i for i in ids if i in geo_meta.index]
        # subset genetic distance matrix to matching sample
        geo_dm_input = gen_dm.filter(geo_ids)

        # create empty geo. distance matrix
        n = len(geo_ids)
        geo_mat = np.zeros((n, n))
        # extract coordinate arrays
        lat = geo_meta.loc[geo_ids, "latitude"].values
        lon = geo_meta.loc[geo_ids, "longitude"].values

        # calc. pairwise geographic distances
        for i in range(n):
            for j in range(n):
                geo_mat[i, j] = haversine_km(lat[i], lon[i], lat[j], lon[j])
        # convert geo. distances into scikit-bio format
        geo_dm = DistanceMatrix(geo_mat, ids=geo_ids)
        # test isolation by distance, are genetically dif. samples geographically further apart?
        r, p, _ = mantel(geo_dm_input, geo_dm, permutations=args.permutations)
        print(f"genetic vs. geographic distance:  r = {r:.3f}, p = {p:.4f} ✅")

        # test isolation by depth: are genetic dif. samples associated w/ depth?
        if "depth" in geo_meta.columns:
            depth = geo_meta.loc[geo_ids, "depth"].astype(float).values
            # calc. absolute depth differentiation between samples
            depth_mat = np.abs(depth[:, None] - depth[None, :])
            depth_dm = DistanceMatrix(depth_mat, ids=geo_ids)
            r, p, _ = mantel(geo_dm_input, depth_dm, permutations=args.permutations)
            print(f"genetic vs. depth difference:     r = {r:.3f}, p = {p:.4f} ✅")
            # are depth and geography correlated? high corr.: depth/loc confounded
            r, p, _ = mantel(depth_dm, geo_dm, permutations=args.permutations)
            print(f"(depth vs. geography themselves): r = {r:.3f}, p = {p:.4f}  "
                  f"-- high r here means depth and geography are confounded in your sampling")
    else:
        print("No 'latitude'/'longitude' columns found -- skipping geography-based Mantel tests ⚠️")

    # CHUNK: PCOA
    print("\n" + "=" * 60)
    print("PCoA plots")
    print("=" * 60)

    # create output dir. for ordination plots
    pcoa_dir = Path("pcoa")
    pcoa_dir.mkdir(exist_ok=True)

    # coordinate analyses on genetic distances, convert to two axes
    ordination = pcoa(gen_dm, number_of_dimensions=2)
    # combine PCoA coordinates into sample metadata
    coords = ordination.samples[["PC1", "PC2"]].join(meta)
    # add sample name for plotting labels
    coords["sample"] = coords.index

    # metadata fields to show when hovering over interactive plots
    hover_cols = [c for c in ["depth_group", "clade", "region", "site", "depth"] if c in coords.columns]

    for factor in ["depth_group", "clade", "region", "site"]:
        if factor in coords.columns and coords[factor].notna().any():
            # static PNG
            fig, ax = plt.subplots()
            for val, grp in coords.groupby(factor):
                ax.scatter(grp["PC1"], grp["PC2"], label=str(val), s=40)
            ax.set_xlabel("PC1")
            ax.set_ylabel("PC2")
            ax.set_title(f"PCoA colored by {factor}")
            ax.legend(title=factor, fontsize=8)
            out_png = pcoa_dir / f"pcoa_by_{factor}.png"
            fig.savefig(out_png, dpi=150, bbox_inches="tight")
            plt.close(fig)
            print(f"Saved {out_png} ✅")

            # interactive HTML: hover to see sample ID + metadata
            fig_html = px.scatter(
                coords, x="PC1", y="PC2", color=factor,
                hover_name="sample", hover_data=hover_cols,
                title=f"PCoA colored by {factor}",
            )
            out_html = pcoa_dir / f"pcoa_by_{factor}.html"
            fig_html.write_html(out_html)
            print(f"Saved {out_html} ✅")

    # CHUNK: DISPERSION
    print("\n" + "=" * 60)
    print("Within-group variance / outlier check")
    print("=" * 60)

    # dispersion table for each metadata grouping
    for factor in ["depth_group", "clade", "region", "site"]:
        # only existing metadata categories
        if factor in coords.columns and coords[factor].notna().any():
            rows = []
            # split PCoA into groups for each metadata group
            for val, grp in coords.groupby(factor):
                # avg PCoA position of the samples in this group
                centroid = grp[["PC1", "PC2"]].mean()
                # distance of each sample from centroid in PCoA, high values = greater dist
                dist_to_centroid = np.sqrt((grp["PC1"] - centroid["PC1"]) ** 2 + (grp["PC2"] - centroid["PC2"]) ** 2)
                # store each sample's distance with its group label
                for sample, d in zip(grp["sample"], dist_to_centroid):
                    rows.append({"sample": sample, factor: val, "dist_to_centroid": d})

            # convert sample dispersion values into dataframe, rank samples from most to least dispersed
            variance_df = pd.DataFrame(rows).sort_values("dist_to_centroid", ascending=False)
            # save sample-level dispersion results for manual check
            out_csv = pcoa_dir / f"variance_by_{factor}.csv"
            variance_df.to_csv(out_csv, index=False)
            print(f"Saved {out_csv} (top outlier: {variance_df.iloc[0]['sample']}, "
                  f"dist_to_centroid = {variance_df.iloc[0]['dist_to_centroid']:.4f}) ✅")

            # group-level average dispersion, flags whether PERMANOVA significance
            # might be partly driven by unequal spread rather than separation, check out later
            group_dispersion = variance_df.groupby(factor)["dist_to_centroid"].mean().sort_values(ascending=False)
            print(f"  Average within-group dispersion ({factor}):")
            for g, d in group_dispersion.items():
                print(f"    {g}: {d:.4f}")

    print("\nDone ✅")
