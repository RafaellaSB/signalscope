#!/usr/bin/env python3
"""make_wgs_target_bed.py - target regions of a WGS run: the genes of the gene table, as the
regions the decision tree looks at (WGS mode has no panel BED).

  --regions genes   whole gene (Ensembl gene span) +- --flank bp, as the panel BEDs (default 10 kb)
  --regions exons   coding exons of the MANE Select / canonical transcript +- --pad bp (splice region)

Writes a 4-column BED (chrom, start, end, gene), one row per gene (genes) or per exon (exons),
sorted, with 'chr' names; the Snakefile harmonises the names to the reference afterwards.
--clingen_regions adds the ClinGen dosage regions (recurrent CNV regions), for the SV filter.
A gene whose symbol is not in the Ensembl index is looked up by its aliases (gene-table column
'aliases'), so a gene renamed in HGNC but not yet in Ensembl is not lost.

  python3 make_wgs_target_bed.py --index ensembl116_region_index.tsv.gz --gene_table gt.tsv \
      --regions genes --flank 10000 --out targets.bed
"""
import argparse
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import classify_small_variants as cs  # noqa: E402
import region_annotate as ra  # noqa: E402
import sv_dosage_annotate as sd  # noqa: E402


def chrname(c):
    return c if c.startswith("chr") else "chr" + c


def ensembl_ids(model, gene, row, table_genes):
    """Ensembl gene IDs for a gene-table gene: by its symbol, else by its aliases (gene-table column
    'aliases', e.g. a previous symbol still used by Ensembl). An alias that is itself a gene of the
    table is not used. Returns (sorted IDs, the name that matched)."""
    names = [gene] + [x.strip() for x in (row.get("aliases") or "").split(",") if x.strip()]
    for n in names:
        if n != gene and n in table_genes:
            continue
        ids = model.by_name.get(n.upper(), set())
        if ids:
            return sorted(ids), n
    return [], ""


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--index", required=True, help="Ensembl region index (region_annotate.py --build_index)")
    ap.add_argument("--gene_table", required=True)
    ap.add_argument("--regions", choices=("genes", "exons"), default="genes")
    ap.add_argument("--flank", type=int, default=10000, help="genes: bp added on each side of the gene")
    ap.add_argument("--pad", type=int, default=20, help="exons: bp added on each side of each coding exon")
    ap.add_argument("--clingen_regions", default="", help="ClinGen region curation list: its regions are added")
    ap.add_argument("--out", required=True)
    a = ap.parse_args()

    genes, _ = cs.load_gene_table(a.gene_table, "green")
    if not genes:
        sys.exit("[FATAL] no genes read from the gene table %s" % a.gene_table)
    m = ra.Model(a.index)
    rows, found, missing, by_alias = [], set(), [], []
    for g in sorted(genes):
        gids, hit = ensembl_ids(m, g, genes[g], genes)
        if not gids:
            missing.append(g)
            continue
        if hit != g:
            by_alias.append("%s (as %s)" % (g, hit))
        if a.regions == "genes":
            # one gene name can map to more than one Ensembl gene (e.g. a copy on a patch):
            # the gene on a main chromosome is used
            main = [x for x in gids if m.genes[x][0].replace("chr", "") in
                    [str(i) for i in range(1, 23)] + ["X", "Y", "MT", "M"]] or gids
            ch, s, e = m.genes[main[0]][0], m.genes[main[0]][1], m.genes[main[0]][2]
            rows.append((chrname(ch), max(0, s - 1 - a.flank), e + a.flank, g))
            found.add(g)
        else:
            t = None
            for gid in gids:
                t = m.main_tx(gid)
                if t and t["cds"]:
                    break
            if not t or not t["cds"]:
                missing.append(g)
                continue
            found.add(g)
            for s, e in t["cds"]:
                rows.append((chrname(t["chrom"]), max(0, s - 1 - a.pad), e + a.pad, g))
    n_reg = 0
    if a.clingen_regions:
        for ch, s, e, name, hi, ts, extra in sd.load_clingen(a.clingen_regions, "ISCA ID"):
            rows.append((chrname(ch), max(0, s - 1), e, "region:" + (extra or name).replace(" ", "_")))
            n_reg += 1
    rows.sort(key=lambda r: (r[0], r[1], r[2]))
    with open(a.out, "w") as fh:
        for r in rows:
            fh.write("%s\t%d\t%d\t%s\n" % r)
    span = sum(r[2] - r[1] for r in rows)
    what = ("whole genes +-%d bp" % a.flank) if a.regions == "genes" else ("coding exons +-%d bp" % a.pad)
    print("  %s: %d intervals in %d genes (%.1f Mb before merging)%s; genes not found%s: %d (%s)"
          % (what, len(rows) - n_reg, len(found), span / 1e6,
             ("; ClinGen dosage regions added: %d" % n_reg) if a.clingen_regions else "",
             " or without a coding transcript" if a.regions == "exons" else "",
             len(missing), ", ".join(missing[:15])), file=sys.stderr)
    if by_alias:
        print("  found by an alias of the gene table: %d (%s)" % (len(by_alias), ", ".join(by_alias[:15])),
              file=sys.stderr)
    if not found:
        sys.exit("[FATAL] none of the gene-table genes was found in %s" % a.index)


if __name__ == "__main__":
    main()
