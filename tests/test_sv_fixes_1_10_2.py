#!/usr/bin/env python3
"""Tests for the SV rules of v1.10.2: dosage flags in a UTR / intron only, genotype 0/0 (python3 -m pytest tests/)."""
import os
import sys

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "scripts"))
import sv_prioritise as sp  # noqa: E402

A = sp.parse_args(["--sv_dosage", "x", "--regions", "x", "--gene_table", "x", "--out", "x"])
AD = {"gene": "G", "moi": "AD", "lof_not_mechanism": "no"}
AR = {"gene": "G", "moi": "AR", "lof_not_mechanism": "no"}


def sv(**k):
    d = {"sv": "1_100_DEL_500", "svtype": "DEL", "gt": "0/1", "concordance": "both", "callers": "sniffles+cutesv",
         "support": "20", "gnomad_sv_af": "0.0001", "dosage_flag": "", "genes_overlapped": ""}
    d.update(k)
    return d


def reg(region="coding_exon", detail="exon 3 of 10", **k):
    d = {"region": region, "region_detail": detail, "region_gene": "G", "gene": "G", "boundary_note": ""}
    d.update(k)
    return d


def tier(s, r, g, cands=None, svp=None):
    out, why = sp.prioritise(s, r, g, cands or {}, svp or {}, A)
    return out["sv_tier"], out, why


def test_dosage_flag_in_utr_only_is_not_counted():
    # 53 bp homozygous deletion in the 3' UTR of a recessive (HI 30) gene: the dosage flag does not
    # make it high impact, so it is tiered by its region (moderate -> supporting -> Tier 3 at most)
    s = sv(svtype="DEL", gt="1/1", dosage_flag="yes", dosage_genes="G(HI=30,homozygous)",
           genes_overlapped="G(HI=30,TS=Not yet evaluated,0%,exons=1)", gnomad_sv_af="", lr_sv_af="")
    r = reg("3_prime_UTR", "3' UTR; exon 8 of 8")
    assert sp.dosage_counted(s, r) == "no"
    t, out, why = tier(s, r, AR)
    assert t != "Tier1_high_priority" and out["impact"] == "moderate"
    assert any("not counted" in w for w in why)


def test_dosage_flag_on_coding_exon_still_counts():
    s = sv(svtype="DEL", gt="1/1", dosage_flag="yes", dosage_genes="G(HI=30,homozygous)",
           genes_overlapped="G(HI=30,TS=-,5%,exons=2)")
    r = reg("coding_exon", "exon 3 of 10")
    assert sp.dosage_counted(s, r) == "yes"
    assert tier(s, r, AR)[0] == "Tier1_high_priority"


def test_dosage_flag_covering_half_the_gene_counts_even_from_an_intron_label():
    s = sv(svtype="DEL", gt="0/1", dosage_flag="yes", dosage_genes="G(HI=3)",
           genes_overlapped="G(HI=3,TS=-,60%,exons=4)")
    assert sp.dosage_counted(s, reg("intron", "intron 2 of 9")) == "yes"


def test_dosage_region_flag_counts():
    s = sv(dosage_flag="yes", dosage_regions="ISCA-1(HI=3)", dosage_genes="")
    assert sp.dosage_counted(s, reg("3_prime_UTR", "3' UTR")) == "yes"


def test_genotype_0_0_is_listed_only():
    t, out, why = tier(sv(gt="0/0", svtype="DUP", support="3"), reg("coding_exon", "whole transcript (31 exons)"), AD)
    assert t == "listed" and "0/0" in why[0]


def test_genotype_0_0_gets_no_dosage_flag():
    import sv_dosage_annotate as sd_
    flag, flagged, notes = sd_.dosage_decision("DEL", "0/0", [("G", "3")], [], False, "both")
    assert not flag and not flagged and "0/0" in notes[0]
