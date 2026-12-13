#!/usr/bin/env python3
"""Small, auditable GRCh38 VCF annotator for user-supplied variants.

This tool does not contain CTGA data. It calls public Ensembl VEP and gnomAD
APIs for a small input VCF and writes one row per ALT allele. It is intended
for research triage, not diagnosis.
"""
from __future__ import annotations
import argparse, csv, re, sys, time
from pathlib import Path
from typing import Dict, Iterable, List, Tuple

import requests

VEP_URL = "https://rest.ensembl.org/vep/homo_sapiens/region"
GNOMAD_URL = "https://gnomad.broadinstitute.org/api"
GNOMAD_QUERY = """query($variantId:String!,$dataset:DatasetId!){variant(variantId:$variantId,dataset:$dataset){variant_id genome{ac an af} exome{ac an af}}}"""


def minimalize(pos: int, ref: str, alt: str) -> Tuple[int, str, str]:
    """Trim shared suffix/prefix. This is minimal representation, not full left alignment."""
    if pos < 1 or not re.fullmatch(r"[ACGT]+", ref) or not re.fullmatch(r"[ACGT]+", alt) or ref == alt:
        raise ValueError("Expected a positive position and two distinct, explicit A/C/G/T alleles; structural variants are unsupported")
    while len(ref) > 1 and len(alt) > 1 and ref[-1] == alt[-1]:
        ref, alt = ref[:-1], alt[:-1]
    while len(ref) > 1 and len(alt) > 1 and ref[0] == alt[0]:
        ref, alt = ref[1:], alt[1:]
        pos += 1
    return pos, ref, alt


def parse_vcf(path: Path) -> Iterable[Dict[str, str]]:
    with path.open() as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            fields = line.rstrip("\n").split("\t")
            if len(fields) < 5:
                raise ValueError(f"VCF row has fewer than 5 columns: {line.rstrip()}")
            chrom, pos, vid, ref, alts = fields[:5]
            for alt in alts.split(","):
                yield {"chrom": chrom, "pos": int(pos), "id": vid or ".", "ref": ref, "alt": alt}


def normalize_record(rec: Dict[str, str], assembly: str) -> Dict[str, str]:
    if assembly != "GRCh38":
        raise ValueError("This tested profile supports GRCh38 only; do not mix builds.")
    chrom = rec["chrom"].removeprefix("chr")
    pos, ref, alt = minimalize(int(rec["pos"]), rec["ref"].upper(), rec["alt"].upper())
    if chrom == "MT":
        chrom = "M"
    return {**rec, "chrom": chrom, "pos": pos, "ref": ref, "alt": alt,
            "variant_id": f"{chrom}-{pos}-{ref}-{alt}"}


def request_json(session: requests.Session, method: str, url: str, **kwargs):
    last = None
    for attempt in range(3):
        try:
            r = session.request(method, url, timeout=60, **kwargs)
            if r.status_code in (429, 500, 502, 503, 504) and attempt < 2:
                time.sleep(2 ** attempt)
                continue
            r.raise_for_status()
            return r.json(), r.status_code
        except Exception as exc:
            last = exc
            if attempt < 2:
                time.sleep(2 ** attempt)
    raise last


def gnomad_one(session: requests.Session, variant_id: str, dataset: str) -> Dict[str, object]:
    try:
        body, _ = request_json(session, "POST", GNOMAD_URL,
                               json={"query": GNOMAD_QUERY,
                                     "variables": {"variantId": variant_id, "dataset": dataset}})
    except Exception as exc:
        return {"status": "missing", "error": type(exc).__name__}
    errors = body.get("errors") or []
    if errors:
        messages = [str(x.get("message", "")).lower().strip().rstrip(".") for x in errors]
        explicit = all(m in {"variant not found", "variant not found in dataset"} for m in messages)
        return {"status": "absent" if explicit else "missing", "error": "; ".join(messages)}
    if "variant" not in (body.get("data") or {}):
        return {"status": "missing", "error": "unexpected GraphQL response"}
    if body["data"]["variant"] is None:
        return {"status": "absent", "error": "null result for exact allele; coverage not established"}
    v = body["data"]["variant"]
    out: Dict[str, object] = {"status": "present", "variant_id": v.get("variant_id", variant_id)}
    for cohort in ("genome", "exome"):
        block = v.get(cohort) or {}
        out[f"{cohort}_ac"] = block.get("ac")
        out[f"{cohort}_an"] = block.get("an")
        out[f"{cohort}_af"] = block.get("af")
    return out


def vep_one(session: requests.Session, recs: List[Dict[str, str]]) -> Dict[str, Dict[str, object]]:
    # Do not send sample annotations, user-supplied IDs or genotype columns.
    unique = {r["variant_id"]: r for r in recs}
    variants = [f"{r['chrom']} {r['pos']} . {r['ref']} {r['alt']} . . ." for r in unique.values()]
    params = {"AlphaMissense": 1, "canonical": 1, "mane": 1, "hgvs": 1,
              "variant_class": 1, "pick": 1}
    try:
        body, _ = request_json(session, "POST", VEP_URL, params=params,
                               json={"variants": variants},
                               headers={"Content-Type": "application/json", "Accept": "application/json"})
    except Exception as exc:
        return {r["variant_id"]: {"vep_status": "missing", "vep_error": type(exc).__name__} for r in recs}
    by_id: Dict[str, Dict[str, object]] = {}
    for item in body:
        words = item.get("input", "").split()
        if len(words) < 5:
            continue
        key = f"{words[0]}-{words[1]}-{words[3]}-{words[4]}"
        if key not in unique or item.get("assembly_name") != "GRCh38":
            continue
        tc = (item.get("transcript_consequences") or [{}])[0]
        am = tc.get("alphamissense") or {}
        by_id[key] = {
            "vep_status": "present",
            "vep_assembly": item.get("assembly_name"),
            "vep_most_severe": item.get("most_severe_consequence"),
            "vep_gene": tc.get("gene_symbol"),
            "vep_transcript": tc.get("transcript_id"),
            "vep_hgvsc": tc.get("hgvsc"),
            "vep_hgvsp": tc.get("hgvsp"),
            "vep_consequence": ",".join(tc.get("consequence_terms") or []),
            "alphamissense_score": am.get("am_pathogenicity"),
            "alphamissense_class": am.get("am_class"),
        }
    for r in recs:
        by_id.setdefault(r["variant_id"], {"vep_status": "missing", "vep_error": "no exact input/build response"})
    return by_id


def annotate(input_vcf: Path, output_tsv: Path, assembly: str = "GRCh38", dataset: str = "gnomad_r4") -> int:
    if dataset != "gnomad_r4":
        raise ValueError("The tested data pairing is GRCh38 with gnomad_r4 only.")
    with input_vcf.open() as stream:
        references = [x.strip().lower() for x in stream if x.startswith("##reference=") or x.startswith("##assembly=")]
    if any(re.search(r"hg19|grch37|b37|hs37", x) for x in references):
        raise ValueError("VCF header contradicts GRCh38; do not mix reference builds.")
    recs = [normalize_record(r, assembly) for r in parse_vcf(input_vcf)]
    if not recs:
        raise ValueError("Input VCF has no variant records")
    session = requests.Session()
    session.headers.update({"User-Agent": "ctga-legal-annotator/1.0 (research)"})
    vep = {}
    for start in range(0, len(recs), 100):
        vep.update(vep_one(session, recs[start:start+100]))
    fields = ["chrom", "pos", "id", "ref", "alt", "variant_id", "assembly", "gnomad_dataset",
              "gnomad_status", "genome_ac", "genome_an", "genome_af", "exome_ac", "exome_an", "exome_af",
              "vep_status", "vep_assembly", "vep_most_severe", "vep_gene", "vep_transcript", "vep_hgvsc",
              "vep_hgvsp", "vep_consequence", "alphamissense_score", "alphamissense_class"]
    output_tsv.parent.mkdir(parents=True, exist_ok=True)
    with output_tsv.open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        for r in recs:
            g = gnomad_one(session, r["variant_id"], dataset)
            row = {**r, "assembly": assembly, "gnomad_dataset": dataset,
                   "gnomad_status": g.get("status"), **vep.get(r["variant_id"], {})}
            for k in ("genome_ac", "genome_an", "genome_af", "exome_ac", "exome_an", "exome_af"):
                row[k] = g.get(k)
            w.writerow(row)
    return len(recs)


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("input_vcf", type=Path)
    ap.add_argument("output_tsv", type=Path)
    ap.add_argument("--assembly", default="GRCh38")
    ap.add_argument("--gnomad-dataset", default="gnomad_r4")
    ap.add_argument("--public-query-authorized", action="store_true", help="Confirm permission to send these allele coordinates (not sample IDs) to public Ensembl and gnomAD endpoints.")
    args = ap.parse_args()
    if not args.public_query_authorized:
        ap.error("Network queries disabled: only use permitted public alleles or explicitly authorized coordinates; pass --public-query-authorized if applicable.")
    try:
        n = annotate(args.input_vcf, args.output_tsv, args.assembly, args.gnomad_dataset)
    except Exception as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        return 2
    print(f"annotated_records={n} output={args.output_tsv}")
    return 0

if __name__ == "__main__":
    raise SystemExit(main())
