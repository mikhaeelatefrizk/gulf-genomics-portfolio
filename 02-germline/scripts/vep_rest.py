#!/usr/bin/env python3
"""Annotate a small VCF-derived variant list through the Ensembl VEP REST API.

Input lines use the VEP region endpoint's whitespace-delimited form:
CHROM POS ID REF ALT QUAL FILTER INFO
The output is JSON containing the request, response, and service metadata.
"""
import argparse
import json
import sys
import time
import urllib.error
import urllib.request


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input", required=True)
    ap.add_argument("--output", required=True)
    ap.add_argument("--assembly", default="GRCh38")
    ap.add_argument("--endpoint", default="https://rest.ensembl.org/vep/human/region")
    args = ap.parse_args()

    with open(args.input, encoding="utf-8") as handle:
        variants = [line.strip() for line in handle if line.strip()]
    payload = json.dumps({"variants": variants}).encode("utf-8")
    request = urllib.request.Request(
        args.endpoint,
        data=payload,
        headers={
            "Content-Type": "application/json",
            "Accept": "application/json",
            "User-Agent": "giab-germline-02/0.2",
        },
        method="POST",
    )
    result = {
        "status": "requested",
        "endpoint": args.endpoint,
        "assembly": args.assembly,
        "variant_count": len(variants),
        "input": args.input,
    }
    last_error = None
    for attempt in range(1, 4):
        try:
            with urllib.request.urlopen(request, timeout=120) as response:
                body = response.read().decode("utf-8")
                result.update(
                    {
                        "status": "ok",
                        "http_status": response.status,
                        "content_type": response.headers.get("Content-Type"),
                        "release": response.headers.get("X-Ensembl-API-Version"),
                        "annotations": json.loads(body),
                    }
                )
            break
        except (urllib.error.HTTPError, urllib.error.URLError, TimeoutError, json.JSONDecodeError) as exc:
            last_error = f"{type(exc).__name__}: {exc}"
            if attempt < 3:
                time.sleep(2 ** attempt)
    else:
        result.update({"status": "error", "error": last_error})
        with open(args.output, "w", encoding="utf-8") as handle:
            json.dump(result, handle, indent=2)
        print(last_error, file=sys.stderr)
        return 1

    with open(args.output, "w", encoding="utf-8") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
