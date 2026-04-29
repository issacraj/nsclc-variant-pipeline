#!/usr/bin/env python3
import argparse, re, sys
from datetime import datetime
from pathlib import Path
import pandas as pd

def parse_args():
    p = argparse.ArgumentParser()
    p.add_argument("--vcf", required=True)
    p.add_argument("--sample", required=True)
    p.add_argument("--out", required=True)
    p.add_argument("--title", default="Somatic Variant Report")
    p.add_argument("--author", default="Nawyn Issac Raj C")
    p.add_argument("--min-impacts", nargs="+", default=["HIGH","MODERATE"])
    return p.parse_args()

def parse_csq_header(vcf_path):
    with open(vcf_path) as f:
        for line in f:
            if line.startswith("##INFO=<ID=CSQ"):
                m = re.search(r"Format: (.+?)\"", line)
                if m:
                    return m.group(1).split("|")
    return []

def parse_vep_vcf(vcf_path, min_impacts):
    csq_fields = parse_csq_header(vcf_path)
    records = []
    with open(vcf_path) as f:
        for line in f:
            if line.startswith("#"):
                continue
            parts = line.strip().split("\t")
            if len(parts) < 8:
                continue
            chrom, pos, var_id, ref, alt, qual, filt, info = parts[:8]
            format_fields = parts[8] if len(parts) > 8 else ""
            sample_data = parts[9] if len(parts) > 9 else ""
            af, t_depth = ".", "."
            if format_fields and sample_data:
                fmt = format_fields.split(":")
                samp = sample_data.split(":")
                fmt_dict = dict(zip(fmt, samp))
                af = fmt_dict.get("AF", ".")
                t_depth = fmt_dict.get("DP", ".")
            csq_raw = ""
            for field in info.split(";"):
                if field.startswith("CSQ="):
                    csq_raw = field[4:]
                    break
            if not csq_raw:
                continue
            for csq_entry in csq_raw.split(",")[:1]:
                vals = csq_entry.split("|")
                csq_map = dict(zip(csq_fields, vals + [""] * max(0, len(csq_fields) - len(vals))))
                impact = csq_map.get("IMPACT", "")
                if impact not in min_impacts:
                    continue
                records.append({
                    "Chr": chrom, "Pos": pos, "Ref": ref, "Alt": alt,
                    "Gene": csq_map.get("SYMBOL", "."),
                    "Consequence": csq_map.get("Consequence", "."),
                    "Impact": impact,
                    "HGVSc": csq_map.get("HGVSc", "."),
                    "HGVSp": csq_map.get("HGVSp", "."),
                    "SIFT": csq_map.get("SIFT", "."),
                    "PolyPhen": csq_map.get("PolyPhen", "."),
                    "ClinVar": csq_map.get("CLIN_SIG", "."),
                    "gnomAD_AF": csq_map.get("gnomADg_AF", "."),
                    "Tumor_AF": af,
                    "Tumor_Depth": t_depth,
                })
    return pd.DataFrame(records)

def main():
    args = parse_args()
    df = parse_vep_vcf(args.vcf, set(args.min_impacts))
    print(f"Found {len(df)} variants")
    summary = {
        "total": len(df),
        "high": len(df[df["Impact"]=="HIGH"]) if len(df) else 0,
        "moderate": len(df[df["Impact"]=="MODERATE"]) if len(df) else 0,
        "genes": df["Gene"].nunique() if len(df) else 0,
    }
    rows = ""
    for _, row in df.iterrows():
        rows += f"<tr><td><strong>{row.Gene}</strong></td><td>{row.Chr}:{row.Pos}</td><td>{row.Ref}</td><td>{row.Alt}</td><td>{row.HGVSc}</td><td>{row.HGVSp}</td><td>{row.Consequence}</td><td><span class='badge badge-{row.Impact}'>{row.Impact}</span></td><td>{row.Tumor_AF}</td><td>{row.Tumor_Depth}</td><td>{row.gnomAD_AF}</td><td>{row.SIFT}</td><td>{row.PolyPhen}</td><td>{row.ClinVar}</td></tr>\n"
    html = f"""<!DOCTYPE html><html><head><meta charset="UTF-8"><title>{args.title}</title>
<link rel="stylesheet" href="https://cdn.datatables.net/1.13.7/css/jquery.dataTables.min.css">
<style>body{{font-family:sans-serif;padding:2rem}}h1{{margin-bottom:1rem}}.cards{{display:flex;gap:1rem;margin-bottom:2rem}}.card{{padding:1rem 1.5rem;border-radius:8px;border:1px solid #ddd;min-width:120px}}.badge{{padding:2px 8px;border-radius:12px;font-size:11px;font-weight:600}}.badge-HIGH{{background:#fce8e8;color:#a32d2d}}.badge-MODERATE{{background:#fef3e2;color:#ba7517}}</style>
</head><body>
<h1>{args.title}</h1>
<p>Sample: <strong>{args.sample}</strong> | Date: {datetime.now().strftime("%Y-%m-%d")} | Author: {args.author}</p>
<div class="cards">
<div class="card"><div style="font-size:11px;color:#888">Total variants</div><div style="font-size:2rem;font-weight:600">{summary["total"]}</div></div>
<div class="card"><div style="font-size:11px;color:#888">HIGH impact</div><div style="font-size:2rem;font-weight:600;color:#a32d2d">{summary["high"]}</div></div>
<div class="card"><div style="font-size:11px;color:#888">MODERATE impact</div><div style="font-size:2rem;font-weight:600;color:#ba7517">{summary["moderate"]}</div></div>
<div class="card"><div style="font-size:11px;color:#888">Genes affected</div><div style="font-size:2rem;font-weight:600">{summary["genes"]}</div></div>
</div>
<table id="variants" class="display compact"><thead><tr><th>Gene</th><th>Chr:Pos</th><th>Ref</th><th>Alt</th><th>HGVSc</th><th>HGVSp</th><th>Consequence</th><th>Impact</th><th>Tumor AF</th><th>Depth</th><th>gnomAD AF</th><th>SIFT</th><th>PolyPhen</th><th>ClinVar</th></tr></thead><tbody>{rows}</tbody></table>
<script src="https://code.jquery.com/jquery-3.7.0.min.js"></script>
<script src="https://cdn.datatables.net/1.13.7/js/jquery.dataTables.min.js"></script>
<script>$(document).ready(function(){{$('#variants').DataTable({{pageLength:25}});}});</script>
</body></html>"""
    out_path = Path(args.out)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(html, encoding="utf-8")
    print(f"Report written to {out_path}")

if __name__ == "__main__":
    main()
