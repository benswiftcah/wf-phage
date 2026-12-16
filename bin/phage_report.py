#!/usr/bin/env python3
"""Build the wf-phage HTML report and summary TSV from per-sample tables.

Standard library only, so it runs in any container with Python 3.
"""
import argparse
import base64
import csv
import datetime
import glob
import html
import json
import os

SUFFIXES = {
    "raw_stats": ".raw.readstats.tsv",
    "filt_stats": ".filtered.readstats.tsv",
    "dehost_stats": ".dehosted.readstats.tsv",
    "flye": ".flye_info.tsv",
    "size_est": ".genome_size.tsv",
    "circ": ".circularity.tsv",
    "reorient": ".reorientation.tsv",
    "phageterm": ".phageterm_summary.tsv",
    "checkv": ".checkv_quality.tsv",
    "pk_len": "_length_gc_cds_density.tsv",
    "pk_func": "_cds_functions.tsv",
    "pk_map": "_map.png",
}


# ----------------------------------------------------------------- loading
def read_tsv(path):
    with open(path, newline="", errors="replace") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load(tables_dir, samples):
    data = {s: {} for s in samples}
    files = sorted(glob.glob(os.path.join(tables_dir, "*")))
    for f in files:
        base = os.path.basename(f)
        for key, suf in SUFFIXES.items():
            if base.endswith(suf):
                sample = base[: -len(suf)]
                if sample not in data:
                    data[sample] = {}
                if key == "pk_map":
                    data[sample][key] = f if os.path.getsize(f) > 0 else None
                elif os.path.getsize(f) > 0:
                    data[sample][key] = read_tsv(f)
                break
    return data


# ----------------------------------------------------------------- helpers
def esc(x):
    return html.escape("" if x is None else str(x))


def num(x, default=None):
    try:
        return float(str(x).replace(",", ""))
    except (TypeError, ValueError):
        return default


def fmt_int(x):
    v = num(x)
    return f"{int(v):,}" if v is not None else "–"


def fmt_mb(x):
    v = num(x)
    return f"{v / 1e6:,.1f}" if v is not None else "–"


def fmt_f(x, d=1):
    v = num(x)
    return f"{v:.{d}f}" if v is not None else "–"


def gc_pct(x):
    """Pharokka writes GC as a fraction (0.42); show it as a percentage."""
    v = num(x)
    if v is None:
        return None
    return v * 100 if v <= 1 else v


def first(rows):
    return rows[0] if rows else {}


def table(headers, rows, cls=""):
    out = [f'<table class="{cls}"><thead><tr>']
    out += [f"<th>{esc(h)}</th>" for h in headers]
    out.append("</tr></thead><tbody>")
    for r in rows:
        cells = []
        for c in r:
            if isinstance(c, tuple):   # (content, css class)
                cells.append(f'<td class="{c[1]}">{c[0]}</td>')
            else:
                cells.append(f"<td>{c}</td>")
        out.append("<tr>" + "".join(cells) + "</tr>")
    out.append("</tbody></table>")
    return "".join(out)


def badge(text, kind):
    return f'<span class="badge {kind}">{esc(text)}</span>'


def quality_badge(q):
    if not q:
        return badge("not run", "grey")
    kind = {"Complete": "good", "High-quality": "good", "Medium-quality": "warn",
            "Low-quality": "bad", "Not-determined": "grey"}.get(q, "grey")
    return badge(q, kind)


def func_count(rows, name):
    tot = 0
    found = False
    for r in rows or []:
        if r.get("Description", "").strip().lower() == name.lower():
            v = num(r.get("Count"))
            if v is not None:
                tot += v
                found = True
    return int(tot) if found else None


def failure_reason(d):
    """Best guess at why Flye produced nothing, from the read stats."""
    raw = first(d.get("raw_stats"))
    deh = first(d.get("dehost_stats"))
    filt = first(d.get("filt_stats"))
    n_raw, n_deh, n_filt = num(raw.get("num_seqs")), num(deh.get("num_seqs")), num(filt.get("num_seqs"))
    q_raw = num(raw.get("AvgQual"))
    if n_deh is not None and n_raw and n_deh < 0.05 * n_raw:
        return (f"Host removal kept only {int(n_deh):,} of {int(n_raw):,} reads - most reads map to the host "
                "genome. Check the host FASTA is the propagation strain and that the prep is phage DNA.")
    if n_filt is not None and n_filt < 50:
        before = n_deh if n_deh is not None else n_raw
        msg = (f"Only {int(n_filt):,} of {int(before or 0):,} reads passed read filtering (minimum quality / length). ")
        if q_raw is not None and q_raw < 10:
            msg += (f"Mean read quality is only Q{q_raw:.1f}. Check the basecalling model; if it was HAC/SUP, the DNA "
                    "itself may be basecalled poorly (e.g. modified bases) - sequence an amplified (MDA/PCR) copy.")
        else:
            msg += "Lower 'Minimum read length' or 'Minimum mean read quality' and re-run."
        return msg
    if d.get("flye"):
        n = len(d["flye"])
        return (f"Flye assembled {n} contig(s), but a later step (polishing or reorientation) failed for this "
                "sample, so it was skipped. See execution/trace.txt for the failed step - usually far too few reads.")
    if n_filt is not None and n_filt < 1000:
        return (f"Only {int(n_filt):,} reads after filtering - too few to assemble. This barcode may be empty or "
                "contain only cross-talk reads from other barcodes.")
    return ("Flye produced no assembly. Coverage may be too low or too uneven - check the read stats and NanoPlot "
            "report; try Flye --meta mode or a different approximate genome size.")


# ----------------------------------------------------------------- summary
def summarise(sample, d):
    raw = first(d.get("raw_stats"))
    filt = first(d.get("filt_stats"))
    circ = d.get("circ") or []
    checkv = d.get("checkv") or []
    pk_len = d.get("pk_len") or []
    pk_func = d.get("pk_func")
    pt = first(d.get("phageterm"))
    reo = first(d.get("reorient"))

    main_contig = max(circ, key=lambda r: num(r.get("length"), 0)) if circ else {}
    cv_main = next((r for r in checkv if r.get("contig_id") == main_contig.get("contig")), first(checkv))
    pk_main = max(pk_len, key=lambda r: num(r.get("length"), 0)) if pk_len else {}

    status = "ok"
    if not circ:
        status = "failed after assembly" if d.get("flye") else "assembly failed"
    elif len(circ) > 1:
        status = f"{len(circ)} contigs"

    return {
        "sample": sample,
        "raw_reads": raw.get("num_seqs"),
        "raw_bases": raw.get("sum_len"),
        "filtered_reads": filt.get("num_seqs"),
        "filtered_bases": filt.get("sum_len"),
        "filtered_N50": filt.get("N50"),
        "filtered_mean_Q": filt.get("AvgQual"),
        "measured_genome_size": first(d.get("size_est")).get("estimated_genome_size"),
        "n_contigs": len(circ) if circ else 0,
        "genome_length": main_contig.get("length"),
        "flye_coverage": main_contig.get("flye_coverage"),
        "flye_circular": main_contig.get("flye_circular"),
        "terminal_repeat_bp": main_contig.get("terminal_repeat_bp"),
        "structure": main_contig.get("interpretation"),
        "reorientation": reo.get("reorientation"),
        "checkv_quality": cv_main.get("checkv_quality"),
        "checkv_completeness": cv_main.get("completeness"),
        "checkv_contamination": cv_main.get("contamination"),
        "checkv_method": cv_main.get("completeness_method"),
        "phageterm": pt.get("interpretation"),
        "gc_percent": pk_main.get("gc_perc"),
        "coding_density": pk_main.get("cds_coding_density"),
        "cds": func_count(pk_func, "CDS"),
        "amr_genes_card": func_count(pk_func, "CARD_AMR_Genes"),
        "virulence_genes_vfdb": func_count(pk_func, "VFDB_Virulence_Factors"),
        "trnas": func_count(pk_func, "tRNAs"),
        "status": status,
    }


def short_termini(text):
    if not text:
        return badge("not run", "grey")
    t = text.lower()
    if t.startswith("fixed termini"):
        return badge("fixed ends", "good")
    if t.startswith("single"):
        return badge("one end (pac?)", "warn")
    if t.startswith("no significant"):
        return badge("none (permuted?)", "grey")
    return badge("failed", "bad")


# ----------------------------------------------------------------- html
CSS = """
:root{--ink:#1d2433;--muted:#5b6475;--line:#e3e6ec;--bg:#f7f8fa;--accent:#0f6e8c;
--good:#1f7a4d;--warn:#a86400;--bad:#b3261e}
*{box-sizing:border-box}body{margin:0;font:14px/1.5 -apple-system,Segoe UI,Roboto,Helvetica,Arial,sans-serif;color:var(--ink);background:var(--bg)}
header{background:#12303d;color:#fff;padding:28px 40px}header h1{margin:0;font-size:24px;font-weight:600}
header p{margin:4px 0 0;color:#b9cdd6}main{max-width:1280px;margin:0 auto;padding:24px 40px 60px}
section{background:#fff;border:1px solid var(--line);border-radius:8px;padding:20px 24px;margin:0 0 20px}
h2{font-size:18px;margin:0 0 12px}h3{font-size:15px;margin:18px 0 8px;color:var(--accent)}
table{border-collapse:collapse;width:100%;font-size:13px}th,td{text-align:left;padding:6px 10px;border-bottom:1px solid var(--line);vertical-align:top;white-space:nowrap}
td.wrap{white-space:normal;min-width:260px}
th{background:#f0f2f5;font-weight:600;white-space:nowrap}td.n,th.n{text-align:right}
.scroll{overflow-x:auto}.badge{display:inline-block;padding:1px 8px;border-radius:10px;font-size:12px;font-weight:600;white-space:nowrap}
.good{background:#e3f3ea;color:var(--good)}.warn{background:#fdf0dc;color:var(--warn)}.bad{background:#fbe5e3;color:var(--bad)}.grey{background:#eceef1;color:var(--muted)}
.bar{background:#eef2f5;border-radius:3px;height:10px;width:220px;display:inline-block;vertical-align:middle;margin-right:8px}
.bar span{display:block;height:10px;border-radius:3px;background:var(--accent)}
.grid{display:grid;grid-template-columns:1fr 1fr;gap:20px}@media(max-width:900px){.grid{grid-template-columns:1fr}}
.map img{max-width:100%;border:1px solid var(--line);border-radius:6px}.muted{color:var(--muted)}
nav a{margin-right:14px;color:var(--accent);text-decoration:none}ul.notes li{margin-bottom:4px}
pre{background:#f0f2f5;padding:10px;border-radius:6px;overflow-x:auto;font-size:12px}
"""


def summary_section(summ):
    hdr = ["Sample", "Status", "Reads (filtered)", "Mb (filtered)", "Read N50", "Contigs",
           "Genome (bp)", "Flye cov.", "Circular", "DTR (bp)", "CheckV", "Completeness %",
           "CDS", "GC %", "AMR / VF hits", "Termini (PhageTerm)"]
    rows = []
    for s in summ:
        st = badge(s["status"], "good" if s["status"] == "ok" else ("bad" if "failed" in s["status"] else "warn"))
        amr = s["amr_genes_card"]
        vf = s["virulence_genes_vfdb"]
        flag = "–" if amr is None and vf is None else f"{amr or 0} / {vf or 0}"
        if (amr or 0) + (vf or 0) > 0:
            flag = badge(flag, "bad")
        rows.append([
            f'<a href="#s-{esc(s["sample"])}">{esc(s["sample"])}</a>', st,
            fmt_int(s["filtered_reads"]), fmt_mb(s["filtered_bases"]), fmt_int(s["filtered_N50"]),
            esc(s["n_contigs"]), fmt_int(s["genome_length"]), esc(s["flye_coverage"] or "–"),
            esc(s["flye_circular"] or "–"), fmt_int(s["terminal_repeat_bp"]),
            quality_badge(s["checkv_quality"]), fmt_f(s["checkv_completeness"]),
            esc(s["cds"] if s["cds"] is not None else "–"), fmt_f(gc_pct(s["gc_percent"])), flag,
            short_termini(s["phageterm"]),
        ])
    return ('<section id="summary"><h2>Summary</h2><div class="scroll">'
            + table(hdr, rows) + "</div>"
            '<p class="muted">Genome-level columns describe the longest contig per sample. '
            "AMR / VF = CARD antimicrobial-resistance and VFDB virulence-factor hits from Pharokka "
            "(any hit is flagged red - relevant for therapeutic phage selection).</p></section>")


def sample_section(sample, d, s):
    parts = [f'<section id="s-{esc(sample)}"><h2>{esc(sample)}</h2>']

    # reads
    rr = []
    for label, key in (("Raw", "raw_stats"), ("After host removal", "dehost_stats"), ("Filtered", "filt_stats")):
        r = first(d.get(key))
        if r:
            rr.append([label, fmt_int(r.get("num_seqs")), fmt_mb(r.get("sum_len")), fmt_int(r.get("avg_len")),
                       fmt_int(r.get("N50")), fmt_int(r.get("max_len")), fmt_f(r.get("AvgQual"))])
    if rr:
        parts.append("<h3>Reads</h3>" + table(["Stage", "Reads", "Mb", "Mean length", "N50", "Longest", "Mean Q"], rr))

    est = first(d.get("size_est"))
    if est:
        size = num(est.get("estimated_genome_size"))
        if size:
            parts.append("<p><b>Measured genome size:</b> {} bp <span class='muted'>({})</span></p>".format(
                fmt_int(est.get("estimated_genome_size")), esc(est.get("method"))))
        else:
            parts.append("<p>" + badge("genome size not measured", "warn") +
                         " All reads were used for assembly. " + esc(est.get("method") or "") +
                         " See <code>assembly/" + esc(sample) + ".size_probe.log</code>.</p>")

    # contigs
    circ = d.get("circ") or []
    checkv = {r.get("contig_id"): r for r in (d.get("checkv") or [])}
    if circ:
        cr = []
        for c in sorted(circ, key=lambda r: -num(r.get("length"), 0)):
            cv = checkv.get(c.get("contig"), {})
            cr.append([esc(c.get("contig")), fmt_int(c.get("length")), esc(c.get("flye_coverage")),
                       esc(c.get("flye_circular")), fmt_int(c.get("terminal_repeat_bp")),
                       quality_badge(cv.get("checkv_quality")), fmt_f(cv.get("completeness")),
                       esc(cv.get("completeness_method") or "–"), fmt_f(cv.get("contamination")),
                       (esc(c.get("interpretation")), "wrap")])
        parts.append("<h3>Assembly, structure and quality</h3><div class='scroll'>" + table(
            ["Contig", "Length", "Flye cov.", "Flye circ.", "DTR (bp)", "CheckV", "Compl. %",
             "Method", "Contam. %", "Structure"], cr) + "</div>")
        warns = [r.get("warnings") for r in (d.get("checkv") or []) if r.get("warnings")]
        if warns:
            parts.append("<p class='muted'>CheckV warnings: " + esc("; ".join(sorted(set(warns)))) + "</p>")
    else:
        parts.append("<p>" + badge("Assembly failed", "bad") + " " + esc(failure_reason(d)) + "</p>")

    reo = first(d.get("reorient"))
    if reo:
        parts.append(f"<p><b>Reorientation:</b> {esc(reo.get('reorientation'))}</p>")

    pt = first(d.get("phageterm"))
    if pt:
        parts.append("<h3>Termini and packaging (PhageTerm)</h3>" + table(
            ["Left end (+)", "T", "padj", "Right end (−)", "T", "padj", "Interpretation"],
            [[esc(pt.get("left_terminus")), esc(pt.get("left_T")), esc(pt.get("left_padj")),
              esc(pt.get("right_terminus")), esc(pt.get("right_T")), esc(pt.get("right_padj")),
              (esc(pt.get("interpretation")), "wrap")]]) +
            f"<p class='muted'>Full class (COS 5'/3', DTR short/long, headful, Mu-like) and repeat/overhang "
            f"sequence: <code>{esc(sample)}/phageterm/{esc(sample)}_PhageTerm_report.pdf</code></p>")

    # annotation
    func = d.get("pk_func")
    mp = d.get("pk_map")
    if func or mp:
        parts.append("<h3>Annotation (Pharokka)</h3><div class='grid'><div>")
        if func:
            agg = {}
            for r in func:
                agg[r.get("Description", "")] = agg.get(r.get("Description", ""), 0) + (num(r.get("Count"), 0) or 0)
            cds = agg.get("CDS", 0) or 1
            cats = [(k, v) for k, v in agg.items() if k not in ("CDS",) and not k.startswith(("CARD", "VFDB", "CRISPR", "tRNA", "tmRNA"))]
            rows = [[esc(k), f'<span class="bar"><span style="width:{min(100, 100 * v / cds):.0f}%"></span></span>{int(v)}']
                    for k, v in sorted(cats, key=lambda x: -x[1])]
            extra = [[esc(k), str(int(v))] for k, v in agg.items() if k.startswith(("CARD", "VFDB", "CRISPR", "tRNA", "tmRNA"))]
            parts.append(table(["PHROG category", f"CDS (of {int(agg.get('CDS', 0))})"], rows))
            if extra:
                parts.append(table(["Other features", "Count"], extra))
        pk_len = d.get("pk_len") or []
        if pk_len:
            parts.append(table(["Contig", "Length", "GC %", "Code", "Coding density %"],
                               [[esc(r.get("contig")), fmt_int(r.get("length")), fmt_f(gc_pct(r.get("gc_perc"))),
                                 esc(r.get("transl_table")), fmt_f(r.get("cds_coding_density"))] for r in pk_len]))
        parts.append("</div><div class='map'>")
        if mp:
            with open(mp, "rb") as fh:
                b64 = base64.b64encode(fh.read()).decode()
            parts.append(f'<img alt="genome map" src="data:image/png;base64,{b64}">')
            if len(d.get("pk_len") or []) > 1:
                parts.append("<p class='muted'>Largest contig shown; maps of every contig are in "
                             f"<code>{esc(sample)}/pharokka/maps/</code>.</p>")
        else:
            parts.append("<p class='muted'>Genome map not available.</p>")
        parts.append("</div></div>")
        parts.append(f"<p class='muted'>GenBank/GFF and full tables: <code>{esc(sample)}/pharokka/</code></p>")

    parts.append("</section>")
    return "".join(parts)


def build_html(summ, data, versions, params, wf_version):
    now = datetime.datetime.now().strftime("%Y-%m-%d %H:%M")
    nav = " ".join(f'<a href="#s-{esc(s["sample"])}">{esc(s["sample"])}</a>' for s in summ)
    body = [summary_section(summ)]
    for s in summ:
        body.append(sample_section(s["sample"], data.get(s["sample"], {}), s))

    vrows = [[esc(k), esc(v)] for k, v in sorted(versions.items(), key=lambda x: x[0].lower())]
    body.append("<section id='software'><h2>Software</h2>" + table(["Tool", "Version"], vrows) + "</section>")
    body.append("<section id='notes'><h2>Interpretation notes</h2><ul class='notes'>"
                "<li><b>Circularity:</b> most phage genomes are linear in the virion. A circular Flye contig "
                "usually means a circularly permuted (headful) or cos genome; a long direct terminal repeat "
                "is reported separately. A 'concatemer' flag means the assembly contains the genome more than "
                "once - trim to one repeat unit before submission.</li>"
                "<li><b>PhageTerm with Nanopore reads:</b> PhageTerm was designed for randomly fragmented "
                "short-read libraries. Long reads give far fewer read ends per position, and transposase "
                "(rapid kit) insertion bias can create spurious peaks. Treat results as indicative; confirm "
                "important termini by Illumina or primer walking.</li>"
                "<li><b>CheckV completeness</b> is most reliable when reported as 'DTR' or 'AAI-based (high-"
                "confidence)'. HMM-based estimates for novel phages are approximate.</li>"
                "<li><b>Lifestyle:</b> integrase/excisionase/repressor PHROG hits in Pharokka indicate "
                "temperate potential - check the 'integration and excision' category before therapeutic use."
                "</li></ul></section>")
    body.append("<section id='params'><h2>Parameters</h2><pre>" + esc(json.dumps(params, indent=2)) + "</pre></section>")

    return f"""<!DOCTYPE html><html lang="en"><head><meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1"><title>wf-phage report</title>
<style>{CSS}</style></head><body>
<header><h1>wf-phage report</h1><p>{len(summ)} sample(s) · wf-phage v{esc(wf_version)} · {now}</p></header>
<main><nav><a href="#summary">Summary</a>{nav}<a href="#software">Software</a><a href="#params">Parameters</a></nav><br>
{''.join(body)}</main></body></html>"""


# ----------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--tables", required=True)
    ap.add_argument("--samples", required=True, help="comma-separated sample names in input order")
    ap.add_argument("--versions")
    ap.add_argument("--params")
    ap.add_argument("--wf-version", default="")
    ap.add_argument("--out-html", required=True)
    ap.add_argument("--out-tsv", required=True)
    a = ap.parse_args()

    samples = [s for s in a.samples.split(",") if s]
    data = load(a.tables, samples)
    # keep input order, then any extra names discovered from files
    order = samples + [s for s in data if s not in samples]
    summ = [summarise(s, data.get(s, {})) for s in order]

    versions = {}
    if a.versions and os.path.exists(a.versions):
        with open(a.versions) as fh:
            for line in fh:
                if "\t" in line:
                    k, v = line.rstrip("\n").split("\t", 1)
                    versions[k] = v
    params = {}
    if a.params and os.path.exists(a.params):
        with open(a.params) as fh:
            params = json.load(fh)

    with open(a.out_html, "w") as fh:
        fh.write(build_html(summ, data, versions, params, a.wf_version))

    with open(a.out_tsv, "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(summ[0].keys()) if summ else ["sample"], delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        for s in summ:
            w.writerow({k: ("" if v is None else v) for k, v in s.items()})


if __name__ == "__main__":
    main()
