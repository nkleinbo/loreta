#!/usr/bin/env python3
"""LORETA helper script (Python standard library only).

Subcommands:
  regions  cut T-DNA containing regions (+ flanks) out of a genome assembly
  report   annotate contigs/reads, call T-DNA junctions, write the per-sample report
  summary  combine all per-sample results into an overview page
"""
import argparse
import csv
import gzip
import html
import json
import re
import statistics
from collections import defaultdict
from datetime import datetime

BLAST_FIELDS = ["qaccver", "saccver", "pident", "length", "mismatch", "gapopen",
                "qstart", "qend", "sstart", "send", "evalue", "bitscore", "qlen"]
INT_FIELDS = {"length", "mismatch", "gapopen", "qstart", "qend", "sstart", "send", "qlen"}
FLOAT_FIELDS = {"pident", "evalue", "bitscore"}
GENOMIC_TYPES = {"plant"}
INSERT_TYPES = {"tdna", "vector", "LB", "RB"}
CIGAR_RE = re.compile(r"(\d+)([MIDNSHP=X])")
esc = html.escape


# ----------------------------------------------------------------------------- I/O helpers

def open_text(path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def read_fasta(path):
    seqs, name, chunks = {}, None, []
    with open_text(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name is not None:
                    seqs[name] = "".join(chunks)
                name, chunks = line[1:].split()[0], []
            else:
                chunks.append(line.strip())
    if name is not None:
        seqs[name] = "".join(chunks)
    return seqs


def fasta_lengths(path):
    return {name: len(seq) for name, seq in read_fasta(path).items()} if path else {}


def read_blast(path):
    """Parse BLAST tabular output (outfmt 6, standard 12 columns + optional qlen)."""
    if not path:
        return []
    hits = []
    with open(path) as fh:
        for line in fh:
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 12:
                continue
            hit = dict(zip(BLAST_FIELDS, parts))
            for k in INT_FIELDS & hit.keys():
                hit[k] = int(hit[k])
            for k in FLOAT_FIELDS:
                hit[k] = float(hit[k])
            hits.append(hit)
    return hits


def read_feature_map(path):
    fmap = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 2:
                fmap[parts[0]] = parts[1]
    return fmap


def read_seqkit_stats(path):
    """First data row of `seqkit stats -a -T` as dict (numbers converted)."""
    if not path:
        return {}
    with open(path) as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    if not rows:
        return {}
    out = {}
    for k, v in rows[0].items():
        try:
            out[k] = float(v.replace(",", "")) if "." in v else int(v.replace(",", ""))
        except (ValueError, AttributeError):
            out[k] = v
    return out


def read_flye_info(path):
    info = {}
    if not path:
        return info
    with open(path) as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            p = line.split("\t")
            info[p[0]] = {"cov": p[2], "circular": p[3], "repeat": p[4]}
    return info


def parse_sam(path, min_mapq, min_len):
    """Return {contig: [segment, ...]} from header-less SAM lines (primary + supplementary)."""
    segs = defaultdict(list)
    if not path:
        return segs
    with open(path) as fh:
        for line in fh:
            if line.startswith("@"):
                continue
            f = line.split("\t")
            flag, mapq = int(f[1]), int(f[4])
            if flag & 0x104 or mapq < min_mapq or f[5] == "*":
                continue
            ops = [(int(n), op) for n, op in CIGAR_RE.findall(f[5])]
            lead = trail = 0
            i = 0
            while i < len(ops) and ops[i][1] in "SH":
                lead += ops[i][0]
                i += 1
            j = len(ops) - 1
            while j >= i and ops[j][1] in "SH":
                trail += ops[j][0]
                j -= 1
            ref_len = sum(n for n, op in ops if op in "MDN=X")
            q_aln = sum(n for n, op in ops if op in "MI=X")
            if ref_len < min_len:
                continue
            rstart = int(f[3])
            segs[f[2]].append({"read": f[0], "rstart": rstart, "rend": rstart + ref_len - 1,
                               "lead": lead, "trail": trail, "qlen": lead + q_aln + trail,
                               "strand": "-" if flag & 16 else "+", "mapq": mapq, "supp": bool(flag & 0x800)})
    return segs


def place_reads(segments):
    """Keep each read only on the contig of its primary alignment (its best mapping), with all of its
    alignments on that contig. Supplementary-only hits on other contigs (e.g. shared T-DNA) are dropped."""
    home = {s["read"]: c for c, segs in segments.items() for s in segs if not s["supp"]}
    return {c: [s for s in segs if home.get(s["read"]) == c] for c, segs in segments.items()}


# ----------------------------------------------------------------------------- analysis

def select_hits(hits, min_identity, max_overlap):
    """Per query: greedy best-bitscore selection of hits that do not overlap on the query."""
    by_query = defaultdict(list)
    for h in hits:
        if h["pident"] >= min_identity:
            by_query[h["qaccver"]].append(h)
    selected = {}
    for q, qhits in by_query.items():
        # ties between identical references go to the reference that explains most of the query
        total = defaultdict(float)
        for h in qhits:
            total[h["saccver"]] += h["bitscore"]
        keep = []
        for h in sorted(qhits, key=lambda x: (-x["bitscore"], -total[x["saccver"]], x["saccver"], x["qstart"])):
            ok = all(min(h["qend"], k["qend"]) - max(h["qstart"], k["qstart"]) + 1 <= max_overlap
                     for k in keep)
            if ok:
                keep.append(h)
        selected[q] = sorted(keep, key=lambda x: x["qstart"])
    return selected


def find_junctions(query, hits, ftype, max_gap):
    """Junctions between host genome and insert features that are adjacent on the query.

    orientation 'genome|insert': insert continues towards higher genome coordinates,
    'insert|genome': insert lies before `pos` in genome coordinates.
    """
    out = []
    for a, b in zip(hits, hits[1:]):
        gap = b["qstart"] - a["qend"] - 1
        if gap > max_gap:
            continue
        ta, tb = ftype(a["saccver"]), ftype(b["saccver"])
        if ta in GENOMIC_TYPES and tb in INSERT_TYPES:
            plant, ins, insert_after = a, b, True
            pos, ins_pos = a["send"], b["sstart"]
        elif ta in INSERT_TYPES and tb in GENOMIC_TYPES:
            plant, ins, insert_after = b, a, False
            pos, ins_pos = b["sstart"], a["send"]
        else:
            continue
        plant_fwd = plant["sstart"] <= plant["send"]
        orient = "genome|insert" if insert_after == plant_fwd else "insert|genome"
        out.append({"query": query, "chrom": plant["saccver"], "pos": pos, "orientation": orient,
                    "element": ins["saccver"], "element_pos": ins_pos, "gap": gap,
                    "qpos": (a["qend"] + b["qstart"]) // 2})
    return out


def cluster_junctions(junctions, window):
    groups = defaultdict(list)
    for j in junctions:
        groups[(j["chrom"], j["orientation"])].append(j)
    clusters = []
    for (chrom, orient), js in groups.items():
        js.sort(key=lambda x: x["pos"])
        cur = [js[0]]
        for j in js[1:]:
            if j["pos"] - cur[-1]["pos"] <= window:
                cur.append(j)
            else:
                clusters.append(cur)
                cur = [j]
        clusters.append(cur)
    result = []
    for c in clusters:
        reads = sorted({j["query"] for j in c if j["source"] == "read"} |
                       {r for j in c for r in j.get("spanning", ())})
        contigs = sorted({j["query"] for j in c if j["source"] == "contig"})
        elements = defaultdict(int)
        for j in c:
            elements[j["element"]] += 1
        result.append({"chrom": c[0]["chrom"], "orientation": c[0]["orientation"],
                       "pos": int(statistics.median(j["pos"] for j in c)),
                       "min_pos": c[0]["pos"], "max_pos": c[-1]["pos"],
                       "reads": reads, "contigs": contigs,
                       "elements": dict(sorted(elements.items(), key=lambda x: -x[1]))})
    return sorted(result, key=lambda x: (x["chrom"], x["pos"]))


def group_loci(clusters, window, min_support):
    good = [c for c in clusters if len(c["reads"]) + len(c["contigs"]) >= min_support]
    loci = []
    for c in sorted(good, key=lambda x: (x["chrom"], x["pos"])):
        if loci and loci[-1]["chrom"] == c["chrom"] and c["pos"] - loci[-1]["end"] <= window:
            loci[-1]["junctions"].append(c)
            loci[-1]["end"] = c["pos"]
        else:
            loci.append({"chrom": c["chrom"], "start": c["pos"], "end": c["pos"], "junctions": [c]})
    for i, locus in enumerate(loci, 1):
        locus["id"] = f"L{i}"
        locus["reads"] = sorted({r for c in locus["junctions"] for r in c["reads"]})
        locus["contigs"] = sorted({r for c in locus["junctions"] for r in c["contigs"]})
    # loci joined by the same contig hint at rearrangements (inversions, translocations)
    for locus in loci:
        locus["linked"] = sorted({other["id"] for other in loci if other is not locus
                                  and set(other["contigs"]) & set(locus["contigs"])})
    return loci


# ----------------------------------------------------------------------------- SVG drawing

def css_type(t):
    return "ft-" + re.sub(r"[^A-Za-z0-9_-]", "_", t)


def arrow(x1, x2, y, h, forward, cls, title):
    x1, x2 = min(x1, x2), max(x1, x2)
    tip = min(6, (x2 - x1) / 2)
    if forward:
        pts = [(x1, y - h / 2), (x2 - tip, y - h / 2), (x2, y), (x2 - tip, y + h / 2), (x1, y + h / 2)]
    else:
        pts = [(x1 + tip, y - h / 2), (x2, y - h / 2), (x2, y + h / 2), (x1 + tip, y + h / 2), (x1, y)]
    p = " ".join(f"{a:.1f},{b:.1f}" for a, b in pts)
    return f'<polygon class="{cls}" points="{p}"><title>{esc(title)}</title></polygon>'


def read_anchor(read):
    return "r-" + re.sub(r"[^A-Za-z0-9_.:-]", "_", read)


def svg_track(length, hits, ftype, segments=None, links=(), width=1000, max_rows=300):
    margin, axis_y = 20, 52
    scale = (width - 2 * margin) / max(length, 1)

    def x(p):
        return margin + (p - 1) * scale

    parts = [f'<line class="axis" x1="{x(1):.1f}" y1="{axis_y}" x2="{x(length):.1f}" y2="{axis_y}"/>']
    top = True
    for h in hits:
        t = ftype(h["saccver"])
        x1, x2 = x(h["qstart"]), x(h["qend"])
        title = (f'{h["saccver"]} ({t})\nquery {h["qstart"]:,}-{h["qend"]:,}\n'
                 f'subject {h["sstart"]:,}-{h["send"]:,}\nidentity {h["pident"]:.1f}%')
        parts.append(arrow(x1, x2, axis_y, 14, h["sstart"] <= h["send"], f"feat {css_type(t)}", title))
        if x2 - x1 >= 28:
            cx = (x1 + x2) / 2
            y1, y2 = (18, 32) if top else (78, 92)
            parts.append(f'<text x="{cx:.1f}" y="{y1}" text-anchor="middle">{esc(h["saccver"])}</text>'
                         f'<text x="{cx:.1f}" y="{y2}" text-anchor="middle" class="muted">'
                         f'{h["sstart"]:,}-{h["send"]:,}</text>')
            top = not top
    height = 104
    if segments:
        by_read = defaultdict(list)
        for s in segments:
            by_read[s["read"]].append(s)
        # one row per read: the unaligned rest of the read (light) is taken from the primary alignment,
        # all alignments of the read on this contig are drawn on the same row
        def primary(r):
            return next((s for s in by_read[r] if not s["supp"]), by_read[r][0])
        order = sorted(by_read, key=lambda r: -(primary(r)["rend"] - primary(r)["rstart"]))
        y = 108
        for read in order[:max_rows]:
            p = primary(read)
            ext1 = max(1, p["rstart"] - p["lead"])
            ext2 = min(length, p["rend"] + p["trail"])
            if read in links:
                parts.append(f'<a href="#{read_anchor(read)}"><rect class="rowhit" x="{x(ext1):.1f}" y="{y - 3}" '
                             f'width="{max(x(ext2) - x(ext1), 2):.1f}" height="6"/>')
            parts.append(f'<line class="readext" x1="{x(ext1):.1f}" y1="{y}" x2="{x(ext2):.1f}" y2="{y}"/>')
            for s in sorted(by_read[read], key=lambda s: s["rstart"]):
                kind = "supplementary" if s["supp"] else "primary"
                title = (f'{read} ({kind}, {s["strand"]}, MAPQ {s["mapq"]})\ncontig {s["rstart"]:,}-{s["rend"]:,}\n'
                         f'read length {s["qlen"]:,}')
                cls = "aln" if s["strand"] == "+" else "aln rev"
                parts.append(arrow(x(s["rstart"]), x(s["rend"]), y, 3, s["strand"] == "+", cls, title))
            if read in links:
                parts.append("</a>")
            y += 6
        if len(order) > max_rows:
            parts.append(f'<text x="{margin}" y="{y + 12}">… only the first {max_rows} of {len(order)} reads are drawn</text>')
            y += 16
        height = y + 6
    return (f'<svg viewBox="0 0 {width} {height}" width="{width}" height="{height}" '
            f'xmlns="http://www.w3.org/2000/svg">{"".join(parts)}</svg>')


# ----------------------------------------------------------------------------- HTML helpers

def fmt_bases(n):
    if not n:
        return "–"
    return f"{n / 1e9:.2f} Gb" if n >= 1e8 else f"{n / 1e6:.1f} Mb"


def fmt(v, digits=1):
    if isinstance(v, float):
        return f"{v:,.{digits}f}"
    if isinstance(v, int):
        return f"{v:,}"
    return esc(str(v))


# open a collapsed <details> when a link jumps to it (or to something inside it)
OPEN_TARGET_JS = """
function openTarget() {
  var id = decodeURIComponent(location.hash.slice(1));
  var el = id && document.getElementById(id);
  if (!el) return;
  for (var d = el; d; d = d.parentElement) if (d.tagName === 'DETAILS') d.open = true;
  el.scrollIntoView({block: 'start'});
}
window.addEventListener('hashchange', openTarget);
window.addEventListener('load', openTarget);
"""


def page(title, subtitle, body, css):
    return (f'<!doctype html><html lang="en"><head><meta charset="utf-8">'
            f'<meta name="viewport" content="width=device-width, initial-scale=1">'
            f'<title>{esc(title)}</title><style>{css}</style></head><body>'
            f'<header><h1>{esc(title)}</h1><div class="sub">{subtitle}</div></header>'
            f'<main>{body}<footer>Generated by LORETA on {datetime.now():%Y-%m-%d %H:%M}</footer></main>'
            f'<script>{OPEN_TARGET_JS}</script></body></html>\n')


def cards(items):
    return '<div class="cards">' + "".join(
        f'<div class="card"><div class="v">{v}</div><div class="k">{esc(k)}</div></div>' for k, v in items
    ) + "</div>"


def table(header, rows, num_cols=()):
    out = ["<table><tr>" + "".join(f"<th>{esc(h)}</th>" for h in header) + "</tr>"]
    for r in rows:
        out.append("<tr>" + "".join(
            f'<td class="num">{c}</td>' if i in num_cols else f"<td>{c}</td>" for i, c in enumerate(r)
        ) + "</tr>")
    return "".join(out) + "</table>"


def badge(name, t):
    return f'<span class="badge {css_type(t)}" title="{esc(t)}">{esc(name)}</span>'


def legend(types):
    return '<p class="legend">' + "".join(badge(t, t) for t in types) + "</p>"


def hit_table(hits, ftype):
    rows = [[badge(h["saccver"], ftype(h["saccver"])), f'{h["qstart"]:,}', f'{h["qend"]:,}',
             f'{h["sstart"]:,}', f'{h["send"]:,}', "+" if h["sstart"] <= h["send"] else "-",
             f'{h["pident"]:.1f}', f'{h["length"]:,}', f'{h["bitscore"]:,.0f}'] for h in hits]
    return table(["feature", "q start", "q end", "s start", "s end", "strand", "identity %", "aln length",
                  "bitscore"], rows, num_cols=(1, 2, 3, 4, 6, 7, 8))


def junction_rows(clusters):
    rows = []
    for c in clusters:
        els = ", ".join(f"{esc(k)} ({v})" for k, v in c["elements"].items())
        rows.append([esc(c["chrom"]), f'{c["pos"]:,}', esc(c["orientation"]), len(c["reads"]),
                     len(c["contigs"]), els, f'{c["min_pos"]:,}–{c["max_pos"]:,}'])
    return rows


# ----------------------------------------------------------------------------- subcommands

def cmd_regions(a):
    ranges = defaultdict(list)
    for h in read_blast(a.hits):
        if h["pident"] >= a.min_identity and h["length"] >= a.min_length:
            ranges[h["qaccver"]].append(sorted((h["qstart"], h["qend"])))
    seqs = read_fasta(a.assembly) if ranges else {}
    n = 0
    with open(a.out, "w") as out:
        for contig in sorted(ranges):
            seq = seqs[contig]
            ivs = sorted([max(1, s - a.flank), min(len(seq), e + a.flank)] for s, e in ranges[contig])
            merged = [ivs[0]]
            for s, e in ivs[1:]:
                if s <= merged[-1][1] + 1:
                    merged[-1][1] = max(merged[-1][1], e)
                else:
                    merged.append([s, e])
            for s, e in merged:
                sub = seq[s - 1:e]
                out.write(f">{contig}_{s}-{e}\n")
                out.write("\n".join(sub[i:i + 80] for i in range(0, len(sub), 80)) + "\n")
                n += 1
    print(f"{n} regions written to {a.out}")


def cmd_report(a):
    fmap = read_feature_map(a.feature_map)

    def ftype(name):
        return fmap.get(name, "other")

    css = open(a.css).read()
    contig_len = fasta_lengths(a.contigs)
    contig_hits = select_hits(read_blast(a.contig_hits), a.min_identity, a.max_overlap)
    read_hits = select_hits(read_blast(a.read_hits), a.min_identity, a.max_overlap)
    read_len = {h["qaccver"]: h["qlen"] for hs in read_hits.values() for h in hs if "qlen" in h}
    segments = parse_sam(a.mappings, a.min_mapq, a.min_map_len)
    placed = place_reads(segments)  # for display: each read only on its best contig
    flye = read_flye_info(a.assembly_info)
    raw = read_seqkit_stats(a.read_stats)
    tdna = read_seqkit_stats(a.tdna_stats)

    junctions = []
    for src, sel in (("contig", contig_hits), ("read", read_hits)):
        for q, hits in sel.items():
            for j in find_junctions(q, hits, ftype, a.max_junction_gap):
                j["source"] = src
                if src == "contig":  # reads whose alignment to the contig runs across the junction
                    j["spanning"] = {s["read"] for s in segments.get(q, ())
                                     if s["rstart"] <= j["qpos"] - 50 and s["rend"] >= j["qpos"] + 50}
                junctions.append(j)
    clusters = cluster_junctions(junctions, a.junction_window) if junctions else []
    loci = group_loci(clusters, a.locus_window, a.min_support)

    # --- machine readable outputs
    with open(f"{a.sample}.features.tsv", "w") as fh:
        fh.write("source\tquery\tfeature\ttype\tqstart\tqend\tsstart\tsend\tpident\tlength\tbitscore\n")
        for src, sel in (("contig", contig_hits), ("read", read_hits)):
            for q, hits in sel.items():
                for h in hits:
                    fh.write(f'{src}\t{q}\t{h["saccver"]}\t{ftype(h["saccver"])}\t{h["qstart"]}\t{h["qend"]}\t'
                             f'{h["sstart"]}\t{h["send"]}\t{h["pident"]}\t{h["length"]}\t{h["bitscore"]}\n')
    with open(f"{a.sample}.junctions.tsv", "w") as fh:
        fh.write("sample\tchrom\tpos\torientation\tn_reads\tn_contigs\telements\tmin_pos\tmax_pos\treads\tcontigs\n")
        for c in clusters:
            els = ",".join(f"{k}:{v}" for k, v in c["elements"].items())
            fh.write(f'{a.sample}\t{c["chrom"]}\t{c["pos"]}\t{c["orientation"]}\t{len(c["reads"])}\t'
                     f'{len(c["contigs"])}\t{els}\t{c["min_pos"]}\t{c["max_pos"]}\t'
                     f'{",".join(c["reads"])}\t{",".join(c["contigs"])}\n')

    n_bases = raw.get("sum_len", 0)
    summary = {
        "sample": a.sample, "mode": a.mode,
        "reads": raw.get("num_seqs"), "bases": n_bases, "read_n50": raw.get("N50"),
        "coverage": round(n_bases / a.genome_size, 1) if n_bases and a.genome_size else None,
        "tdna_reads": tdna.get("num_seqs") if tdna else None,
        "contigs": len(contig_len),
        "loci": [{"id": l["id"], "chrom": l["chrom"], "start": l["start"], "end": l["end"],
                  "n_reads": len(l["reads"]), "n_contigs": len(l["contigs"]), "linked": l["linked"],
                  "junctions": [{"pos": c["pos"], "orientation": c["orientation"], "n_reads": len(c["reads"]),
                                 "n_contigs": len(c["contigs"]), "elements": c["elements"]}
                                for c in l["junctions"]]} for l in loci],
    }
    with open(f"{a.sample}.summary.json", "w") as fh:
        json.dump(summary, fh, indent=1)

    # --- HTML report
    body = [cards([
        ("reads", fmt(summary["reads"] or 0)),
        ("bases", fmt_bases(n_bases)),
        ("read N50", fmt(summary["read_n50"] or 0)),
        ("est. coverage", f'{summary["coverage"]}×' if summary["coverage"] is not None else "–"),
        ("T-DNA reads", fmt(summary["tdna_reads"]) if summary["tdna_reads"] is not None else "–"),
        ("contigs" if a.mode == "reads" else "regions", fmt(len(contig_len))),
        ("insertion loci", fmt(len(loci))),
    ])]
    used_types = sorted({ftype(h["saccver"]) for sel in (contig_hits, read_hits)
                         for hs in sel.values() for h in hs})
    body.append(legend(used_types))

    body.append("<h2>Insertion loci</h2>")
    body.append(f'<p class="muted">Junctions between host genome ({", ".join(sorted(GENOMIC_TYPES))}) and insert '
                f'features ({", ".join(sorted(INSERT_TYPES))}) found on contigs and individual reads, clustered '
                f'within {a.junction_window} bp; junctions within {a.locus_window:,} bp form a locus. Read support '
                f'counts reads showing the junction themselves and reads mapped across it on a contig. '
                f'Only junctions supported by ≥{a.min_support} reads/contigs are shown here. '
                f'Orientation <i>genome|insert</i>: the insert follows the given position in genome '
                f'coordinates.</p>')
    if loci:
        for l in loci:
            body.append(f'<div class="box"><b>{l["id"]}: {esc(l["chrom"])}:{l["start"]:,}'
                        f'{"–" + format(l["end"], ",") if l["end"] != l["start"] else ""}</b> '
                        f'<span class="muted">({len(l["reads"])} reads, {len(l["contigs"])} contigs)</span>')
            body.append(table(["chrom", "pos", "orientation", "reads", "contigs", "adjacent insert elements",
                               "position range"], junction_rows(l["junctions"]), num_cols=(1, 3, 4)))
            if l["contigs"]:
                body.append("<p>Contigs: " + ", ".join(
                    f'<a href="#c-{esc(c)}">{esc(c)}</a>' for c in l["contigs"]) + "</p>")
            if l["linked"]:
                body.append(f'<p class="warn">Shares a contig with {", ".join(l["linked"])} – '
                            f'possible rearrangement (inversion, translocation, duplication).</p>')
            body.append("</div>")
    else:
        body.append('<p class="warn">No supported junction between host genome and insert was found.</p>')
    weak = [c for c in clusters if len(c["reads"]) + len(c["contigs"]) < a.min_support]
    if weak:
        body.append(f"<details><summary>{len(weak)} junctions with weak support</summary>")
        body.append(table(["chrom", "pos", "orientation", "reads", "contigs", "adjacent insert elements",
                           "position range"], junction_rows(weak), num_cols=(1, 3, 4)))
        body.append("</details>")

    title = "Contigs (Flye assembly of T-DNA reads)" if a.mode == "reads" else "Assembly regions around T-DNA hits"
    body.append(f"<h2>{title}</h2>")
    body.append('<p class="muted">Top: annotated features (arrow = orientation on the reference; hover for '
                'coordinates and identity). Below: reads mapped to the contig, one row per read, shown only on '
                'the contig of their best (primary) alignment: '
                '<span class="sw sw-fwd"></span> aligned, forward strand '
                '<span class="sw sw-rev"></span> aligned, reverse strand '
                '<span class="sw sw-ext"></span> unaligned rest of the read. '
                'Several aligned pieces in one row = the read is split, e.g. across inverted T-DNA copies. '
                'All alignments are in the BAM file.'
                + (' Click a read to jump to its T-DNA annotation.' if read_hits else '') + '</p>')
    if not contig_len:
        body.append('<p class="warn">No contigs available: Flye did not produce an assembly (too few or too '
                    f'short T-DNA reads); see assembly/{esc(a.sample)}.flye.log.</p>' if a.mode == "reads"
                    else '<p class="warn">No contigs available: no T-DNA hit in the assembly.</p>')
    for c in sorted(contig_len, key=lambda c: -len(contig_hits.get(c, []))):
        hits = contig_hits.get(c, [])
        info = flye.get(c)
        extra = f', coverage {info["cov"]}×, circular: {info["circular"]}' if info else ""
        n_reads = len({s["read"] for s in placed.get(c, [])})
        chain = " ".join(badge(h["saccver"], ftype(h["saccver"])) for h in hits)
        body.append(f'<div class="box" id="c-{esc(c)}"><h3>{esc(c)}</h3>'
                    f'<p class="muted">length {contig_len[c]:,} bp{extra}, {n_reads} reads with their best mapping here</p>'
                    f'<p>{chain}</p>')
        body.append(svg_track(contig_len[c], hits, ftype, placed.get(c), links=read_hits or ()))
        if hits:
            body.append(f"<details><summary>{len(hits)} annotated features</summary>{hit_table(hits, ftype)}</details>")
        body.append("</div>")

    if read_hits:
        home = {s["read"]: c for c, segs in placed.items() for s in segs}
        junction_reads = {j["query"] for j in junctions if j["source"] == "read"}
        body.append(f"<h2>T-DNA reads ({len(read_hits)})</h2>")
        body.append('<p class="muted">All reads with a T-DNA hit, annotated individually. Reads with a '
                    'genome/insert junction come first. ↑ contig = jumps back to the contig the read maps '
                    'best to.</p>')
        order = sorted(read_hits, key=lambda r: (r not in junction_reads, -read_len.get(r, 0)))
        for r in order:
            hits = read_hits[r]
            chain = " ".join(badge(h["saccver"], ftype(h["saccver"])) for h in hits)
            back = (f' <a class="back" href="#c-{esc(home[r])}">↑ {esc(home[r])}</a>' if r in home else "")
            body.append(f'<details id="{read_anchor(r)}"><summary><b>{esc(r)}</b> '
                        f'<span class="muted">{read_len.get(r, 0):,} bp</span> {chain}{back}</summary>')
            body.append(svg_track(read_len.get(r, max(h["qend"] for h in hits)), hits, ftype))
            body.append(hit_table(hits, ftype) + "</details>")

    sub = f"mode: {'read assembly (Flye)' if a.mode == 'reads' else 'existing genome assembly'}"
    with open(f"{a.sample}.report.html", "w") as fh:
        fh.write(page(f"LORETA – {a.sample}", sub, "".join(body), css))


def cmd_summary(a):
    css = open(a.css).read()
    samples = []
    for path in a.json:
        with open(path) as fh:
            samples.append(json.load(fh))
    samples.sort(key=lambda s: s["sample"])
    rows = []
    for s in samples:
        rows.append([f'<a href="{esc(s["sample"])}/{esc(s["sample"])}.report.html">{esc(s["sample"])}</a>',
                     esc(s["mode"]), fmt(s["reads"] or 0), fmt_bases(s["bases"]),
                     f'{s["coverage"]}×' if s["coverage"] is not None else "–",
                     fmt(s["tdna_reads"]) if s["tdna_reads"] is not None else "–", fmt(s["contigs"]),
                     fmt(len(s["loci"]))])
    body = [cards([("samples", len(samples)), ("insertion loci", sum(len(s["loci"]) for s in samples))])]
    body.append("<h2>Samples</h2>")
    body.append(table(["sample", "mode", "reads", "bases", "coverage", "T-DNA reads", "contigs/regions", "loci"],
                      rows, num_cols=(2, 3, 4, 5, 6, 7)))
    body.append("<h2>Insertion loci</h2>")
    lrows = []
    with open("loci.tsv", "w") as fh:
        fh.write("sample\tlocus\tchrom\tstart\tend\tn_reads\tn_contigs\tlinked_loci\tjunctions\n")
        for s in samples:
            for l in s["loci"]:
                js = "; ".join(f'{j["pos"]:,} {j["orientation"]} ({j["n_reads"]} reads, {j["n_contigs"]} contigs; '
                               f'{", ".join(j["elements"])})' for j in l["junctions"])
                linked = ", ".join(l.get("linked", []))
                lrows.append([esc(s["sample"]), l["id"], esc(l["chrom"]), f'{l["start"]:,}', f'{l["end"]:,}',
                              l["n_reads"], l["n_contigs"], linked, esc(js)])
                fh.write(f'{s["sample"]}\t{l["id"]}\t{l["chrom"]}\t{l["start"]}\t{l["end"]}\t{l["n_reads"]}\t'
                         f'{l["n_contigs"]}\t{linked}\t{js}\n')
    body.append(table(["sample", "locus", "chrom", "start", "end", "reads", "contigs", "linked loci", "junctions"],
                      lrows,
                      num_cols=(3, 4, 5, 6)) if lrows else "<p>No insertion loci found.</p>")
    if a.versions:
        vrows = []
        with open(a.versions) as fh:
            for line in sorted(set(fh)):
                p = line.rstrip("\n").split("\t")
                if len(p) == 2:
                    vrows.append([esc(p[0]), esc(p[1])])
        body.append("<h2>Software versions</h2>" + table(["tool", "version"], vrows))
    with open("index.html", "w") as fh:
        fh.write(page("LORETA – overview", "Long Read-based T-DNA insertion Analysis", "".join(body), css))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest="cmd", required=True)

    r = sp.add_parser("regions", help="extract T-DNA regions with flanks from an assembly")
    r.add_argument("--assembly", required=True)
    r.add_argument("--hits", required=True, help="BLAST hits of the assembly vs. T-DNA (outfmt 6)")
    r.add_argument("--out", required=True)
    r.add_argument("--flank", type=int, default=50000)
    r.add_argument("--min-identity", type=float, default=95.0)
    r.add_argument("--min-length", type=int, default=50)
    r.set_defaults(func=cmd_regions)

    p = sp.add_parser("report", help="per-sample annotation and HTML report")
    p.add_argument("--sample", required=True)
    p.add_argument("--mode", choices=["reads", "assembly"], default="reads")
    p.add_argument("--contigs", default="")
    p.add_argument("--contig-hits", default="")
    p.add_argument("--read-hits", default="")
    p.add_argument("--mappings", default="", help="SAM records of reads mapped to the contigs")
    p.add_argument("--assembly-info", default="")
    p.add_argument("--read-stats", default="")
    p.add_argument("--tdna-stats", default="")
    p.add_argument("--feature-map", required=True)
    p.add_argument("--css", required=True)
    p.add_argument("--min-identity", type=float, default=80.0)
    p.add_argument("--max-overlap", type=int, default=20)
    p.add_argument("--min-mapq", type=int, default=20)
    p.add_argument("--min-map-len", type=int, default=200)
    p.add_argument("--max-junction-gap", type=int, default=500)
    p.add_argument("--junction-window", type=int, default=100)
    p.add_argument("--locus-window", type=int, default=50000)
    p.add_argument("--min-support", type=int, default=2)
    p.add_argument("--genome-size", type=float, default=135e6)
    p.set_defaults(func=cmd_report)

    s = sp.add_parser("summary", help="overview page across all samples")
    s.add_argument("--json", nargs="+", required=True)
    s.add_argument("--css", required=True)
    s.add_argument("--versions", default="")
    s.set_defaults(func=cmd_summary)

    a = ap.parse_args()
    a.func(a)


if __name__ == "__main__":
    main()
