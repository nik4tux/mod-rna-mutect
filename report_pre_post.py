#!/usr/bin/env python3
"""Build a static PRE/POST report from paired Stage 4, 5, and 6 results."""

import argparse
from collections import Counter, defaultdict
from dataclasses import dataclass
from html import escape
import math
from pathlib import Path
import shutil

from rna_paired import read_pairs
from rna_vep_report import EVIDENCE_FIELDS, SUMMARY_FIELDS, tsv_rows


IDENTITY = ("person_id", "pre_sample", "post_sample", "shared_callable_bases")
STAGE4_FIELDS = (*IDENTITY, "pre_callable_bases", "post_callable_bases",
                 "pre_coding_snv_candidates", "post_coding_snv_candidates",
                 "pre_snv_per_mb", "post_snv_per_mb", "delta_snv_per_mb_post_minus_pre")
GENE_FIELDS = ("gene_id", "gene_symbol", "pre_nonsynonymous_snvs",
               "post_nonsynonymous_snvs", "shared_nonsynonymous_snvs")
ANNOTATIONS = ("SYMBOL", "Consequence", "CLIN_SIG", "gnomADe_AF", "gnomADg_AF")
TRANSCRIPTS = ("variant_id", "Feature", "HGVSc", "HGVSp", "MANE_SELECT", "CANONICAL")
STATUS = {
    "PASS_PRE_ONLY": ("PRE only", "#34669a", "^"),
    "PASS_BOTH": ("Both", "#208075", "o"),
    "PASS_POST_ONLY": ("POST only", "#bf5c30", "s"),
    "NOT_SHARED_CALLABLE": ("Outside shared coverage", "#a3a7ad", "x"),
}
PRE, POST = "#34669a", "#bf5c30"
COHORT_PAGE = 24


@dataclass
class Patient:
    pre: str
    post: str
    stage4: dict
    stage5: dict
    genes: dict
    statuses: Counter
    selected: list


def numeric(value):
    if value in ("NA", ".", "", "-"):
        return math.nan
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"Expected a finite value or NA, got {value!r}")
    return result


def text_number(value):
    return "NA" if math.isnan(value) else f"{value:,.2f}"


def present(value):
    return value not in ("", "-", ".", "NA")


def cohort_rows(path, fields, pairs):
    rows = {}
    for row in tsv_rows(path, fields):
        person = row["person_id"]
        if person not in pairs:
            continue
        expected = pairs[person]
        if person in rows or (row["pre_sample"], row["post_sample"]) != (expected["PRE"], expected["POST"]):
            raise ValueError(f"Duplicate or inconsistent PRE/POST metadata for {person} in {path}")
        rows[person] = row
    missing = pairs.keys() - rows.keys()
    if missing:
        raise ValueError(f"Patients missing from {path}: {', '.join(sorted(missing))}")
    return rows


def locus(row):
    return tuple(row[field] for field in EVIDENCE_FIELDS[:4])


def variant_order(row):
    pre, post = numeric(row["pre_af"]), numeric(row["post_af"])
    difference = abs(post - pre)
    return (row["status"] == "NOT_SHARED_CALLABLE", row["pre_pass"] == row["post_pass"],
            -difference if math.isfinite(difference) else math.inf, locus(row))


def variant_rows(stage4, person):
    path = stage4 / "pairs" / person / "paired_variants.tsv"
    for row in tsv_rows(path, (*EVIDENCE_FIELDS, "type")):
        if row["status"] not in STATUS:
            raise ValueError(f"Unrecognized paired status in {path}: {row['status']}")
        yield row


def read_patients(args):
    pairs = read_pairs(args.pairs, args.person_id)
    stage4 = cohort_rows(args.stage4_dir / "paired_summary.tsv", STAGE4_FIELDS, pairs)
    stage5 = cohort_rows(args.stage5_dir / "paired_nonsynonymous_summary.tsv", SUMMARY_FIELDS, pairs)
    patients = {}
    for person, samples in pairs.items():
        if int(stage4[person]["shared_callable_bases"]) != int(stage5[person]["shared_callable_bases"]):
            raise ValueError(f"Stage 4 and 5 disagree on shared callable coverage for {person}")
        path = args.stage5_dir / "pairs" / person / "gene_summary.tsv"
        genes = {row["gene_id"]: row for row in tsv_rows(path, GENE_FIELDS)}
        variants = list(variant_rows(args.stage4_dir, person))
        statuses = Counter(row["status"] for row in variants)
        if len({locus(row) for row in variants}) != len(variants):
            raise ValueError(f"Duplicate Stage 4 allele for {person}")
        selected = sorted(variants, key=variant_order)[:args.max_variants]
        patients[person] = Patient(samples["PRE"], samples["POST"], stage4[person],
                                   stage5[person], genes, statuses, selected)
    return patients


def read_annotations(directory, patients):
    wanted = {(person, locus(row)): row for person, data in patients.items() for row in data.selected}
    rows, counts = {}, Counter()
    fields = ("person_id", "pre_sample", "post_sample", "variant_id", *EVIDENCE_FIELDS, *ANNOTATIONS)
    table = directory / "extended_variants.tsv"
    for row in tsv_rows(table, fields):
        person = row["person_id"]
        if person not in patients:
            continue
        data = patients[person]
        if (row["pre_sample"], row["post_sample"]) != (data.pre, data.post):
            raise ValueError(f"Inconsistent Stage 6 PRE/POST metadata for {person}")
        counts[person] += 1
        key = person, locus(row)
        if key in wanted:
            if key in rows or any(row[field] != wanted[key][field] for field in EVIDENCE_FIELDS):
                raise ValueError(f"Stage 4 and 6 evidence differs for {person} {key[1]}")
            rows[key] = row
    if rows.keys() != wanted.keys() or any(counts[p] != sum(d.statuses.values()) for p, d in patients.items()):
        raise ValueError(f"{table} does not match the selected Stage 4 variant tables")

    representatives = {}
    ids = {row["variant_id"] for row in rows.values()}
    for row in tsv_rows(directory / "transcript_annotations.tsv", TRANSCRIPTS):
        variant = row["variant_id"]
        if variant not in ids or not (present(row["HGVSc"]) or present(row["HGVSp"])):
            continue
        rank = (not present(row["MANE_SELECT"]), row["CANONICAL"] != "YES",
                not present(row["HGVSp"]), row["Feature"], row["HGVSp"], row["HGVSc"])
        if variant not in representatives or rank < representatives[variant][0]:
            representatives[variant] = (rank, row)
    return rows, {variant: row for variant, (_, row) in representatives.items()}


def save(plt, figure, path):
    figure.savefig(path, dpi=145, bbox_inches="tight", facecolor="white")
    plt.close(figure)


def patient_axis(ax, people):
    ax.set_yticks(range(len(people)), people)
    ax.set_ylim(len(people) - 0.5, -0.5)
    ax.grid(axis="x", alpha=0.22)
    ax.set_axisbelow(True)


def common_limits(values):
    observed = [0, *(value for value in values if math.isfinite(value))]
    low, high = min(observed), max(observed)
    margin = (high - low) * 0.06 or 1
    return low - margin, high + margin


def cohort_plots(plt, output, people, patients, index):
    height = max(2.35, 1.55 + 0.31 * len(people))
    delta_prefixes = ("delta_snv_per_mb_post_minus_pre", "delta_nonsynonymous_snv_per_mb_post_minus_pre")
    prefixes = ("snv_per_mb", "nonsynonymous_snv_per_mb")
    titles = ("Stage 4 · Coding SNV candidates", "Stage 5 · Nonsynonymous SNV candidates")
    positions = list(range(len(people)))
    deltas, pairs = [], []
    for i, stage in enumerate(("stage4", "stage5")):
        rows = [getattr(patients[p], stage) for p in people]
        deltas.append([numeric(row[delta_prefixes[i]]) for row in rows])
        pairs.append([(numeric(row[f"pre_{prefixes[i]}"]), numeric(row[f"post_{prefixes[i]}"])) for row in rows])
    figures = []
    for change in (True, False):
        panels = 3 if change else 2
        fig, axes = plt.subplots(1, panels, sharey=True, figsize=(11 if change else 9.2, height),
                                 layout="constrained")
        for i, ax in enumerate(axes[:2]):
            all_rows = [getattr(data, ("stage4", "stage5")[i]) for data in patients.values()]
            ax.set_title(titles[i], fontsize=10)
            patient_axis(ax, people)
            if change:
                ax.set_xlim(*common_limits(numeric(row[delta_prefixes[i]]) for row in all_rows))
                ax.axvline(0, color="#596270", linewidth=0.8)
                for y, delta in enumerate(deltas[i]):
                    if math.isfinite(delta):
                        ax.barh(y, delta, color=POST if delta > 0 else PRE, height=0.58)
                        ax.plot(delta, y, ".", color=POST if delta > 0 else PRE)
                    else:
                        ax.text(0.5, y, "NA", transform=ax.get_yaxis_transform(), ha="center")
            else:
                ax.set_xlim(*common_limits(numeric(row[f"{phase}_{prefixes[i]}"])
                                           for row in all_rows for phase in ("pre", "post")))
                for y, (pre, post) in enumerate(pairs[i]):
                    if math.isfinite(pre) and math.isfinite(post):
                        ax.plot([pre, post], [y, y], color="#adb5bf")
                    else:
                        ax.text(0.5, y, "NA", transform=ax.get_yaxis_transform(), ha="center")
                ax.scatter([values[0] for values in pairs[i]], positions, c=PRE, s=25, label="PRE")
                ax.scatter([values[1] for values in pairs[i]], positions, edgecolors=POST,
                           facecolors="none", marker="s", s=35, label="POST")
                ax.legend(loc="lower right", bbox_to_anchor=(1, 1.10), ncol=2, frameon=False)
            ax.set_xlabel(("POST − PRE, " if change else "") + "candidates per Mb")
        if change:
            axes[2].set_title("Shared coding territory", fontsize=10)
            patient_axis(axes[2], people)
            axes[2].barh(positions, [int(patients[p].stage4["shared_callable_bases"]) / 1e6 for p in people],
                         color="#777b91", height=0.58)
            axes[2].set_xlim(0, max(0.001, *(int(data.stage4["shared_callable_bases"]) / 1e6
                                            for data in patients.values())) * 1.05)
            axes[2].set_xlabel("Mb")
        name = f"cohort-{'change' if change else 'paired'}-{index:02}.png"
        save(plt, fig, output / name)
        figures.append(image(name, "Cohort changes and coverage" if change else "Paired PRE and POST densities"))
    fig, ax = plt.subplots(figsize=(9.5, height + 0.45), layout="constrained")
    patient_axis(ax, people)
    left = [0] * len(people)
    for status, (label, color, _) in STATUS.items():
        values = [patients[p].statuses[status] for p in people]
        ax.barh(positions, values, left=left, color=color, label=label, height=0.58)
        left = [a + b for a, b in zip(left, values)]
    ax.set_xlabel("Distinct coding candidate alleles, including indels")
    ax.set_xlim(0, max(1, *(sum(data.statuses.values()) for data in patients.values())) * 1.05)
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1), ncol=2, frameon=False)
    name = f"cohort-detection-{index:02}.png"
    save(plt, fig, output / name)
    figures.append(image(name, "Candidate alleles by PRE and POST detection status"))
    return figures


def top_genes(patients, limit):
    turnover, names = Counter(), {}
    for data in patients.values():
        for gene, row in data.genes.items():
            pre, post, shared = map(int, (row[field] for field in GENE_FIELDS[2:]))
            turnover[gene] += pre + post - 2 * shared
            names.setdefault(gene, row["gene_symbol"] if present(row["gene_symbol"]) else gene)
    return [(gene, names[gene]) for gene in sorted(turnover, key=lambda g: (-turnover[g], g))[:limit]]


def gene_plot(plt, output, people, patients, genes, index):
    if not genes:
        return "<p>No genes with reported nonsynonymous candidates.</p>"
    values, turnover = [], []
    for y, (gene, _) in enumerate(genes):
        row = []
        for x, person in enumerate(people):
            data = patients[person]
            if not int(data.stage4["shared_callable_bases"]):
                row.append(math.nan)
                continue
            pre, post, shared = map(int, (data.genes.get(gene, {}).get(field, 0) for field in GENE_FIELDS[2:]))
            row.append(post - pre)
            if pre == post and pre > shared:
                turnover.append((x, y))
        values.append(row)
    limit = max(1, *(abs(int(data.genes[gene][GENE_FIELDS[3]]) - int(data.genes[gene][GENE_FIELDS[2]]))
                     for data in patients.values() for gene, _ in genes if gene in data.genes))
    fig, ax = plt.subplots(figsize=(max(5.5, 2.4 + 0.49 * len(people)), max(2.8, 1.8 + 0.31 * len(genes))),
                           layout="constrained")
    cmap = plt.get_cmap("RdBu_r").copy()
    cmap.set_bad("#d4d7dd")
    heatmap = ax.imshow(values, aspect="auto", cmap=cmap, vmin=-limit, vmax=limit)
    ax.set_xticks(range(len(people)), people, rotation=45, ha="right")
    ax.set_yticks(range(len(genes)), [symbol for _, symbol in genes])
    if turnover:
        x, y = zip(*turnover)
        ax.scatter(x, y, s=25, facecolors="none", edgecolors="#1f2832")
    fig.colorbar(heatmap, ax=ax, label="POST − PRE, nonsynonymous SNV candidates")
    ax.set_title("Stage 5 · Genes ranked by allele turnover", fontsize=10)
    name = f"cohort-genes-{index:02}.png"
    save(plt, fig, output / name)
    return image(name, "Gene by patient heatmap")


def allele_label(row):
    ref, alt = row["ref"], row["alt"]
    short = lambda value: value if len(value) <= 12 else value[:9] + "…"
    return f"{row['chrom']}:{row['pos']} {short(ref)}>{short(alt)}"


def patient_plots(plt, output, person, data, stage4, annotations):
    points = defaultdict(list)
    missing = 0
    for row in variant_rows(stage4, person):
        pre, post = numeric(row["pre_af"]), numeric(row["post_af"])
        if math.isfinite(pre) and math.isfinite(post):
            points[row["status"]].append((pre, post))
        else:
            missing += 1
    fig, ax = plt.subplots(figsize=(5.6, 4.65), layout="constrained")
    ax.plot([0, 1], [0, 1], color="#737d8a", linestyle="--", linewidth=0.9)
    for status in reversed(STATUS):
        if series := points.get(status):
            x, y = zip(*series)
            label, color, marker = STATUS[status]
            ax.scatter(x, y, color=color, marker=marker, alpha=0.53, s=19, label=label)
    ax.set(xlim=(-0.025, 1.025), ylim=(-0.025, 1.025), xlabel="PRE RNA allele fraction",
           ylabel="POST RNA allele fraction", aspect="equal")
    if points:
        ax.legend(loc="upper left", fontsize=8, frameon=False)
    else:
        ax.text(0.5, 0.44, "No candidates with AF in both samples", ha="center", transform=ax.transAxes)
    path = f"{person}-af.png"
    save(plt, fig, output / path)
    plots = [image(path, f"PRE and POST allele fractions for {person}"),
             f"<p>{missing:,} candidates lack an allele fraction in one or both samples.</p>"]

    if data.selected:
        # Callability controls shading. PASS and the observed AF are shown independently as text.
        fig, ax = plt.subplots(figsize=(7.2, max(2.5, 1.4 + 0.32 * len(data.selected))), layout="constrained")
        labels, fractions = [], []
        cmap = plt.get_cmap("YlGnBu").copy()
        cmap.set_bad("#d4d7dd")
        for y, row in enumerate(data.selected):
            annotation = annotations[(person, locus(row))]
            symbol = annotation["SYMBOL"].split("|")[0]
            labels.append(f"{symbol} · {allele_label(row)}" if present(symbol) else allele_label(row))
            values = []
            for x, phase in enumerate(("pre", "post")):
                af = numeric(row[f"{phase}_af"])
                callable_site = row[f"{phase}_callable"] == "1"
                values.append(af if callable_site else math.nan)
                label = "NA" if not math.isfinite(af) else f"{af:.0%}"
                if row[f"{phase}_pass"] == "1":
                    label += " · PASS"
                if not callable_site:
                    label += " · low coverage"
                ax.text(x, y, label, ha="center", va="center", fontsize=8,
                        color="white" if callable_site and af >= 0.7 else "#172331")
            fractions.append(values)
        chart = ax.imshow(fractions, aspect="auto", cmap=cmap, vmin=0, vmax=1)
        ax.set_xticks([0, 1], ["PRE", "POST"])
        ax.set_yticks(range(len(labels)), labels, fontsize=8)
        fig.colorbar(chart, ax=ax, label="RNA allele fraction")
        path = f"{person}-annotated.png"
        save(plt, fig, output / path)
        plots.append(image(path, f"Selected annotated variants for {person}"))
    return plots


def table(headers, rows):
    header = "".join(f"<th scope='col'>{escape(column)}</th>" for column in headers)
    body = "".join("<tr>" + "".join(f"<td>{escape(str(cell))}</td>" for cell in row) + "</tr>" for row in rows)
    return f"<div class='scroll'><table><thead><tr>{header}</tr></thead><tbody>{body}</tbody></table></div>"


def image(path, description):
    return f"<figure><img loading='lazy' src='png/{escape(path)}' alt='{escape(description)}'></figure>"


def summary_table(people, patients):
    fields = ("pre_callable_bases", "post_callable_bases", "shared_callable_bases")
    rows = []
    for person in people:
        data = patients[person]
        rows.append((person, data.pre, data.post, *(f"{int(data.stage4[key])/1e6:.3f}" for key in fields),
                     f"{data.stage4['pre_coding_snv_candidates']} / {data.stage4['post_coding_snv_candidates']}",
                     *(text_number(numeric(data.stage4[key])) for key in STAGE4_FIELDS[-3:]),
                     f"{data.stage5['pre_nonsynonymous_snv_candidates']} / "
                     f"{data.stage5['post_nonsynonymous_snv_candidates']}",
                     *(text_number(numeric(data.stage5[key])) for key in SUMMARY_FIELDS[-5:-2])))
    return table(("Patient", "PRE sample", "POST sample", "PRE Mb", "POST Mb", "Shared Mb",
                  "Stage 4 PRE / POST count", "Stage 4 PRE/Mb", "Stage 4 POST/Mb", "Stage 4 Δ/Mb",
                  "Stage 5 PRE / POST count", "Stage 5 PRE/Mb", "Stage 5 POST/Mb", "Stage 5 Δ/Mb"), rows)


def detail_table(person, data, annotations, transcripts):
    rows = []
    for row in data.selected:
        annotation = annotations[(person, locus(row))]
        transcript = transcripts.get(annotation["variant_id"], {})
        evidence = [f"{row[f'{phase}_alt']}/{row[f'{phase}_dp']} ({row[f'{phase}_af']})"
                    for phase in ("pre", "post")]
        notes = [annotation[key] if present(annotation[key]) else "–" for key in ANNOTATIONS]
        rows.append((" ".join(locus(row)), *evidence, STATUS[row["status"]][0], notes[0],
                     transcript.get("HGVSp", "–"), transcript.get("HGVSc", "–"), *notes[1:]))
    if not rows:
        return "<p>No coding candidates in the Stage 4 variant table.</p>"
    return table(("Allele", "PRE alt/depth (AF)", "POST alt/depth (AF)", "Detection", "Gene",
                  "Protein HGVS", "Coding HGVS", "Consequence", "ClinVar (VEP cache)",
                  "gnomAD exomes AF", "gnomAD genomes AF"), rows)


def read_stage7(directory, patients):
    pairs = {person: {"PRE": data.pre, "POST": data.post} for person, data in patients.items()}
    summary = cohort_rows(
        directory / "stage7_summary.tsv",
        ("person_id", "pre_sample", "post_sample", "civic_release", "civic_matches", "hotspots"),
        pairs,
    )
    matches = (*EVIDENCE_FIELDS[:4], "gene", "civic_variant", "match_method", "matched_hgvsc", "pre_pass", "post_pass", "status", "pre_dp", "pre_alt", "pre_af",
               "post_dp", "post_alt", "post_af", "disease", "disease_match", "evidence_type",
               "evidence_level", "evidence_direction", "significance", "therapies", "variant_origin",
               "citation", "citation_id", "source_type", "evidence_id")
    hotspots = ("label", *EVIDENCE_FIELDS[:4], "pre_pass", "post_pass", "min_depth", "pre_status",
                "post_status", "pre_dp", "pre_alt", "pre_af", "post_dp", "post_alt", "post_af")
    sections = {person: [summary[person], [], [], []] for person in patients}
    for index, (name, fields) in enumerate((
        ("civic_matches.tsv", matches),
        ("hotspot_coverage.tsv", hotspots),
        ("gene_only.tsv", ("gene", "candidates_without_allele_match")),
    ), 1):
        for row in tsv_rows(directory / name, ("person_id", "pre_sample", "post_sample", *fields)):
            person = row["person_id"]
            if person not in patients:
                continue
            if (row["pre_sample"], row["post_sample"]) != (patients[person].pre, patients[person].post):
                raise ValueError(f"Inconsistent Stage 7 samples for {person} in {name}")
            sections[person][index].append(row)
    for person, (meta, matches, hotspots, _) in sections.items():
        if (len({locus(r) for r in matches}), len(hotspots)) != (int(meta["civic_matches"]), int(meta["hotspots"])):
            raise ValueError(f"Inconsistent Stage 7 result counts for {person}")
    return sections


def stage7_section(section):
    info, matches, hotspots, genes = section

    def support(row, phase):
        return f"{row[f'{phase}_alt']}/{row[f'{phase}_dp']} ({row[f'{phase}_af']})"

    parts = ["<h3>Stage 7 · Oncology markers</h3>",
             f"<p>CIViC release {escape(info['civic_release'])}. "
             "RNA evidence and curated associations are provided for research review.</p>"]
    if matches:
        parts.append(table(
            ("Allele", "CIViC marker", "Match", "PRE ALT/DP (AF)", "POST ALT/DP (AF)",
             "PRE / POST PASS", "Stage 4 status", "Disease", "Disease match", "Type", "Level", "Direction",
             "Significance", "Therapies studied", "Evidence origin", "Citation", "CIViC evidence ID"),
            ((" ".join(locus(r)), f"{r['gene']} {r['civic_variant']}",
              r["matched_hgvsc"] or r["match_method"], support(r, "pre"), support(r, "post"),
              f"{r['pre_pass']} / {r['post_pass']}", r["status"], r["disease"] or "–",
              r["disease_match"], r["evidence_type"], r["evidence_level"], r["evidence_direction"],
              r["significance"], r["therapies"], r["variant_origin"],
              " ".join(filter(None, (r["citation"], r["source_type"], r["citation_id"]))),
              r["evidence_id"])
             for r in matches),
        ))
        links = {}
        for row in matches:
            eid, pmid = row["evidence_id"], row["citation_id"]
            if eid.isascii() and eid.isdecimal() and eid not in links:
                source = f"<a href='https://civicdb.org/links/evidence_items/{eid}'>CIViC EID {eid}</a>"
                if row["source_type"] == "PubMed" and pmid.isascii() and pmid.isdecimal():
                    source += f" · <a href='https://pubmed.ncbi.nlm.nih.gov/{pmid}/'>PubMed {pmid}</a>"
                links[eid] = f"<li>{source}</li>"
        if links:
            parts.append("<details><summary>Evidence sources</summary><ul>" +
                         "".join(links.values()) + "</ul></details>")
    else:
        parts.append("<p>No exact CIViC allele matches in the Stage 6 candidates.</p>")
    if hotspots:
        parts.extend(("<h4>Targeted hotspot coverage</h4>",
                      "<p>Depth and ALT support are measured at the normalized anchor. "
                      "NA in PASS means the allele was absent from the Stage 6 candidate table.</p>", table(
            ("Hotspot", "Allele", "Minimum depth", "PRE ALT/DP (AF)", "PRE coverage",
             "POST ALT/DP (AF)", "POST coverage", "PRE / POST PASS"),
            ((r["label"], " ".join(locus(r)), r["min_depth"], support(r, "pre"), r["pre_status"],
              support(r, "post"), r["post_status"], f"{r['pre_pass']} / {r['post_pass']}")
             for r in hotspots),
        )))
    if genes:
        parts.extend(("<details><summary>CIViC gene overlap without an exact allele match</summary>",
                      table(("Gene", "Candidate count"),
                            ((r["gene"], r["candidates_without_allele_match"]) for r in genes)),
                      "</details>"))
    return "".join(parts)


def create_report(args, patients, annotations, transcripts, plt, stage7=None):
    parts = ["<!doctype html><html lang='en'><head><meta charset='utf-8'>"
             "<meta name='viewport' content='width=device-width, initial-scale=1'>"
             "<title>Tumor RNA-seq PRE/POST report</title><style>"
             "body{font:16px/1.55 system-ui,sans-serif;color:#1b2837;background:#f3f5f8;margin:0}"
             "main{max-width:1200px;margin:auto;padding:2rem 1rem}section{background:white;padding:1.25rem;"
             "border:1px solid #dae1ea;border-radius:10px;margin:1rem 0}h1,h2,h3{line-height:1.2}"
             "figure{margin:1rem 0}img{max-width:100%;height:auto}.scroll{overflow-x:auto}"
             "table{border-collapse:collapse;width:100%;font-size:.9rem}th,td{padding:.55em;text-align:left;"
             "border-bottom:1px solid #dce3eb;overflow-wrap:anywhere}th{background:#edf2f7}"
             "a{color:#235d93}details{padding:.8rem 0}summary{cursor:pointer}</style></head><body><main>"
             "<h1>Tumor RNA-seq PRE/POST report</h1>"
             "<p>Stage 4 measures coding SNV candidate density. Stage 5 measures nonsynonymous SNV "
             "candidate density. Each patient uses the same callable coding denominator for PRE and POST. "
             "The change is POST minus PRE. NA indicates that no shared territory was callable.</p>"
             "<p>PASS describes detection after filtering. RNA allele fractions can vary with expression "
             "and coverage. VEP and ClinVar entries provide annotation for review.</p>"]
    deltas = {person: numeric(data.stage4[STAGE4_FIELDS[-1]]) for person, data in patients.items()}
    people = sorted(patients, key=lambda p: (deltas[p] if math.isfinite(deltas[p]) else math.inf, p))
    parts.append("<nav><a href='#cohort'>Cohort</a> · " +
                 " · ".join(f"<a href='#patient-{escape(p)}'>{escape(p)}</a>" for p in people) + "</nav>")
    parts.extend(("<section id='cohort'><h2>Cohort comparison</h2>", summary_table(people, patients),
                  "<p>Heatmap circles mark equal PRE and POST counts with different alleles. "
                  "A zero cell reports zero net change in candidate counts. Gray indicates empty shared territory.</p>"))
    output = args.output_dir / "png"
    output.mkdir()
    genes = top_genes(patients, args.top_genes)
    for offset in range(0, len(people), COHORT_PAGE):
        page, index = people[offset:offset + COHORT_PAGE], offset // COHORT_PAGE + 1
        if len(people) > COHORT_PAGE:
            parts.append(f"<h3>Patients {offset + 1}–{offset + len(page)}</h3>")
        parts.extend(cohort_plots(plt, output, page, patients, index))
        parts.append(gene_plot(plt, output, page, patients, genes, index))
    parts.append("</section>")
    for person in people:
        data = patients[person]
        parts.append(f"<section id='patient-{escape(person)}'><h2>{escape(person)}</h2>"
                     f"<p>PRE {escape(data.pre)} · POST {escape(data.post)}</p>")
        parts.extend(patient_plots(plt, output, person, data, args.stage4_dir, annotations))
        parts.append(f"<h3>Selected variant details ({len(data.selected):,} of {sum(data.statuses.values()):,})</h3>"
                     "<p>Selection prioritizes shared coverage, a difference in PASS status, "
                     "and larger absolute RNA allele-fraction changes. Transcript labels favor MANE Select "
                     "and then canonical annotations where available.</p>")
        parts.append(detail_table(person, data, annotations, transcripts))
        if stage7 is not None:
            parts.append(stage7_section(stage7[person]))
        genes_sorted = sorted(data.genes.values(), key=lambda row: (
            -(int(row[GENE_FIELDS[2]]) + int(row[GENE_FIELDS[3]]) - 2 * int(row[GENE_FIELDS[4]])),
            row["gene_id"]))
        parts.append("<details><summary>Stage 5 gene counts</summary>" + table(
            ("Gene ID", "Symbol", "PRE", "POST", "Both"),
            (tuple(row[field] for field in GENE_FIELDS) for row in genes_sorted)) + "</details></section>")
    parts.append("</main></body></html>")
    (args.output_dir / "index.html").write_text("\n".join(parts), encoding="utf-8")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for option in ("pairs", "stage4-dir", "stage5-dir", "stage6-dir", "output-dir"):
        parser.add_argument(f"--{option}", type=Path, required=True)
    parser.add_argument("--stage7-dir", type=Path, help="Optional Stage 7 results directory")
    parser.add_argument("--person-id", default="", help="Report a single patient from the pair list")
    parser.add_argument("--top-genes", type=int, default=20, help="Maximum genes on cohort heatmaps")
    parser.add_argument("--max-variants", type=int, default=20, help="Maximum detailed variants per patient")
    args = parser.parse_args()
    if not 1 <= args.top_genes <= 80 or not 1 <= args.max_variants <= 80:
        parser.error("--top-genes and --max-variants must be between 1 and 80")
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        parser.exit(1, "ERROR: Install matplotlib in the Python environment used for this report.\n")
    try:
        patients = read_patients(args)
        annotations, transcripts = read_annotations(args.stage6_dir, patients)
        stage7 = read_stage7(args.stage7_dir, patients) if args.stage7_dir else None
        args.output_dir.mkdir()
        try:
            create_report(args, patients, annotations, transcripts, plt, stage7)
        except BaseException:
            shutil.rmtree(args.output_dir)
            raise
    except (OSError, ValueError, TypeError) as error:
        parser.exit(1, f"ERROR: {error}\n")
    print(f"Report: {args.output_dir / 'index.html'}")


if __name__ == "__main__":
    main()
