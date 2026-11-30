"""Stage a reproducible snapshot of verified CHRONOS sources for local Vite.

No network/package dependencies. Input: original sibling chronos/ and PAPER/.
Use --check to verify the public copy without writing anything.
"""

import argparse
import hashlib
import json
import re
import sys
import tempfile
from pathlib import Path
from urllib.parse import quote, unquote, urlsplit

APP = Path(__file__).resolve().parents[1]
SOURCE_ROOT = APP.parent
OUTPUT = APP / "public" / "workspace"
MANIFEST = "CHRONOS_PDF_MANIFEST.md"
URL_ROOT = "/workspace/"

DOCS = (
    "README.md",
    "RESEARCH.md",
    "GAP_MATRIX.md",
    "EXPERIMENTS.md",
    "PHASE_PROTOCOL.md",
    "PAPER_DRAFT.md",
    "APERTURE.md",
    "ELLIS_KG_AUDIT.md",
    "MISNER_PHASE.md",
    "MISNER_SCALING.md",
    "COUNCIL.md",
    "RESEARCH_LOG.md",
    MANIFEST,
    "MISNER_PROBE.md",
    "PHYSICAL_ROUTE_GATES.md",
    "DRIVEN_CLOCK_GATE.md",
    "FKZ_FINITE_CORE.md",
)

RESULTS = {
    "summary.json": "Experiment summary",
    "event_order.json": "Observer-clock event ordering",
    "ellis_kg.json": "Ellis test-field audit",
    "misner_summary.json": "Misner phase summary",
    "aperture.csv": "Finite-aperture sweep",
    "exploratory_pareto.csv": "Exploratory Pareto sweep",
    "fixed_pareto.csv": "Fixed-parameter Pareto sweep",
    "lhs.csv": "Latin hypercube sweep",
    "local_lhs.csv": "Local Latin hypercube sweep",
    "misner_phase.csv": "Misner phase sweep",
    "misner_scaling.csv": "Misner near-boundary scaling",
    "misner_thresholds.csv": "Misner phase thresholds",
    "shell_latency_pareto.csv": "Shell-latency Pareto sweep",
    "sweep.csv": "Baseline parameter sweep",
    "dashboard.png": "Experiment dashboard",
    "phase-dashboard.png": "Phase dashboard",
    "verification.txt": "Original verification log",
    "misner_probe_summary.json": "Misner test-field probe summary",
    "misner_probe_packet.csv": "Misner test-field wave packet",
    "ring_core_gate.json": "Physical source gate: FKZ ring",
    "ring_core_gate_mesh.csv": "Physical source gate: ring numerical checks",
    "mmp_static_gate.json": "MMP static optical flight reproduction",
    "clock_ptb_reanalysis.txt": "PTB empirical differential-clock reference",
    "maeda_round_trip_replay.json": "Maeda driven mouth archive reanalysis",
    "abel_clearance.json": "Affine exterior comparison and Abel-vacuum stress gate",
    "fkz_finite_core.json": "FKZ finite core, matter obstruction and Maxwell benchmark",
}

TOPICS = {
    "ctc": "Closed Timelike Curves",
    "wormhole": "Traversable Wormholes",
    "thin-shell": "Thin Shells & Junctions",
    "energy-conditions": "Energy Conditions & QEIs",
    "quantum-fields": "Quantum Fields",
    "chronology-protection": "Chronology Protection",
    "backreaction": "Backreaction",
    "warp-drive": "Warp Drives",
    "quantum-time-travel": "Quantum Time Travel",
    "modified-gravity": "Modified Gravity",
    "stability": "Stability & Evolution",
    "holography": "Holography",
}

# Author bylines inspected in the manifest's primary PDF or its own publisher/
# author-repository record. Publication year is from the bibliographic record;
# Sarbach–Zannias is listed by arXiv's preprint year, not a journal year.
# Titles below replace title fragments from the manifest only where needed.
PAPER_METADATA = {
    "02": ("Michael S. Morris|Kip S. Thorne|Ulvi Yurtsever", "ctc wormhole energy-conditions", None),
    "03": ("S. W. Hawking", "ctc chronology-protection quantum-fields backreaction", None),
    "04": ("Eric Poisson|Matt Visser", "wormhole thin-shell stability", None),
    "05": ("Bernard S. Kay|Marek J. Radzikowski|Robert M. Wald", "quantum-fields chronology-protection ctc", None),
    "06": ("L. H. Ford|Thomas A. Roman", "wormhole quantum-fields energy-conditions", None),
    "07": ("Matt Visser", "wormhole chronology-protection quantum-fields", None),
    "08": ("Matt Visser|Sayan Kar|Naresh Dadhich", "wormhole energy-conditions", None),
    "09": ("Christopher J. Fewster|Thomas A. Roman", "wormhole quantum-fields energy-conditions", None),
    "10": ("Nadiezhda Montelongo Garcia|Francisco S. N. Lobo|Matt Visser", "wormhole thin-shell stability", None),
    "11": ("Ping Gao|Daniel Louis Jafferis|Aron C. Wall", "wormhole quantum-fields backreaction holography energy-conditions", None),
    "12": ("Juan Maldacena|Alexey Milekhin|Fedor Popov", "wormhole quantum-fields energy-conditions", None),
    "13": ("Roberto Emparan|Marija Tomašević", "ctc chronology-protection quantum-fields backreaction holography", None),
    "14": ("Miguel Alcubierre", "warp-drive energy-conditions", None),
    "15": ("Seth Lloyd|Lorenzo Maccone|Raul Garcia-Patron|Vittorio Giovannetti|Yutaka Shikano", "ctc quantum-time-travel", None),
    "16": ("I. D. Novikov", "ctc wormhole", None),
    "17": ("Valeri P. Frolov|Pavel Krtouš|Andrei Zelnikov", "ctc wormhole energy-conditions", None),
    "18": ("Ben Kain", "wormhole stability energy-conditions", "Are Einstein-Dirac-Maxwell wormholes traversable?"),
    "19": ("Matt Visser", "ctc wormhole chronology-protection backreaction", "From wormhole to time machine: Remarks on Hawking’s chronology protection conjecture"),
    "20": ("Matt Visser", "wormhole chronology-protection quantum-fields backreaction", "Hawking’s chronology protection conjecture: Singularity structure of the quantum stress-energy tensor"),
    "21": ("Hisa-aki Shinkai|Sean A. Hayward", "wormhole stability backreaction", "Fate of the first traversible wormhole: Black-hole collapse or inflationary expansion"),
    "22": ("Barak Shoshany|Jared Wogan", "ctc wormhole", None),
    "23": ("Eleni-Alexandra Kontou", "wormhole quantum-fields energy-conditions chronology-protection", None),
    "24": ("Haris Mehulić|Tomislav Prokopec", "wormhole quantum-fields backreaction stability", None),
    "25": ("David Senjaya", "wormhole chronology-protection quantum-fields stability", None),
    "26": ("Marija Tomašević", "ctc wormhole energy-conditions chronology-protection", None),
    "27": ("Olivier Sarbach|Thomas Zannias", "wormhole stability", None),
    "28": ("Moustafa Ismail|David Mattingly", "ctc chronology-protection modified-gravity stability", None),
    "29": ("Daniel R. Terno", "wormhole stability energy-conditions", None),
    "30": ("Yukie Maeda", "wormhole backreaction quantum-fields chronology-protection", None),
}

# Documented pairs, not an inferred bibliography. Match a checked-in evidence
# line; the graph links are bidirectional navigation, not citation direction.
RELATIONS = (
    ("02", "16", "comparison", "RESEARCH.md", "offset จาก twin paradox", "trajectory ที่เร่งจริง", "Clock offsets and acceleration"),
    ("16", "17", "comparison", "RESEARCH.md", "trajectory ที่เร่งจริง", "กลไก offset เพิ่มตามเวลา", "Acceleration versus ring lapse"),
    ("17", "26", "comparison", "RESEARCH.md", "finite transit และ lapse mismatch", "กลไก offset เพิ่มตามเวลา", "Finite transit and lapse mismatch"),
    ("02", "22", "co-topic", "GAP_MATRIX.md", "MTY/Novikov/Shoshany–Wogan/Frolov", "clock identification", "Clock identification and causal routes"),
    ("03", "07", "comparison", "RESEARCH.md", "loop blueshift/van Vleck/redshift cancellation", "PhysRevD.49.3963", "Loop blueshift and van Vleck control"),
    ("03", "05", "co-topic", "RESEARCH.md", "Hawking → KRW → Emparan–Tomašević", "backward citation chain", "Chronology horizon research chain"),
    ("04", "10", "co-topic", "RESEARCH.md", "Poisson–Visser → Garcia/Lobo/Visser", "backward citation chain", "Thin-shell stability research chain"),
    ("05", "13", "co-topic", "GAP_MATRIX.md", "Visser/KRW/Emparan–Tomašević/Kontou", "Hadamard", "Quantum validity at chronology horizons"),
    ("08", "09", "comparison", "RESEARCH.md", "volume-integral cost", "QEI/geodesic integral", "Small-exotic-matter result versus QEI restriction"),
    ("11", "12", "comparison", "RESEARCH.md", "เปิด BTZ bridge", "long wormhole", "Traversability in AdS versus a four-dimensional long throat"),
    ("12", "23", "comparison", "GAP_MATRIX.md", "ผล DSNEC", "long MMP model", "DSNEC applied to the long MMP model"),
    ("19", "20", "co-topic", "GAP_MATRIX.md", "PRD 47, 554 (1993)", "NPB 416, 895 (1994)", "Visser chronology protection series"),
    ("20", "07", "co-topic", "GAP_MATRIX.md", "NPB 416, 895 (1994)", "PRD 49, 3963 (1994)", "Visser stress-energy and van Vleck analyses"),
    ("21", "18", "comparison", "GAP_MATRIX.md", "Poisson–Visser/Shinkai–Hayward/Kain", "horizon bifurcation", "Dynamical throat and horizon benchmarks"),
    ("21", "27", "comparison", "GAP_MATRIX.md", "Sarbach–Zannias, “The propagation", "coupled metric–ghost instability", "Fixed test-field versus coupled collapse"),
    ("24", "25", "comparison", "GAP_MATRIX.md", "Mehulić–Prokopec/Senjaya/Sarbach–Zannias", "test-field vs coupled response", "Quantum response versus scalar test-field"),
    ("25", "27", "comparison", "GAP_MATRIX.md", "Mehulić–Prokopec/Senjaya/Sarbach–Zannias", "finite-energy spectral control", "Scalar quasiresonance benchmark versus test-field spectrum"),
)


def asset_path(relative):
    return URL_ROOT + quote(relative, safe="/")


def assert_inside(path, root):
    if not path.resolve().is_relative_to(root.resolve()):
        raise ValueError(f"path escapes {root}: {path}")


def load(path, root):
    assert_inside(path, root)
    if not path.is_file():
        raise ValueError(f"required source file missing: {path}")
    return path.read_bytes()


def digest(data):
    return hashlib.sha256(data).hexdigest()


def decode(data):
    return data.decode("utf-8-sig")


def metadata(relative, data):
    return {"path": asset_path(relative), "bytes": len(data), "sha256": digest(data)}


def markdown_pair(value):
    m = re.fullmatch(r"\[([^]\n]+)\]\((.+)\)", value)
    if not m:
        raise ValueError(f"expected [label](URL), got: {value}")
    return m.group(1), m.group(2)


def web_url(value):
    parts = urlsplit(value)
    if parts.scheme not in ("https", "http") or not parts.hostname or parts.username or parts.password:
        raise ValueError(f"expected a primary HTTP(S) URL: {value}")
    return parts


def manifest_records(manifest, media, stage):
    rows = [line for line in manifest.splitlines() if line.startswith("| [")]
    records = {}
    for line in rows:
        cells = [x.strip() for x in line.split("|")[1:-1]]
        if not line.endswith("|") or len(cells) != 8:
            raise ValueError(f"malformed manifest paper row: {line}")
        filename, link = markdown_pair(cells[0])
        match = re.fullmatch(r"(\d{2})_[A-Za-z0-9_]+_((?:19|20)\d{2})_[A-Za-z0-9_]+\.pdf", filename)
        if link != filename or not match:
            raise ValueError(f"unexpected manifest filename: {filename}")
        prefix, year = match.groups()
        if prefix in records or prefix not in PAPER_METADATA:
            raise ValueError(f"duplicate or uncurated manifest paper: {filename}")
        authors, tags, display_title = PAPER_METADATA[prefix]
        topics = tags.split()
        if not all(topic in TOPICS for topic in topics):
            raise ValueError(f"unknown topic in paper: {filename}")
        record_label, record_url = markdown_pair(cells[2])
        source_url = markdown_pair(cells[4])[1]
        web_url(source_url)
        parsed = web_url(record_url)
        doi = unquote(parsed.path.lstrip("/")) if parsed.hostname == "doi.org" else None
        if doi is not None and (doi != record_label or not re.fullmatch(r"10\.\d{4,9}/\S+", doi)):
            raise ValueError(f"invalid DOI in manifest: {filename}")
        pages, size = map(int, cells[5:7])
        if pages <= 0 or not re.fullmatch(r"[0-9a-f]{64}", cells[7]):
            raise ValueError(f"invalid pages or SHA-256 in manifest: {filename}")
        data = load(media / filename, media)
        if not (data.startswith(b"%PDF-") and data.rstrip().endswith(b"%%EOF")):
            raise ValueError(f"invalid PDF envelope: {filename}")
        if len(data) != size or digest(data) != cells[7]:
            raise ValueError(f"source PDF size/SHA-256 mismatch: {filename}")
        rel = f"papers/{filename}"
        stage[rel] = data
        records[prefix] = {
            "id": Path(filename).stem.lower(),
            "title": display_title or cells[1],
            "authors": authors.split("|"),
            "year": int(year),
            "yearKind": "preprint" if prefix in {"27","30"} else "publication",
            "doi": doi,
            "referenceUrl": record_url,
            "source": source_url,
            "version": cells[3],
            "pages": pages,
            **metadata(rel, data),
            "topics": topics,
            "relationships": [],
        }
    if set(records) != set(PAPER_METADATA):
        raise ValueError(f"verified-paper manifest incomplete: expected {len(PAPER_METADATA)}, got {len(records)}")
    return records


def comparison_links(papers, docs):
    for a, b, kind, source, first, second, description in RELATIONS:
        lines = docs[source].splitlines()
        hits = [i for i, line in enumerate(lines, 1) if first in line and second in line]
        if len(hits) != 1 or a == b:
            raise ValueError(f"ambiguous/missing comparison evidence: {a}, {b} in {source}")
        if kind == "co-topic" and not set(papers[a]["topics"]).intersection(papers[b]["topics"]):
            raise ValueError(f"co-topic pair has no shared topic: {a}, {b}")
        for paper, other in ((a, b), (b, a)):
            papers[paper]["relationships"].append(
                {
                    "paperId": papers[other]["id"], "kind": kind,
                    "evidence": f"{description} ({source}, L{hits[0]})",
                    "evidencePath": asset_path(f"docs/{source}"),
                    "evidenceLine": hits[0],
                }
            )


def reference_key(url):
    """Canonicalize a DOI or arXiv identifier, ignoring representations/revisions."""
    key = urlsplit(url)
    path = unquote(key.path).casefold().strip("/")
    if key.hostname == "doi.org":
        return "doi:" + path
    if key.hostname == "arxiv.org" and re.match(r"^(?:abs|html|pdf)/", path):
        return "arxiv:" + re.sub(r"v[0-9]+$", "", path.split("/", 1)[1].removesuffix(".pdf"))
    return (key.hostname, path, key.query)


def markdown_destinations(raw):
    # Handles balanced URL parentheses (DOIs, publisher filenames), optional
    # link title/angle brackets, and inline-code names used for raw evidence.
    pattern = r"\]\((<[^<>\s]+>|(?:[^()\s]|\([^()\n]*\))+)(?:\s+[\"'][^\"'\n]*[\"'])?\)"
    for m in re.finditer(pattern, raw):
        yield m.group(1).strip("<>")
    for m in re.finditer(r"(?<=\x60)[\w./-]+\.(?:csv|json|png|md|txt)(?=\x60)", raw):
        yield m.group()


def document_links(raw, local_aliases, paper_refs):
    links = []
    seen = set()
    for value in markdown_destinations(raw):
        if value in seen:
            continue
        seen.add(value)
        parsed = urlsplit(value)
        item = {"source": value}
        if parsed.scheme in ("http", "https") and parsed.netloc:
            item.update({"target": value, "kind": "external"})
            paper = paper_refs.get(reference_key(value))
            if paper:
                item.update({"paperId": paper["id"], "localTarget": paper["path"]})
        elif value.startswith("#"):
            item.update({"target": value, "kind": "anchor"})
        else:
            base = local_aliases.get(unquote(parsed.path))
            if parsed.query and base:
                base += "?" + parsed.query
            if parsed.fragment and base:
                base += "#" + parsed.fragment
            item.update({"target": base, "kind": "local" if base else "not-copied"})
        links.append(item)
    return links


def validate_raw(filename, data):
    ext = Path(filename).suffix
    if ext in (".json", ".csv", ".txt"):
        raw = decode(data)
        if not raw.strip() or "\x00" in raw:
            raise ValueError(f"empty/binary text evidence file: {filename}")
        if ext == ".json":
            json.loads(raw, parse_constant=reject_nonfinite)
        if ext == ".csv" and not ("," in raw.splitlines()[0] and len(raw.splitlines()) > 1):
            raise ValueError(f"missing CSV header or rows: {filename}")
    elif ext == ".png" and not data.startswith(b"\x89PNG\r\n\x1a\n"):
        raise ValueError(f"invalid PNG header: {filename}")


def reject_nonfinite(value):
    raise ValueError(f"nonfinite JSON constant: {value}")


def build_snapshot(root):
    legacy, media = root / "chronos", root / "PAPER"
    assert_inside(legacy, root)
    assert_inside(media, root)
    stage = {}
    manifest_data = load(media / MANIFEST, media)
    papers = manifest_records(decode(manifest_data), media, stage)
    docs = {}
    for name in DOCS:
        rel = f"docs/{name}"
        stage[rel] = manifest_data if name == MANIFEST else load(legacy / name, legacy)
        docs[name] = decode(stage[rel])
    comparison_links(papers, docs)

    aliases = {"../PAPER/" + MANIFEST: asset_path(f"docs/{MANIFEST}")}
    aliases.update({name: asset_path(f"docs/{name}") for name in DOCS})
    for rel in stage:
        if rel.startswith("papers/"):
            filename = Path(rel).name
            aliases[filename] = aliases["../PAPER/" + filename] = asset_path(rel)
    for name in RESULTS:
        rel = f"results/{name}"
        stage[rel] = load(legacy / rel, legacy)
        validate_raw(name, stage[rel])
        for alias in (name, rel, "../" + rel):
            aliases[alias] = asset_path(rel)

    paper_refs = {}
    for paper in papers.values():
        for url in (paper["referenceUrl"], paper["source"]):
            key = reference_key(url)
            if key in paper_refs and paper_refs[key]["id"] != paper["id"]:
                raise ValueError(f"duplicate primary reference alias: {url}")
            paper_refs[key] = paper

    doc_entries = []
    for name, raw in docs.items():
        rel = f"docs/{name}"
        title = next((line[2:].strip() for line in raw.splitlines() if line.startswith("# ")), None)
        if not title:
            raise ValueError(f"no Markdown document title: {name}")
        doc_entries.append({
            "id": Path(name).stem.lower(),
            "title": title,
            **metadata(rel, stage[rel]),
            "links": document_links(raw, aliases, paper_refs),
        })

    result_entries = []
    for name, title in RESULTS.items():
        rel = f"results/{name}"
        result_entries.append({
            "id": Path(name).stem.lower(),
            "title": title,
            "format": Path(name).suffix[1:],
            **metadata(rel, stage[rel]),
        })

    catalog = {
        "schemaVersion": 1,
        "sourceRoots": ["chronos", "PAPER"],
        "topics": [{"id": key, "label": label} for key, label in TOPICS.items()],
        "relationshipKinds": {
            "comparison": "Explicitly compared in a CHRONOS source document; not a citation edge.",
            "co-topic": "Grouped in a CHRONOS source document by a shared topic; not a citation edge.",
        },
        "papers": list(papers.values()),
        "docs": doc_entries,
        "results": result_entries,
    }
    stage["catalog.json"] = (json.dumps(catalog, ensure_ascii=False, indent=2, allow_nan=False) + "\n").encode("utf-8")
    return catalog, stage


def atomic_write(path, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, prefix=".sync-data-", delete=False) as temp:
        temp_path = Path(temp.name)
        try:
            temp.write(data)
            temp.close()  # Windows requires closing before replace.
            temp_path.replace(path)
        finally:
            temp_path.unlink(missing_ok=True)


def output_inventory(output):
    if not output.exists():
        return set()
    if not output.is_dir():
        raise ValueError(f"output is not a directory: {output}")
    candidates = set()
    for entry in output.rglob("*"):
        assert_inside(entry, output)
        if entry.is_symlink():
            raise ValueError(f"link in generated output: {entry}")
        if entry.is_file():
            candidates.add(entry.relative_to(output).as_posix())
    return candidates


def sync(output, stage, check):
    assert_inside(output, APP)
    if output.resolve() != output:
        raise ValueError(f"refusing linked output root or parent: {output}")
    existing = output_inventory(output)
    extras = existing - stage.keys()
    if extras:
        raise ValueError(f"unexpected generated files (left untouched): {', '.join(sorted(extras))}")

    changed = []
    for rel, content in stage.items():
        path = output / rel
        assert_inside(path, output)
        if not path.is_file() or path.read_bytes() != content:
            changed.append(rel)
    if check and changed:
        raise ValueError(f"missing or stale generated files: {', '.join(changed)}")
    for rel in changed:
        atomic_write(output / rel, stage[rel])
    for rel, content in stage.items():
        if (output / rel).read_bytes() != content:
            raise ValueError(f"failed post-write byte verification: {rel}")
    return len(changed)


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true", help="verify generated output; make no changes")
    args = parser.parse_args(argv)
    try:
        catalog, stage = build_snapshot(SOURCE_ROOT)
        changed = sync(OUTPUT, stage, args.check)
    except (OSError, ValueError) as exc:
        print(f"CHRONOS-X data sync error: {exc}", file=sys.stderr)
        return 1
    print(
        f"CHRONOS-X verified: {len(catalog['papers'])} PDFs, {len(catalog['docs'])} docs, "
        f"{len(catalog['results'])} results; {changed} file(s) written."
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
