import assert from "node:assert/strict";
import { spawnSync } from "node:child_process";
import { createHash } from "node:crypto";
import { readFileSync, readdirSync } from "node:fs";
import { basename, dirname, join } from "node:path";
import { fileURLToPath } from "node:url";
import { test } from "node:test";

const app = fileURLToPath(new URL("../", import.meta.url));
const root = dirname(dirname(fileURLToPath(import.meta.url)));
const sourceRoot = dirname(root);
const generated = join(app, "public", "workspace");
const script = join(app, "scripts", "sync-data.py");
const read = (path) => readFileSync(path.startsWith("/workspace/") ? join(app, "public", path) : path);
const fileName = (row) => decodeURIComponent(basename(row.path));
const catalogPath = join(generated, "catalog.json");
const catalog = JSON.parse(read(catalogPath));
const entries = [...catalog.docs, ...catalog.results, ...catalog.papers];
const catalogPaths = new Set(entries.map(({ path }) => path));

function python(args) {
  const p = spawnSync(process.env.PYTHON || "python", args, { cwd: app, encoding: "utf8" });
  assert.ifError(p.error);
  return p;
}

test("catalog and generated track exactly the approved source inventory", () => {
  assert.equal(catalog.schemaVersion, 1);
  assert.deepEqual(catalog.sourceRoots, ["chronos", "PAPER"]);
  assert.equal(catalog.docs.length, 17);
  assert.equal(catalog.results.length, 26);
  assert.equal(catalog.papers.length, 29);
  assert.equal(catalogPaths.size, entries.length);
  for (const [folder, rows] of Object.entries({ docs: catalog.docs, results: catalog.results, papers: catalog.papers })) {
    assert.equal(new Set(rows.map(({ id }) => id)).size, rows.length);
    assert.deepEqual(readdirSync(join(generated, folder)).sort(), rows.map(fileName).sort());
    for (const row of rows) {
      assert.ok(row.path.startsWith("/workspace/" + folder + "/"));
      const name = fileName(row);
      let source;
      if (folder === "papers" || name === "CHRONOS_PDF_MANIFEST.md") {
        source = join(sourceRoot, "PAPER", name);
      } else if (folder === "docs") {
        source = join(sourceRoot, "chronos", name);
      } else {
        source = join(sourceRoot, "chronos", "results", name);
      }
      const local = read(row.path);
      assert.equal(local.length, row.bytes, row.path);
      assert.equal(createHash("sha256").update(local).digest("hex"), row.sha256, row.path);
      assert.ok(local.equals(read(source)), row.path + " differs from the original");
    }
  }
  const phase = catalog.results.find(({ id }) => id === "misner_summary");
  assert.ok(Object.keys(JSON.parse(read(phase.path))).length > 0);
});

test("paper bylines, versions, primary URLs, and graph provenance remain explicit", () => {
  const topicIds = new Set(catalog.topics.map(({ id }) => id));
  const papers = new Map(catalog.papers.map((paper) => [paper.id, paper]));
  const testField = catalog.papers.find(({ id }) => id.startsWith("27_"));
  assert.equal(testField.doi, null);
  assert.equal(testField.yearKind, "preprint");
  const metricAffine = catalog.papers.find(({ id }) => id.startsWith("28_"));
  assert.equal(metricAffine.doi, "10.1103/gjpb-rhzd");
  assert.equal(metricAffine.year, 2026);
  assert.deepEqual(metricAffine.authors, ["Moustafa Ismail", "David Mattingly"]);
  assert.match(metricAffine.version, /2604\.08511v3/);
  for (const paper of papers.values()) {
    assert.match(read(paper.path).subarray(0, 5).toString("ascii"), /^%PDF-/);
    assert.ok(paper.pages > 0 && paper.authors.length > 0);
    assert.equal(new URL(paper.source).protocol, "https:");
    assert.ok(paper.topics.every((id) => topicIds.has(id)));
    for (const relation of paper.relationships) {
      const other = papers.get(relation.paperId);
      assert.ok(other && other.id !== paper.id);
      assert.ok(other.relationships.some((r) => r.paperId === paper.id && r.kind === relation.kind));
      assert.ok(["comparison", "co-topic"].includes(relation.kind));
      assert.ok(catalogPaths.has(relation.evidencePath));
      assert.ok(read(relation.evidencePath).toString("utf8").split(/\r?\n/)[relation.evidenceLine - 1]);
      if (relation.kind === "co-topic") assert.ok(paper.topics.some((t) => other.topics.includes(t)));
    }
  }
  assert.equal(catalog.papers.reduce((sum, p) => sum + p.relationships.length, 0), 34);
});

test("raw Markdown link overlays preserve URLs and expose offline counterparts", () => {
  for (const doc of catalog.docs) {
    const raw = read(doc.path).toString("utf8");
    const sources = new Set();
    for (const { source, target, kind, localTarget } of doc.links) {
      assert.ok(raw.includes(source), source);
      assert.ok(!sources.has(source));
      sources.add(source);
      if (kind === "local") assert.ok(catalogPaths.has(target.split(/[?#]/)[0]), target);
      else if (kind === "external") assert.equal(target, source);
      else if (kind === "anchor") assert.equal(target, source);
      else assert.equal(target, null);
      if (localTarget) assert.ok(catalogPaths.has(localTarget), localTarget);
    }
  }
  const readme = catalog.docs.find(({ id }) => id === "readme");
  const resultsLink = readme.links.find(({ source }) => source === "results/verification.txt");
  assert.equal(resultsLink?.target, "/workspace/results/verification.txt");
  const research = catalog.docs.find(({ id }) => id === "research");
  const offApp = research.links.find(({ source }) => source === "../literature_review_time_travel.md");
  assert.equal(offApp?.kind, "not-copied");
  const gapMatrix = catalog.docs.find(({ id }) => id === "gap_matrix");
  const doiLink = gapMatrix.links.find(({ source }) => source === "https://doi.org/10.1103/gjpb-rhzd");
  assert.equal(doiLink?.target, doiLink?.source);
  assert.match(doiLink?.localTarget, /\/papers\/28_Ismail/);
  const manifest = catalog.docs.find(({ id }) => id === "chronos_pdf_manifest");
  const pdfLink = manifest.links.find(({ source }) => source === fileName(catalog.papers[0]));
  assert.equal(pdfLink?.target, catalog.papers[0].path);
  const complexExternal = manifest.links.find(({ source }) => source.includes("0550-3213%2894%2990560-6"));
  assert.match(complexExternal?.localTarget, /\/papers\/20_Visser/);
});

test("Misner test-field probe bundles its original document and linked raw evidence", () => {
  const doc = catalog.docs.find(({ id }) => id === "misner_probe");
  const summary = catalog.results.find(({ id }) => id === "misner_probe_summary");
  const packet = catalog.results.find(({ id }) => id === "misner_probe_packet");
  assert.ok(doc && summary && packet);
  for (const target of [summary.path, packet.path, "/workspace/docs/MISNER_PHASE.md", "/workspace/docs/MISNER_SCALING.md"]) {
    assert.ok(doc.links.some((link) => link.kind === "local" && link.target === target), target);
  }
  const summaryData = JSON.parse(read(summary.path));
  assert.equal(typeof summaryData.geometry_source, "string");
  assert.ok(summaryData.packet_rows > 0);
  const lines = read(packet.path).toString("utf8").trimEnd().split(/\r?\n/);
  assert.match(lines[0], /^band,optical_elapsed,radius,/);
  assert.equal(lines.length - 1, summaryData.packet_rows);
});

test("physical route gates and Maeda v1.0 are verified source assets", () => {
  const doc = catalog.docs.find(({id}) => id === "physical_route_gates");
  const ring = catalog.results.find(({path}) => path === "/workspace/results/ring_core_gate.json");
  assert.ok(doc && ring);
  const result = JSON.parse(read("/workspace/results/ring_core_gate.json"));
  assert.equal(result.finite_ring_time_symmetric_tube.case_rows[1].nonnegative_density_excluded,true);
  assert.equal(result.finite_ring_time_symmetric_tube.case_rows.at(-1).nonnegative_density_excluded,false);
  assert.ok(doc.links.some(link=>link.target==="/workspace/results/mmp_static_gate.json"));
  const paper=catalog.papers.find(p=>p.doi==="10.5281/zenodo.23917339");
  assert.ok(paper);
  assert.equal(paper.yearKind,"preprint");
  assert.equal(paper.bytes,547190);
  assert.ok(doc.links.some(link=>link.target===paper.path));
  const replay = JSON.parse(read("/workspace/results/maeda_round_trip_replay.json"));
  assert.equal(replay.samples_in_window,604);
  assert.ok(0 < replay.min_B_reconstructed_samples && replay.min_B_reconstructed_samples < replay.static_round_trip_pi_plus_d);
  assert.match(read("/workspace/results/clock_ptb_reanalysis.txt").toString("utf8"),/3918\.114 \+\/- 2\.606/);
});

test("affine replay keeps distinct clock norms and traceable analytic bounds", () => {
  const doc=catalog.docs.find(d=>d.id==="driven_clock_gate");
  const d=JSON.parse(read("/workspace/results/abel_clearance.json"));
  assert.ok(doc?.links.some(l=>l.target==="/workspace/results/abel_clearance.json"));
  assert.equal(d.archive_cases.length,6);
  assert.equal(d.archive_cases.reduce((sum,row)=>sum+row.validated_archive_samples,0),3648);
  for(const row of d.archive_cases){
    assert.ok(row.min_mouth_lap < row.baseline_affine_lap);
    assert.ok(row.sample_min_exterior_affine_lap > row.baseline_affine_lap);
    assert.ok(row.prescribed_fixed_point.balance_residual < 1e-10);
  }
  assert.equal(d.bounds.find(x=>x.peak_negative_chiral_stress_cap_over_static===100).guaranteed_remaining_lap_fraction,0.1);
});

test("FKZ calculation keeps forward pulse and prescribed timing separate", () => {
  const doc = catalog.docs.find(({id}) => id === "fkz_finite_core");
  const result = catalog.results.find(({id}) => id === "fkz_finite_core");
  assert.ok(doc.links.some(({target}) => target === result.path));
  const data = JSON.parse(read(result.path));
  assert.equal(data.full_NEC_excluded_for_every_ultrastatic_matched_disk, true);
  assert.ok(data.prescribed_guide.interval_s < 0 && data.zero_period_control.interval_s > 0);
  assert.ok(data.unshifted_maxwell_cap.arrival_window_a_over_c[0] > 0);
  assert.match(data.status, /no physical source or earlier bit/);
});

test("sync is repeatable and check is read-only", () => {
  const before = read(catalogPath);
  const check = python([script, "--check"]);
  assert.equal(check.status, 0, check.stderr);
  assert.match(check.stdout, /29 PDFs, 17 docs, 26 results; 0 file\(s\) written/);
  assert.ok(before.equals(read(catalogPath)));
});

test("check rejects corrupt fixtures, keeps unexpected files, and rejects unverified source PDF", () => {
  const command = [
    "import runpy, sys, tempfile",
    "from pathlib import Path",
    "loaded=runpy.run_path(sys.argv[1])",
    "sync=loaded['sync']",
    "manifest_records=loaded['manifest_records']",
    "row=next(line for line in (Path(sys.argv[2])/'PAPER'/'CHRONOS_PDF_MANIFEST.md').read_text(encoding='utf-8-sig').splitlines() if line.startswith('| ['))",
    "pname=row.split('[')[1].split(']')[0]",
    "with tempfile.TemporaryDirectory(prefix='chronos-x-fixture-') as tmp:",
    "    base=Path(tmp).resolve()",
    "    sync.__globals__['APP']=base",
    "    output=base/'workspace'",
    "    stage={'results/fixture.json': b'{\"verified\":true}'}",
    "    assert sync(output, stage, False)==1",
    "    bad=output/'results'/'fixture.json'",
    "    bad.write_bytes(b'corrupt')",
    "    try: sync(output, stage, True)",
    "    except ValueError as e: assert 'stale' in str(e)",
    "    else: raise AssertionError('corruption passed check')",
    "    assert bad.read_bytes()==b'corrupt'",
    "    assert sync(output, stage, False)==1",
    "    (output/'unrelated.keep').write_bytes(b'preserve')",
    "    try: sync(output, stage, False)",
    "    except ValueError as e: assert 'unexpected' in str(e)",
    "    else: raise AssertionError('unexpected file passed check')",
    "    assert (output/'unrelated.keep').read_bytes()==b'preserve'",
    "    (base/pname).write_bytes(b'%PDF-1.4\\ninvalid\\n%%EOF\\n')",
    "    try: manifest_records(row, base, {})",
    "    except ValueError as e: assert 'SHA-256' in str(e)",
    "    else: raise AssertionError('unverified source PDF passed check')",
  ].join("\n");
  const result = python(["-c", command, script, sourceRoot]);
  assert.equal(result.status, 0, result.stderr);
});
