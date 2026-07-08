#!/usr/bin/env python3
"""
Interactive local GUI for EDU/immune_pipeline.py.

Run:
  conda run -n bv2026_msa python EDU/pipeline_gui.py --port 8765

Open:
  http://127.0.0.1:8765
"""

from __future__ import annotations

import argparse
import csv
import json
import mimetypes
import os
import queue
import re
import subprocess
import sys
import threading
import time
import uuid
from dataclasses import dataclass, field
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
from urllib.parse import parse_qs, urlparse

from immune_pipeline import parse_where_filters, row_matches_filters

WORKSPACE = Path(__file__).resolve().parents[1]
EDU_DIR = WORKSPACE / "EDU"
PIPELINE = EDU_DIR / "immune_pipeline.py"
RESULTS_DIR = EDU_DIR / "results" / "gui_jobs"
UPLOADS_DIR = EDU_DIR / "uploads"

STAGES = [
    "loading sequences",
    "deduplicating sequences",
    "annotating best reference hits with Biopython",
    "translating DNA to amino acids",
    "running MAFFT",
    "reading aligned FASTA",
    "building MST with dense Prim",
    "writing distance matrix",
    "drawing pictures",
]


@dataclass
class Job:
    job_id: str
    command: list[str]
    output_dir: Path
    prefix: str
    created_at: float = field(default_factory=time.time)
    started_at: float | None = None
    finished_at: float | None = None
    status: str = "queued"
    stage: str = "queued"
    progress: float = 0.0
    returncode: int | None = None
    logs: list[str] = field(default_factory=list)
    report: dict | None = None
    error: str | None = None


class JobStore:
    def __init__(self) -> None:
        self._lock = threading.Lock()
        self._jobs: dict[str, Job] = {}

    def add(self, job: Job) -> None:
        with self._lock:
            self._jobs[job.job_id] = job

    def get(self, job_id: str) -> Job | None:
        with self._lock:
            return self._jobs.get(job_id)

    def list(self) -> list[Job]:
        with self._lock:
            return sorted(self._jobs.values(), key=lambda job: job.created_at, reverse=True)

    def mutate(self, job_id: str, fn) -> None:
        with self._lock:
            job = self._jobs[job_id]
            fn(job)


JOB_STORE = JobStore()
JOB_QUEUE: queue.Queue[str] = queue.Queue()


def json_response(handler: BaseHTTPRequestHandler, payload: object, status: int = 200) -> None:
    body = json.dumps(payload, ensure_ascii=False).encode("utf-8")
    handler.send_response(status)
    handler.send_header("Content-Type", "application/json; charset=utf-8")
    handler.send_header("Content-Length", str(len(body)))
    handler.end_headers()
    handler.wfile.write(body)


def text_response(handler: BaseHTTPRequestHandler, payload: str, status: int = 200, content_type: str = "text/plain") -> None:
    body = payload.encode("utf-8")
    handler.send_response(status)
    handler.send_header("Content-Type", f"{content_type}; charset=utf-8")
    handler.send_header("Content-Length", str(len(body)))
    handler.end_headers()
    handler.wfile.write(body)


def read_json(handler: BaseHTTPRequestHandler) -> dict:
    length = int(handler.headers.get("Content-Length", "0"))
    body = handler.rfile.read(length)
    if not body:
        return {}
    return json.loads(body.decode("utf-8"))


def safe_path(raw_path: str) -> Path:
    path = Path(raw_path).expanduser()
    if not path.is_absolute():
        path = WORKSPACE / path
    resolved = path.resolve()
    # Scoped to the EDU sandbox (data/results/uploads all live under here),
    # not the whole repository checkout, to keep the file-read surface tight.
    allowed_roots = [EDU_DIR.resolve()]
    if not any(resolved == root or root in resolved.parents for root in allowed_roots):
        raise ValueError(f"Path is outside the EDU sandbox: {raw_path}")
    return resolved


def infer_kind(path: Path) -> str:
    suffix = path.suffix.lower()
    if suffix in {".tsv", ".csv"}:
        return "tsv"
    return "fasta"


def inspect_fasta(path: Path) -> dict:
    count = 0
    lengths: list[int] = []
    header: str | None = None
    chunks: list[str] = []

    def flush() -> None:
        nonlocal count, header, chunks
        if header is None:
            return
        seq = re.sub(r"\s+", "", "".join(chunks))
        count += 1
        lengths.append(len(seq.replace("-", "")))
        header = None
        chunks = []

    with path.open() as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                flush()
                header = line[1:]
            else:
                chunks.append(line)
    flush()

    return {
        "kind": "fasta",
        "path": str(path),
        "records": count,
        "matched_records": count,
        "min_length": min(lengths) if lengths else 0,
        "max_length": max(lengths) if lengths else 0,
        "mean_length": round(sum(lengths) / len(lengths), 2) if lengths else 0,
    }


def inspect_tsv(
    path: Path,
    filters: list[tuple[str, str]] | None = None,
    productive_only: bool = False,
    limit: int | None = None,
) -> dict:
    filters = filters or []
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        columns = reader.fieldnames or []
        rows = 0
        matched = 0
        locus_counts: dict[str, int] = {}
        for row in reader:
            rows += 1
            locus = row.get("locus")
            if locus:
                locus_counts[locus] = locus_counts.get(locus, 0) + 1
            if productive_only and str(row.get("productive", "")).lower() != "true":
                continue
            if filters and not row_matches_filters(row, filters):
                continue
            matched += 1
    matched_records = min(matched, limit) if limit is not None else matched
    return {
        "kind": "tsv",
        "path": str(path),
        "records": rows,
        "matched_records": matched_records,
        "columns": columns,
        "locus_counts": locus_counts,
    }


def inspect_input(path: Path, kind: str | None = None, tsv_options: dict | None = None) -> dict:
    actual_kind = kind or infer_kind(path)
    if actual_kind == "tsv":
        opts = tsv_options or {}
        filters = parse_where_filters([item for item in opts.get("where", []) if item])
        return inspect_tsv(
            path,
            filters=filters,
            productive_only=bool(opts.get("productiveOnly")),
            limit=opts.get("limit"),
        )
    return inspect_fasta(path)


def clean_prefix(value: str) -> str:
    value = re.sub(r"[^A-Za-z0-9_.-]+", "_", value.strip())
    return value.strip("_") or "analysis"


def optimized_settings(info: dict, requested: dict) -> dict:
    records_value = info.get("matched_records")
    if records_value is None:
        records_value = info.get("records")
    if records_value is None:
        records_value = requested.get("limit")
    records = int(records_value) if records_value is not None else 0
    settings = dict(requested)
    if settings.get("mafftMode") == "optimized":
        if records and records <= 120:
            settings["mafftMode"] = "globalpair"
        elif records and records > 800:
            settings["mafftMode"] = "fast"
        else:
            settings["mafftMode"] = "auto"
    if settings.get("matrixMax") in {None, ""}:
        settings["matrixMax"] = 300 if records <= 300 else 0
    if settings.get("pics") == "auto":
        settings["pics"] = records <= 500
    return settings


def build_pipeline_command(config: dict, info: dict) -> tuple[list[str], Path, str]:
    input_path = safe_path(config["inputPath"])
    kind = config.get("inputKind") or infer_kind(input_path)
    settings = optimized_settings(info, config)
    prefix = clean_prefix(settings.get("prefix") or input_path.stem)
    job_slug = f"{prefix}_{time.strftime('%Y%m%d_%H%M%S')}_{uuid.uuid4().hex[:8]}"
    output_dir = RESULTS_DIR / job_slug

    command = [
        sys.executable,
        str(PIPELINE),
        "--output-dir",
        str(output_dir),
        "--prefix",
        prefix,
        "--alphabet",
        settings.get("alphabet", "auto"),
        "--mafft-mode",
        settings.get("mafftMode", "auto"),
        "--gap-policy",
        settings.get("gapPolicy", "count"),
        "--matrix-max",
        str(settings.get("matrixMax", 300)),
        "--pics-max",
        str(settings.get("picsMax", 500)),
        "--conda-env",
        "",
    ]

    if kind == "tsv":
        command.extend(["--input-tsv", str(input_path)])
        command.extend(["--tsv-sequence-column", settings.get("tsvSequenceColumn", "sequence_vdj")])
        command.extend(["--tsv-id-column", settings.get("tsvIdColumn", "sequence_id")])
        for item in settings.get("where", []):
            if item:
                command.extend(["--where", item])
        if settings.get("productiveOnly"):
            command.append("--productive-only")
        if settings.get("limit"):
            command.extend(["--limit", str(int(settings["limit"]))])
    else:
        command.extend(["--input-fasta", str(input_path)])

    if not settings.get("dedup", True):
        command.append("--no-dedup")
    if settings.get("translate"):
        command.append("--translate")
        command.extend(["--frame", str(int(settings.get("frame", 0)))])
    if settings.get("normalizeDistances"):
        command.append("--normalize-distances")
    if settings.get("referenceFasta"):
        reference_path = safe_path(settings["referenceFasta"])
        command.extend(["--reference-fasta", str(reference_path)])
        command.extend(["--reference-mode", settings.get("referenceMode", "local")])
    if settings.get("threads"):
        command.extend(["--threads", str(int(settings["threads"]))])
    if settings.get("pics") is True:
        command.append("--pics")

    return command, output_dir, prefix


MAFFT_STAGE_INDEX = STAGES.index("running MAFFT")
MST_STAGE_INDEX = STAGES.index("building MST with dense Prim")


def update_progress_from_line(job: Job, line: str) -> None:
    mafft_match = re.search(r"\[progress\]\s+mafft\s+(\d+)/(\d+)\s+\(([\d.]+)%\)", line)
    if mafft_match:
        done = int(mafft_match.group(1))
        total = max(1, int(mafft_match.group(2)))
        local = done / total
        job.stage = f"aligning (MAFFT {done}/{total})"
        # Keep sub-progress inside the MAFFT stage band [idx/N, (idx+1)/N).
        job.progress = max(job.progress, (MAFFT_STAGE_INDEX / len(STAGES)) + local * (1 / len(STAGES)))
        return

    progress_match = re.search(r"\[progress\]\s+mst\s+(\d+)/(\d+)\s+\(([\d.]+)%\)", line)
    if progress_match:
        done = int(progress_match.group(1))
        total = max(1, int(progress_match.group(2)))
        local = done / total
        job.stage = f"building MST ({done}/{total})"
        job.progress = max(job.progress, (MST_STAGE_INDEX / len(STAGES)) + local * (1 / len(STAGES)))
        return

    if not line.startswith("[pipeline]"):
        return
    lowered = line.lower()
    for index, stage_name in enumerate(STAGES):
        if stage_name.lower() in lowered:
            job.stage = stage_name
            # index/len(STAGES) marks "N stages fully done, this one just
            # started" so it lines up with the MST sub-progress base below
            # instead of jumping straight to this stage's own completion
            # fraction (which used to freeze the bar for the whole MST step).
            job.progress = max(job.progress, index / len(STAGES))
            return


def worker_loop() -> None:
    while True:
        job_id = JOB_QUEUE.get()
        job = JOB_STORE.get(job_id)
        if job is None:
            continue

        def start(j: Job) -> None:
            j.status = "running"
            j.started_at = time.time()
            j.stage = "starting"
            j.progress = 0.02
            j.logs.append("$ " + " ".join(j.command))

        JOB_STORE.mutate(job_id, start)
        env = os.environ.copy()
        env["PYTHONUNBUFFERED"] = "1"

        try:
            process = subprocess.Popen(
                job.command,
                cwd=str(WORKSPACE),
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1,
                env=env,
            )
            assert process.stdout is not None
            for raw_line in process.stdout:
                line = raw_line.rstrip()

                def append_line(j: Job) -> None:
                    j.logs.append(line)
                    if len(j.logs) > 800:
                        j.logs = j.logs[-800:]
                    update_progress_from_line(j, line)

                JOB_STORE.mutate(job_id, append_line)

            returncode = process.wait()
            report_path = job.output_dir / f"{job.prefix}.00_report.json"

            def finish(j: Job) -> None:
                j.returncode = returncode
                j.finished_at = time.time()
                if returncode == 0:
                    j.status = "done"
                    j.stage = "complete"
                    j.progress = 1.0
                    if report_path.exists():
                        j.report = json.loads(report_path.read_text())
                else:
                    j.status = "failed"
                    j.stage = "failed"
                    j.error = f"Pipeline exited with code {returncode}"

            JOB_STORE.mutate(job_id, finish)
        except Exception as exc:
            def fail(j: Job) -> None:
                j.status = "failed"
                j.finished_at = time.time()
                j.stage = "failed"
                j.error = str(exc)
                j.logs.append(f"ERROR: {exc}")

            JOB_STORE.mutate(job_id, fail)


def job_payload(job: Job) -> dict:
    return {
        "job_id": job.job_id,
        "status": job.status,
        "stage": job.stage,
        "progress": job.progress,
        "created_at": job.created_at,
        "started_at": job.started_at,
        "finished_at": job.finished_at,
        "returncode": job.returncode,
        "logs": job.logs[-160:],
        "report": job.report,
        "error": job.error,
        "output_dir": str(job.output_dir),
        "prefix": job.prefix,
    }


HTML = r"""<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8" />
  <meta name="viewport" content="width=device-width, initial-scale=1" />
  <title>Immune Pipeline</title>
  <script src="https://unpkg.com/lucide@latest/dist/umd/lucide.min.js"></script>
  <script src="https://cdn.jsdelivr.net/npm/three@0.160.1/build/three.min.js"></script>
  <link rel="preconnect" href="https://fonts.googleapis.com" />
  <link rel="preconnect" href="https://fonts.gstatic.com" crossorigin />
  <link href="https://fonts.googleapis.com/css2?family=Manrope:wght@400;600;700;800&display=swap" rel="stylesheet" />
  <style>
    :root {
      /* Design tokens adapted from EDU/ozon.design.example (Ozon
         Farmatsevtika corporate site): brand palette, radii, shadows. */
      --bg: #eef1f6;
      --panel: #ffffff;
      --panel-2: #f4f7fb;
      --line: #e2e6ee;
      --line-strong: #d3d9e4;
      --text: #1d232c;
      --muted: #737a86;
      --muted-2: #9aa1ad;

      --brand-500: #00add9;
      --brand-300: #54c8e6;
      --brand-600: #017ea7;
      --primary-500: #018ab8;
      --primary-50: #e6f3f8;
      --secondary-600: #024c74;
      --secondary-700: #013c5a;
      --secondary-800: #012e46;

      --green: #2f9e5b;
      --green-50: #e7f6ec;
      --red: #d62b3a;
      --red-50: #fdeced;
      --amber: #e08606;
      --amber-50: #fdf1e0;

      --graph-1: #122c82; --graph-2: #e1ba24; --graph-3: #8b56ce; --graph-4: #208cae;
      --graph-5: #f98f15; --graph-6: #2e7657; --graph-7: #c24d99; --graph-8: #fb9385;
      --graph-9: #0aa2e3; --graph-10: #3a2457;

      --radius-s: 8px;
      --radius-m: 12px;
      --radius-l: 16px;
      --radius-pill: 500px;
      --shadow: 0 1px 2px rgba(18,28,45,.06), 0 8px 24px rgba(18,28,45,.06);
      --shadow-sm: 0 1px 2px rgba(18,28,45,.08);
      --rail-w: 62px;
    }
    * { box-sizing: border-box; }
    html, body { height: 100%; }
    body {
      margin: 0;
      font-family: Manrope, "SF Pro Display", ui-sans-serif, system-ui, -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif;
      background: var(--bg);
      color: var(--text);
      font-size: 13px;
      -webkit-font-smoothing: antialiased;
    }
    button, input, select { font: inherit; }
    ::-webkit-scrollbar { width: 10px; height: 10px; }
    ::-webkit-scrollbar-thumb { background: #c7cedb; border-radius: 8px; border: 2px solid transparent; background-clip: content-box; }
    ::-webkit-scrollbar-thumb:hover { background: #aab3c4; background-clip: content-box; }

    /* ---- App shell -------------------------------------------------- */
    .app { display: flex; height: 100vh; overflow: hidden; }

    .rail {
      width: var(--rail-w);
      flex: none;
      background: linear-gradient(180deg, var(--secondary-700), var(--secondary-800));
      display: flex;
      flex-direction: column;
      align-items: center;
      padding: 12px 0 10px;
      gap: 4px;
      z-index: 20;
    }
    .rail-logo {
      width: 40px; height: 40px;
      display: flex; align-items: center; justify-content: center;
      background: rgba(255,255,255,.10);
      border-radius: 11px;
      margin-bottom: 12px;
    }
    .rail-logo img, .rail-logo svg { width: 26px; height: 26px; display: block; }
    .rail-btn {
      position: relative;
      width: 44px; height: 44px;
      display: flex; align-items: center; justify-content: center;
      border: 0; background: transparent; cursor: pointer;
      color: rgba(255,255,255,.62);
      border-radius: 11px;
      transition: background .15s, color .15s;
    }
    .rail-btn svg { width: 20px; height: 20px; }
    .rail-btn:hover { background: rgba(255,255,255,.10); color: #fff; }
    .rail-btn.active { background: rgba(255,255,255,.16); color: #fff; }
    .rail-btn.active::before {
      content: ""; position: absolute; left: -12px; top: 10px; bottom: 10px;
      width: 3px; border-radius: 3px; background: var(--brand-500);
    }
    .rail-btn .tip {
      position: absolute; left: 54px; top: 50%; transform: translateY(-50%);
      background: var(--secondary-800); color: #fff; font-size: 12px; font-weight: 600;
      padding: 5px 9px; border-radius: 7px; white-space: nowrap;
      opacity: 0; pointer-events: none; transition: opacity .12s; box-shadow: var(--shadow);
    }
    .rail-btn:hover .tip { opacity: 1; }
    .rail-spacer { flex: 1; }

    .workspace { flex: 1; min-width: 0; display: flex; flex-direction: column; }

    /* ---- Topbar ----------------------------------------------------- */
    .topbar {
      flex: none;
      background: var(--panel);
      border-bottom: 1px solid var(--line);
      padding: 10px 20px;
      display: flex; align-items: center; gap: 18px;
    }
    .topbar-title { display: flex; flex-direction: column; gap: 1px; min-width: 150px; }
    .topbar-title h1 { margin: 0; font-size: 16px; font-weight: 800; letter-spacing: -.01em; }
    .topbar-title .sub { font-size: 11px; color: var(--muted); }
    .topbar-metrics {
      display: flex; align-items: stretch; flex: 1;
      background: var(--panel-2);
      border: 1px solid var(--line);
      border-radius: var(--radius-m);
      box-shadow: var(--shadow-sm);
      overflow: hidden;
      margin-left: auto;
    }
    .topbar-metrics.is-hidden { display: none; }
    .mchip {
      display: flex; flex-direction: column; justify-content: center;
      padding: 6px 16px;
      border-right: 1px solid var(--line);
      min-width: 82px;
    }
    .mchip:last-child { border-right: 0; }
    .mchip small { display: block; font-size: 10px; color: var(--muted); line-height: 1.2; }
    .mchip strong { font-size: 15px; font-weight: 800; color: var(--secondary-700); }

    /* ---- Stepper strip (always visible under topbar) ---------------- */
    .stepper {
      flex: none;
      background: var(--panel);
      border-bottom: 1px solid var(--line);
      padding: 12px 20px 10px;
      display: flex; align-items: flex-start; overflow-x: auto;
    }
    .step { display: flex; flex-direction: column; align-items: center; flex: 1; min-width: 76px; position: relative; gap: 6px; }
    .step:not(:last-child)::after {
      content: ""; position: absolute; top: 13px; left: 56%; right: -44%; height: 2px; background: var(--line-strong); z-index: 0;
    }
    .step.done:not(:last-child)::after { background: var(--brand-500); }
    .step-circle {
      width: 26px; height: 26px; border-radius: 50%;
      display: flex; align-items: center; justify-content: center;
      font-size: 12px; font-weight: 700; background: var(--panel-2); color: var(--muted);
      border: 2px solid var(--line-strong); z-index: 1;
    }
    .step.done .step-circle { background: var(--brand-500); border-color: var(--brand-500); color: #fff; }
    .step.active .step-circle { background: #fff; border-color: var(--brand-500); color: var(--brand-600); box-shadow: 0 0 0 4px rgba(0,173,217,.16); }
    .step.error .step-circle { background: var(--red); border-color: var(--red); color: #fff; }
    .step-label { font-size: 10.5px; color: var(--muted); text-align: center; line-height: 1.2; max-width: 90px; }
    .step.active .step-label, .step.done .step-label { color: var(--text); font-weight: 600; }
    .progress-mini { flex: none; padding: 6px 20px 0; background: var(--panel); border-bottom: 1px solid var(--line); }
    .progress-mini .row2 { display: flex; justify-content: space-between; font-size: 11px; color: var(--muted); margin-bottom: 5px; }
    .bar { height: 6px; border-radius: var(--radius-pill); background: #e3e8f0; overflow: hidden; }
    .bar span { display: block; height: 100%; width: 0%; background: linear-gradient(90deg, var(--primary-500), var(--brand-500)); transition: width .35s ease; }

    /* ---- Viewport / views ------------------------------------------ */
    .viewport { flex: 1; min-height: 0; overflow: auto; padding: 18px 20px; }
    .view { display: none; height: 100%; }
    .view.active { display: block; }
    .view.fill { display: none; }
    .view.fill.active { display: flex; flex-direction: column; }

    .panel {
      background: var(--panel);
      border: 1px solid var(--line);
      border-radius: var(--radius-l);
      box-shadow: var(--shadow-sm);
      overflow: hidden;
    }
    .panel-head {
      display: flex; align-items: center; justify-content: space-between; gap: 12px; flex-wrap: wrap;
      padding: 11px 16px; border-bottom: 1px solid var(--line); background: var(--panel-2);
    }
    .panel-head .title { display: flex; align-items: center; gap: 8px; font-size: 13px; font-weight: 700; color: var(--secondary-700); }
    .panel-head .title i { width: 16px; height: 16px; }
    .panel-tools { display: flex; align-items: center; gap: 8px; flex-wrap: wrap; font-size: 12px; color: var(--muted); }
    .chip {
      display: inline-flex; align-items: center; gap: 6px; padding: 3px 10px; border-radius: var(--radius-pill);
      background: var(--primary-50); color: var(--brand-600); font-size: 11px; font-weight: 700;
    }
    .icon-btn {
      width: 28px; height: 28px; display: inline-flex; align-items: center; justify-content: center;
      border: 1px solid var(--line); border-radius: var(--radius-s); background: #fff; color: var(--secondary-700); cursor: pointer;
    }
    .icon-btn:hover { background: var(--primary-50); border-color: var(--brand-300); }

    /* ---- Forms / Run view ------------------------------------------ */
    label { display: block; color: var(--muted); font-size: 11px; font-weight: 600; margin: 12px 0 6px; }
    input[type="text"], input[type="number"], select {
      width: 100%; min-height: 38px; border: 1px solid var(--line-strong); background: #fff;
      border-radius: var(--radius-s); padding: 9px 11px; color: var(--text); outline: none;
    }
    input:focus, select:focus { border-color: var(--brand-500); box-shadow: 0 0 0 3px rgba(0,173,217,.15); }
    .row { display: grid; grid-template-columns: 1fr 1fr; gap: 12px; }
    .check-row { display: flex; gap: 16px; flex-wrap: wrap; margin-top: 12px; }
    .check-row label { margin: 0; color: var(--text); display: inline-flex; align-items: center; gap: 7px; font-weight: 600; font-size: 12px; }
    .actions { display: flex; gap: 10px; margin-top: 6px; }
    .btn {
      min-height: 40px; display: inline-flex; align-items: center; justify-content: center; gap: 8px;
      border: 1px solid var(--line-strong); border-radius: var(--radius-pill); padding: 9px 18px;
      background: #fff; color: var(--secondary-700); cursor: pointer; font-weight: 700;
      transition: background .15s, border-color .15s, color .15s;
    }
    .btn i { width: 16px; height: 16px; }
    .btn:hover { background: var(--primary-50); border-color: var(--primary-50); }
    .btn.primary { background: var(--brand-500); border-color: var(--brand-500); color: #fff; }
    .btn.primary:hover { background: var(--brand-300); border-color: var(--brand-300); }
    .btn.primary:active { background: var(--brand-600); border-color: var(--brand-600); }
    .btn.block { flex: 1; }
    .btn:disabled { opacity: .55; cursor: not-allowed; }

    .config-grid { display: grid; grid-template-columns: repeat(auto-fill, minmax(300px, 1fr)); gap: 16px; align-items: start; }
    .card {
      background: var(--panel); border: 1px solid var(--line); border-radius: var(--radius-l);
      box-shadow: var(--shadow-sm); padding: 16px 18px;
    }
    .card > h3 {
      display: flex; align-items: center; gap: 8px; margin: 0 0 4px; font-size: 12px; font-weight: 800;
      text-transform: uppercase; letter-spacing: .05em; color: var(--secondary-600);
    }
    .card > h3 i { width: 15px; height: 15px; }
    .card.span-2 { grid-column: 1 / -1; }
    .run-actions { display: flex; gap: 10px; align-items: center; }
    .drop {
      border: 1.5px dashed var(--line-strong); border-radius: var(--radius-s); padding: 18px;
      background: var(--panel-2); color: var(--muted); text-align: center; cursor: pointer; font-weight: 600;
    }
    .drop.drag { border-color: var(--brand-500); background: var(--primary-50); color: var(--brand-600); }
    .mini { color: var(--muted); font-size: 12px; line-height: 1.5; }

    /* ---- Alignment viewer ------------------------------------------ */
    .aln-wrap { position: relative; flex: 1; min-height: 260px; background: #fff; }
    .aln-canvas { position: absolute; inset: 0; display: block; }
    .aln-scroll { position: absolute; inset: 0; overflow: auto; }
    .aln-spacer { width: 1px; height: 1px; }
    .aln-empty { display: flex; align-items: center; justify-content: center; height: 100%; color: var(--muted); font-size: 13px; }

    /* ---- Network / scene ------------------------------------------- */
    .net-grid { display: grid; grid-template-columns: minmax(0, 1.4fr) minmax(300px, 1fr); gap: 16px; flex: 1; min-height: 0; }
    .scene {
      position: relative; min-height: 320px; background: #0b1020; border: 1px solid #16233a;
      border-radius: var(--radius-l); overflow: hidden; box-shadow: var(--shadow-sm);
    }
    #graph3d { width: 100%; height: 100%; min-height: 320px; display: block; }
    .scene-toolbar { position: absolute; top: 12px; left: 12px; right: 12px; display: flex; justify-content: space-between; gap: 8px; pointer-events: none; }
    .scene-toolbar .badge {
      pointer-events: auto; background: rgba(15,23,42,.78); color: #dbeafe;
      border: 1px solid rgba(148,163,184,.38); border-radius: 7px; padding: 6px 9px; font-size: 12px; font-weight: 600;
    }

    /* ---- Result canvas host ---------------------------------------- */
    .canvas-host { flex: 1; min-height: 0; display: flex; flex-direction: column; }
    .tab-canvas-wrap { position: relative; width: 100%; flex: 1; min-height: 240px; }
    .tab-canvas-wrap canvas { display: block; }
    .tab-caption { height: 24px; display: flex; align-items: center; font-size: 11px; color: var(--muted); padding: 0 4px; }
    .result-image { width: 100%; max-height: 78vh; object-fit: contain; background: #fff; border: 1px solid var(--line); border-radius: var(--radius-s); }
    .note-box {
      background: var(--primary-50); border: 1px solid var(--brand-300); border-radius: var(--radius-s);
      padding: 14px 16px; color: var(--secondary-700); font-size: 13px; line-height: 1.5;
    }
    .note-box b { color: var(--brand-600); }

    pre { margin: 0; white-space: pre-wrap; word-break: break-word; font-family: ui-monospace, SFMono-Regular, Menlo, Monaco, Consolas, monospace; font-size: 12px; line-height: 1.5; }
    .report-json { background: var(--panel-2); border: 1px solid var(--line); border-radius: var(--radius-s); padding: 14px; overflow: auto; }

    table { width: 100%; border-collapse: collapse; font-size: 12px; }
    th, td { border-bottom: 1px solid var(--line); padding: 8px 10px; text-align: left; vertical-align: top; white-space: nowrap; }
    th { position: sticky; top: 0; background: var(--panel-2); z-index: 1; font-weight: 700; color: var(--secondary-700); }
    tbody tr:hover { background: var(--panel-2); }
    h3.tbl-title { margin: 4px 0 8px; font-size: 13px; color: var(--secondary-700); }
    .table-wrap { border: 1px solid var(--line); border-radius: var(--radius-s); overflow: auto; margin-bottom: 16px; max-height: 42vh; }

    /* ---- Log -------------------------------------------------------- */
    .log { background: var(--secondary-800); color: #cdeee2; border-radius: var(--radius-s); overflow: auto; padding: 12px 14px; border: 1px solid var(--secondary-600); }
    .log pre { color: inherit; }

    /* ---- Jobs list -------------------------------------------------- */
    .jobs-list { display: flex; flex-direction: column; gap: 10px; }
    .job-row {
      display: grid; grid-template-columns: 12px 1fr auto auto; align-items: center; gap: 14px;
      background: var(--panel); border: 1px solid var(--line); border-radius: var(--radius-m); padding: 12px 16px;
      box-shadow: var(--shadow-sm); cursor: pointer; transition: border-color .15s, box-shadow .15s;
    }
    .job-row:hover { border-color: var(--brand-300); box-shadow: var(--shadow); }
    .job-dot { width: 10px; height: 10px; border-radius: 50%; }
    .job-dot.done { background: var(--green); } .job-dot.failed { background: var(--red); }
    .job-dot.running { background: var(--brand-500); } .job-dot.queued { background: var(--muted-2); }
    .job-name { font-weight: 700; font-size: 13px; }
    .job-meta { font-size: 11px; color: var(--muted); }
    .job-badge { font-size: 11px; font-weight: 700; padding: 3px 10px; border-radius: var(--radius-pill); }
    .job-badge.done { background: var(--green-50); color: var(--green); }
    .job-badge.failed { background: var(--red-50); color: var(--red); }
    .job-badge.running { background: var(--primary-50); color: var(--brand-600); }
    .job-badge.queued { background: var(--panel-2); color: var(--muted); }

    .empty-state { display: flex; flex-direction: column; align-items: center; justify-content: center; height: 100%; color: var(--muted); gap: 10px; text-align: center; }
    .empty-state i { width: 34px; height: 34px; color: var(--muted-2); }

    @media (max-width: 900px) {
      .net-grid { grid-template-columns: 1fr; }
    }
  </style>
</head>
<body>
  <div class="app">
    <nav class="rail">
      <div class="rail-logo">
        <svg class="brand-logo" viewBox="0 0 120 120" xmlns="http://www.w3.org/2000/svg" width="28" height="28">
          <g stroke="#7fd3e6" opacity="0.15" stroke-width="1.5" stroke-linecap="round">
            <line x1="42" y1="24" x2="78" y2="24" />
            <line x1="30" y1="36" x2="90" y2="36" />
            <line x1="42" y1="48" x2="78" y2="48" />
            <line x1="42" y1="72" x2="78" y2="72" />
            <line x1="30" y1="84" x2="90" y2="84" />
            <line x1="42" y1="96" x2="78" y2="96" />
          </g>
          <g fill="#7fd3e6">
            <circle cx="20" cy="36" r="2" opacity="0.4" />
            <circle cx="12" cy="36" r="1" fill="#00add9" opacity="0.8" />
            <circle cx="22" cy="26" r="1.5" opacity="0.3" />
            <circle cx="22" cy="46" r="1.5" opacity="0.3" />
            <circle cx="16" cy="84" r="2" opacity="0.4" />
            <circle cx="24" cy="76" r="1.5" opacity="0.2" />
            <circle cx="24" cy="92" r="1.5" fill="#018ab8" opacity="0.5" />
            <circle cx="18" cy="60" r="1" opacity="0.15" />
            <circle cx="100" cy="36" r="1.5" opacity="0.3" />
            <circle cx="108" cy="36" r="1" fill="#018ab8" opacity="0.6" />
            <circle cx="96" cy="26" r="1.5" opacity="0.4" />
            <circle cx="96" cy="46" r="2" fill="#54c8e6" opacity="0.5" />
            <circle cx="100" cy="84" r="2" opacity="0.4" />
            <circle cx="108" cy="84" r="1.5" fill="#54c8e6" opacity="0.7" />
            <circle cx="96" cy="76" r="1.5" opacity="0.2" />
            <circle cx="96" cy="92" r="1.5" opacity="0.4" />
            <circle cx="102" cy="60" r="1" opacity="0.15" />
          </g>
          <g fill="#7fd3e6" opacity="0.35">
            <circle cx="78" cy="24" r="2.5" />
            <circle cx="90" cy="36" r="2" />
            <circle cx="78" cy="48" r="2.5" />
            <circle cx="42" cy="72" r="2.5" />
            <circle cx="30" cy="84" r="2" />
            <circle cx="42" cy="96" r="2.5" />
          </g>
          <g fill="#7fd3e6">
            <circle cx="60" cy="12" r="3.5" fill="#018ab8" />
            <circle cx="42" cy="24" r="4.5" />
            <circle cx="30" cy="36" r="5.5" />
            <circle cx="42" cy="48" r="4.5" fill="#00add9" />
            <circle cx="60" cy="60" r="4" />
            <circle cx="78" cy="72" r="4.5" fill="#54c8e6" />
            <circle cx="90" cy="84" r="5.5" fill="#54c8e6" />
            <circle cx="78" cy="96" r="4.5" fill="#54c8e6" />
            <circle cx="60" cy="108" r="3.5" fill="#018ab8" />
          </g>
        </svg>
      </div>
      <button class="rail-btn active" data-view="run"><i data-lucide="play"></i><span class="tip">Analyze</span></button>
      <button class="rail-btn" data-view="alignment"><i data-lucide="align-left"></i><span class="tip">Alignment</span></button>
      <button class="rail-btn" data-view="network"><i data-lucide="git-fork"></i><span class="tip">Network (MST)</span></button>
      <button class="rail-btn" data-view="heatmap"><i data-lucide="grid-3x3"></i><span class="tip">Heatmap</span></button>
      <button class="rail-btn" data-view="composition"><i data-lucide="bar-chart-3"></i><span class="tip">Composition</span></button>
      <button class="rail-btn" data-view="tables"><i data-lucide="table"></i><span class="tip">Tables</span></button>
      <button class="rail-btn" data-view="report"><i data-lucide="file-text"></i><span class="tip">Report</span></button>
      <button class="rail-btn" data-view="jobs"><i data-lucide="history"></i><span class="tip">Jobs</span></button>
      <div class="rail-spacer"></div>
    </nav>

    <div class="workspace">
      <div class="topbar">
        <div class="topbar-title">
          <h1 id="viewTitle">Analyze</h1>
          <span class="sub" id="viewSub">Immune-receptor similarity pipeline</span>
        </div>
        <div class="topbar-metrics" id="topbarMetrics">
          <div class="mchip"><small>Input</small><strong id="mInput">–</strong></div>
          <div class="mchip"><small>After prep</small><strong id="mPrep">–</strong></div>
          <div class="mchip"><small>Aligned</small><strong id="mAligned">–</strong></div>
          <div class="mchip"><small>MST edges</small><strong id="mEdges">–</strong></div>
          <div class="mchip"><small>Total dist</small><strong id="mDistance">–</strong></div>
        </div>
      </div>

      <div class="stepper" id="stepper"></div>
      <div class="progress-mini">
        <div class="row2"><span id="stageText">idle</span><span id="percentText">0%</span></div>
        <div class="bar"><span id="progressBar"></span></div>
      </div>

      <div class="viewport">
        <!-- RUN / ANALYZE -->
        <section class="view active" data-view="run">
          <div class="config-grid">
            <div class="card">
              <h3><i data-lucide="database"></i> Input</h3>
              <div class="drop" id="dropZone">
                <input id="fileInput" type="file" hidden />
                <span id="dropText">Upload or drop FASTA / TSV</span>
              </div>
              <label>File path</label>
              <input id="inputPath" type="text" value="EDU/data/IMGT_V-QUEST_reference_directory/Bos_taurus/IG/IGHD.fasta" />
              <div class="row">
                <div><label>Type</label>
                  <select id="inputKind"><option value="auto">Auto</option><option value="fasta">FASTA</option><option value="tsv">TSV</option></select>
                </div>
                <div><label>Alphabet</label>
                  <select id="alphabet"><option value="auto">Auto</option><option value="dna">DNA</option><option value="aa">Protein</option></select>
                </div>
              </div>
              <div class="actions" style="margin-top:16px">
                <button class="btn block" id="inspectBtn"><i data-lucide="scan-search"></i>Inspect</button>
                <button class="btn primary block" id="runBtn"><i data-lucide="play"></i>Run pipeline</button>
              </div>
            </div>

            <div class="card">
              <h3><i data-lucide="sliders-horizontal"></i> Pipeline</h3>
              <label>Preset</label>
              <select id="preset"><option value="optimized">Optimized</option><option value="global">Strict global</option><option value="repertoire">Repertoire scale</option></select>
              <label>MAFFT strategy</label>
              <select id="mafftMode"><option value="optimized">Optimized</option><option value="auto">Auto</option><option value="globalpair">Global pair</option><option value="localpair">Local pair</option><option value="fast">Fast</option></select>
              <label>Gap policy</label>
              <select id="gapPolicy"><option value="count">Count gaps</option><option value="ignore-pairwise">Ignore pairwise gaps</option><option value="ignore-double-gap">Ignore double gaps</option></select>
              <div class="row">
                <div><label>Limit</label><input id="limit" type="number" min="0" placeholder="none" /></div>
                <div><label>Threads</label><input id="threads" type="number" min="1" placeholder="auto" /></div>
              </div>
              <div class="check-row">
                <label><input id="dedup" type="checkbox" checked /> Dedup</label>
                <label><input id="translate" type="checkbox" /> Translate</label>
                <label><input id="normalizeDistances" type="checkbox" /> Normalize</label>
                <label><input id="pics" type="checkbox" checked /> Pics</label>
              </div>
            </div>

            <div class="card">
              <h3><i data-lucide="table-properties"></i> TSV options</h3>
              <div class="row">
                <div><label>Sequence column</label><input id="tsvSequenceColumn" type="text" value="sequence_vdj" /></div>
                <div><label>ID column</label><input id="tsvIdColumn" type="text" value="sequence_id" /></div>
              </div>
              <label>Filters</label>
              <input id="where" type="text" placeholder="locus=IGH,subject_id=subject1" />
              <div class="check-row"><label><input id="productiveOnly" type="checkbox" /> Productive only</label></div>
            </div>

            <div class="card">
              <h3><i data-lucide="badge-check"></i> Reference (optional)</h3>
              <label>Reference FASTA</label>
              <input id="referenceFasta" type="text" placeholder="optional IMGT FASTA" />
              <label>Mode</label>
              <select id="referenceMode"><option value="local">Local</option><option value="global">Global</option></select>
              <label>Inspect</label>
              <pre id="inspectBox" class="mini">No input inspected yet.</pre>
            </div>

            <div class="card span-2">
              <h3><i data-lucide="terminal"></i> Run log</h3>
              <div class="log" style="max-height:300px"><pre id="logBox"></pre></div>
            </div>
          </div>
        </section>

        <!-- ALIGNMENT -->
        <section class="view fill" data-view="alignment">
          <div class="panel" style="flex:1; display:flex; flex-direction:column;">
            <div class="panel-head">
              <span class="title"><i data-lucide="align-left"></i> Alignment</span>
              <div class="panel-tools">
                <span class="chip" id="alnMode">—</span>
                <span id="alnInfo">no alignment yet</span>
                <button class="icon-btn" id="alnZoomOut" title="Zoom out">−</button>
                <button class="icon-btn" id="alnZoomIn" title="Zoom in">+</button>
              </div>
            </div>
            <div class="aln-wrap" id="alnWrap">
              <canvas class="aln-canvas" id="alnCanvas"></canvas>
              <div class="aln-scroll" id="alnScroll"><div class="aln-spacer" id="alnSpacer"></div></div>
              <div class="aln-empty" id="alnEmpty">Run the pipeline to see the colored residue alignment.</div>
            </div>
          </div>
        </section>

        <!-- NETWORK -->
        <section class="view fill" data-view="network">
          <div class="net-grid">
            <section class="scene">
              <canvas id="graph3d"></canvas>
              <div class="scene-toolbar">
                <span class="badge" id="sceneBadge">3D MST</span>
                <span class="badge" id="hoverBadge">drag to rotate</span>
              </div>
            </section>
            <div class="panel" style="display:flex; flex-direction:column;">
              <div class="panel-head"><span class="title"><i data-lucide="git-fork"></i> 2D radial MST</span></div>
              <div class="canvas-host" id="mst2dHost" style="padding:12px;"></div>
            </div>
          </div>
        </section>

        <!-- HEATMAP -->
        <section class="view fill" data-view="heatmap">
          <div class="panel" style="flex:1; display:flex; flex-direction:column;">
            <div class="panel-head"><span class="title"><i data-lucide="grid-3x3"></i> Pairwise distance heatmap</span></div>
            <div class="canvas-host" id="heatmapHost" style="padding:12px;"></div>
          </div>
        </section>

        <!-- COMPOSITION -->
        <section class="view fill" data-view="composition">
          <div class="panel" style="flex:1; display:flex; flex-direction:column;">
            <div class="panel-head"><span class="title"><i data-lucide="bar-chart-3"></i> Residue composition</span></div>
            <div class="canvas-host" id="compositionHost" style="padding:12px;"></div>
          </div>
        </section>

        <!-- TABLES -->
        <section class="view" data-view="tables">
          <div id="tablesHost"></div>
        </section>

        <!-- REPORT -->
        <section class="view" data-view="report">
          <div id="reportHost"></div>
        </section>

        <!-- JOBS -->
        <section class="view" data-view="jobs">
          <div id="jobsHost"></div>
        </section>
      </div>
    </div>
  </div>

  <script>
    lucide.createIcons();

    const state = {
      currentJob: null,
      timer: null,
      inspect: null,
      activeView: 'run',
      lastReport: null,
      graph: { nodes: [], edges: [] },
      three: null,
      aln: null
    };

    const VIEW_META = {
      run: { title: 'Analyze', sub: 'Configure and run the pipeline' },
      alignment: { title: 'Alignment', sub: 'Colored residue multiple alignment' },
      network: { title: 'Network (MST)', sub: 'Minimum spanning tree of aligned sequences' },
      heatmap: { title: 'Heatmap', sub: 'Pairwise distance matrix' },
      composition: { title: 'Composition', sub: 'Per-column residue distribution' },
      tables: { title: 'Tables', sub: 'MST edges and node statistics' },
      report: { title: 'Report', sub: 'Run parameters, stats and outputs' },
      jobs: { title: 'Jobs', sub: 'Run history' }
    };

    // Result metrics only make sense once a run has produced them; hide the
    // strip on screens that aren't about a specific run's numbers.
    const VIEWS_WITHOUT_METRICS = new Set(['run', 'jobs']);

    function showView(name) {
      state.activeView = name;
      document.querySelectorAll('.rail-btn').forEach(b => b.classList.toggle('active', b.dataset.view === name));
      document.querySelectorAll('.view').forEach(v => v.classList.toggle('active', v.dataset.view === name));
      const meta = VIEW_META[name] || { title: name, sub: '' };
      $('viewTitle').textContent = meta.title;
      $('viewSub').textContent = meta.sub;
      document.title = 'Immune Pipeline · ' + meta.title;
      $('topbarMetrics').classList.toggle('is-hidden', VIEWS_WITHOUT_METRICS.has(name));
      renderView(name);
    }

    function renderView(name) {
      const report = state.lastReport;
      if (name === 'alignment') { if (state.aln) drawAlignment(); }
      else if (name === 'network') { if (state.graph.nodes.length) renderMstTab($('mst2dHost')); }
      else if (name === 'heatmap') { report ? renderHeatmapTab($('heatmapHost')) : emptyHost('heatmapHost'); }
      else if (name === 'composition') { report ? renderCompositionTab($('compositionHost')) : emptyHost('compositionHost'); }
      else if (name === 'tables') { renderTablesView(); }
      else if (name === 'report') { renderReportView(); }
      else if (name === 'jobs') { loadJobs(); }
    }

    function emptyHost(id, msg) {
      $(id).innerHTML = `<div class="empty-state"><i data-lucide="inbox"></i><div>${msg || 'Run the pipeline to see this view.'}</div></div>`;
      lucide.createIcons();
    }

    const $ = (id) => document.getElementById(id);

    function setPreset(name) {
      if (name === 'global') {
        $('mafftMode').value = 'globalpair';
        $('gapPolicy').value = 'count';
        $('pics').checked = true;
      } else if (name === 'repertoire') {
        $('mafftMode').value = 'fast';
        $('gapPolicy').value = 'ignore-pairwise';
        $('limit').value = $('limit').value || '500';
        $('pics').checked = false;
      } else {
        $('mafftMode').value = 'optimized';
        $('gapPolicy').value = 'count';
        $('pics').checked = true;
      }
    }

    function configFromForm() {
      const where = $('where').value.split(',').map(x => x.trim()).filter(Boolean);
      const kindValue = $('inputKind').value;
      return {
        inputPath: $('inputPath').value.trim(),
        inputKind: kindValue === 'auto' ? null : kindValue,
        prefix: cleanPrefix(PathStem($('inputPath').value.trim())),
        alphabet: $('alphabet').value,
        mafftMode: $('mafftMode').value,
        gapPolicy: $('gapPolicy').value,
        limit: numberOrNull($('limit').value),
        threads: numberOrNull($('threads').value),
        dedup: $('dedup').checked,
        translate: $('translate').checked,
        normalizeDistances: $('normalizeDistances').checked,
        pics: $('pics').checked,
        tsvSequenceColumn: $('tsvSequenceColumn').value.trim() || 'sequence_vdj',
        tsvIdColumn: $('tsvIdColumn').value.trim() || 'sequence_id',
        where,
        productiveOnly: $('productiveOnly').checked,
        referenceFasta: $('referenceFasta').value.trim(),
        referenceMode: $('referenceMode').value,
        matrixMax: null,
        picsMax: 500
      };
    }

    function PathStem(path) {
      const name = path.split(/[\\/]/).pop() || 'analysis';
      return name.replace(/\.[^.]+$/, '');
    }

    function cleanPrefix(value) {
      return (value || 'analysis').replace(/[^A-Za-z0-9_.-]+/g, '_').replace(/^_+|_+$/g, '') || 'analysis';
    }

    function numberOrNull(value) {
      if (value === '' || value === null || value === undefined) return null;
      const n = Number(value);
      return Number.isFinite(n) && n > 0 ? n : null;
    }

    async function api(path, options = {}) {
      const res = await fetch(path, options);
      const contentType = res.headers.get('content-type') || '';
      const data = contentType.includes('application/json') ? await res.json() : await res.text();
      if (!res.ok) throw new Error(data.error || data || res.statusText);
      return data;
    }

    async function inspectInput() {
      const config = configFromForm();
      const data = await api('/api/inspect', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({
          path: config.inputPath,
          kind: config.inputKind,
          where: config.where,
          productiveOnly: config.productiveOnly,
          limit: config.limit
        })
      });
      state.inspect = data;
      $('inspectBox').textContent = JSON.stringify(data, null, 2);
      $('mInput').textContent = data.records ?? '-';
      return data;
    }

    async function runJob() {
      const config = configFromForm();
      // Always re-inspect right before running: filters/limit/path may have
      // changed since the last inspect, and the heuristics below depend on
      // an up-to-date matched-record count.
      const info = await inspectInput();
      showView('run'); // surface the live log while the pipeline runs
      const response = await api('/api/jobs', {
        method: 'POST',
        headers: { 'Content-Type': 'application/json' },
        body: JSON.stringify({ config, info })
      });
      state.currentJob = response.job_id;
      pollJob();
      if (state.timer) clearInterval(state.timer);
      state.timer = setInterval(pollJob, 1000);
    }

    async function loadJobs() {
      const host = $('jobsHost');
      host.innerHTML = '<pre class="mini">Loading jobs…</pre>';
      let jobs;
      try { jobs = await api('/api/jobs'); } catch (e) { host.innerHTML = `<div class="note-box">${e.message}</div>`; return; }
      if (!jobs.length) { emptyHost('jobsHost', 'No jobs yet — run the pipeline from Analyze.'); return; }
      host.innerHTML = '<div class="jobs-list">' + jobs.map(j => {
        const st = j.status;
        const when = j.created_at ? new Date(j.created_at * 1000).toLocaleString() : '';
        const dur = (j.started_at && j.finished_at) ? ` · ${(j.finished_at - j.started_at).toFixed(1)}s` : '';
        return `<div class="job-row" data-job="${j.job_id}">
          <span class="job-dot ${st}"></span>
          <div><div class="job-name">${escapeHtml(j.prefix || j.job_id.slice(0,8))}</div>
          <div class="job-meta">${when}${dur} · ${escapeHtml(j.stage || '')}</div></div>
          <span class="job-badge ${st}">${st}</span>
          <span class="job-meta">${Math.round((j.progress||0)*100)}%</span>
        </div>`;
      }).join('') + '</div>';
      host.querySelectorAll('.job-row').forEach(row => {
        row.addEventListener('click', async () => {
          state.currentJob = row.dataset.job;
          state.pendingView = 'alignment';
          const job = await api(`/api/jobs/${row.dataset.job}`);
          updateJob(job);
          if (job.status === 'done') await loadResults(job);
          else showView('run');
        });
      });
    }

    async function pollJob() {
      if (!state.currentJob) return;
      const job = await api(`/api/jobs/${state.currentJob}`);
      updateJob(job);
      if (job.status === 'done' || job.status === 'failed') {
        clearInterval(state.timer);
        state.timer = null;
        if (job.status === 'done') {
          await loadResults(job);
        }
      }
    }

    function updateJob(job) {
      const pct = Math.round((job.progress || 0) * 100);
      $('progressBar').style.width = `${pct}%`;
      $('percentText').textContent = `${pct}%`;
      $('stageText').textContent = job.stage || job.status;
      $('logBox').textContent = (job.logs || []).join('\n');
      $('logBox').parentElement.scrollTop = $('logBox').parentElement.scrollHeight;
      renderStepper(job);
      if (job.report) updateMetrics(job.report);
    }

    // Mirrors the backend STAGES list in pipeline_gui.py (immune_pipeline.py
    // print()s "[pipeline] <stage>" lines the backend matches against it).
    const STAGE_LABELS = ['Load', 'Dedup', 'Reference', 'Translate', 'Align (MAFFT)', 'Read aligned', 'Build MST', 'Distances', 'Pictures'];
    const STAGE_KEYWORDS = [
      'loading sequences',
      'deduplicating sequences',
      'annotating best reference hits',
      'translating dna to amino acids',
      'mafft',
      'reading aligned fasta',
      'building mst',
      'writing distance matrix',
      'drawing pictures'
    ];

    function currentStageIndex(job) {
      if (!job) return -1;
      if (job.status === 'done') return STAGE_LABELS.length - 1;
      const stage = (job.stage || '').toLowerCase();
      for (let i = STAGE_KEYWORDS.length - 1; i >= 0; i--) {
        if (stage.includes(STAGE_KEYWORDS[i])) return i;
      }
      return -1;
    }

    function renderStepper(job) {
      const idx = currentStageIndex(job);
      const failed = job && job.status === 'failed';
      const html = STAGE_LABELS.map((label, i) => {
        let cls = 'step';
        let content = String(i + 1);
        if (failed && i === Math.max(idx, 0)) {
          cls += ' error';
        } else if (i < idx || (job && job.status === 'done')) {
          cls += ' done';
          content = '✓';
        } else if (i === idx) {
          cls += ' active';
        }
        return `<div class="${cls}"><span class="step-circle">${content}</span><span class="step-label">${label}</span></div>`;
      }).join('');
      $('stepper').innerHTML = html;
    }

    function updateMetrics(report) {
      const stats = report.stats || {};
      $('mInput').textContent = stats.input_records ?? '-';
      $('mPrep').textContent = stats.deduplicated_records ?? '-';
      $('mAligned').textContent = stats.aligned_records ?? '-';
      $('mEdges').textContent = stats.mst_edges ?? '-';
      $('mDistance').textContent = formatDistance(stats.mst_total_distance);
    }

    function formatDistance(value) {
      if (value === undefined || value === null) return '-';
      const n = Number(value);
      if (!Number.isFinite(n)) return String(value);
      return Math.abs(n - Math.round(n)) < 1e-6 ? String(Math.round(n)) : n.toFixed(4);
    }

    async function loadResults(job) {
      state.lastReport = job.report;
      updateMetrics(job.report);
      const outputs = job.report.outputs || {};
      const [nodesText, mstText, alignedText] = await Promise.all([
        fetchText(outputs.nodes_tsv),
        fetchText(outputs.mst_tsv),
        fetchText(outputs.aligned_fasta)
      ]);
      state.graph = parseGraph(nodesText, mstText);
      state.alignedText = alignedText;
      // Navigate to a results view so output is immediately visible; the view
      // itself lazily builds its canvas via renderView(). Default to Alignment
      // unless a specific target was requested (deep-link / explicit).
      const target = state.pendingView || 'alignment';
      state.pendingView = null;
      draw3DGraph(state.graph);
      loadAlignment(alignedText);
      showView(target);
    }

    async function fetchText(path) {
      if (!path) return '';
      return await api(`/api/file?path=${encodeURIComponent(path)}&mode=text`);
    }

    function fileUrl(path) {
      return `/api/file?path=${encodeURIComponent(path)}&mode=raw`;
    }

    function parseGraph(nodesTsv, mstTsv) {
      const nodes = [];
      const byId = new Map();
      const nodeRows = parseTsv(nodesTsv);
      for (const row of nodeRows) {
        const node = {
          id: row.record_id,
          count: Number(row.count || 1),
          gap_count: Number(row.gap_count || 0),
          length: Number(row.ungapped_length || 0),
          x: (Math.random() - 0.5) * 12,
          y: (Math.random() - 0.5) * 12,
          z: (Math.random() - 0.5) * 12,
          vx: 0, vy: 0, vz: 0
        };
        nodes.push(node);
        byId.set(node.id, node);
      }
      const edges = parseTsv(mstTsv).map(row => ({
        source: byId.get(row.from),
        target: byId.get(row.to),
        distance: Number(row.distance || 0)
      })).filter(edge => edge.source && edge.target);
      return { nodes, edges };
    }

    function parseTsv(text) {
      const lines = text.trim().split(/\r?\n/).filter(Boolean);
      if (!lines.length) return [];
      const header = lines[0].split('\t');
      return lines.slice(1).map(line => {
        const cells = line.split('\t');
        const row = {};
        header.forEach((key, i) => row[key] = cells[i] ?? '');
        return row;
      });
    }

    function renderTablesView() {
      const host = $('tablesHost');
      const report = state.lastReport;
      if (!report) { emptyHost('tablesHost'); return; }
      const outputs = report.outputs || {};
      host.innerHTML = '<pre class="mini">Loading tables…</pre>';
      Promise.all([fetchText(outputs.mst_tsv), fetchText(outputs.nodes_tsv)]).then(([mst, nodes]) => {
        host.innerHTML =
          `<h3 class="tbl-title">MST edges</h3><div class="table-wrap">${tsvTable(mst, 200)}</div>` +
          `<h3 class="tbl-title">Node statistics</h3><div class="table-wrap">${tsvTable(nodes, 200)}</div>`;
      });
    }

    function renderReportView() {
      const host = $('reportHost');
      const report = state.lastReport;
      if (!report) { emptyHost('reportHost'); return; }
      host.innerHTML = `<pre class="report-json">${escapeHtml(JSON.stringify(report, null, 2))}</pre>`;
    }

    // Build a canvas that fills a host container and return its 2D context.
    function tabCanvas(content, caption) {
      content.innerHTML = `<div class="tab-canvas-wrap"><canvas></canvas></div>` +
        (caption ? `<div class="tab-caption">${caption}</div>` : '');
      const wrap = content.querySelector('.tab-canvas-wrap');
      const canvas = wrap.querySelector('canvas');
      const dpr = Math.min(window.devicePixelRatio || 1, 2);
      const W = Math.max(200, wrap.clientWidth);
      const H = Math.max(200, wrap.clientHeight);
      canvas.width = Math.floor(W * dpr);
      canvas.height = Math.floor(H * dpr);
      canvas.style.width = W + 'px';
      canvas.style.height = H + 'px';
      const ctx = canvas.getContext('2d');
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      return { ctx, W, H };
    }

    // ---- MST: always-on 2D radial tree (simplified for any N) -------------
    function radialLayout(graph) {
      if (graph._radial) return graph._radial;
      const nodes = graph.nodes, edges = graph.edges;
      const n = nodes.length;
      const index = new Map(nodes.map((nd, i) => [nd.id, i]));
      const adj = nodes.map(() => []);
      for (const e of edges) {
        const a = index.get(e.source.id), b = index.get(e.target.id);
        if (a === undefined || b === undefined) continue;
        adj[a].push(b); adj[b].push(a);
      }
      // Root = highest-degree node.
      let root = 0;
      for (let i = 1; i < n; i++) if (adj[i].length > adj[root].length) root = i;
      const parent = new Array(n).fill(-1);
      const depth = new Array(n).fill(0);
      const order = [];
      const seen = new Array(n).fill(false);
      if (n) { seen[root] = true; const q = [root]; while (q.length) { const u = q.shift(); order.push(u); for (const v of adj[u]) if (!seen[v]) { seen[v] = true; parent[v] = u; depth[v] = depth[u] + 1; q.push(v); } } }
      // Leaf-weighted angular spans (process in reverse BFS = post-order-ish).
      const leaves = new Array(n).fill(0);
      const kids = nodes.map(() => []);
      for (let i = 0; i < n; i++) if (parent[i] >= 0) kids[parent[i]].push(i);
      for (let i = order.length - 1; i >= 0; i--) {
        const u = order[i];
        leaves[u] = kids[u].length ? kids[u].reduce((s, c) => s + leaves[c], 0) : 1;
      }
      const a0 = new Array(n).fill(0), a1 = new Array(n).fill(Math.PI * 2);
      const px = new Array(n).fill(0), py = new Array(n).fill(0);
      let maxDepth = 0;
      for (const u of order) {
        maxDepth = Math.max(maxDepth, depth[u]);
        let start = a0[u];
        const span = a1[u] - a0[u];
        for (const c of kids[u]) {
          const frac = leaves[c] / leaves[u];
          a0[c] = start; a1[c] = start + span * frac; start = a1[c];
        }
        const ang = (a0[u] + a1[u]) / 2;
        const r = depth[u];
        px[u] = r * Math.cos(ang); py[u] = r * Math.sin(ang);
      }
      graph._radial = { px, py, parent, maxDepth: Math.max(1, maxDepth), root };
      return graph._radial;
    }

    function renderMstTab(content) {
      const graph = state.graph;
      if (!graph || !graph.nodes.length) { content.innerHTML = '<div class="note-box">No MST to draw.</div>'; return; }
      const { ctx, W, H } = tabCanvas(content, `${graph.nodes.length} nodes · ${graph.edges.length} edges · radial MST`);
      const { px, py, parent, maxDepth } = radialLayout(graph);
      const n = graph.nodes.length;
      const pad = 20;
      const R = Math.min(W, H) / 2 - pad;
      const cx = W / 2, cy = H / 2;
      const scale = R / maxDepth;
      const X = i => cx + px[i] * scale;
      const Y = i => cy + py[i] * scale;
      ctx.clearRect(0, 0, W, H);
      // edges
      ctx.strokeStyle = 'rgba(120,134,150,0.45)';
      ctx.lineWidth = 1;
      ctx.beginPath();
      for (let i = 0; i < n; i++) {
        if (parent[i] < 0) continue;
        ctx.moveTo(X(i), Y(i)); ctx.lineTo(X(parent[i]), Y(parent[i]));
      }
      ctx.stroke();
      // nodes
      const dotR = n > 1500 ? 1.6 : (n > 400 ? 2.4 : 4);
      for (let i = 0; i < n; i++) {
        ctx.beginPath();
        ctx.fillStyle = '#' + GRAPH_PALETTE[i % GRAPH_PALETTE.length].toString(16).padStart(6, '0');
        ctx.arc(X(i), Y(i), dotR, 0, Math.PI * 2);
        ctx.fill();
      }
      if (n <= 60) {
        ctx.fillStyle = '#12202b';
        ctx.font = '10px Manrope, sans-serif';
        ctx.textAlign = 'left'; ctx.textBaseline = 'middle';
        for (let i = 0; i < n; i++) ctx.fillText(graph.nodes[i].id, X(i) + dotR + 2, Y(i));
      }
    }

    // ---- Heatmap: always-on, downsampled pairwise distances ---------------
    const HEATMAP_CAP = 160;
    function colormap(t) {
      // dark blue -> teal -> green -> yellow (viridis-ish)
      const stops = [[13, 24, 82], [33, 105, 140], [46, 150, 120], [130, 190, 70], [240, 235, 60]];
      t = Math.max(0, Math.min(1, t));
      const s = t * (stops.length - 1);
      const i = Math.min(stops.length - 2, Math.floor(s));
      const f = s - i;
      const a = stops[i], b = stops[i + 1];
      return `rgb(${Math.round(a[0] + (b[0] - a[0]) * f)},${Math.round(a[1] + (b[1] - a[1]) * f)},${Math.round(a[2] + (b[2] - a[2]) * f)})`;
    }
    function renderHeatmapTab(content) {
      const aln = state.aln;
      if (!aln || !aln.all.length) { content.innerHTML = '<div class="note-box">No alignment available for the heatmap.</div>'; return; }
      const all = aln.all;
      const total = all.length;
      const step = Math.max(1, Math.ceil(total / HEATMAP_CAP));
      const sample = [];
      for (let i = 0; i < total && sample.length < HEATMAP_CAP; i += step) sample.push(all[i]);
      const m = sample.length;
      // pairwise raw mismatch distance on aligned columns (count-gaps policy)
      const dist = Array.from({ length: m }, () => new Float64Array(m));
      let maxD = 1;
      for (let i = 0; i < m; i++) {
        const si = sample[i].seq;
        for (let j = i + 1; j < m; j++) {
          const sj = sample[j].seq;
          const L = Math.min(si.length, sj.length);
          let d = 0;
          for (let c = 0; c < L; c++) if (si[c] !== sj[c]) d++;
          dist[i][j] = d; dist[j][i] = d;
          if (d > maxD) maxD = d;
        }
      }
      const { ctx, W, H } = tabCanvas(content, `pairwise distance · ${m}${total > m ? ' of ' + total.toLocaleString() + ' (downsampled)' : ''} · brighter = more different`);
      const pad = 8;
      const cellSize = Math.max(1, Math.floor((Math.min(W, H) - pad * 2) / m));
      const gridPx = cellSize * m;
      const ox = Math.floor((W - gridPx) / 2), oy = Math.floor((H - gridPx) / 2);
      ctx.clearRect(0, 0, W, H);
      for (let i = 0; i < m; i++) {
        for (let j = 0; j < m; j++) {
          ctx.fillStyle = i === j ? '#0b1836' : colormap(dist[i][j] / maxD);
          ctx.fillRect(ox + j * cellSize, oy + i * cellSize, cellSize, cellSize);
        }
      }
    }

    // ---- Composition: per-column residue stacked bars (Geneious-style) ----
    function renderCompositionTab(content) {
      const aln = state.aln;
      if (!aln || !aln.all.length) { content.innerHTML = '<div class="note-box">No alignment available for the composition chart.</div>'; return; }
      const cols = aln.cols;
      const colors = aln.colors;
      const sample = aln.all.slice(0, 1500);
      const { ctx, W, H } = tabCanvas(content,
        `${aln.alphabet} composition per alignment column · ${cols} cols · ${sample.length} seq sampled`);
      const pad = { l: 34, r: 8, t: 8, b: 20 };
      const plotW = W - pad.l - pad.r;
      const plotH = H - pad.t - pad.b;
      ctx.clearRect(0, 0, W, H);
      // axis
      ctx.strokeStyle = '#e2e5eb'; ctx.lineWidth = 1;
      ctx.beginPath(); ctx.moveTo(pad.l, pad.t); ctx.lineTo(pad.l, pad.t + plotH); ctx.lineTo(pad.l + plotW, pad.t + plotH); ctx.stroke();
      ctx.fillStyle = '#6a7586'; ctx.font = '9px ui-monospace, monospace'; ctx.textAlign = 'right'; ctx.textBaseline = 'middle';
      ctx.fillText('100%', pad.l - 3, pad.t + 4); ctx.fillText('0%', pad.l - 3, pad.t + plotH);
      const colW = plotW / cols;
      for (let c = 0; c < cols; c++) {
        const counts = {};
        let tot = 0;
        for (const s of sample) {
          const ch = s.seq[c];
          if (!ch || ch === '-') continue;
          counts[ch] = (counts[ch] || 0) + 1; tot++;
        }
        if (!tot) continue;
        const x = pad.l + c * colW;
        const bw = Math.max(1, colW);
        let y = pad.t;
        // draw larger fractions first for a stable look
        const entries = Object.entries(counts).sort((a, b) => b[1] - a[1]);
        for (const [ch, cnt] of entries) {
          const h = (cnt / tot) * plotH;
          ctx.fillStyle = colors[ch] || '#c7cdd6';
          ctx.fillRect(x, y, bw, h);
          y += h;
        }
      }
      // ruler ticks
      ctx.fillStyle = '#6a7586'; ctx.textAlign = 'center'; ctx.textBaseline = 'top';
      const tickEvery = cols > 400 ? 100 : (cols > 120 ? 50 : 20);
      for (let c = tickEvery; c < cols; c += tickEvery) {
        const x = pad.l + c * colW;
        ctx.fillText(String(c), x, pad.t + plotH + 4);
      }
    }

    function tsvTable(text, maxRows) {
      const rows = parseTsv(text).slice(0, maxRows);
      if (!rows.length) return '<pre>No rows.</pre>';
      const headers = Object.keys(rows[0]);
      return `<table><thead><tr>${headers.map(h => `<th>${escapeHtml(h)}</th>`).join('')}</tr></thead><tbody>` +
        rows.map(row => `<tr>${headers.map(h => `<td>${escapeHtml(row[h] ?? '')}</td>`).join('')}</tr>`).join('') +
        '</tbody></table>';
    }

    function escapeHtml(value) {
      return String(value).replace(/[&<>"']/g, ch => ({'&':'&amp;','<':'&lt;','>':'&gt;','"':'&quot;',"'":'&#039;'}[ch]));
    }

    // ---- Alignment (colored residue) viewer -------------------------------
    // Nucleotide palette (A/C/G/T-U) and an amino-acid palette grouped by
    // physicochemical property, so the letters read like a real MSA viewer.
    const NT_COLORS = { A: '#4ac36b', C: '#4a90d9', G: '#f2a63b', T: '#e0575f', U: '#e0575f', N: '#c7cdd6', '-': '#eef1f5' };
    const AA_COLORS = (() => {
      const groups = {
        'GASTP': '#4ac36b',            // small / polar-ish
        'CVILMF': '#4a90d9',           // hydrophobic
        'YW': '#3ec6c6',              // aromatic
        'HKR': '#c46bd0',            // basic
        'DE': '#e0575f',             // acidic
        'NQ': '#f2a63b',             // amide
        'X': '#c7cdd6', 'B': '#c7cdd6', 'Z': '#c7cdd6', '*': '#9aa3b0', '-': '#eef1f5'
      };
      const map = {};
      for (const [letters, hex] of Object.entries(groups)) {
        for (const ch of letters) map[ch] = hex;
      }
      return map;
    })();

    const ALN_MAX_ROWS = 300;
    const ALN_CELL_H = 16;
    const ALN_RULER_H = 20;
    const ALN_GUTTER_W = 132;

    function parseFastaText(text) {
      const seqs = [];
      let id = null, chunks = [];
      const flush = () => {
        if (id !== null) seqs.push({ id, seq: chunks.join('') });
        id = null; chunks = [];
      };
      for (const raw of text.split(/\r?\n/)) {
        const line = raw.trim();
        if (!line) continue;
        if (line[0] === '>') { flush(); id = line.slice(1).split(/\s+/)[0]; }
        else chunks.push(line.toUpperCase());
      }
      flush();
      return seqs;
    }

    function detectAlphabet(seqs) {
      let nt = 0, total = 0;
      for (const s of seqs.slice(0, 50)) {
        for (const ch of s.seq) {
          if (ch === '-') continue;
          total++;
          if ('ACGTUN'.includes(ch)) nt++;
        }
      }
      return total && nt / total > 0.9 ? 'nucleotide' : 'protein';
    }

    function computeConsensus(seqs, cols) {
      const consensus = new Array(cols).fill('-');
      const counts = new Array(cols);
      const sample = seqs.slice(0, 400);
      for (let c = 0; c < cols; c++) counts[c] = {};
      for (const s of sample) {
        const seq = s.seq;
        for (let c = 0; c < cols && c < seq.length; c++) {
          const ch = seq[c];
          if (ch === '-') continue;
          counts[c][ch] = (counts[c][ch] || 0) + 1;
        }
      }
      for (let c = 0; c < cols; c++) {
        let best = '-', bestN = 0;
        for (const [ch, n] of Object.entries(counts[c])) {
          if (n > bestN) { bestN = n; best = ch; }
        }
        consensus[c] = best;
      }
      return consensus;
    }

    function loadAlignment(text) {
      const empty = $('alnEmpty');
      if (!text) { if (empty) empty.style.display = 'flex'; state.aln = null; return; }
      const all = parseFastaText(text);
      if (all.length < 1) { if (empty) empty.style.display = 'flex'; state.aln = null; return; }
      if (empty) empty.style.display = 'none';

      const cols = all.reduce((m, s) => Math.max(m, s.seq.length), 0);
      const alphabet = detectAlphabet(all);
      const consensus = computeConsensus(all, cols);
      const shown = all.slice(0, ALN_MAX_ROWS);

      state.aln = {
        all, shown, cols, alphabet, consensus,
        colors: alphabet === 'nucleotide' ? NT_COLORS : AA_COLORS,
        cellW: 11,
        canvas: $('alnCanvas'),
        ctx: $('alnCanvas').getContext('2d')
      };
      $('alnMode').textContent = alphabet === 'nucleotide' ? 'Nucleotide' : 'Protein';
      $('alnInfo').textContent = `${all.length} seq · ${cols} cols` +
        (all.length > ALN_MAX_ROWS ? ` · showing first ${ALN_MAX_ROWS}` : '');
      layoutAlignment();
      drawAlignment();
    }

    function layoutAlignment() {
      const a = state.aln;
      if (!a) return;
      const headerTop = ALN_RULER_H + ALN_CELL_H; // ruler + frozen consensus row
      $('alnSpacer').style.width = (ALN_GUTTER_W + a.cols * a.cellW) + 'px';
      $('alnSpacer').style.height = (headerTop + a.shown.length * ALN_CELL_H) + 'px';
    }

    function drawAlignment() {
      const a = state.aln;
      if (!a) return;
      const scroll = $('alnScroll');
      const canvas = a.canvas, ctx = a.ctx;
      const dpr = Math.min(window.devicePixelRatio || 1, 2);
      const W = scroll.clientWidth, H = scroll.clientHeight;
      if (canvas.width !== Math.floor(W * dpr) || canvas.height !== Math.floor(H * dpr)) {
        canvas.width = Math.floor(W * dpr); canvas.height = Math.floor(H * dpr);
        canvas.style.width = W + 'px'; canvas.style.height = H + 'px';
      }
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.clearRect(0, 0, W, H);

      const sx = scroll.scrollLeft, sy = scroll.scrollTop;
      const cw = a.cellW, ch = ALN_CELL_H;
      const gut = ALN_GUTTER_W, rulerH = ALN_RULER_H, headerTop = rulerH + ch;
      const drawLetters = cw >= 8;
      ctx.font = `${Math.min(ch - 4, cw)}px ui-monospace, Menlo, monospace`;
      ctx.textAlign = 'center';
      ctx.textBaseline = 'middle';

      const firstCol = Math.max(0, Math.floor((sx) / cw));
      const lastCol = Math.min(a.cols - 1, Math.floor((sx + (W - gut)) / cw));
      const firstRow = Math.max(0, Math.floor(sy / ch));
      const lastRow = Math.min(a.shown.length - 1, Math.floor((sy + (H - headerTop)) / ch));

      // Residue cells (clipped to the scrollable area, below/right of headers).
      ctx.save();
      ctx.beginPath();
      ctx.rect(gut, headerTop, W - gut, H - headerTop);
      ctx.clip();
      for (let r = firstRow; r <= lastRow; r++) {
        const seq = a.shown[r].seq;
        const y = headerTop + r * ch - sy;
        for (let c = firstCol; c <= lastCol; c++) {
          const res = seq[c] || '-';
          const x = gut + c * cw - sx;
          const col = a.colors[res] || '#dbe1ea';
          if (res !== '-') { ctx.fillStyle = col; ctx.fillRect(x, y, cw - 0.5, ch - 0.5); }
          if (drawLetters && res !== '-') {
            ctx.fillStyle = '#12202b';
            ctx.fillText(res, x + cw / 2, y + ch / 2 + 0.5);
          }
        }
      }
      ctx.restore();

      // Frozen consensus row.
      ctx.save();
      ctx.beginPath();
      ctx.rect(gut, rulerH, W - gut, ch);
      ctx.clip();
      for (let c = firstCol; c <= lastCol; c++) {
        const res = a.consensus[c] || '-';
        const x = gut + c * cw - sx;
        const col = a.colors[res] || '#dbe1ea';
        if (res !== '-') { ctx.fillStyle = col; ctx.fillRect(x, rulerH, cw - 0.5, ch - 0.5); }
        if (drawLetters && res !== '-') { ctx.fillStyle = '#12202b'; ctx.fillText(res, x + cw / 2, rulerH + ch / 2 + 0.5); }
      }
      ctx.restore();

      // Top ruler (frozen vertically, scrolls horizontally).
      ctx.fillStyle = '#f0f4f8';
      ctx.fillRect(gut, 0, W - gut, rulerH);
      ctx.fillStyle = '#6a7586';
      ctx.font = '10px ui-monospace, Menlo, monospace';
      ctx.textAlign = 'center';
      const tickEvery = cw >= 11 ? 10 : (cw >= 6 ? 20 : 50);
      for (let c = 0; c < a.cols; c++) {
        if ((c + 1) % tickEvery !== 0) continue;
        const x = gut + c * cw - sx + cw / 2;
        if (x < gut || x > W) continue;
        ctx.fillText(String(c + 1), x, rulerH / 2);
      }

      // Left gutter names (frozen horizontally, scrolls vertically).
      ctx.fillStyle = '#f8fafc';
      ctx.fillRect(0, 0, gut, H);
      ctx.strokeStyle = '#e2e5eb';
      ctx.beginPath(); ctx.moveTo(gut + 0.5, 0); ctx.lineTo(gut + 0.5, H); ctx.stroke();
      ctx.fillStyle = '#12202b';
      ctx.font = '11px Manrope, sans-serif';
      ctx.textAlign = 'left';
      // consensus label
      ctx.fillStyle = '#024c74';
      ctx.fillText('Consensus', 8, rulerH + ch / 2 + 0.5);
      ctx.fillStyle = '#12202b';
      for (let r = firstRow; r <= lastRow; r++) {
        const y = headerTop + r * ch - sy + ch / 2 + 0.5;
        if (y < headerTop) continue;
        let name = a.shown[r].id;
        if (name.length > 18) name = name.slice(0, 17) + '…';
        ctx.fillText(name, 8, y);
      }

      // Corner box.
      ctx.fillStyle = '#f0f4f8';
      ctx.fillRect(0, 0, gut, rulerH);
    }

    function zoomAlignment(delta) {
      const a = state.aln;
      if (!a) return;
      a.cellW = Math.max(4, Math.min(24, a.cellW + delta));
      layoutAlignment();
      drawAlignment();
    }

    const GRAPH_PALETTE = [0x122c82, 0xe1ba24, 0x8b56ce, 0x208cae, 0xf98f15, 0x2e7657, 0xc24d99, 0xfb9385, 0x0aa2e3, 0x3a2457];

    function draw3DGraph(graph) {
      const canvas = $('graph3d');
      if (!window.THREE || !canvas) return;

      // Tear down a previous instance so re-runs do not stack renderers /
      // animation loops on the same canvas.
      if (state.three && state.three.dispose) state.three.dispose();

      const nodes = graph.nodes;
      const edges = graph.edges;
      const n = nodes.length;
      const camera = new THREE.PerspectiveCamera(50, 1, 0.1, 4000);

      const scene = new THREE.Scene();
      scene.background = new THREE.Color(0x0b1020);
      const renderer = new THREE.WebGLRenderer({ canvas, antialias: true });
      renderer.setPixelRatio(Math.min(window.devicePixelRatio || 1, 2));
      const light = new THREE.DirectionalLight(0xffffff, 1.1);
      light.position.set(12, 16, 24);
      scene.add(light);
      scene.add(new THREE.AmbientLight(0x9bb7ff, 0.5));

      const world = new THREE.Group();
      scene.add(world);

      // Spread the initial cloud so ~O(cbrt(n)) settling has room to unfold.
      const spread = Math.max(8, Math.cbrt(Math.max(1, n)) * 2.6);
      for (const node of nodes) {
        node.x = (Math.random() - 0.5) * spread;
        node.y = (Math.random() - 0.5) * spread;
        node.z = (Math.random() - 0.5) * spread;
        node.vx = 0; node.vy = 0; node.vz = 0;
        node.size = 0.28 + Math.log2(Math.max(1, node.count)) * 0.14 + Math.min(0.22, node.length / 900);
      }
      camera.position.set(0, 0, spread * 2.1);

      // One InstancedMesh for all node spheres (single draw call instead of n).
      const sphere = new THREE.SphereGeometry(1, 12, 8);
      const nodeMaterial = new THREE.MeshStandardMaterial({ roughness: 0.45, metalness: 0.05 });
      const instanced = new THREE.InstancedMesh(sphere, nodeMaterial, Math.max(1, n));
      instanced.instanceMatrix.setUsage(THREE.DynamicDrawUsage);
      const color = new THREE.Color();
      for (let i = 0; i < n; i++) {
        color.setHex(GRAPH_PALETTE[i % GRAPH_PALETTE.length]);
        instanced.setColorAt(i, color);
      }
      world.add(instanced);

      // One LineSegments buffer for all edges (single draw call instead of one
      // Line per edge). node.idx lets edge endpoints be found in O(1).
      nodes.forEach((node, i) => { node.idx = i; });
      const edgePositions = new Float32Array(Math.max(1, edges.length) * 2 * 3);
      const edgeGeometry = new THREE.BufferGeometry();
      edgeGeometry.setAttribute('position', new THREE.BufferAttribute(edgePositions, 3));
      const edgeMaterial = new THREE.LineBasicMaterial({ color: 0x94a3b8, transparent: true, opacity: 0.5 });
      const lineSegments = new THREE.LineSegments(edgeGeometry, edgeMaterial);
      world.add(lineSegments);

      const dummy = new THREE.Object3D();
      function syncBuffers() {
        for (let i = 0; i < n; i++) {
          const node = nodes[i];
          dummy.position.set(node.x, node.y, node.z);
          dummy.scale.setScalar(node.size);
          dummy.updateMatrix();
          instanced.setMatrixAt(i, dummy.matrix);
        }
        instanced.instanceMatrix.needsUpdate = true;
        for (let e = 0; e < edges.length; e++) {
          const s = edges[e].source, t = edges[e].target;
          const o = e * 6;
          edgePositions[o] = s.x; edgePositions[o + 1] = s.y; edgePositions[o + 2] = s.z;
          edgePositions[o + 3] = t.x; edgePositions[o + 4] = t.y; edgePositions[o + 5] = t.z;
        }
        edgeGeometry.attributes.position.needsUpdate = true;
        edgeGeometry.computeBoundingSphere();
      }

      let yaw = 0;
      let pointerDown = false;
      let lastX = 0;
      canvas.onpointerdown = (event) => { pointerDown = true; lastX = event.clientX; };
      canvas.onpointerup = () => { pointerDown = false; };
      canvas.onpointerleave = () => { pointerDown = false; };
      canvas.onpointermove = (event) => {
        if (pointerDown) { yaw += (event.clientX - lastX) * 0.006; lastX = event.clientX; }
      };

      function resize() {
        const rect = canvas.getBoundingClientRect();
        const width = Math.max(1, Math.floor(rect.width));
        const height = Math.max(1, Math.floor(rect.height));
        renderer.setSize(width, height, false);
        camera.aspect = width / height;
        camera.updateProjectionMatrix();
      }

      // Grid-bucketed repulsion: each node only repels neighbours in adjacent
      // cells, so one step is ~O(n) instead of O(n^2). This is what lets the
      // 3D view handle thousands of TSV-derived nodes without freezing.
      const cell = 3.4;
      function stepPhysics() {
        const grid = new Map();
        for (let i = 0; i < n; i++) {
          const a = nodes[i];
          const k = Math.floor(a.x / cell) + ',' + Math.floor(a.y / cell) + ',' + Math.floor(a.z / cell);
          let bucket = grid.get(k);
          if (!bucket) { bucket = []; grid.set(k, bucket); }
          bucket.push(i);
        }
        for (let i = 0; i < n; i++) {
          const a = nodes[i];
          const cx = Math.floor(a.x / cell), cy = Math.floor(a.y / cell), cz = Math.floor(a.z / cell);
          for (let gx = cx - 1; gx <= cx + 1; gx++)
            for (let gy = cy - 1; gy <= cy + 1; gy++)
              for (let gz = cz - 1; gz <= cz + 1; gz++) {
                const bucket = grid.get(gx + ',' + gy + ',' + gz);
                if (!bucket) continue;
                for (const j of bucket) {
                  if (j <= i) continue;
                  const b = nodes[j];
                  let dx = a.x - b.x, dy = a.y - b.y, dz = a.z - b.z;
                  let d2 = dx * dx + dy * dy + dz * dz;
                  if (d2 > cell * cell * 4) continue;
                  d2 = Math.max(0.25, d2);
                  const f = 1.1 / d2;
                  a.vx += dx * f; a.vy += dy * f; a.vz += dz * f;
                  b.vx -= dx * f; b.vy -= dy * f; b.vz -= dz * f;
                }
              }
        }
        for (const edge of edges) {
          const a = edge.source, b = edge.target;
          let dx = b.x - a.x, dy = b.y - a.y, dz = b.z - a.z;
          const dist = Math.max(0.001, Math.sqrt(dx * dx + dy * dy + dz * dz));
          const target = 2.4 + Math.min(7, edge.distance / 12);
          const force = (dist - target) * 0.02;
          dx /= dist; dy /= dist; dz /= dist;
          a.vx += dx * force; a.vy += dy * force; a.vz += dz * force;
          b.vx -= dx * force; b.vy -= dy * force; b.vz -= dz * force;
        }
        for (const node of nodes) {
          node.vx += -node.x * 0.0012; node.vy += -node.y * 0.0012; node.vz += -node.z * 0.0012;
          node.vx *= 0.85; node.vy *= 0.85; node.vz *= 0.85;
          node.x += node.vx; node.y += node.vy; node.z += node.vz;
        }
      }

      // Settle over a bounded number of steps, then FREEZE (only rotate +
      // render). Steps run a few per frame so the layout unfolds visibly and
      // never blocks the main thread.
      const maxSteps = Math.max(60, Math.min(180, Math.round(9000 / Math.sqrt(Math.max(1, n)))));
      const stepsPerFrame = n > 2000 ? 1 : (n > 600 ? 2 : 4);
      let stepsDone = 0;
      let running = true;

      function loop() {
        if (!running) return;
        resize();
        if (stepsDone < maxSteps) {
          for (let i = 0; i < stepsPerFrame && stepsDone < maxSteps; i++) { stepPhysics(); stepsDone++; }
          syncBuffers();
        }
        yaw += 0.0016;
        world.rotation.y = yaw;
        world.rotation.x = -0.16;
        renderer.render(scene, camera);
        state.three.frame = requestAnimationFrame(loop);
      }

      $('sceneBadge').textContent = `${n} nodes / ${edges.length} edges`;
      state.three = {
        scene, renderer, camera,
        dispose() {
          running = false;
          if (this.frame) cancelAnimationFrame(this.frame);
          sphere.dispose();
          nodeMaterial.dispose();
          edgeGeometry.dispose();
          edgeMaterial.dispose();
          renderer.dispose();
        }
      };
      syncBuffers();
      loop();
    }

    async function uploadFile(file) {
      const form = new FormData();
      form.append('file', file);
      const data = await api('/api/upload', { method: 'POST', body: form });
      $('inputPath').value = data.path;
      $('inputKind').value = data.kind;
      await inspectInput();
    }

    $('preset').addEventListener('change', () => setPreset($('preset').value));
    $('inspectBtn').addEventListener('click', () => inspectInput().catch(err => alert(err.message)));
    $('runBtn').addEventListener('click', () => runJob().catch(err => alert(err.message)));
    $('dropZone').addEventListener('click', () => $('fileInput').click());
    $('fileInput').addEventListener('change', event => {
      const file = event.target.files[0];
      if (file) uploadFile(file).catch(err => alert(err.message));
    });
    $('dropZone').addEventListener('dragover', event => {
      event.preventDefault();
      $('dropZone').classList.add('drag');
    });
    $('dropZone').addEventListener('dragleave', () => $('dropZone').classList.remove('drag'));
    $('dropZone').addEventListener('drop', event => {
      event.preventDefault();
      $('dropZone').classList.remove('drag');
      const file = event.dataTransfer.files[0];
      if (file) uploadFile(file).catch(err => alert(err.message));
    });
    document.querySelectorAll('.rail-btn').forEach(btn => {
      btn.addEventListener('click', () => showView(btn.dataset.view));
    });

    $('alnScroll').addEventListener('scroll', () => { if (state.aln) drawAlignment(); });
    $('alnZoomIn').addEventListener('click', () => zoomAlignment(2));
    $('alnZoomOut').addEventListener('click', () => zoomAlignment(-2));
    let viewResizeRaf = null;
    window.addEventListener('resize', () => {
      if (viewResizeRaf) cancelAnimationFrame(viewResizeRaf);
      viewResizeRaf = requestAnimationFrame(() => {
        if (state.activeView === 'alignment' && state.aln) drawAlignment();
        else if (state.lastReport) renderView(state.activeView);
      });
    });

    renderStepper(null);
    // Establish the default view's chrome (hides the metrics strip on Analyze,
    // matching showView()'s per-view rules) before any deep-link overrides it.
    $('topbarMetrics').classList.toggle('is-hidden', VIEWS_WITHOUT_METRICS.has(state.activeView));

    // Deep-link: ?job=<id>&view=<name> reopens a previous run's results on a
    // given screen (handy for sharing). Skip the default inspect in that case
    // so its record count does not race over the loaded job's real metrics.
    const params = new URLSearchParams(location.search);
    const jobParam = params.get('job');
    const viewParam = params.get('view') || params.get('tab');
    const VIEW_ALIAS = { mstImg: 'network', mst: 'network' };
    if (jobParam) {
      if (viewParam && VIEW_META[VIEW_ALIAS[viewParam] || viewParam]) {
        state.pendingView = VIEW_ALIAS[viewParam] || viewParam;
      }
      state.currentJob = jobParam;
      pollJob().catch(() => {});
    } else {
      inspectInput().catch(() => {});
    }
  </script>
</body>
</html>
"""


class GuiHandler(BaseHTTPRequestHandler):
    server_version = "ImmunePipelineGUI/1.0"

    def log_message(self, format: str, *args) -> None:
        return

    def do_GET(self) -> None:
        try:
            parsed = urlparse(self.path)
            if parsed.path == "/":
                text_response(self, HTML, content_type="text/html")
            elif parsed.path == "/api/jobs":
                json_response(self, [job_payload(job) for job in JOB_STORE.list()])
            elif parsed.path.startswith("/api/jobs/"):
                job_id = parsed.path.rsplit("/", 1)[-1]
                job = JOB_STORE.get(job_id)
                if job is None:
                    json_response(self, {"error": "job not found"}, HTTPStatus.NOT_FOUND)
                else:
                    json_response(self, job_payload(job))
            elif parsed.path == "/api/file":
                self.serve_file(parsed.query)
            else:
                json_response(self, {"error": "not found"}, HTTPStatus.NOT_FOUND)
        except Exception as exc:
            json_response(self, {"error": str(exc)}, HTTPStatus.INTERNAL_SERVER_ERROR)

    def do_HEAD(self) -> None:
        try:
            parsed = urlparse(self.path)
            if parsed.path == "/api/file":
                self.serve_file(parsed.query, head_only=True)
            else:
                self.send_response(HTTPStatus.NOT_FOUND)
                self.end_headers()
        except Exception:
            self.send_response(HTTPStatus.INTERNAL_SERVER_ERROR)
            self.end_headers()

    def do_POST(self) -> None:
        try:
            parsed = urlparse(self.path)
            if parsed.path == "/api/inspect":
                payload = read_json(self)
                path = safe_path(payload["path"])
                kind = payload.get("kind")
                if kind == "auto":
                    kind = None
                json_response(self, inspect_input(path, kind, payload))
            elif parsed.path == "/api/jobs":
                payload = read_json(self)
                config = payload["config"]
                input_path = safe_path(config["inputPath"])
                kind = config.get("inputKind") or infer_kind(input_path)
                info = payload.get("info") or inspect_input(input_path, kind, config)
                command, output_dir, prefix = build_pipeline_command(config, info)
                job = Job(job_id=uuid.uuid4().hex, command=command, output_dir=output_dir, prefix=prefix)
                JOB_STORE.add(job)
                JOB_QUEUE.put(job.job_id)
                json_response(self, {"job_id": job.job_id})
            elif parsed.path == "/api/upload":
                self.handle_upload()
            else:
                json_response(self, {"error": "not found"}, HTTPStatus.NOT_FOUND)
        except Exception as exc:
            json_response(self, {"error": str(exc)}, HTTPStatus.BAD_REQUEST)

    def handle_upload(self) -> None:
        content_type = self.headers.get("Content-Type", "")
        match = re.search(r"multipart/form-data;\s*boundary=(.+)", content_type)
        if not match:
            raise ValueError("Expected multipart/form-data")
        boundary = match.group(1).strip().strip('"').encode("utf-8")
        length = int(self.headers.get("Content-Length", "0"))
        body = self.rfile.read(length)
        filename, payload = parse_multipart_file(body, boundary, field_name="file")
        filename = clean_prefix(Path(filename or "upload.fasta").name)
        UPLOADS_DIR.mkdir(parents=True, exist_ok=True)
        target = UPLOADS_DIR / f"{time.strftime('%Y%m%d_%H%M%S')}_{filename}"
        with target.open("wb") as handle:
            handle.write(payload)
        kind = infer_kind(target)
        json_response(self, {"path": str(target), "kind": kind})

    def serve_file(self, query: str, head_only: bool = False) -> None:
        params = parse_qs(query)
        raw_path = params.get("path", [""])[0]
        mode = params.get("mode", ["raw"])[0]
        path = safe_path(raw_path)
        if not path.exists() or not path.is_file():
            json_response(self, {"error": "file not found"}, HTTPStatus.NOT_FOUND)
            return
        if mode == "text":
            text = path.read_text(errors="replace")
            # Aligned FASTA for a few thousand sequences can be several MB; keep
            # a generous cap so the alignment/heatmap/composition views see the
            # whole run, while still guarding against pathological files.
            limit = 24_000_000
            if len(text) > limit:
                text = text[:limit] + "\n... truncated ...\n"
            text_response(self, text)
            return
        content_type = mimetypes.guess_type(str(path))[0] or "application/octet-stream"
        size = path.stat().st_size
        self.send_response(200)
        self.send_header("Content-Type", content_type)
        self.send_header("Content-Length", str(size))
        self.end_headers()
        if not head_only:
            self.wfile.write(path.read_bytes())


def parse_multipart_file(body: bytes, boundary: bytes, field_name: str) -> tuple[str, bytes]:
    marker = b"--" + boundary
    for part in body.split(marker):
        # Strip exactly the one CRLF the multipart delimiter contributes on
        # each side (not a greedy char-class strip, which would also eat
        # real trailing newlines from the uploaded file's own content).
        if part.startswith(b"\r\n"):
            part = part[2:]
        if part.endswith(b"\r\n"):
            part = part[:-2]
        if not part or part == b"--":
            continue
        if b"\r\n\r\n" not in part:
            continue
        raw_headers, payload = part.split(b"\r\n\r\n", 1)
        headers = raw_headers.decode("utf-8", errors="replace")
        disposition = next(
            (line for line in headers.split("\r\n") if line.lower().startswith("content-disposition:")),
            "",
        )
        if f'name="{field_name}"' not in disposition:
            continue
        filename_match = re.search(r'filename="([^"]*)"', disposition)
        filename = filename_match.group(1) if filename_match else "upload.fasta"
        return filename, payload
    raise ValueError(f"Multipart field not found: {field_name}")


def make_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(description="Run the interactive EDU immune pipeline GUI.")
    parser.add_argument("--host", default="127.0.0.1")
    parser.add_argument("--port", type=int, default=8765)
    return parser


def main() -> int:
    args = make_parser().parse_args()
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    UPLOADS_DIR.mkdir(parents=True, exist_ok=True)
    threading.Thread(target=worker_loop, daemon=True).start()
    server = ThreadingHTTPServer((args.host, args.port), GuiHandler)
    print(f"Immune Pipeline GUI: http://{args.host}:{args.port}", flush=True)
    try:
        server.serve_forever()
    except KeyboardInterrupt:
        print("Stopping GUI.", flush=True)
    finally:
        server.server_close()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
