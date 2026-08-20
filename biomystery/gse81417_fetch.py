#!/usr/bin/env python3
"""Download and inspect the GSE81417 processed-data archive.

This is an execution-only provenance step. It writes compact text/JSON outputs
that are safe to commit; it does not commit the downloaded biological data.
"""
from __future__ import annotations

import csv
import datetime as dt
import gzip
import hashlib
import io
import json
import os
from pathlib import Path
import shutil
import tarfile
import traceback
import urllib.request

SOURCE_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE81nnn/GSE81417/suppl/GSE81417_RAW.tar"
WORK = Path("biomystery/runtime_gse81417")
OUT = Path("biomystery/out_gse81417")
ARCHIVE = WORK / "GSE81417_RAW.tar"


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def decode_member(raw: bytes, name: str) -> str:
    if name.endswith(".gz"):
        raw = gzip.decompress(raw)
    return raw.decode("utf-8", errors="replace")


def inspect_table(text: str) -> dict:
    lines = [line for line in text.splitlines() if line.strip()]
    preview = lines[:12]
    if not lines:
        return {"line_count": 0, "preview": [], "delimiter": None, "column_counts": []}
    candidates = ["\t", ",", ";"]
    counts = {d: lines[0].count(d) for d in candidates}
    delimiter = max(counts, key=counts.get)
    if counts[delimiter] == 0:
        delimiter = None
        column_counts = [1 for _ in preview]
    else:
        column_counts = [len(line.split(delimiter)) for line in preview]
    return {
        "line_count": len(lines),
        "preview": preview,
        "delimiter": {"\t": "tab", ",": "comma", ";": "semicolon"}.get(delimiter),
        "column_counts": column_counts,
    }


def main() -> None:
    shutil.rmtree(WORK, ignore_errors=True)
    shutil.rmtree(OUT, ignore_errors=True)
    WORK.mkdir(parents=True, exist_ok=True)
    OUT.mkdir(parents=True, exist_ok=True)
    status = {
        "status": "STARTED",
        "source_url": SOURCE_URL,
        "hostname": "ftp.ncbi.nlm.nih.gov",
        "download_utc": dt.datetime.now(dt.timezone.utc).isoformat(),
    }
    try:
        req = urllib.request.Request(
            SOURCE_URL,
            headers={"User-Agent": "BioMysteryQualificationAudit/1.0 (public GEO verification)"},
        )
        with urllib.request.urlopen(req, timeout=180) as response, ARCHIVE.open("wb") as out:
            status["http_status"] = getattr(response, "status", None)
            status["content_type"] = response.headers.get("Content-Type")
            status["content_length_header"] = response.headers.get("Content-Length")
            shutil.copyfileobj(response, out)

        status["archive_size_bytes"] = ARCHIVE.stat().st_size
        status["archive_sha256"] = sha256_file(ARCHIVE)
        if ARCHIVE.stat().st_size < 1000:
            raise RuntimeError("Downloaded archive is implausibly small")

        members_report = []
        table_reports = {}
        with tarfile.open(ARCHIVE, "r:*") as tf:
            members = [m for m in tf.getmembers() if m.isfile()]
            if not members:
                raise RuntimeError("Archive contains no regular files")
            for member in members:
                extracted = tf.extractfile(member)
                if extracted is None:
                    continue
                raw = extracted.read()
                rec = {
                    "member": member.name,
                    "size_bytes": member.size,
                    "sha256_stored_bytes": hashlib.sha256(raw).hexdigest(),
                }
                try:
                    text = decode_member(raw, member.name)
                    report = inspect_table(text)
                    rec.update({
                        "decoded_line_count": report["line_count"],
                        "delimiter": report["delimiter"],
                        "preview_column_counts": report["column_counts"],
                    })
                    table_reports[member.name] = report
                except Exception as exc:  # pragma: no cover - audit output path
                    rec["decode_error"] = f"{type(exc).__name__}: {exc}"
                members_report.append(rec)

        status["member_count"] = len(members_report)
        status["status"] = "SOURCE_VERIFIED"
        (OUT / "source_status.json").write_text(json.dumps(status, indent=2), encoding="utf-8")
        (OUT / "archive_members.json").write_text(json.dumps(members_report, indent=2), encoding="utf-8")
        (OUT / "table_previews.json").write_text(json.dumps(table_reports, indent=2), encoding="utf-8")

        with (OUT / "archive_members.tsv").open("w", newline="", encoding="utf-8") as fh:
            fieldnames = sorted({k for row in members_report for k in row})
            writer = csv.DictWriter(fh, fieldnames=fieldnames, delimiter="\t", extrasaction="ignore")
            writer.writeheader()
            writer.writerows(members_report)

        lines = [
            "# GSE81417 source verification",
            "",
            f"- Status: **{status['status']}**",
            f"- Exact URL: `{SOURCE_URL}`",
            f"- Size: `{status['archive_size_bytes']}` bytes",
            f"- SHA-256: `{status['archive_sha256']}`",
            f"- Regular files: `{status['member_count']}`",
            "",
            "## Members",
            "",
        ]
        for rec in members_report:
            lines.append(
                f"- `{rec['member']}` — {rec['size_bytes']} bytes; "
                f"decoded lines={rec.get('decoded_line_count', 'NA')}; delimiter={rec.get('delimiter', 'NA')}"
            )
        (OUT / "source_verification.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    except Exception as exc:
        status["status"] = "SOURCE_DOWNLOAD_FAILED"
        status["error"] = f"{type(exc).__name__}: {exc}"
        status["traceback"] = traceback.format_exc()
        OUT.mkdir(parents=True, exist_ok=True)
        (OUT / "source_status.json").write_text(json.dumps(status, indent=2), encoding="utf-8")
        (OUT / "source_verification.md").write_text(
            "# GSE81417 source verification\n\n"
            f"- Status: **{status['status']}**\n"
            f"- Error: `{status['error']}`\n",
            encoding="utf-8",
        )


if __name__ == "__main__":
    main()
