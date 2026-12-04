#!/usr/bin/env python3
"""Restore and verify the immutable ToV#122 conversation-source archive.

Run from any directory:
    python3 research/TV122/restore_source.py --check-only
    python3 research/TV122/restore_source.py --output /tmp/tov122-source.txt
"""
from __future__ import annotations

import argparse
import gzip
import hashlib
from pathlib import Path
import sys
import zlib

RAW_BYTES = 132_761
RAW_SHA256 = "dbe7fd4a6b850415cfd7afb86f18f5daa8c598d7cec0375d2fa8173c94cd01be"
RAW_GIT_BLOB_SHA1 = "0a5f3b0fa637683957085a80f5c68dbd89bbe6d1"
LOGICAL_LINES = 1_056
BYTE_LINES = 945
LF_COUNT = 944
U2028_COUNT = 111
ARCHIVE_BYTES = 37_079
ARCHIVE_SHA256 = "ef4403ca6be924e03e7ca74febad01a093b4860ad32fa34e959cfb0d1834444f"
ARCHIVE_GIT_BLOB_SHA1 = "8aeccce86112e153e3268022cd5855c181aebea5"


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def git_blob_sha1(data: bytes) -> str:
    header = b"blob " + str(len(data)).encode("ascii") + b"\0"
    return hashlib.sha1(header + data).hexdigest()


def verify(raw: bytes, archive: bytes) -> list[str]:
    errors: list[str] = []
    if len(archive) != ARCHIVE_BYTES:
        errors.append(f"archive byte count: {len(archive)} != {ARCHIVE_BYTES}")
    if sha256(archive) != ARCHIVE_SHA256:
        errors.append("archive SHA-256 mismatch")
    if git_blob_sha1(archive) != ARCHIVE_GIT_BLOB_SHA1:
        errors.append("archive Git blob SHA-1 mismatch")
    if len(raw) != RAW_BYTES:
        errors.append(f"raw byte count: {len(raw)} != {RAW_BYTES}")
    if sha256(raw) != RAW_SHA256:
        errors.append("raw SHA-256 mismatch")
    if git_blob_sha1(raw) != RAW_GIT_BLOB_SHA1:
        errors.append("raw Git blob SHA-1 mismatch")
    try:
        text = raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        errors.append(f"raw file is not valid UTF-8: {exc}")
        return errors
    if len(text.splitlines()) != LOGICAL_LINES:
        errors.append("Python str.splitlines() count mismatch")
    if len(raw.splitlines()) != BYTE_LINES:
        errors.append("Python bytes.splitlines() count mismatch")
    if raw.count(bytes.fromhex("0a")) != LF_COUNT:
        errors.append("LF byte count mismatch")
    if raw.count(b"\xe2\x80\xa8") != U2028_COUNT:
        errors.append("U+2028 count mismatch")
    if raw.count(b"\xe2\x80\xa9") != 0:
        errors.append("unexpected U+2029 sequence")
    return errors


def main() -> int:
    here = Path(__file__).resolve().parent
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=here / "submission.restored.txt",
        help="output path for byte-identical uncompressed source",
    )
    parser.add_argument(
        "--check-only",
        action="store_true",
        help="verify the archive and decompressed bytes without writing output",
    )
    args = parser.parse_args()

    archive_path = here / "submission.txt.gz"
    try:
        archive = archive_path.read_bytes()
        raw = gzip.decompress(archive)
    except (OSError, EOFError, zlib.error) as exc:
        print(f"ERROR: cannot read/decompress {archive_path}: {exc}", file=sys.stderr)
        return 2

    errors = verify(raw, archive)
    if errors:
        for error in errors:
            print(f"FAIL: {error}", file=sys.stderr)
        return 1

    print(f"archive_sha256={sha256(archive)}")
    print(f"raw_sha256={sha256(raw)}")
    print(f"raw_git_blob_sha1={git_blob_sha1(raw)}")
    print(f"raw_bytes={len(raw)} logical_lines_str={len(raw.decode('utf-8').splitlines())} logical_lines_bytes={len(raw.splitlines())} LF={raw.count(bytes.fromhex('0a'))}")
    print(f"U+2028={raw.count(bytes.fromhex('e280a8'))}")
    if args.check_only:
        print("PASS: archive restores the exact submitted source bytes")
        return 0

    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_bytes(raw)
    written = args.output.read_bytes()
    if written != raw:
        print("FAIL: written output differs from restored bytes", file=sys.stderr)
        return 1
    print(f"PASS: exact source restored to {args.output}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
