#!/usr/bin/env python3
"""Emit a tiny assembly file that embeds the glibc stub ELF and libihsnpeaks_vk.so
into read-only data via .incbin (compiles in <10 ms for 5+ MiB payloads)."""

from __future__ import annotations

import argparse
from pathlib import Path


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--stub", required=True, help="Path to vk_glibc_stub.elf")
    ap.add_argument("--engine", required=True, help="Path to libihsnpeaks_vk.so")
    ap.add_argument("--out", required=True, help="Output .S assembly path")
    ns = ap.parse_args()

    stub_path = Path(ns.stub).resolve()
    eng_path = Path(ns.engine).resolve()
    out_path = Path(ns.out).resolve()
    out_path.parent.mkdir(parents=True, exist_ok=True)

    asm = f""".section .rodata
.balign 16
.global ihs_vk_glibc_stub_start
.global ihs_vk_glibc_stub_end
ihs_vk_glibc_stub_start:
    .incbin "{stub_path}"
ihs_vk_glibc_stub_end:

.balign 16
.global ihs_vk_engine_so_start
.global ihs_vk_engine_so_end
ihs_vk_engine_so_start:
    .incbin "{eng_path}"
ihs_vk_engine_so_end:

.section .note.GNU-stack,"",@progbits
"""
    out_path.write_text(asm, encoding="utf-8")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
