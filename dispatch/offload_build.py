#!/usr/bin/env python3
"""Build helper for downstream/offload (libihsnpeaks_vk.a) in release scripts."""

from __future__ import annotations

import os
import shutil
import subprocess
from pathlib import Path


def _find_glslc() -> str | None:
    p = shutil.which("glslc")
    if p:
        return p
    cand = Path("/usr/local/VulkanSDK/default/bin/glslc")
    if cand.is_file() and os.access(cand, os.X_OK):
        return str(cand)
    return None


def ensure_offload(
    root: Path,
    build_root: Path,
    cc: str,
    *,
    ar: str = "ar",
    strip: str = "strip",
    foreign_bridge: bool = True,
    glibc_cc: str | None = None,
    glibc_strip: str | None = None,
    jobs: int | None = None,
) -> tuple[Path | None, Path | None]:
    """Build downstream/offload/libihsnpeaks_vk.a if glslc is available.
    Returns (offload_include_dir, offload_lib_path), or (None, None) if disabled."""
    if os.environ.get("VULKAN", "1") == "0":
        return None, None
    if not _find_glslc():
        print("Warning: glslc not found; building release without Vulkan offload.", flush=True)
        return None, None

    offload_dir = root / "downstream" / "offload"
    out_dir = build_root / "offload"
    out_dir.mkdir(parents=True, exist_ok=True)
    make_jobs = jobs if (jobs is not None and jobs > 0) else (os.cpu_count() or 4)
    cmd = [
        "make",
        "-C",
        str(offload_dir),
        f"-j{make_jobs}",
        f"BUILD_DIR={out_dir}",
        f"CC={cc}",
        f"AR={ar}",
        f"STRIP={strip}",
        f"FOREIGN_BRIDGE={1 if foreign_bridge else 0}",
    ]
    if glibc_cc:
        cmd.append(f"GLIBC_CC={glibc_cc}")
    if glibc_strip:
        cmd.append(f"GLIBC_STRIP={glibc_strip}")

    print("+ " + " ".join(cmd), flush=True)
    subprocess.run(cmd, cwd=root, check=True)
    return offload_dir, out_dir / "libihsnpeaks_vk.a"
