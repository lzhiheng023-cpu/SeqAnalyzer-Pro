"""Fail when private biological data or generated artifacts enter the repository."""

from __future__ import annotations

import subprocess
import sys
from pathlib import Path


ROOT = Path(__file__).resolve().parents[1]
FORBIDDEN_NAMES = {
    "templates.json",
    "templates.json.bak",
    "key_mutants.json",
    "key_mutants.json.bak",
}
FORBIDDEN_SUFFIXES = {
    ".ab1",
    ".abi",
    ".seq",
    ".fasta",
    ".fa",
    ".fas",
    ".fna",
    ".exe",
    ".msi",
}
FORBIDDEN_PARTS = {
    "__pycache__",
    "build",
    "dist",
    "备份，别动",
}
MAX_FILE_SIZE = 5 * 1024 * 1024


def tracked_files() -> list[Path]:
    result = subprocess.run(
        ["git", "ls-files"],
        cwd=ROOT,
        check=True,
        capture_output=True,
        text=True,
        encoding="utf-8",
    )
    return [ROOT / line for line in result.stdout.splitlines() if line]


def main() -> int:
    problems: list[str] = []
    for path in tracked_files():
        relative = path.relative_to(ROOT)
        lower_name = path.name.lower()
        parts = set(relative.parts)

        if lower_name in FORBIDDEN_NAMES:
            problems.append(f"禁止提交本地模板数据库: {relative}")
        if path.suffix.lower() in FORBIDDEN_SUFFIXES:
            problems.append(f"禁止提交测序原始文件或二进制程序: {relative}")
        if parts & FORBIDDEN_PARTS or any(part.startswith("源码备份_") for part in parts):
            problems.append(f"禁止提交构建或备份目录: {relative}")
        if path.exists() and path.stat().st_size > MAX_FILE_SIZE:
            problems.append(f"文件超过公开仓库上限 5 MiB: {relative}")

    if problems:
        print("公开仓库检查失败：", file=sys.stderr)
        for problem in problems:
            print(f"- {problem}", file=sys.stderr)
        return 1

    print(f"公开仓库检查通过：{len(tracked_files())} 个受版本控制文件。")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
