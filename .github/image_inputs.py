#!/usr/bin/env python3
"""Print a hash of everything that goes into the image.

The inputs are the Dockerfile, envs/environment.yml and every source of a COPY or ADD
instruction, read from the Dockerfile itself. A form that cannot be followed is an error,
so that a file is never left out silently. Run from the repository root.
"""
import hashlib
import json
import re
import shlex
import subprocess
import sys


def sources(dockerfile):
    """Files of the build context that COPY and ADD bring into the image."""
    text = "\n".join(line for line in dockerfile.splitlines() if not line.lstrip().startswith("#"))
    text = re.sub(r"\\[ \t]*\n", " ", text)
    found = []
    for line in text.splitlines():
        match = re.match(r"\s*(COPY|ADD)\s+(.*)", line, re.IGNORECASE)
        if not match:
            continue
        rest = match.group(2).strip()
        flags = []
        while rest.startswith("--"):
            flag, _, rest = rest.partition(" ")
            flags.append(flag)
            rest = rest.strip()
        if any(flag.startswith("--from=") for flag in flags):
            continue  # from another stage or image, both named in the Dockerfile
        words = json.loads(rest) if rest.startswith("[") else shlex.split(rest)
        for source in words[:-1]:
            if "$" in source or "://" in source or source.startswith(("<<", "git@")):
                sys.exit(f"image_inputs.py cannot follow this source: {source}")
            found.append(source.lstrip("/") or ".")
    return found


def git_entries(path):
    """Mode, content id and name of the tracked files under `path`."""
    out = subprocess.run(["git", "ls-files", "-s", "--", path],
                         check=True, capture_output=True, text=True).stdout
    if not out:
        sys.exit(f"image_inputs.py: no tracked file matches {path}")
    return out.splitlines()


def main():
    with open("Dockerfile") as handle:
        paths = ["Dockerfile", "envs/environment.yml"] + sources(handle.read())
    entries = sorted({entry for path in paths for entry in git_entries(path)})
    print("\n".join(entries), file=sys.stderr)
    print(hashlib.sha256("\n".join(entries).encode()).hexdigest())


if __name__ == "__main__":
    main()
