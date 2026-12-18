#!/usr/bin/env python3
"""Print 'image cmd cmd ...' for every container the workflow uses.

The images are read from nextflow.config, so bumping a container version can
never leave this check pointing at the old one. The commands are the ones the
process bodies in modules/local/ actually invoke - a container that no longer
provides one of them breaks a real run hours in, and a stub run cannot see it.
"""
import os
import re
import sys

COMMANDS = {
    "seqkit":    ["seqkit"],
    "nanoplot":  ["NanoPlot"],
    "chopper":   ["chopper", "pigz"],
    "filtlong":  ["filtlong"],
    "minimap2":  ["minimap2", "samtools"],
    "flye":      ["flye", "gzip", "awk"],
    "racon":     ["racon"],
    "medaka":    ["medaka", "medaka_consensus"],
    "dnaapler":  ["dnaapler", "python3"],
    "python":    ["python3"],
    "checkv":    ["checkv", "diamond", "cp"],
    "pharokka":  ["pharokka.py", "pharokka_plotter.py", "pharokka_multiplotter.py", "cp"],
    "phageterm": ["phageterm", "pip", "gzip"],
    "blast":     ["blastn", "makeblastdb"],
}

root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
config = open(os.path.join(root, "nextflow.config")).read()

registry = "docker.io"
m = re.search(r"^\s*registry\s*=\s*'([^']+)'", config, re.M)
if m:
    registry = m.group(1)

params = dict(re.findall(r"^\s*(\w+)\s*=\s*'([^']+)'", config, re.M))

def resolve(image):
    """Apply Nextflow's rule: prepend the registry only to a bare repo name."""
    image = image.strip()
    if image.startswith("params."):
        image = params.get(image.split(".", 1)[1], image)
    head = image.split("/")[0]
    if "/" in image and ("." in head or ":" in head or head == "localhost"):
        return image
    return f"{registry}/{image}"

# Any process that calls a bin/ script needs an interpreter for it inside its
# own container. Deriving that from the module source means a process moved to
# a different container cannot silently lose its interpreter - which is exactly
# how COVERAGE and SIMILARITY failed the first time they ran for real.
def script_requirements():
    import glob
    need = {}
    for path in glob.glob(os.path.join(root, "modules", "local", "*.nf")):
        src = open(path).read()
        for block in re.split(r"^process\s+\w+\s*\{", src, flags=re.M)[1:]:
            m = re.search(r"label\s+'(\w+)'", block)
            if not m:
                continue
            label = m.group(1)
            body = block.split("stub:")[0]
            if re.search(r"\b[\w.-]+\.py\b", body):
                need.setdefault(label, set()).add("python3")
    return need


for label, cmds in script_requirements().items():
    COMMANDS.setdefault(label, [])
    for c in cmds:
        if c not in COMMANDS[label]:
            COMMANDS[label].append(c)

seen, missing = {}, []
for label, image in re.findall(r"withLabel:\s*(\w+)\s*\{\s*container\s*=\s*([^}]+?)\s*\}", config):
    image = image.strip().strip("'\"")
    cmds = COMMANDS.get(label)
    if cmds is None:
        missing.append(label)
        continue
    seen[label] = (resolve(image), cmds)

for label in COMMANDS:
    if label not in seen:
        missing.append(label)

if missing:
    sys.stderr.write(
        "container labels in nextflow.config and in this file disagree: "
        + ", ".join(sorted(set(missing))) + "\n")
    sys.exit(1)

for label, (image, cmds) in seen.items():
    print(image, *cmds)
