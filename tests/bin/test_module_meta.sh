#!/bin/bash
#
# Checks that every local module documents its interface in meta.yml
# (CONTRIBUTING.md "Module meta.yml") and that the descriptor matches the
# process declarations in main.nf:
#   - every modules/local/<name>/ has a meta.yml that parses as YAML,
#   - `name` matches the directory,
#   - per process: the meta.yml input entries are the process inputs (meta
#     maps plus every val/path variable, in order) and the output entries
#     are exactly the process `emit:` names (plus optional meta entries),
#   - every process in the file has a tag and a label,
#   - no module, workflow or config file tests `workflow.containerEngine`
#     == or != 'singularity' / 'apptainer' alone: both engines take the same
#     image (CONTRIBUTING.md),
#   - an image of its own for these engines can be switched off with
#     ext.singularity_pull_docker_container, an ubuntu image has a digest,
#     no image has a tag and a digest (apptainer cannot pull it), and no
#     script opens its files to everybody (roadmap Phase 41b).
# Single-process files use top-level input/output; multi-process files use a
# `processes:` list (name, description, input, output).
#
# Runs on the host (python3 + PyYAML).
#
set -euo pipefail

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_DIR="$( cd "${SCRIPT_DIR}/../.." && pwd )"

echo "=== module meta.yml / declaration consistency ==="

python3 - "${REPO_DIR}/modules/local" <<'PYEOF'
import re, sys
from pathlib import Path
import yaml

root = Path(sys.argv[1])
problems = []

def block(body, start, ends):
    """Text of a process section (input:/output:) up to the next section."""
    m = re.search(rf'^\s*{start}:\s*$', body, re.M)
    if not m:
        return ''
    rest = body[m.end():]
    e = re.search(rf'^\s*(?:{"|".join(ends)}):', rest, re.M)
    return rest[:e.start()] if e else rest

def input_names(text):
    names = []
    for line in text.splitlines():
        line = line.split('//')[0]
        for kind, arg in re.findall(r'\b(val|path|env)\s*\(\s*([^,)\s]+)', line):
            names.append(arg.strip('"\''))
        m = re.match(r'\s*(?:val|path)\s+([A-Za-z_]\w*)\s*$', line)
        if m:
            names.append(m.group(1))
    return names

def emit_names(text):
    return re.findall(r'emit:\s*([A-Za-z_]\w*)', text)

def entry_names(entries):
    out = []
    for e in entries or []:
        if isinstance(e, dict):
            out.extend(e.keys())
        else:
            out.append(str(e))
    return out

for d in sorted(p for p in root.iterdir() if p.is_dir()):
    nf, meta = d / 'main.nf', d / 'meta.yml'
    if not nf.exists():
        continue
    if not meta.exists():
        problems.append(f'{d.name}: no meta.yml'); continue
    try:
        doc = yaml.safe_load(meta.read_text())
    except yaml.YAMLError as err:
        problems.append(f'{d.name}: meta.yml does not parse: {err}'); continue
    if doc.get('name') != d.name:
        problems.append(f"{d.name}: name is {doc.get('name')!r}")
    src = nf.read_text()
    procs = {}
    for m in re.finditer(r'^process\s+(\w+)\s*\{', src, re.M):
        nxt = re.search(r'^process\s+\w+\s*\{', src[m.end():], re.M)
        procs[m.group(1)] = src[m.end(): m.end() + nxt.start()] if nxt else src[m.end():]
    if len(procs) == 1:
        documented = {next(iter(procs)): doc}
    else:
        documented = {p.get('name'): p for p in (doc.get('processes') or [])}
        missing = set(procs) - set(documented)
        extra = set(documented) - set(procs)
        if missing: problems.append(f'{d.name}: processes not documented: {sorted(missing)}')
        if extra: problems.append(f'{d.name}: documented processes not in main.nf: {sorted(extra)}')
    for pname, body in procs.items():
        if not re.search(r'^\s*tag\s', body, re.M):
            problems.append(f'{d.name}/{pname}: no tag')
        if not re.search(r'^\s*label\s', body, re.M):
            problems.append(f'{d.name}/{pname}: no label')
        pd = documented.get(pname)
        if pd is None:
            continue
        want_in = input_names(block(body, 'input', ['output', 'when', 'script', 'exec', 'stub']))
        got_in = entry_names(pd.get('input'))
        if got_in != want_in:
            problems.append(f'{d.name}/{pname}: input {got_in} != declared {want_in}')
        want_out = emit_names(block(body, 'output', ['when', 'script', 'exec', 'stub']))
        # nf-core style lists the meta map of tuple outputs too; not an emit
        got_out = [o for o in entry_names(pd.get('output')) if o not in ('meta', 'meta_list')]
        if sorted(got_out) != sorted(want_out):
            problems.append(f'{d.name}/{pname}: output {sorted(got_out)} != emits {sorted(want_out)}')

# modules, workflows and config files choose the singularity image the same
# way for both engines (an == or != against one of them leaves the other out)
repo = root.parent.parent
# a module with an image of its own for the two engines can be told to use the docker
# one (ext.singularity_pull_docker_container). Not eggNOG-mapper: the developers' sif and
# the pipeline's docker image are different builds. An ubuntu image has a digest
for f in sorted((repo / 'modules' / 'local').glob('*/main.nf')):
    text = f.read_text()
    if "workflow.containerEngine in ['singularity', 'apptainer']" in text and not f.parent.name.startswith('eggnog_mapper_') \
            and "['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?" not in text:
        problems.append(f'{f.parent.name}: no task.ext.singularity_pull_docker_container in its container')
    for image in re.findall(r"['\"]([^'\"\s]*\bubuntu[:@][^'\"\s]*)['\"]", text):
        if '@sha256:' not in image:
            problems.append(f'{f.parent.name}: {image} has no digest')
    for image in re.findall(r"['\"]([^'\"\s]+:[^'\"\s/]+@sha256:\w+)['\"]", text):
        problems.append(f'{f.parent.name}: {image} has a tag and a digest, which apptainer refuses')
    if re.search(r'chmod\s.*\b777\b', text):
        problems.append(f'{f.parent.name}: chmod 777')

engine_eq = re.compile(r"containerEngine\s*[!=]=\s*['\"](singularity|apptainer)"
                       r"|['\"](singularity|apptainer)['\"]\s*[!=]=\s*workflow\.containerEngine")
files = [repo / 'main.nf', repo / 'nextflow.config', *repo.glob('modules/local/**/*.nf'),
         *repo.glob('subworkflows/local/**/*.nf'), *repo.glob('conf/**/*.config'),
         *repo.glob('config/**/*.config')]
for f in sorted(files):
    for n, line in enumerate(f.read_text().splitlines(), 1):
        if not line.lstrip().startswith('//') and engine_eq.search(line):
            problems.append(f"{f.relative_to(repo)}:{n}: containerEngine == / != a single "
                            f"engine; test containerEngine in ['singularity', 'apptainer']")

checked = sum(1 for d in root.iterdir() if (d / 'main.nf').exists())
for p in problems:
    print(f'✗ {p}')
print(f'\n{checked} modules checked, {len(problems)} problem(s)')
sys.exit(1 if problems else 0)
PYEOF
