#!/bin/bash
#
# An edit to an imported bin/ module reruns the tasks that use it on -resume
# (roadmap Phase 38b, RW13; review finding W4-02). Nextflow puts in a task's
# hash the script block and the content of the executable bin/ files named in
# it, not the modules those scripts import: a fix in bin/summary_depth.py alone
# left the old 00_summary/ cached. So the script string of such a process holds
# a shell comment naming every sibling module its scripts import, directly or
# through another module:
#     # bin/ modules imported (resume guard): id_columns.py summary_common.py
# Measured on 25.10.7 and 26.04.4: the names count only inside the script
# string (a Groovy comment above it does on 25.10 only), and only for
# executable files, so the imported modules are executable too.
#
# Checked for every process under modules/:
#   - the guard lists exactly the modules its scripts import;
#   - every listed module is executable, in the working tree and in git;
#   - RESULTS_SUMMARY's script also holds the pipeline version (its README and
#     report print it; a version of the same length stayed cached).
#
# Usage: test_import_guards.sh           check
#        test_import_guards.sh --print   print the guard line each process needs
#
# Requires python3 and git.
#
set -euo pipefail

SCRIPT_DIR="$( cd "$( dirname "${BASH_SOURCE[0]}" )" && pwd )"
REPO_DIR="${REPO_DIR:-$( cd "${SCRIPT_DIR}/../.." && pwd )}"

python3 -I - "${REPO_DIR}" "${1:-}" <<'EOF'
import ast, glob, os, re, subprocess, sys

repo, mode = sys.argv[1:3]
modules = {os.path.basename(p)[:-3]: p for p in glob.glob(f"{repo}/bin/*.py")}

def direct(name):
    found = set()
    for node in ast.walk(ast.parse(open(modules[name]).read())):  # imports inside functions too
        if isinstance(node, ast.Import): found |= {a.name.split(".")[0] for a in node.names}
        elif isinstance(node, ast.ImportFrom) and node.module: found.add(node.module.split(".")[0])
    return found & set(modules)

def imported(name):
    seen, todo = set(), [name]
    while todo:
        new = direct(todo.pop()) - seen
        seen |= new; todo += new
    return seen - {name}

passed = failed = 0
def check(ok, desc, detail=""):
    global passed, failed
    print(f"{'✓' if ok else '✗'} {desc}" + ("" if ok or not detail else f": {detail}"))
    passed += ok; failed += not ok

tracked = subprocess.run(["git", "-C", repo, "ls-files", "-s", "bin"], capture_output=True, text=True).stdout
git_mode = {line.split("\t")[1]: line.split()[0] for line in tracked.splitlines()}
guard_re = re.compile(r"^\s*# bin/ modules imported \(resume guard\): (.+)$", re.M)
used = set()
for path in sorted(glob.glob(f"{repo}/modules/**/main.nf", recursive=True)):
    for process, body in re.findall(r"^process (\w+) \{(.*?)^\}", open(path).read(), re.S | re.M):
        script = re.split(r"^\s*stub:", re.split(r"^\s*(?:script|shell):", body, maxsplit=1, flags=re.M)[-1], maxsplit=1, flags=re.M)[0]
        code = re.sub(r"^\s*//.*$", "", script, flags=re.M)
        guards = guard_re.findall(code)
        code = guard_re.sub("", code)
        calls = {m for m in re.findall(r"\b(\w+)\.py\b", code) if m in modules}
        need = set().union(*(imported(m) for m in calls)) - calls if calls else set()
        used |= need
        if mode == "--print":
            if need: print(process, path[len(repo) + 1:], "# bin/ modules imported (resume guard): " + " ".join(f"{m}.py" for m in sorted(need)), sep="\t")
            continue
        listed = {w[:-3] for g in guards for w in g.split()}
        strings = "".join(re.findall(r'"""(.*?)"""', code + "".join(guards), re.S))
        if need or listed:
            in_string = all(any(g in s for s in re.findall(r'"""(.*?)"""', script, re.S)) for g in guards)
            check(listed == need and in_string, f"{process}: guard names the {len(need)} modules its scripts import",
                  f"missing {sorted(need - listed)}, not imported {sorted(listed - need)}" + ("" if in_string else "; outside the script string"))
        if process == "RESULTS_SUMMARY":
            check("${workflow.manifest.version}" in script, "RESULTS_SUMMARY: the script holds the pipeline version")
if mode == "--print": sys.exit(0)
bad = sorted(m for m in used if not os.access(modules[m], os.X_OK) or git_mode.get(f"bin/{m}.py", "100755") != "100755")
check(bool(used) and not bad, f"the {len(used)} imported modules are executable", " ".join(bad) + " (chmod +x, git add)")
print(f"\n=== Results: {passed} passed, {failed} failed ===")
sys.exit(1 if failed else 0)
EOF
