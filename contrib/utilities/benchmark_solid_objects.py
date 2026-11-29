#!/usr/bin/env python3
# SPDX-FileCopyrightText: Copyright (c) 2026 The Lethe Authors
# SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later

"""
Benchmark the wall time of the DEM solid objects across the pull requests that
modified them, with two examples:

  * the bunny drill (examples/dem/3d-bunny-drill): loading, then drilling from
    the checkpoint of the loading, on 16 MPI ranks by default;
  * the granular dam break with the 20 cm bed
    (examples/dem/3d-dam-break/granular-dam-break.prm, 60 000 particles), on
    4 MPI ranks. The 40 cm bed (granular-dam-break-H-40cm.prm, 120 000
    particles) is not used: it runs too long.

The commits are the master commits of the solid-object pull requests, from the
commit right before the triangle double contact (#1746) to #2235. #1746 keeps
a single contact when a particle touches several triangles of the same solid
surface at the same time. Its commit is skipped: its particle-triangle contact
search contains an infinite while loop, fixed by #1855, so the first point
after the baseline is #1855.

For each commit, the script checks the commit out in its own git worktree
(your checkout is never touched), builds lethe-particles in Release in a single
build directory (the builds after the first one are incremental), runs the
cases and appends the wall times to <work-dir>/results.csv. The runs are
resumable: a commit, case and repetition already measured is skipped.

The physics is identical for every commit: the case files are taken from one
reference commit (--case-ref, the last commit of the list by default). Only the
syntax of the mesh subsection is adapted for the commits before #1914, which
renamed "type = cylinder, grid type = balanced" to
"type = lethe, grid type = cylinder_balanced". By default, the VTU output is
disabled (output frequency = 0) so that the wall time measures the solver and
not the disk; the checkpoints that the bunny drill needs are still written.

Requirements: git, CMake, a C++ compiler, MPI and a deal.II that can build
every commit of the list (deal.II >= 9.7 with MPI, p4est, Trilinos and
magic_enum), a full clone of Lethe (not shallow), Python >= 3.8, and
matplotlib for the plot.

Examples:

  # Show the commits and what is already measured
  ./benchmark_solid_objects.py list --work-dir ~/solid-bench

  # Check that every commit builds and runs (a few time steps per case)
  ./benchmark_solid_objects.py run --work-dir ~/solid-bench \\
      --dealii-dir ~/software/dealii/install --jobs 16 --smoke-test

  # Full benchmark, 3 repetitions
  ./benchmark_solid_objects.py run --work-dir ~/solid-bench \\
      --dealii-dir ~/software/dealii/install --jobs 16 --repeats 3

  # Plot the evolution of the wall times
  ./benchmark_solid_objects.py plot --work-dir ~/solid-bench --show

When you are done, remove the worktree with
  git worktree remove --force <work-dir>/lethe-src
"""

import argparse
import csv
import datetime
import os
import re
import shlex
import shutil
import signal
import statistics
import subprocess
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

# ---------------------------------------------------------------------------
# Commits
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Commit:
    sha: str
    pr: int
    label: str
    title: str


# Master commits of the solid-object pull requests, in merge order. Each point
# of the benchmark is master right after the merge of the pull request, so it
# also contains the other pull requests merged before it.
COMMITS = [
    Commit("4bd98fb1a647b82f6ec63b3a78f8dc224e6c6e8a", 1804, "baseline",
           "Linear solver: master right before the triangle double contact "
           "(#1746)"),
    Commit("3f0d19d4d11f520c6caa154a665cf1c96c72d793", 1855,
           "double contact",
           "Fix while loop error on contact detection: first working version "
           "of the triangle double contact (#1746), which keeps one contact "
           "when a particle touches two triangles at the same time"),
    Commit("f3632c57b0673dd23497c60e119329a143893b2b", 1865, "solid surface",
           "Dem solid surface"),
    Commit("d3fe303bbefa77121992f8724b6bf18444c0594f", 1928,
           "tangential forces", "Fix tangential forces in solid objects"),
    Commit("8c6ed9c8061fccc83c541704e958404e5559e446", 2122,
           "triangle-particle", "Dem triangle particle"),
    Commit("ea2b7e5466808573078a54fb7f70d1657381ec65", 2176, "triangle opt.",
           "Dem particle triangle optimization"),
    Commit("fd1f81be5862e90e673d1397668a6b36d4ad2227", 2227,
           "packed insertion", "Dem packed insertion triangle"),
    Commit("27aae96daf2ca77b58ce55dd20dc09306f74da40", 2228, "search R-tree",
           "Dem solid surface search speedup"),
    Commit("8e0f492fe11dd5ef278ef8d1bdf7dc8c937fb1c9", 2232, "store R-tree",
           "Dem store the rtree"),
    Commit("b9d4225eca21bafb8fbdf931c93c197cf1d22153", 2235,
           "pairs by triangle",
           "Group the solid-surface mapping pairs by triangle"),
]

# Commits deliberately left out of the benchmark.
SKIPPED = [
    Commit("c9e982e842cb9d8b29bde010bf17803d932ffccb", 1746, "double contact",
           "Dem - Triangle double contact: infinite while loop in the "
           "particle-triangle contact search, fixed by #1855"),
]

# Custom Lethe mesh (#1914): "set type = cylinder" + "set grid type = balanced"
# became "set type = lethe" + "set grid type = cylinder_balanced".
CUSTOM_LETHE_MESH_SHA = "30c17a58cbe9414051ca07a55e073d6375b2da9b"

# ---------------------------------------------------------------------------
# Cases
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Phase:
    name: str
    prm: str
    # Parameter overrides, as "subsection/.../entry" -> value.
    overrides: dict = field(default_factory=dict)
    # Additional overrides of --smoke-test (a few time steps).
    smoke_overrides: dict = field(default_factory=dict)


@dataclass(frozen=True)
class Case:
    name: str
    title: str
    example_dir: str
    files: tuple
    phases: tuple
    default_ranks: int


CASES = {
    "bunny-drill": Case(
        name="bunny-drill",
        title="Bunny drill",
        example_dir="examples/dem/3d-bunny-drill",
        files=("bunny-drill-loading.prm", "bunny-drill.prm",
               "bunny-low-poly.msh"),
        phases=(
            # The loading writes the checkpoint read by the drilling. Its
            # frequency (10000) divides the number of time steps (500000), so
            # the last checkpoint is at the end time on every commit.
            Phase("loading", "bunny-drill-loading.prm",
                  {"restart/checkpoint": "true",
                   "restart/restart": "false"},
                  {"simulation control/time end": "0.001",
                   "restart/frequency": "100"}),
            Phase("drilling", "bunny-drill.prm",
                  {"restart/checkpoint": "false",
                   "restart/restart": "true"},
                  {"simulation control/time end": "0.002"}),
        ),
        default_ranks=16,
    ),
    "dam-break": Case(
        name="dam-break",
        title="Granular dam break (20 cm bed, 60 000 particles)",
        example_dir="examples/dem/3d-dam-break",
        # The 20 cm bed; the 40 cm one (granular-dam-break-H-40cm.prm, twice
        # the particles) runs too long.
        files=("granular-dam-break.prm", "square.msh"),
        phases=(
            Phase("full", "granular-dam-break.prm", {},
                  {"simulation control/time end": "0.005"}),
        ),
        default_ranks=4,
    ),
}

# Applied to every phase. "timer/type = end" prints the TimerOutput summary,
# whose total wall time is recorded next to the one measured by this script.
COMMON_OVERRIDES = {"timer/type": "end"}
NO_OUTPUT_OVERRIDES = {
    "simulation control/output frequency": "0",
    "simulation control/output boundaries": "false",
}

RESULT_FIELDS = [
    "date", "order", "pr", "label", "commit", "commit_date", "case", "phase",
    "ranks", "repeat", "status", "wall_time_s", "lethe_wall_time_s", "log",
]

STATUS_OK = "ok"

# ---------------------------------------------------------------------------
# Small helpers
# ---------------------------------------------------------------------------


def log(message):
    now = datetime.datetime.now().strftime("%H:%M:%S")
    print(f"[{now}] {message}", flush=True)


def fail(message):
    sys.exit(f"error: {message}")


def git(repo, *args, check=True, capture=True):
    result = subprocess.run(["git", "-C", str(repo), *args],
                            check=False, text=True,
                            stdout=subprocess.PIPE if capture else None,
                            stderr=subprocess.PIPE if capture else None)
    if check and result.returncode != 0:
        fail(f"git {' '.join(args)} failed:\n{result.stderr}")
    return result


def git_show_bytes(repo, ref, path):
    result = subprocess.run(["git", "-C", str(repo), "show", f"{ref}:{path}"],
                            check=False, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE)
    if result.returncode != 0:
        fail(f"cannot read {path} at {ref}:\n{result.stderr.decode()}")
    return result.stdout


def is_ancestor(repo, ancestor, commit):
    return git(repo, "merge-base", "--is-ancestor", ancestor, commit,
               check=False).returncode == 0


def default_repo():
    here = Path(__file__).resolve().parent
    result = git(here, "rev-parse", "--show-toplevel", check=False)
    if result.returncode == 0:
        return Path(result.stdout.strip())
    return Path.cwd()


def format_seconds(seconds):
    if seconds is None:
        return "-"
    if seconds >= 3600:
        return f"{seconds / 3600:.2f} h"
    if seconds >= 60:
        return f"{seconds / 60:.1f} min"
    return f"{seconds:.1f} s"


# ---------------------------------------------------------------------------
# Parameter files
# ---------------------------------------------------------------------------

_SUBSECTION = re.compile(r"^\s*subsection\s+(.+?)\s*$")
_END = re.compile(r"^\s*end\s*$")
_SET = re.compile(r"^(\s*)set\s+(.+?)\s*=\s*(.*?)\s*$")


def _normalize(name):
    return " ".join(name.split())


def _prm_entries(lines):
    """Yield (line index, "subsection/.../entry", indentation, value)."""
    stack = []
    for index, raw in enumerate(lines):
        line = raw.split("#", 1)[0].rstrip()
        match = _SUBSECTION.match(line)
        if match:
            stack.append(_normalize(match.group(1)))
            continue
        if _END.match(line):
            if not stack:
                fail(f"unbalanced 'end' at line {index + 1} of a .prm file")
            stack.pop()
            continue
        match = _SET.match(line)
        if match:
            key = "/".join(stack + [_normalize(match.group(2))])
            yield index, key, match.group(1), match.group(3)


def get_prm_value(text, key):
    """Return the last value of an entry, or None if it is absent."""
    value = None
    for _, entry, _, entry_value in _prm_entries(text.splitlines()):
        if entry == key:
            value = entry_value
    return value


def set_prm_values(text, overrides):
    """
    Replace every "set" line of each overridden entry. An entry absent from
    the file is appended in its own subsections at the end (ParameterHandler
    accepts a subsection opened several times). An unknown entry makes Lethe
    stop with a parsing error, so a typo cannot go unnoticed.
    """
    lines = text.splitlines()
    found = set()
    for index, key, indentation, _ in list(_prm_entries(lines)):
        if key in overrides:
            name = key.rsplit("/", 1)[-1]
            lines[index] = f"{indentation}set {name} = {overrides[key]}"
            found.add(key)
    for key, value in overrides.items():
        if key in found:
            continue
        *subsections, name = key.split("/")
        lines.append("")
        for depth, subsection in enumerate(subsections):
            lines.append("  " * depth + f"subsection {subsection}")
        lines.append("  " * len(subsections) + f"set {name} = {value}")
        for depth in reversed(range(len(subsections))):
            lines.append("  " * depth + "end")
    return "\n".join(lines) + "\n"


def mesh_syntax_overrides(text, uses_lethe_mesh_type):
    """Overrides that express the mesh of `text` in the syntax of a commit."""
    if uses_lethe_mesh_type:
        return {}
    if get_prm_value(text, "mesh/type") != "lethe":
        return {}
    grid_type = get_prm_value(text, "mesh/grid type") or ""
    if not grid_type.startswith("cylinder_"):
        fail(f"cannot express the Lethe grid type '{grid_type}' in the mesh "
             "syntax used before #1914")
    return {"mesh/type": "cylinder",
            "mesh/grid type": grid_type[len("cylinder_"):]}


# ---------------------------------------------------------------------------
# Results
# ---------------------------------------------------------------------------


class Results:
    """Append-only CSV; the last row of a measurement wins."""

    def __init__(self, path):
        self.path = path
        self.rows = []
        if path.exists():
            with path.open(newline="") as stream:
                self.rows = list(csv.DictReader(stream))

    def latest(self):
        latest = {}
        for row in self.rows:
            key = (row["commit"], row["case"], row["phase"], row["repeat"])
            latest[key] = row
        return latest

    def is_done(self, sha, case, repeat):
        latest = self.latest()
        return all(
            latest.get((sha, case.name, phase.name, str(repeat)),
                       {}).get("status") == STATUS_OK
            for phase in case.phases)

    def append(self, row):
        new_file = not self.path.exists()
        self.path.parent.mkdir(parents=True, exist_ok=True)
        with self.path.open("a", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=RESULT_FIELDS)
            if new_file:
                writer.writeheader()
            writer.writerow(row)
        self.rows.append({k: str(v) for k, v in row.items()})


def results_path(work_dir, smoke_test):
    name = "results_smoke.csv" if smoke_test else "results.csv"
    return work_dir / name


# ---------------------------------------------------------------------------
# Commit selection
# ---------------------------------------------------------------------------


def select_commits(args, repo):
    commits = list(COMMITS)
    for spec in args.extra_commit or []:
        ref, _, label = spec.partition(":")
        result = git(repo, "rev-parse", "--verify", f"{ref}^{{commit}}",
                     check=False)
        if result.returncode != 0:
            fail(f"unknown commit '{ref}' given to --extra-commit")
        sha = result.stdout.strip()
        subject = git(repo, "log", "-1", "--format=%s", sha).stdout.strip()
        match = re.search(r"\(#(\d+)\)\s*$", subject)
        pr = int(match.group(1)) if match else 0
        commits.append(Commit(sha, pr, label or ref, subject))
    if args.commits:
        wanted = [token.strip().lstrip("#")
                  for token in args.commits.split(",") if token.strip()]
        selected = []
        for token in wanted:
            matches = [c for c in commits
                       if str(c.pr) == token or c.sha.startswith(token)]
            if not matches:
                fail(f"'{token}' matches no commit of the list (see 'list')")
            selected.extend(m for m in matches if m not in selected)
        commits = [c for c in commits if c in selected]
    return commits


def commit_order(commit):
    for index, candidate in enumerate(COMMITS):
        if candidate.sha == commit.sha:
            return index
    return len(COMMITS) + 1000  # extra commits, plotted after the list


def selected_cases(args):
    names = [name.strip() for name in args.cases.split(",") if name.strip()]
    for name in names:
        if name not in CASES:
            fail(f"unknown case '{name}', choose among {', '.join(CASES)}")
    return [CASES[name] for name in names]


# ---------------------------------------------------------------------------
# Build
# ---------------------------------------------------------------------------


def ensure_worktree(repo, source_dir, first_sha):
    if source_dir.exists():
        result = git(source_dir, "rev-parse", "--git-common-dir", check=False)
        if result.returncode != 0:
            fail(f"{source_dir} exists and is not a git worktree; remove it "
                 "or choose another --work-dir")
        return
    source_dir.parent.mkdir(parents=True, exist_ok=True)
    # Forget the worktrees whose directory was deleted, so that the path can
    # be registered again.
    git(repo, "worktree", "prune")
    log(f"Creating the worktree {source_dir}")
    git(repo, "worktree", "add", "--detach", str(source_dir), first_sha)


def build_lethe_particles(args, source_dir, build_dir, commit, log_dir):
    """Check out and build `commit`. Return the executable or None."""
    executable = build_dir / "applications" / "lethe-particles" / \
        "lethe-particles"
    stamp = build_dir / ".benchmark_commit"
    if stamp.exists() and stamp.read_text().strip() == commit.sha and \
            executable.exists():
        return executable

    git(source_dir, "checkout", "--quiet", "--detach", "--force", commit.sha)
    git(source_dir, "clean", "-ffdxq")
    if stamp.exists():
        stamp.unlink()

    build_dir.mkdir(parents=True, exist_ok=True)
    configure = ["cmake", "-S", str(source_dir), "-B", str(build_dir),
                 f"-DCMAKE_BUILD_TYPE={args.build_type}",
                 "-DBUILD_TESTING=OFF"]
    if not (build_dir / "CMakeCache.txt").exists() and shutil.which("ninja"):
        configure += ["-G", "Ninja"]
    if args.dealii_dir:
        configure.append(f"-DDEAL_II_DIR={Path(args.dealii_dir).resolve()}")
    if args.ccache and shutil.which("ccache"):
        configure.append("-DCMAKE_CXX_COMPILER_LAUNCHER=ccache")
    configure += shlex.split(args.cmake_args)
    build = ["cmake", "--build", str(build_dir), "--target",
             "lethe-particles", "--parallel", str(args.jobs)]

    log_dir.mkdir(parents=True, exist_ok=True)
    build_log = log_dir / f"build-pr{commit.pr}-{commit.sha[:8]}.log"
    log(f"Building #{commit.pr} ({commit.sha[:8]}), log: {build_log}")
    start = time.perf_counter()
    with build_log.open("w") as stream:
        for command in (configure, build):
            stream.write("$ " + shlex.join(command) + "\n")
            stream.flush()
            if subprocess.run(command, stdout=stream,
                              stderr=subprocess.STDOUT).returncode != 0:
                tail = build_log.read_text().splitlines()[-25:]
                log("Build FAILED, end of the log:\n    " + "\n    ".join(tail))
                return None
    if not executable.exists():
        log(f"Build finished but {executable} does not exist")
        return None
    stamp.write_text(commit.sha + "\n")
    log(f"Built in {format_seconds(time.perf_counter() - start)}")
    return executable


# ---------------------------------------------------------------------------
# Runs
# ---------------------------------------------------------------------------

_LETHE_TOTAL_WALL_TIME = re.compile(
    r"Total wallclock time elapsed since start\s*\|\s*"
    r"([0-9]+(?:\.[0-9]*)?(?:[eE][+-]?[0-9]+)?)\s*s")


def lethe_wall_time(log_file):
    """Total wall time of the last TimerOutput summary of a Lethe log."""
    try:
        matches = _LETHE_TOTAL_WALL_TIME.findall(log_file.read_text(
            errors="replace"))
    except OSError:
        return None
    return float(matches[-1]) if matches else None


def run_mpi(command, cwd, log_file, timeout):
    """Run `command`; return (status, wall time in seconds)."""
    environment = dict(os.environ, OMP_NUM_THREADS="1",
                       DEAL_II_NUM_THREADS="1")
    start = time.perf_counter()
    with log_file.open("w") as stream:
        stream.write("$ " + shlex.join(command) + "\n")
        stream.flush()
        # Own process group, so that a timeout or Ctrl+C stops every rank.
        process = subprocess.Popen(command, cwd=cwd, stdout=stream,
                                   stderr=subprocess.STDOUT, env=environment,
                                   start_new_session=True)
        try:
            return_code = process.wait(timeout=timeout if timeout > 0 else None)
        except subprocess.TimeoutExpired:
            _stop(process)
            return "timeout", time.perf_counter() - start
        except KeyboardInterrupt:
            _stop(process)
            raise
    elapsed = time.perf_counter() - start
    return (STATUS_OK if return_code == 0 else f"failed({return_code})",
            elapsed)


def _stop(process):
    for sig in (signal.SIGTERM, signal.SIGKILL):
        try:
            os.killpg(process.pid, sig)
        except ProcessLookupError:
            return
        try:
            process.wait(timeout=10)
            return
        except subprocess.TimeoutExpired:
            continue


def prepare_phase_files(case, case_files, run_dir, commit, args, repo):
    """Write the files of `case` in `run_dir`, adapted to `commit`."""
    uses_lethe_mesh_type = is_ancestor(repo, CUSTOM_LETHE_MESH_SHA, commit.sha)
    for name, content in case_files[case.name].items():
        if not name.endswith(".prm"):
            (run_dir / name).write_bytes(content)
    for phase in case.phases:
        text = case_files[case.name][phase.prm].decode()
        overrides = dict(COMMON_OVERRIDES)
        if not args.keep_output:
            overrides.update(NO_OUTPUT_OVERRIDES)
        overrides.update(phase.overrides)
        if args.smoke_test:
            overrides.update(phase.smoke_overrides)
        overrides.update(mesh_syntax_overrides(text, uses_lethe_mesh_type))
        (run_dir / phase.prm).write_text(set_prm_values(text, overrides))
    (run_dir / "output").mkdir(exist_ok=True)


def run_case(args, repo, work_dir, results, commit, commit_date, case,
             case_files, ranks, repeat, executable):
    run_dir = (work_dir / "runs" /
               f"{commit_order(commit):02d}-pr{commit.pr}-{commit.sha[:8]}" /
               case.name / f"repeat-{repeat}")
    if run_dir.exists():
        shutil.rmtree(run_dir)
    run_dir.mkdir(parents=True)
    prepare_phase_files(case, case_files, run_dir, commit, args, repo)

    previous_ok = True
    for phase in case.phases:
        log_file = run_dir / f"{phase.name}.log"
        row = {
            "date": datetime.datetime.now().isoformat(timespec="seconds"),
            "order": commit_order(commit), "pr": commit.pr,
            "label": commit.label, "commit": commit.sha,
            "commit_date": commit_date, "case": case.name,
            "phase": phase.name, "ranks": ranks, "repeat": repeat,
            "status": "", "wall_time_s": "", "lethe_wall_time_s": "",
            "log": str(log_file),
        }
        if not previous_ok:
            row["status"] = "skipped(previous phase failed)"
            results.append(row)
            continue
        command = (shlex.split(args.mpirun) + ["-np", str(ranks)] +
                   shlex.split(args.mpi_args) + [str(executable), phase.prm])
        log(f"#{commit.pr} {case.name}/{phase.name}, {ranks} ranks, "
            f"repeat {repeat}")
        status, elapsed = run_mpi(command, run_dir, log_file, args.timeout)
        lethe_time = lethe_wall_time(log_file)
        row.update(status=status, wall_time_s=f"{elapsed:.3f}",
                   lethe_wall_time_s="" if lethe_time is None
                   else f"{lethe_time:.3f}")
        results.append(row)
        if status == STATUS_OK:
            log(f"    {format_seconds(elapsed)} (Lethe timer: "
                f"{format_seconds(lethe_time)})")
        else:
            previous_ok = False
            tail = log_file.read_text(errors="replace").splitlines()[-15:]
            log(f"    {status} after {format_seconds(elapsed)}, end of "
                f"{log_file}:\n        " + "\n        ".join(tail))


def load_case_files(repo, ref, cases):
    files = {}
    for case in cases:
        files[case.name] = {
            name: git_show_bytes(repo, ref, f"{case.example_dir}/{name}")
            for name in case.files}
    return files


def cmd_run(args):
    repo = Path(args.repo).resolve()
    work_dir = Path(args.work_dir).resolve()
    for tool in ("git", "cmake", shlex.split(args.mpirun)[0]):
        if not shutil.which(tool):
            fail(f"'{tool}' is not in the PATH")
    if git(repo, "rev-parse", "--is-shallow-repository").stdout.strip() \
            == "true":
        fail(f"{repo} is a shallow clone; run 'git -C {repo} fetch "
             "--unshallow origin' first")
    commits = select_commits(args, repo)
    if not commits:
        fail("no commit selected")
    for commit in commits + [Commit(CUSTOM_LETHE_MESH_SHA, 1914, "", "")]:
        if git(repo, "cat-file", "-e", f"{commit.sha}^{{commit}}",
               check=False).returncode != 0:
            fail(f"commit {commit.sha[:8]} (#{commit.pr}) is missing from "
                 f"{repo}; run 'git -C {repo} fetch origin master'")
    cases = selected_cases(args)
    ranks = {"bunny-drill": args.ranks_bunny, "dam-break": args.ranks_dam}
    case_ref = args.case_ref or COMMITS[-1].sha
    case_files = load_case_files(repo, case_ref, cases)

    results = Results(results_path(work_dir, args.smoke_test))
    source_dir = work_dir / "lethe-src"
    build_dir = work_dir / ("build-" + args.build_type.lower())
    log_dir = work_dir / "logs"

    log(f"{len(commits)} commits x {len(cases)} cases x {args.repeats} "
        f"repeats, results in {results.path}")
    log(f"Case files from {case_ref[:8]}; skipped: " +
        ", ".join(f"#{c.pr} ({c.title})" for c in SKIPPED))
    ensure_worktree(repo, source_dir, commits[0].sha)

    for commit in commits:
        todo = [(case, repeat) for repeat in range(1, args.repeats + 1)
                for case in cases
                if args.force or not results.is_done(commit.sha, case, repeat)]
        if not todo:
            log(f"#{commit.pr} ({commit.label}): already measured, skipped")
            continue
        commit_date = git(repo, "log", "-1", "--format=%as",
                          commit.sha).stdout.strip()
        log(f"=== #{commit.pr} {commit.label}: {commit.title} "
            f"({commit.sha[:8]}, {commit_date})")
        executable = build_lethe_particles(args, source_dir, build_dir,
                                           commit, log_dir)
        for case, repeat in todo:
            if executable is None:
                for phase in case.phases:
                    results.append({
                        "date": datetime.datetime.now().isoformat(
                            timespec="seconds"),
                        "order": commit_order(commit), "pr": commit.pr,
                        "label": commit.label, "commit": commit.sha,
                        "commit_date": commit_date, "case": case.name,
                        "phase": phase.name, "ranks": ranks[case.name],
                        "repeat": repeat, "status": "build_failed",
                        "wall_time_s": "", "lethe_wall_time_s": "",
                        "log": str(log_dir)})
                continue
            run_case(args, repo, work_dir, results, commit, commit_date, case,
                     case_files, ranks[case.name], repeat, executable)
    log("Done. Plot with: " + shlex.join(
        [sys.argv[0], "plot", "--work-dir", str(work_dir)] +
        (["--smoke-test"] if args.smoke_test else [])))


# ---------------------------------------------------------------------------
# List
# ---------------------------------------------------------------------------


def cmd_list(args):
    repo = Path(args.repo).resolve()
    work_dir = Path(args.work_dir).resolve()
    results = Results(results_path(work_dir, args.smoke_test))
    latest = results.latest()
    cases = selected_cases(args)
    print(f"Commits benchmarked (results: {results.path}):\n")
    print(f"  {'PR':>6}  {'commit':8}  {'date':10}  "
          + "  ".join(f"{c.name:>11}" for c in cases) + "  title")
    for commit in select_commits(args, repo):
        date = git(repo, "log", "-1", "--format=%as", commit.sha,
                   check=False).stdout.strip() or "?"
        states = []
        for case in cases:
            done = sum(
                all(latest.get((commit.sha, case.name, p.name, str(r)),
                               {}).get("status") == STATUS_OK
                    for p in case.phases)
                for r in range(1, args.repeats + 1))
            states.append(f"{done}/{args.repeats} done")
        print(f"  #{commit.pr:<5}  {commit.sha[:8]}  {date:10}  "
              + "  ".join(f"{s:>11}" for s in states) + f"  {commit.title}")
    print("\nSkipped:")
    for commit in SKIPPED:
        print(f"  #{commit.pr:<5}  {commit.sha[:8]}  {commit.title}")


# ---------------------------------------------------------------------------
# Plot
# ---------------------------------------------------------------------------

# Categorical colors (fixed order), checked for color-vision deficiencies.
# Orange and aqua are below 3:1 contrast on white, hence the direct labels,
# the distinct markers and the summary table.
SERIES_STYLE = {
    "total": ("#257de0", "o"),
    "loading": ("#f47230", "s"),
    "drilling": ("#00b894", "^"),
}
TEXT_PRIMARY = "#191919"
TEXT_SECONDARY = "#666666"
GRID_COLOR = "#e6e6e6"
AXIS_COLOR = "#bdbdbd"


def collect_series(rows, metric):
    """
    Return the commits in plot order and, for each (case, series), the
    wall times of each commit, and the failures for each commit.
    """
    latest = {}
    for row in rows:
        latest[(row["commit"], row["case"], row["phase"], row["repeat"])] = row
    commits = {}
    times = {}
    failures = {}
    for (sha, case, phase, repeat), row in latest.items():
        commits.setdefault(sha, (int(row["order"]), row["pr"], row["label"],
                                 row["commit_date"]))
        if row["status"] != STATUS_OK:
            failures.setdefault(sha, set()).add((case, phase, row["status"]))
            continue
        value = row["lethe_wall_time_s"] if metric == "lethe" \
            else row["wall_time_s"]
        if not value:
            value = row["wall_time_s"]
        times.setdefault((case, phase), {}).setdefault(sha, {})[repeat] = \
            float(value)
    # Bunny drill: total = loading + drilling of the same repetition.
    series = {}
    for (case, phase), per_commit in times.items():
        series[(case, "total" if phase == "full" else phase)] = {
            sha: list(values.values()) for sha, values in per_commit.items()}
    if ("bunny-drill", "loading") in times and \
            ("bunny-drill", "drilling") in times:
        loading = times[("bunny-drill", "loading")]
        drilling = times[("bunny-drill", "drilling")]
        series[("bunny-drill", "total")] = {
            sha: [loading[sha][r] + drilling[sha][r]
                  for r in loading[sha] if r in drilling.get(sha, {})]
            for sha in loading}
    ordered = sorted(commits.items(), key=lambda item: (item[1][0],
                                                        item[1][3]))
    return ordered, series, failures


def summarize(values):
    if not values:
        return None
    return statistics.median(values), min(values), max(values), len(values)


def write_summary(path, ordered, series):
    baseline = {}
    lines = []
    with path.open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(["pr", "label", "commit", "case", "series", "runs",
                         "median_s", "min_s", "max_s", "change_vs_first_%"])
        for (case, name), per_commit in sorted(series.items()):
            for sha, (_, pr, label, _) in ordered:
                stats = summarize(per_commit.get(sha, []))
                if stats is None:
                    continue
                median, low, high, count = stats
                baseline.setdefault((case, name), median)
                change = 100 * (median / baseline[(case, name)] - 1)
                writer.writerow([pr, label, sha, case, name, count,
                                 f"{median:.2f}", f"{low:.2f}", f"{high:.2f}",
                                 f"{change:+.1f}"])
                lines.append(f"  {case:11} {name:8} #{pr:<5} {label:18} "
                             f"{median:9.1f} s  {change:+6.1f} %  "
                             f"(n={count})")
    return lines


def _spread_labels(positions, min_gap):
    """Move label y positions apart by at least min_gap, keeping order."""
    order = sorted(range(len(positions)), key=lambda i: positions[i])
    placed = list(positions)
    for previous, current in zip(order, order[1:]):
        if placed[current] - placed[previous] < min_gap:
            placed[current] = placed[previous] + min_gap
    return placed


def cmd_plot(args):
    import matplotlib
    if not args.show:
        matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    work_dir = Path(args.work_dir).resolve()
    path = Path(args.results) if args.results else \
        results_path(work_dir, args.smoke_test)
    if not path.exists():
        fail(f"no results in {path}; run the 'run' command first")
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    ordered, series, failures = collect_series(rows, args.metric)
    if not series:
        fail(f"no successful run in {path}")

    cases = [case for case in CASES.values()
             if any(key[0] == case.name for key in series)]
    ranks = {}
    repeats = {}
    for row in rows:
        if row["status"] == STATUS_OK:
            ranks.setdefault(row["case"], set()).add(row["ranks"])
            repeats.setdefault(row["case"], set()).add(row["repeat"])

    x_of = {sha: index for index, (sha, _) in enumerate(ordered)}
    tick_labels = [f"#{pr}\n{label}" for _, (_, pr, label, _) in ordered]

    plt.rcParams.update({
        "font.size": 10, "axes.edgecolor": AXIS_COLOR,
        "axes.labelcolor": TEXT_SECONDARY, "xtick.color": TEXT_SECONDARY,
        "ytick.color": TEXT_SECONDARY, "text.color": TEXT_PRIMARY,
    })
    figure, axes = plt.subplots(len(cases), 1, sharex=True,
                                figsize=(max(9.0, 1.05 * len(ordered) + 3.5),
                                         3.9 * len(cases) + 1.2),
                                squeeze=False)
    axes = axes[:, 0]
    right_margin = 2.6  # room for the direct labels, in x units

    for ax, case in zip(axes, cases):
        names = [name for name in ("total", "loading", "drilling")
                 if (case.name, name) in series]
        end_labels = []
        y_max = 0.0
        for name in names:
            color, marker = SERIES_STYLE[name]
            per_commit = series[(case.name, name)]
            xs, medians, lows, highs = [], [], [], []
            for sha, _ in ordered:
                stats = summarize(per_commit.get(sha, []))
                xs.append(x_of[sha])
                if stats is None:
                    medians.append(float("nan"))
                    lows.append(0.0)
                    highs.append(0.0)
                    continue
                median, low, high, _ = stats
                medians.append(median)
                lows.append(median - low)
                highs.append(high - median)
                y_max = max(y_max, high)
            ax.errorbar(xs, medians, yerr=[lows, highs], color=color,
                        linewidth=2, marker=marker, markersize=8,
                        markeredgecolor="white", markeredgewidth=1.5,
                        elinewidth=1, capsize=3, zorder=3,
                        label="total" if len(names) == 1 else name)
            valid = [(x, m) for x, m in zip(xs, medians) if m == m]
            if valid:
                first, last = valid[0][1], valid[-1][1]
                change = 100 * (last / first - 1)
                text = f"{name}  {last:.0f} s" if len(names) > 1 \
                    else f"{last:.0f} s"
                if len(valid) > 1:
                    text += f"\n{change:+.0f} % vs #{ordered[0][1][1]}" \
                        if valid[0][0] == 0 else \
                        f"\n{change:+.0f} % vs first point"
                end_labels.append([valid[-1][0], last, text])

        ax.set_ylim(0, 1.12 * y_max if y_max > 0 else 1)
        for sha, _ in ordered:
            if not any(series[(case.name, name)].get(sha) for name in names):
                ax.text(x_of[sha], 0.03 * ax.get_ylim()[1], "no data",
                        ha="center", va="bottom", fontsize=8,
                        color=TEXT_SECONDARY)
        positions = _spread_labels([label[1] for label in end_labels],
                                   0.13 * ax.get_ylim()[1])
        for (x, _, text), y in zip(end_labels, positions):
            ax.annotate(text, xy=(x, y), xytext=(14, 0),
                        textcoords="offset points", va="center",
                        fontsize=9, color=TEXT_PRIMARY)

        rank_text = "/".join(sorted(ranks.get(case.name, {"?"})))
        ax.set_title(f"{case.title} — {rank_text} MPI ranks", loc="left",
                     fontsize=12, fontweight="bold", color=TEXT_PRIMARY)
        ax.set_ylabel("Wall time (s)")
        ax.grid(axis="y", color=GRID_COLOR, linewidth=0.8)
        ax.set_axisbelow(True)
        for spine in ("top", "right"):
            ax.spines[spine].set_visible(False)
        ax.tick_params(length=0)
        if len(names) > 1:
            ax.legend(loc="lower right", bbox_to_anchor=(1.0, 1.0), ncol=3,
                      frameon=False, fontsize=9, handlelength=2.5)
        ax.set_xlim(-0.5, len(ordered) - 0.5 + right_margin)

    axes[-1].set_xticks(range(len(ordered)))
    axes[-1].set_xticklabels(tick_labels, fontsize=8.5)

    metric = "Lethe TimerOutput total" if args.metric == "lethe" \
        else "wall time of mpirun"
    max_runs = max(len(v) for v in repeats.values()) if repeats else 1
    notes = [f"Each point is master right after the merge of the pull "
             f"request. Metric: {metric}"
             + (f"; markers are the median of up to {max_runs} runs, bars "
                "the min–max." if max_runs > 1 else ".")]
    notes += [f"Skipped: #{c.pr} ({c.title})." for c in SKIPPED]
    if failures:
        labels = {sha: f"#{info[1]}" for sha, info in ordered}
        described = []
        for sha, fails in sorted(failures.items(),
                                 key=lambda item: x_of.get(item[0], 0)):
            statuses = sorted({status for _, _, status in fails})
            if len(statuses) == 1:
                text = statuses[0]
            else:
                text = ", ".join(f"{case}/{phase} {status}"
                                 for case, phase, status in sorted(fails))
            described.append(f"{labels.get(sha, sha[:8])} {text}")
        notes.append("Missing or failed: " + "; ".join(described) + ".")
    figure.suptitle("Wall time of the DEM solid-object benchmarks across "
                    "the solid-object pull requests", x=0.01, ha="left",
                    fontsize=13, fontweight="bold", color=TEXT_PRIMARY)
    figure.text(0.01, 0.005, "\n".join(notes), fontsize=8,
                color=TEXT_SECONDARY, va="bottom", ha="left", wrap=True)
    figure.tight_layout(rect=(0, 0.02 + 0.022 * len(notes), 1, 0.97))

    output = Path(args.output) if args.output else \
        work_dir / ("solid_objects_wall_time"
                    + ("_smoke" if args.smoke_test else "") + ".png")
    figure.savefig(output, dpi=200)
    summary = output.with_suffix(".csv")
    lines = write_summary(summary, ordered, series)
    print(f"Figure: {output}\nSummary table: {summary}\n")
    print("\n".join(lines))
    if args.show:
        plt.show()


# ---------------------------------------------------------------------------
# Command line
# ---------------------------------------------------------------------------


def parse_arguments(argv):
    parser = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawTextHelpFormatter)
    common = argparse.ArgumentParser(add_help=False)
    common.add_argument("--work-dir", default="solid-objects-benchmark",
                        help="directory of the worktree, build, runs and "
                             "results (default: %(default)s)")
    common.add_argument("--smoke-test", action="store_true",
                        help="a few time steps per case, to check that every "
                             "commit builds and runs; separate results file")
    commits = argparse.ArgumentParser(add_help=False)
    commits.add_argument("--repo", default=str(default_repo()),
                         help="Lethe git clone with the full history "
                              "(default: %(default)s)")
    commits.add_argument("--commits",
                         help="comma-separated PR numbers or commit hashes "
                              "of the list to keep, e.g. 1804,2176,2235")
    commits.add_argument("--extra-commit", action="append",
                         metavar="REF[:LABEL]",
                         help="add a commit after the list, e.g. "
                              "origin/master:master (repeatable)")
    commits.add_argument("--cases", default=",".join(CASES),
                         help="comma-separated cases (default: %(default)s)")
    commits.add_argument("--repeats", type=int, default=1,
                         help="runs per commit and case (default: "
                              "%(default)s)")
    subparsers = parser.add_subparsers(dest="command", required=True)

    list_parser = subparsers.add_parser(
        "list", parents=[common, commits],
        help="show the commits and what is already measured")
    list_parser.set_defaults(function=cmd_list)

    run = subparsers.add_parser("run", parents=[common, commits],
                                help="build every commit and run the cases")
    run.add_argument("--dealii-dir",
                     help="deal.II installation (else DEAL_II_DIR or CMake "
                          "search paths)")
    run.add_argument("--jobs", type=int, default=os.cpu_count() or 4,
                     help="build jobs (default: %(default)s)")
    run.add_argument("--build-type", default="Release",
                     help="CMake build type (default: %(default)s)")
    run.add_argument("--cmake-args", default="",
                     help="extra CMake configure arguments, quoted")
    run.add_argument("--no-ccache", dest="ccache", action="store_false",
                     help="do not use ccache even if it is installed")
    run.add_argument("--ranks-bunny", type=int,
                     default=CASES["bunny-drill"].default_ranks,
                     help="MPI ranks of the bunny drill (default: "
                          "%(default)s)")
    run.add_argument("--ranks-dam", type=int,
                     default=CASES["dam-break"].default_ranks,
                     help="MPI ranks of the dam break (default: %(default)s)")
    run.add_argument("--mpirun", default="mpirun",
                     help="MPI launcher (default: %(default)s)")
    run.add_argument("--mpi-args", default="",
                     help="extra launcher arguments, quoted, e.g. "
                          "\"--bind-to core\" or \"--oversubscribe\"")
    run.add_argument("--timeout", type=float, default=4 * 3600,
                     help="seconds before a run is stopped, 0 for none "
                          "(default: %(default)s)")
    run.add_argument("--case-ref",
                     help="commit the case files are taken from (default: "
                          "the last commit of the list)")
    run.add_argument("--keep-output", action="store_true",
                     help="keep the VTU output of the examples (slower, "
                          "measures the disk too)")
    run.add_argument("--force", action="store_true",
                     help="run again what is already measured")
    run.set_defaults(function=cmd_run)

    plot = subparsers.add_parser("plot", parents=[common],
                                 help="plot the evolution of the wall times")
    plot.add_argument("--results", help="results CSV (default: "
                                        "<work-dir>/results.csv)")
    plot.add_argument("--metric", choices=("mpirun", "lethe"),
                      default="mpirun",
                      help="wall time measured around mpirun, or the total "
                           "of Lethe's timer (default: %(default)s)")
    plot.add_argument("--output",
                      help="figure file; the extension sets the format "
                           "(default: <work-dir>/solid_objects_wall_time.png)")
    plot.add_argument("--show", action="store_true",
                      help="also open the figure in a window")
    plot.set_defaults(function=cmd_plot)
    return parser.parse_args(argv)


def main(argv=None):
    args = parse_arguments(sys.argv[1:] if argv is None else argv)
    args.function(args)


if __name__ == "__main__":
    main()
