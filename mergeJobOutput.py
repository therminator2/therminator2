#!/usr/bin/env python3
"""Merges the output of the jobs submitted with submitNoNumpy.py, one directory per parameter set.

The jobs of one submission write to <outputdir>/H<H>_E<E>_D<D>_file<N>/ (one directory per job, N = 1 ... NoFiles)
and their SLURM logs to <outputdir>/out/slurm-<job>_<task>.out. For every parameter set H<H>_E<E>_D<D> found in
<outputdir>, this script
  - merges <set>_file*/sr/event???.root into <outputdir>/<set>/events.root and <set>_file*/sr/unigen???.root
    into <outputdir>/<set>/unigen.root with hadd (EventFileType root and unigen in events.ini; with both, a job
    writes both kinds of files),
  - merges <set>_file*/controlHists.root (histograms of the Coulomb afterburner) into <outputdir>/<set>/controlHists.root,
  - copies the other files of <set>_file<ref>/sr (events.ini, SR.ini, fmultiplicity_*.txt) to <outputdir>/<set>/,
    for reference; <ref> is the highest number of the newly merged jobs unless given with --reference,
  - copies the SLURM log of that job (the one that prints "par3 = .../<set>_file<ref>") to <outputdir>/<set>/,
  - removes the directories <set>_file* whose files were merged.
Directories of jobs without output files (failed or still running) are kept and listed at the end.

Adding jobs later: if <set>/events.root or <set>/unigen.root exists, the new jobs are merged into it (not replacing
it). The merged jobs are recorded in <set>/merged_jobs.txt (seed, directory, size and time of the output files), so
that
  - jobs already merged (e.g. kept with --keep) are not merged twice; without --keep they are now removed,
  - jobs with a seed that has already been merged (from a resubmission with the same seeds: submitNoNumpy.py
    starts the seeds from the same prime numbers every time) are not merged, but kept and listed.

Needs hadd in PATH (source thisroot.sh first). Try it with --dry-run first: the removal cannot be undone.

Usage: mergeJobOutput.py <outputdir> [--dry-run] [--keep] [--reference N]
"""

import argparse
import datetime
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

JOB_DIR = re.compile(r"^(H[^_]+_E[^_]+_D[^_]+)_file(\d+)$")
# Output files of a job in sr/ (kind of output: pattern) and the files they are merged into
OUTPUT_FILES = {"event": re.compile(r"^event\d{3}\.root$"), "unigen": re.compile(r"^unigen\d{3}\.root$")}
MERGED_FILES = {"event": "events.root", "unigen": "unigen.root"}
LEDGER = "merged_jobs.txt"


def run_hadd(target, sources, dry_run):
    """Merges sources into target with hadd, through a temporary file, so that target may be one of the sources and
    is replaced only if hadd succeeds; returns True on success."""
    print(f"    hadd -f {target} <{len(sources)} files>")
    if dry_run:
        return True
    temporary = target.with_name(target.name + ".tmp")
    command = ["hadd", "-f", str(temporary)] + [str(s) for s in sources]
    result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode != 0 or not temporary.is_file():
        print(f"    ERROR: hadd failed (exit code {result.returncode}):\n{result.stdout}")
        temporary.unlink(missing_ok=True)
        return False
    os.replace(temporary, target)
    return True


def find_log(log_dir, job_dir_name):
    """The newest SLURM log in log_dir of the job that ran in the directory job_dir_name, or None."""
    pattern = re.compile(r"^par3 = .*/" + re.escape(job_dir_name) + r"/?$", re.MULTILINE)
    logs = [log for log in log_dir.glob("slurm-*.out") if pattern.search(log.read_text(errors="replace"))]
    return max(logs, key=lambda log: log.stat().st_mtime) if logs else None


def read_seed(job):
    """The seed of the job from its events.ini, or None if not found or if the seed is taken from the time."""
    for ini in (job / "sr" / "events.ini", job / "events.ini"):
        if ini.is_file():
            text = ini.read_text(errors="replace")
            randomize = re.search(r"^\s*Randomize\s*=\s*(\d+)", text, re.MULTILINE)
            seed = re.search(r"^\s*Seed\s*=\s*(\d+)", text, re.MULTILINE)
            if randomize and randomize.group(1) != "0":
                return None
            return seed.group(1) if seed else None
    return None


def is_output(path):
    """Whether path is an output file of a job (eventNNN.root, unigenNNN.root)."""
    return any(pattern.match(path.name) for pattern in OUTPUT_FILES.values())


def output_files(job):
    """The output files of the job, by kind of output; kinds without files are left out."""
    files = {}
    if (job / "sr").is_dir():
        for f in sorted((job / "sr").iterdir()):
            for kind, pattern in OUTPUT_FILES.items():
                if pattern.match(f.name) and f.is_file():
                    files.setdefault(kind, []).append(f)
    return files


def fingerprint(outputs):
    """Identifies the output files of one job: names, sizes and modification times."""
    return ",".join(f"{f.name}:{f.stat().st_size}:{f.stat().st_mtime_ns}"
                    for f in sorted((f for files in outputs.values() for f in files), key=lambda f: f.name))


def read_ledger(path):
    """Seeds and fingerprints of the jobs already merged, from the ledger file."""
    seeds, fingerprints = set(), set()
    if path.is_file():
        for line in path.read_text().splitlines():
            fields = line.split("\t")
            if len(fields) >= 3 and not line.startswith("#"):
                if fields[0] != "-":
                    seeds.add(fields[0])
                fingerprints.add(fields[2])
    return seeds, fingerprints


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("outputdir", type=Path, help="output directory of one submission (outputdir in submitNoNumpy.py)")
    parser.add_argument("--dry-run", action="store_true", help="only print what would be done")
    parser.add_argument("--keep", action="store_true", help="do not remove the job directories")
    parser.add_argument("--reference", type=int,
                        help="job number whose sr files and log are copied (default: the highest newly merged)")
    args = parser.parse_args()

    outputdir = args.outputdir.resolve()
    if not outputdir.is_dir():
        sys.exit(f"{outputdir} is not a directory")
    if not args.dry_run and shutil.which("hadd") is None:
        sys.exit("hadd not found: source thisroot.sh first")

    # Parameter sets and their job directories
    sets = {}
    for path in outputdir.iterdir():
        match = JOB_DIR.match(path.name)
        if path.is_dir() and match:
            sets.setdefault(match.group(1), {})[int(match.group(2))] = path
    if not sets:
        sys.exit(f"No directories H*_E*_D*_file* in {outputdir}")
    print(f"{len(sets)} parameter set(s) in {outputdir}: {', '.join(sorted(sets))}")

    incomplete, repeated_seeds, failed_sets = [], [], []
    for name in sorted(sets):
        jobs = sets[name]
        print(f"\n{name}: {len(jobs)} job directories")
        target_dir = outputdir / name
        merged_hists = target_dir / "controlHists.root"
        ledger = target_dir / LEDGER
        merged_seeds, merged_fingerprints = read_ledger(ledger)
        for merged in MERGED_FILES.values():
            if (target_dir / merged).is_file() and not ledger.is_file():
                print(f"  WARNING: {target_dir / merged} exists without {LEDGER}: "
                      f"cannot check whether jobs are merged twice")

        # Sort the jobs: new ones are merged, the ones already merged are only removed,
        # the ones without output files or with a seed already merged are kept
        new_jobs, done_jobs = {}, []
        for number in sorted(jobs):
            job = jobs[number]
            outputs = output_files(job)
            if not outputs:
                incomplete.append(job)
                continue
            seed, stamp = read_seed(job), fingerprint(outputs)
            if stamp in merged_fingerprints:
                done_jobs.append(number)
            elif seed is not None and (seed in merged_seeds or seed in (s for s, _, _ in new_jobs.values())):
                repeated_seeds.append((job, seed))
            else:
                new_jobs[number] = (seed, stamp, outputs)
        print(f"  {len(new_jobs)} new jobs to merge, {len(done_jobs)} merged before, "
              f"{len(jobs) - len(new_jobs) - len(done_jobs)} kept (no output files or seed merged before)")
        for kind in OUTPUT_FILES:
            with_kind = sum(1 for _, _, outputs in new_jobs.values() if kind in outputs)
            if 0 < with_kind < len(new_jobs):
                print(f"  WARNING: only {with_kind} of the {len(new_jobs)} new jobs have {kind}???.root files")

        if new_jobs:
            if not args.dry_run:
                target_dir.mkdir(exist_ok=True)
            ok = True
            for kind, merged_name in MERGED_FILES.items():
                files = [f for _, _, outputs in new_jobs.values() for f in outputs.get(kind, [])]
                if not files:
                    continue
                merged = target_dir / merged_name
                if merged.is_file():
                    print(f"    adding to the existing {merged.relative_to(outputdir)}")
                    files.insert(0, merged)
                ok = ok and run_hadd(merged, files, args.dry_run)
            hist_files = [jobs[n] / "controlHists.root" for n in new_jobs if (jobs[n] / "controlHists.root").is_file()]
            if hist_files and merged_hists.is_file():
                hist_files.insert(0, merged_hists)
            if ok and hist_files:
                ok = run_hadd(merged_hists, hist_files, args.dry_run)
            if not ok:
                failed_sets.append(name)
                continue

            # Record the merged jobs, so that they are never merged again
            if not args.dry_run:
                now = datetime.datetime.now().isoformat(timespec="seconds")
                with ledger.open("a") as f:
                    if ledger.stat().st_size == 0:
                        f.write("# seed\tjob directory\toutput files (name:size:mtime_ns)\tmerged\n")
                    for number, (seed, stamp, _) in new_jobs.items():
                        f.write(f"{seed if seed is not None else '-'}\t{jobs[number].name}\t{stamp}\t{now}\n")

            # Reference files: sr of one job (without its output files, which are merged) and its log
            reference = args.reference if args.reference is not None else max(new_jobs)
            if reference not in jobs:
                print(f"  WARNING: no job directory {name}_file{reference}, no reference files copied")
            else:
                for f in sorted((jobs[reference] / "sr").iterdir()):
                    if f.is_file() and not is_output(f):
                        print(f"    copy {f.relative_to(outputdir)}")
                        if not args.dry_run:
                            shutil.copy2(f, target_dir / f.name)
                log = find_log(outputdir / "out", jobs[reference].name) if (outputdir / "out").is_dir() else None
                if log is None:
                    print(f"  WARNING: no SLURM log of {jobs[reference].name} in {outputdir / 'out'}")
                else:
                    print(f"    copy {log.relative_to(outputdir)}")
                    if not args.dry_run:
                        shutil.copy2(log, target_dir / log.name)

        if not args.keep:
            to_remove = list(new_jobs) + done_jobs
            for number in sorted(to_remove):
                if args.dry_run:
                    print(f"    remove {jobs[number].name}")
                else:
                    shutil.rmtree(jobs[number])
            if to_remove and not args.dry_run:
                print(f"  removed {len(to_remove)} job directories")

    if incomplete:
        print(f"\nKept {len(incomplete)} job directories without event files:")
        for job in incomplete:
            print(f"  {job.name}")
    if repeated_seeds:
        print(f"\nWARNING: kept {len(repeated_seeds)} job directories not merged, because their seeds were merged "
              f"before (resubmission with the same seeds?):")
        for job, seed in repeated_seeds:
            print(f"  {job.name} (seed {seed})")
    if failed_sets:
        print(f"\nNot merged: {', '.join(failed_sets)}")
        sys.exit(1)


if __name__ == "__main__":
    main()
