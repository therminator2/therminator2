#!/usr/bin/env python3
"""Merges the output of the jobs submitted with submitNoNumpy.py, one directory per parameter set.

The jobs of one submission write to <outputdir>/H<H>_E<E>_D<D>_file<N>/ (one directory per job, N = 1 ... NoFiles)
and their SLURM logs to <outputdir>/out/slurm-<job>_<task>.out. For every parameter set H<H>_E<E>_D<D> found in
<outputdir>, this script
  - merges <set>_file*/sr/event*.root into <outputdir>/<set>/events.root with hadd,
  - merges <set>_file*/controlHists.root (histograms of the Coulomb afterburner) into <outputdir>/<set>/controlHists.root,
  - copies the other files of <set>_file<ref>/sr (events.ini, SR.ini, fmultiplicity_*.txt) to <outputdir>/<set>/,
    for reference; <ref> is the highest job number of the set unless given with --reference,
  - copies the SLURM log of that job (the one that prints "par3 = .../<set>_file<ref>") to <outputdir>/<set>/,
  - removes the directories <set>_file* whose files were merged.
Directories of jobs without event files (failed or still running) are kept and listed at the end.
Needs hadd in PATH (source thisroot.sh first). Try it with --dry-run first: the removal cannot be undone.

Usage: mergeJobOutput.py <outputdir> [--dry-run] [--keep] [--reference N]
"""

import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

JOB_DIR = re.compile(r"^(H[^_]+_E[^_]+_D[^_]+)_file(\d+)$")
EVENT_FILE = re.compile(r"^event\d{3}\.root$")


def run_hadd(target, sources, dry_run):
    """Merges sources into target with hadd; returns True on success."""
    command = ["hadd", "-f", str(target)] + [str(s) for s in sources]
    print(f"    hadd -f {target} <{len(sources)} files>")
    if dry_run:
        return True
    result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode != 0 or not target.is_file():
        print(f"    ERROR: hadd failed (exit code {result.returncode}):\n{result.stdout}")
        return False
    return True


def find_log(log_dir, job_dir_name):
    """The newest SLURM log in log_dir of the job that ran in the directory job_dir_name, or None."""
    pattern = re.compile(r"^par3 = .*/" + re.escape(job_dir_name) + r"/?$", re.MULTILINE)
    logs = [log for log in log_dir.glob("slurm-*.out") if pattern.search(log.read_text(errors="replace"))]
    return max(logs, key=lambda log: log.stat().st_mtime) if logs else None


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("outputdir", type=Path, help="output directory of one submission (outputdir in submitNoNumpy.py)")
    parser.add_argument("--dry-run", action="store_true", help="only print what would be done")
    parser.add_argument("--keep", action="store_true", help="do not remove the job directories")
    parser.add_argument("--reference", type=int, help="job number whose sr files and log are copied (default: the highest)")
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

    incomplete = []
    failed_sets = []
    for name in sorted(sets):
        jobs = sets[name]
        print(f"\n{name}: {len(jobs)} job directories")
        target_dir = outputdir / name
        if not args.dry_run:
            target_dir.mkdir(exist_ok=True)

        # Event files and histograms of the jobs; jobs without event files are not merged and not removed
        event_files, hist_files, merged_jobs = [], [], []
        for number in sorted(jobs):
            job = jobs[number]
            events = sorted(f for f in (job / "sr").glob("event*.root") if EVENT_FILE.match(f.name))
            if not events:
                incomplete.append(job)
                continue
            event_files += events
            merged_jobs.append(number)
            hists = job / "controlHists.root"
            if hists.is_file():
                hist_files.append(hists)
        print(f"  {len(merged_jobs)} jobs with event files, {len(jobs) - len(merged_jobs)} without")
        if not merged_jobs:
            failed_sets.append(name)
            continue

        ok = run_hadd(target_dir / "events.root", event_files, args.dry_run)
        if ok and hist_files:
            ok = run_hadd(target_dir / "controlHists.root", hist_files, args.dry_run)
        if not ok:
            failed_sets.append(name)
            continue

        # Reference files: sr of one job (without its event files, which are in events.root) and its log
        reference = args.reference if args.reference is not None else max(merged_jobs)
        if reference not in jobs:
            print(f"  WARNING: no job directory {name}_file{reference}, no reference files copied")
        else:
            for f in sorted((jobs[reference] / "sr").iterdir()):
                if f.is_file() and not EVENT_FILE.match(f.name):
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
            for number in merged_jobs:
                if args.dry_run:
                    print(f"    remove {jobs[number].name}")
                else:
                    shutil.rmtree(jobs[number])
            if not args.dry_run:
                print(f"  removed {len(merged_jobs)} job directories")

    if incomplete:
        print(f"\nKept {len(incomplete)} job directories without event files:")
        for job in incomplete:
            print(f"  {job.name}")
    if failed_sets:
        print(f"\nNot merged: {', '.join(failed_sets)}")
        sys.exit(1)


if __name__ == "__main__":
    main()
