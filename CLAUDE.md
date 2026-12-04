# THERMINATOR 2 — notes for Claude Code

Fork of THERMINATOR 2 with the Siemens–Rasmussen (SR) freeze-out model, UniGen output and a Coulomb afterburner
(`build/src/CoulombAfterburner.cxx`), used for HADES Au+Au at 1.23A GeV. Work is on the branch
`coulomb-afterburner-fixes`. Production runs on the GSI cluster; this file collects what is not obvious from the code.

## Build and environment

- **C++20 is required** (mp-units 2.5 in `external/mp-units`; the Makefile adds `-std=c++20` after the `root-config`
  flags). gcc 12 has no `<format>`, so mp-units uses the vendored header-only {fmt} in `external/fmt`
  (`-DFMT_HEADER_ONLY`). Don't propose workarounds for older compilers or going back to C++14/17.
- UniGen output is compiled in when `DIR_UNIGEN` is set (UniGen's `set.sh` exports it); the binary then needs
  `libUniGen` in `LD_LIBRARY_PATH` at run time.
- **Local**: `source ~/miniforge3/etc/profile.d/conda.sh; conda activate unigen; source ~/UniGen-2.3/set.sh`, then `make`.
  ROOT 6.36 from conda, built with C++20.
- **GSI**: Debian 12 container, gcc 12, ROOT 6.36.02 from `/cvmfs/hadessoft.gsi.de/install/debian12/` (built with C++17:
  one harmless warning per file about the standard mismatch), UniGen in
  `/lustre/hades/user/harabasz/unigen_new/UniGen-2.3_debian12`. `UniGenDict_rdict.pcm` must be copied from UniGen's
  `base/` to its `lib/`, otherwise saving the first UniGen event segfaults. Jobs submitted from inside the container run
  in the same image on the batch nodes, so `submitNoNumpy.py` calls `jobScript_SL.sh` directly (not through `wrap.sh`,
  which starts the old Debian 10 image and fails with a missing `libssl.so.1.1`). The GSI working copy is
  `/u/harabasz/therminator2_github_new3/therminator2` (a clone; the user pulls there).

## Checks

`OUT=<file.root> WORK=<dir> bash checks/coulomb/run.sh` builds and runs `checks/coulomb/coulomb_evolution_checks.cxx`
(needs `root-config` in PATH). All checks must PASS (99 at the last count). The checks use point charges
(`CoulombMinDistance = 0`) and no spectators; test K reads the repository's `events.ini`/`events_template`, so it must be
updated when Coulomb defaults there change.

## Running and reproducibility

- `./therm2_events events.ini`; SR parameters in `fomodel/SR.ini`, output in `sr/` (`eventNNN.root` and/or
  `unigenNNN.root`, `EventFileType` = `root`, `unigen` or both).
- The cache `sr/fmultiplicity_<hash>.txt` changes the random sequence: to reproduce a cluster job exactly (same seed),
  delete it first.
- `Integrator::AdjustRadius` tunes the radius to `protons_req` using the mean of 16 integrations per round (one
  integration fluctuates by 2–3 protons). With a flow faster than light needed (`(1+|δ|)·tanh²(H R) ≥ 1`, limit
  `Model_SR::GetMaxR()`), the program exits with code 3 and a message instead of producing NaN.

## Physics conventions (deliberate, don't "fix")

- **UniGen output stores positions and times in GeV⁻¹**, not fm (other savers convert with `kHbarC`). Analysis macros
  rely on it. The same holds for the UrQMD-header T0 fallback and the time axis of the Coulomb control histograms.
- Coulomb afterburner: velocity Verlet with retarded Liénard–Wiechert fields, r-RESPA sub-steps for close pairs
  (`CoulombSubsteps*`), sibling cut-off for decay daughters (`CoulombSiblingMinDistance`), and charges as uniformly
  charged spheres of radius `CoulombMinDistance` (1 fm) — this softening fixed particles being accelerated to the speed
  of light in close encounters. Quantities are typed with mp-units. Events with no particle of finite kinematics are
  skipped by the afterburner.

## Cluster workflow

1. `submitNoNumpy.py` (edit `whatsin`, `ParamList`, `NoFiles`): one job per directory
   `/lustre/hades/user/harabasz/<whatsin>/H<H*1000>_E<|int(ε·11)|>_D<int(δ·11)>_file<N>`, logs in `<whatsin>/out/`.
   Seeds are primes. Running it again with the same `whatsin` **adds** jobs: numbering continues after the existing
   jobs and seeds already used by the parameter set are skipped (read from the job directories and `merged_jobs.txt`).
2. `mergeJobOutput.py <outputdir> [--dry-run] [--keep]` (needs `hadd`; only when all jobs are finished): per parameter
   set, merges into `<set>/events.root`, `<set>/unigen.root` and `<set>/controlHists.root`, copies reference `sr` files
   and one SLURM log, records merged jobs (seed + file fingerprint) in `<set>/merged_jobs.txt`, removes merged job
   directories. Re-running after adding jobs merges only the new ones.
3. `macro/testDistmt.cc` (run from `macro/`: `root -l -b -q testDistmt.cc`, the experimental data files are read from
   the current directory): m_T / p_T spectra figures and π⁻/π⁺ ratios, one figure per H and rapidity, one panel per δ.
   Reads `<set>/events.root` if merged, otherwise the job directories.

The macros include GSI-only helpers (`/u/harabasz/HistogramTemplate/*.C`, `/u/harabasz/utils/root_utils.h`, HADES
`hphysicsconstants.h`). To test them elsewhere, run a copy with minimal stand-ins for those functions.

## Working with the user

- Commit only when asked; the user pushes. Commit messages: a one-line summary (`<file or component>: <what>`), then a
  short explanatory body.
- Keep changes consistent with the existing code style; integrate changes from the GSI copy "neatly" (separate,
  well-described commits).
- Deferred topic: the discrepancy in pion p_T spectra between model and data (diagnostics were proposed, not done yet).
