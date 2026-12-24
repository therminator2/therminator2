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
- **Local**: `source ~/UniGen-2.3/set.sh`, then `make`, with Homebrew ROOT 6.42 (C++20). `~/UniGen-2.3` is a copy of
  the GSI one with `base/` rebuilt for macOS (`make -B -C base all` in `~/UniGen-2.3`; `libUniGen.so` and
  `UniGenDict_rdict.pcm` in its `lib/`); its `set.sh` has the local paths, the GSI version is kept as `set.sh.gsi`.
- **GSI**: Debian 12 container, gcc 12, ROOT 6.36.02 from `/cvmfs/hadessoft.gsi.de/install/debian12/` (built with C++17:
  one harmless warning per file about the standard mismatch), UniGen in
  `/lustre/hades/user/harabasz/unigen_new/UniGen-2.3_debian12`. `UniGenDict_rdict.pcm` must be copied from UniGen's
  `base/` to its `lib/`, otherwise saving the first UniGen event segfaults. Jobs submitted from inside the container run
  in the same image on the batch nodes, so `submitNoNumpy.py` then calls `jobScript_SL.sh` directly; submitted from
  outside a container (detected by `SINGULARITY_CONTAINER`/`APPTAINER_CONTAINER` or `/.singularity.d`), it starts it
  through `wrap.sh`, which runs it in the Debian 12 VAE container on the worker node. The GSI working copy is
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
  `Model_SR::GetMaxR()`), the program exits with code 3 and a message instead of producing NaN. `Model_SR::SetR` also
  sets the volume of the sampled hypercube (before, multiplicities after `AdjustRadius` were scaled by the starting radius
  over the final one, so the radius came out wrong).
- `./therm2_srlimit [fomodel/SR.ini] [-H min:max:step] [-delta min:max:step]` prints the largest H for each δ at which
  `protons_req` is reached below the speed of light (semi-analytic, A = 0), and a map of the H–δ grid. It agrees with
  `AdjustRadius` within its statistical error.

## Physics conventions (deliberate, don't "fix")

- **UniGen output stores positions and times in GeV⁻¹**, not fm (other savers convert with `kHbarC`). Analysis macros
  rely on it. The same holds for the UrQMD-header T0 fallback and the time axis of the Coulomb control histograms.
- Coulomb afterburner: velocity Verlet with retarded Liénard–Wiechert fields, r-RESPA sub-steps for close pairs
  (`CoulombSubsteps*`), sibling cut-off for decay daughters (`CoulombSiblingMinDistance`), and charges as uniformly
  charged spheres of radius `CoulombMinDistance` (1 fm) — this softening fixed particles being accelerated to the speed
  of light in close encounters. Quantities are typed with mp-units. Events with no particle of finite kinematics are
  skipped by the afterburner.
- Before freeze-out, the field of the primaries comes from straight-line extrapolations (needed for charge
  conservation; control histograms `hRetSourceKind`, `hExtrapDepth*`). By default the fireball is extrapolated with
  each particle's own velocity and without a limit. `CoulombExtrapolateWithFlow` uses the SR flow velocity at the
  freeze-out position instead (flow profile passed from `Model_SR` in `therm2_events.cxx` via `SetFlowProfile`),
  `CoulombRestBeforeExpansion` keeps the charges at rest before `CoulombExpansionDuration` (fm/c) before their
  freeze-out. Spectators always use their own velocity.
- Energy monitors in `controlHists.root` (differences to the end of the first step): `*TotalHamil` is Σ E + ½ q V with
  the retarded potentials (no magnetic term; with Liénard–Wiechert potentials no such sum is conserved),
  `*TotalDarwin` the Darwin energy of the existing non-spectator particles (instantaneous Coulomb + magnetic
  interaction, softened like the forces), conserved to order v²/c². Both grow while particles appear (freeze-out,
  decays); spectators and the fireball before freeze-out act as external sources.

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
   the current directory): m_T / p_T spectra figures and π⁻/π⁺ ratios, one figure per H, ε and rapidity, one panel per δ;
   in `outName/<set>` (next to its `hists2.root`) figures of one parameter set with one panel per rapidity slice
   (`*_rapslices.png`: p_T of π⁻ and π⁺ in one row, π⁻/π⁺ of m_T with the π⁻/π⁺ rapidity ratio as a sixth
   panel, in two rows of three, labelled (a)–(f), to be larger in a paper;
   `drawColumn`, `figureRows`, `drawPanelLabel` in `testDistmt.cc`) and the π⁻/π⁺ rapidity ratio. Curves (components of the
   spectra here, productions in `compareSetups.cc`) in Okabe–Ito colours and, for black and white and colour-blind
   readers, dash patterns (the first, the total, solid; in PNG the dashes are mostly lost on the smooth curves, in EPS
   they are kept; `solidLine` drawn last in a pad keeps the frames of the next pads solid); HADES closed markers with error bars; lower panels: data / model as lines, leaving
   out points where the model is empty or uncertain by more than 50%, in the fixed range 0–2.2 (`kRatioMin`/
   `kRatioMax`; lines leaving it are cut off at the frame, without arrows). The upper pad reaches slightly into the transparent
   lower one (`overlapPads`, `kPadOverlap`; its x axis without labels), so that the label 0 of its y axis, also
   aligned above the edge with `ChangeLabelByValue`, is not clipped at the pad edge. These helpers (`curveColor`, `curveLineStyle`,
   `setCurveStyle`, `solidLine`, `drawModelRatio`, `interpolateModel`) are in `figure_distmt2.C`, shared by both macros. The p_T
   axes of all figures end at 600 MeV/c (`PtMaxDraw`; the spectra are filled up to `PtMax` = 1000). To compare the shapes,
   the model is scaled to the data where they are compared: the ratios π⁻/π⁺ of the m_T spectra at m_T − m₀ =
   400–600 MeV/c² (`scaleToExpRatio`, `kPionRatioNorm*`; scaled also in `hists2.root`), the p_T spectra (each production;
   in `testDistmt.cc` the total and its components by the same factor) at p_T < 600 MeV/c to the maximum of the data
   (highest model bin to highest data point; `ptScaleFactor`, with `kPtScaleToMax = false` to the integral instead;
   `hists2.root` and the cache of `compareSetups.cc` unscaled, the `_nodata` figures too). Integrals from
   `expScaleFactor` (sums of the data and of the interpolated model at the data points); the factors are printed, the
   scaling noted in the figures.
   Reads `<set>/events.root` if merged, otherwise the job directories. Writes only figures and `hists2.root` under
   `outName`; input files are opened read-only. All figures of the plotting macros (also `compareSetups.cc`,
   `drawQ2result_*.cc`) are saved as PNG and EPS (`saveFigure` in `testDistmt.cc`; the EPS page has the size of the
   canvas, 20 cm per 375 pixels, otherwise ROOT shrinks wide canvases but not their line widths).
4. `macro/compareSetups.cc` (from `macro/`: `root -l -b -q 'compareSetups.cc("duration")'`, or `"all"`, optionally
   with parameter sets `"H225_E0_D4,..."`): productions with different afterburner settings in one figure per parameter
   set (the figures and styles of the per-set ones of `testDistmt.cc`, the productions as the curves, but the p_T
   spectra only at mid-rapidity, the only ones published by HADES, `*_pt_midrap.png`; π⁻/π⁺ of m_T in all rapidity
   slices, with the rapidity ratio as the sixth panel, in two rows (a column can have its own `FigureStyle`); lower panels: HADES / model for each production as a line with its colour and dash pattern, without errors; p_T spectra at
   mid-rapidity and π⁻/π⁺ of the rapidity distributions also without data and lower panel, `*_pt_midrap_nodata.png`,
   `*_y_nodata.png`), in
   `/lustre/hades/user/harabasz/compare_b/<comparison>/<set>/`. The comparisons
   (`duration`, `stepsize`, `spectators`, `extrapolation` of case B, and `cases`: A, B and C with 1000 steps, each with
   its main parameter set of `submitNoNumpy.py` (`Setup::set`; one set of figures, in `cases/`), labelled by
   temperature, with the final radius R (last "Round" line of `AdjustRadius` in a SLURM log of the production) and the
   Q² test of the m_T spectra of π⁻, π⁺ and protons as in `drawQ2result_j.cc` (pions from 400 MeV and from 0) in
   `cases/Q2_mt.txt`; all with case B without EM interaction (0 steps) as the first production; all of series
   `_e`, after the `SetR` fix, with `exptrapFireballFlowRestBefore` except where the extrapolation is compared and,
   for the time being, in the production without spectators of `spectators`, `exptrapFireball_nopSpec`), the
   freeze-out temperature written in their figures and the directory names of the productions (`setupDir`, all parts
   explicit, including case and `protons_req`) are in `comparisons()`. The spectra of each production (with the proton m_T spectra) are cached in
   `<production>/hists/<set>/hists_compare.root` (refilled when `events.root` is newer or the cache lacks a spectrum); in one run (e.g. `"all"`) each production
   and set is read once and kept in memory for the other comparisons.

The plotting macros (`testDistmt.cc`, `compareSetups.cc`, `drawQ2result_*.cc`) find the productions under
`lustreUserDir()` of `macro/lustreRoot.h`: `/lustre/hades/user/$USER` on the batch farm, `/u/$USER/lustre/...` (sshfs
mount) on the interactive nodes `lxi*`/`lxg*` (chosen by the host name).

The macros include GSI-only helpers (`/u/harabasz/HistogramTemplate/*.C`, `/u/harabasz/utils/root_utils.h`, HADES
`hphysicsconstants.h`). To test them elsewhere, run a copy with minimal stand-ins for those functions, or with copies
of the real helpers (`ssh lx-pool.gsi.de 'cat /u/harabasz/HistogramTemplate/decorate_twopanels.C'`; `/u` is
mounted on lx-pool, `/lustre` is not, so the produced figures can't be read from there). Locally, macros run with
Homebrew ROOT (`/opt/homebrew/bin/root`, 6.42; 6.34 broke when the macOS SDK it was built against was removed). For
layout checks (overlapping titles and labels), render with the real `decorate_twopanels`: its margins, sizes and
offsets decide the result. The real `decorate_twopanels` transfers the x range between the histogram and the
lower-panel primer **in bin numbers**: a primer must have the binning of the histogram it is drawn with, otherwise the
range comes out wrong (the stand-ins don't reproduce this).

### Experimental data for testDistmt.cc

Not in git: copy them to `macro/` (also at GSI); a missing file gives a warning and figures without data.
- m_T spectra: `pionsNeg2.root`, `pionsPos2.root`, `protons3.root` (5 rapidity ranges, 0–10%, unscaled).
- p_T spectra: HADES analysis files `pim_Standard_20PrecMinEff_25MeVBins_test.root`,
  `pip_Standard_20PrecMinEff_25MeVBin_news.root`. Histograms are named `…_pim_…` in both. Bin `yN` is lab rapidity
  0.09+0.1N … 0.19+0.1N (y_cm = y_lab − 0.74, so `y6` is mid-rapidity); `mult3` = 0–10%, `mult0` = 30–40% (checked
  against HEPData dN/dy). `Mt_Corr_pim_yN_mult3` in the π⁻ file is scaled by 10ᴺ for display (π⁺ and all `Pt_*`
  are not); bins y14–y17 carry an extra factor ~10⁷ in all histograms. `pionsPos2.root` equals the π⁺ file's m_T
  spectra; `pionsNeg2.root` agrees with the π⁻ file's within ~1%.
- Rapidity distributions: `HEPData-ins1796710-v1-root.root` (EPJA 56 (2020) 259), Fig. 6 `Graph1D_y1` = 0–10%.
- `AuAu_exp_Fig3.root` (HEPData Fig. 3) is no longer used: its 0.65 < y < 0.75 spectra are the 30–40% class (the
  label in the paper is wrong), and its errors were lost (√content).

## Working with the user

- At GSI, only copy the files that are needed to the local machine; never run anything there (no ROOT, scripts or
  temporary directories). Anything that must run at GSI is for the user to run.
- Commit only when asked; the user pushes. Commit messages: a one-line summary (`<file or component>: <what>`), then a
  short explanatory body.
- Keep changes consistent with the existing code style; integrate changes from the GSI copy "neatly" (separate,
  well-described commits).
- Deferred topic: the discrepancy in pion p_T spectra between model and data (diagnostics were proposed, not done yet).
