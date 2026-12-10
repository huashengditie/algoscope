# algoscope

**Step through the iterative algorithms of biostatistics and epidemiology, one
update at a time, on public-health cohorts of older adults.**

This rebuilds, in R, the architecture I designed for my own earlier TypeScript
project [`3d-algo-simulator`](https://github.com/viviannnl/3d-algo-simulator)
(GitHub `@viviannnl`) — the same instrument, pointed at statistical algorithms
instead of sorting and graph traversal, and at cohorts of people aged 60 and
over instead of random arrays.

![Six lessons, each a single frame of a scrubbable trace](docs/lessons.png)

---

## The core idea — *instrument, don't animate*

The algorithm runs **once** and emits a flat list of steps (a **trace**). A
frame is then a pure function of `(prepared data, steps[1..k])` — which is what
makes play, pause, rewind and **scrub** fall out for free, and what lets a
change of cohort, sample size or seed produce a new, correct visualisation: the
trace simply regenerates.

```
controls --> prepare() --> data --> trace() --> steps --> frame_at() --> frame --> view() --> stage
                                                              ^
                                                     transport / scrubber
```

A step is a **delta**, not a snapshot. It carries three separable things:

| field   | meaning                                                      | lives for |
|---------|--------------------------------------------------------------|-----------|
| `patch` | persistent state: parameters, assignments, compartments       | until overwritten |
| `mark`  | transient highlight: the edge being traversed, the proposal   | that step only |
| `stats` | counter increments for the telemetry rail                     | accumulated |

That distinction is the whole reason scrubbing backwards and stepping backwards
can never disagree — and it is asserted directly in `tests/testthat/test-engine.R`.

## What changed from the TypeScript original, and why

| | `3d-algo-simulator` (TypeScript) | `algoscope` (R) |
|---|---|---|
| Content | sorting, BFS/DFS/Dijkstra, BST | EM, IRLS, k-means, Kaplan-Meier, Metropolis-Hastings, SEIR |
| Core contract | `Step[]` → `frameAt()` → `Frame` | `steps` → `frame_at()` → `frame` |
| Playback store | Zustand | Shiny `reactiveValues` + `invalidateLater` |
| Stage | 2D DOM stage with Framer Motion (the repo name predates its switch away from 3D) | drawing primitives → one ggplot2 renderer |
| Families | array view, network view | data view, network view |
| Tests | Vitest | testthat |

Two deliberate departures. First, the original's counters are all integers; a
statistical rail also needs **state readouts** that are not counts at all — a
log-likelihood, a deviance, an acceptance rate — so a stat definition declares
`source = "count"` or `source = "state"` and the engine folds each kind
appropriately. Second, the stage is a list of **drawing primitives**
(`points`, `path`, `step`, `segment`, `ribbon`, `network`, …) rather than two
fixed view shapes, because six statistical lessons need more shapes than two —
but `render_stage()` is still the only function in the package that knows
ggplot2 exists, and no lesson can draw anything the renderer does not define.

## Provenance and prior work

Stated explicitly, because this package is submitted as academic work and the
two repositories sit under different account names.

- **The TypeScript project is my own.** `3d-algo-simulator` is a personal
  project of mine, published under my GitHub account `@viviannnl`; this
  package is published under my own name, Baoyi Huang. Neither is another
  person's work, and no third party's permission is involved.
- **No code was translated.** Every line of R in this repository was written
  for it. The two projects share a design, not an implementation: they are
  written in different languages and they visualise entirely different
  algorithms.
- **Reused from my earlier project:** the architectural idea itself
  ("instrument, don't animate" — the trace/frame/replay model), the phrase
  naming it, and some explanatory wording that I carried across into this
  README and into the header comments of `R/types.R` and `R/engine.R`. That
  text is my own, reused deliberately rather than paraphrased for the sake of
  looking different.
- **New in this project:** the six statistical and epidemiological lessons and
  their derivations, the cohort layer and its caveats, the drawing-primitive
  stage, the state-versus-count telemetry contract, the Monte Carlo ensemble
  in the transmission lesson, and the whole test suite, including the
  validation of each algorithm against its reference implementation.
- **Third-party components** are the R packages this builds on — ggplot2,
  shiny, survival, DT and NHANES — and the two public cohorts credited under
  *Data provenance* below. None of their code is vendored here.

## The course

| # | Lesson | Public-health question | Checked against |
|---|--------|------------------------|-----------------|
| 1 | **EM** for a latent two-group mixture | Is this marker one population of older adults, or two? | monotone log-likelihood; parameter recovery on data drawn from a known mixture |
| 2 | **IRLS** (Fisher scoring) | How does a logistic regression actually find its coefficients? | `glm()`, to 1e-8 on every coefficient and the deviance |
| 3 | **Lloyd's k-means** | Do older adults' risk-factor profiles fall into types? | `stats::kmeans(algorithm = "Lloyd")`, identical labels and WCSS |
| 4 | **Kaplan-Meier** risk-set sweep | How long do older adults survive, when most are still alive? | `survival::survfit()`, estimate and both Greenwood bounds |
| 5 | **Metropolis-Hastings** | How common is hypertension in older adults, with honest uncertainty? | the posterior integrated on a grid |
| 6 | **SEIR** on a care-home contact network | How does one introduction move through a care home? | compartment conservation; coverage response across replications |

Each lesson is one file in `R/` and declares its own pseudocode, counters,
legend and input controls; the interface reads all of that from the catalog, so
adding a lesson puts it in the sidebar, the transport, the rail and the test
suite at once.

## Data provenance

**NHANES 2011–2012, participants aged 60+** (`cohort_nhanes()`, n = 924; 839
complete on the analysis variables). Read from the CRAN **NHANES** package, so
nothing is downloaded at runtime. Two properties matter for interpretation and
are stated on the object and under the stage:

- that table has been **resampled** from `NHANESraw` so it can be treated as a
  simple random sample. **Survey design weights are therefore not applied**,
  and every estimate in these lessons is illustrative rather than nationally
  representative;
- **age is top-coded at 80**, so the oldest participants are indistinguishable
  above that bound.

Hypertension follows the 2017 ACC/AHA threshold (systolic ≥ 130 mmHg or
diastolic ≥ 80 mmHg) on the averaged readings. Diabetes is self-reported
diagnosis.

**Mayo Clinic free light chain cohort, aged 65+** (`cohort_flchain()`, n =
3,498 with 1,723 deaths and up to 14.3 years of follow-up), from
`survival::flchain`. Dispenzieri A et al., *Mayo Clin Proc* 2012;87:517–523.
A random subsample is drawn so the risk-set sweep is short enough to watch.

**The care-home contact network is simulated** (`care_home_network()`): 3
wards, 24 residents in shared rooms, 6 staff, with contact weights ordered
room-mate > staff-resident > ward-mate. It is shaped on published descriptions
of long-term care structure, but it is **not measured contact data**, and no
number produced by the SEIR lesson describes a real facility. Latent period 3
days, infectious period 7 days, and the vaccine effect are illustrative
parameters, not estimates.

## Honest notes

These are in the README rather than buried, because they are the sort of thing
a reader should not have to discover by reading the source.

- **EM converges slowly here, and the lesson says so.** Two heavily overlapping
  components leave the likelihood almost flat along a ridge; EM's convergence
  is only linear, so on the real blood-pressure data it usually reaches the
  iteration cap with the log-likelihood still creeping upward. The trace ends
  with a step that reports exactly that rather than hiding it behind a loose
  tolerance.
- **One SEIR run proves nothing.** A lucky seed at 40% coverage can infect more
  people than an unlucky one at zero — the first version of this lesson did
  exactly that. The stage therefore reports a **60-replication ensemble** at the
  current settings alongside the single run being played, and it is the
  ensemble, not the run, that the test suite checks for a coverage response.
- **These are descriptive demonstrations, not findings.** No lesson adjusts for
  confounding, applies survey weights, or corrects for multiplicity, and
  cluster labels are groupings rather than diagnoses.

## Project layout

```
R/
  types.R       step / algorithm contracts and drawing primitives
  engine.R      frame_at(): replay steps[1..k] into a frame
  view_model.R  trace -> telemetry: counters, pseudocode line, step table
  cohort.R      NHANES 60+, flchain 65+, simulated care-home network
  course.R      the catalog, read as a course with prev/next
  stage.R       the only file that knows ggplot2 exists
  algo_em.R algo_irls.R algo_kmeans.R algo_km.R algo_mh.R algo_seir.R
  app.R         launcher
inst/app/       Shiny interface: sidebar, stage, telemetry rail, transport
tests/testthat/ the correctness-critical layer
```

## Install and run

```r
# from the directory containing the package
install.packages(c("shiny", "ggplot2", "survival", "DT", "NHANES", "testthat"))
install.packages("algoscope", repos = NULL, type = "source")

library(algoscope)
algoscope_app()
```

The interface can also be run straight from a checkout, without installing:

```r
shiny::runApp("inst/app")
```

Keyboard: `space` plays and pauses, `←` / `→` step. Clicking a row in the step
trace jumps the playhead to it; changing any control regenerates the trace.

## Tests

```r
testthat::test_dir("tests/testthat", package = "algoscope")
```

**44 tests, 3,034 assertions, no failures, warnings or skips** (testthat 3e,
R 4.5.3).

The suite covers the correctness-critical layer rather than the interface: the
engine's purity, the contract every lesson must satisfy (checked by looping
over the whole catalog, so new lessons are covered automatically), and each
algorithm against the implementation a statistician would otherwise reach for.

## Licence

MIT. Both this package and the TypeScript project it reworks are my own work;
see **Provenance** above.
