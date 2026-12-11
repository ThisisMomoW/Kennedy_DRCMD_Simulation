# Third-party source notices

These notices identify the upstream terms for the third-party materials listed
below. They do not assign a project-wide license to Mo Wang's research code,
reports, or numerical results.

## DRCMD 0.1.0

- Upstream: [keithbarnatchez/drcmd](https://github.com/keithbarnatchez/drcmd).
- Pinned commit: `76dc26abdb921025a2710b2826e96efe9b9df800`.
- Authors: Keith Barnatchez and Griffin DesRoches,
  as identified in the package metadata and citation.
- License: GNU General Public License, version 3 or any later version
  (`GPL (>= 3)` in [DESCRIPTION](drcmd/DESCRIPTION)).
- Included materials: the source package under [drcmd/](drcmd/), including its
  documentation, [license text](drcmd/LICENSE), and [citation](drcmd/inst/CITATION).

The vendored package files are unchanged by the GitHub-sharing preparation.
Project diagnostic adapters are separate from the upstream source package.

## SuperLearner 2.0-40

- Upstream: [ecpolley/SuperLearner](https://github.com/ecpolley/SuperLearner).
- Versioned source: [SuperLearner 2.0-40 on CRAN](https://cran.r-project.org/src/contrib/Archive/SuperLearner/SuperLearner_2.0-40.tar.gz).
- Authors and contributors: Eric Polley, Erin LeDell, Chris Kennedy,
  Sam Lendle, and Mark van der Laan. Copyright in the upstream source remains
  with its respective authors and contributors.
- License: GNU General Public License version 3 (`GPL-3` in the upstream
  [package metadata](SuperLearner_DESCRIPTION.txt)). A complete copy is included
  as [SuperLearner-GPL-3.txt](licenses/SuperLearner-GPL-3.txt).

This notice applies to the following saved function snapshots:

| File | Upstream function |
| --- | --- |
| [software/SL.gam_source.txt](SL.gam_source.txt) | `SuperLearner::SL.gam` |
| [upstream-oracle SL.glm snapshot](../diagnostics/drcmd_upstream_oracles/results/SL.glm_source.txt) | `SuperLearner::SL.glm` |
| [feasible-propensity SL.glm snapshot](../diagnostics/drcmd_feasible_logistic_g/results/SL.glm_source.txt) | `SuperLearner::SL.glm` |

The snapshots were captured from the installed SuperLearner 2.0-40 functions for
implementation provenance. Printed bytecode/environment annotations are runtime
metadata; these files are not independently authored implementations. The
snapshots are unchanged by the sharing preparation. The accompanying DESCRIPTION
is the installed package metadata with only the installation-specific `Built`
field omitted. The complete upstream source is available at the versioned CRAN
link above.

These GPL-covered materials are supplied without warranty, including implied
warranties of merchantability or fitness for a particular purpose, as set out in
their licenses. Retain upstream attribution and license notices when
redistributing them; consult the included license texts for the full terms.
