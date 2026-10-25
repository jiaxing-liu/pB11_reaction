# Group meeting document assets

The Chinese guide is [REPO_GROUP_MEETING_ZH.md](../REPO_GROUP_MEETING_ZH.md).
Its [HTML edition](../REPO_GROUP_MEETING_ZH.html) embeds all three SVG figures
and supports offline reading, larger text and browser printing. Repository
source links remain relative, so keep the repository for following those links.

The guide describes code commit `9453a6e94aeb0389a8cb294d055bb266d2d316da`
on `feature/exl50u-fusion-library`, with the coordinator's D1064 checkpoint
observed on 2026-10-25. It does not certify full device windows.

## Reproduction

From the repository root, using a build of that source version:

```sh
./build/benchmark_pb11 --energy-scan > docs/group-meeting/data/energy.csv
./build/benchmark_pb11 --reactivity-scan > docs/group-meeting/data/reactivity.csv
./build/benchmark_pb11 > docs/group-meeting/data/benchmark.txt
./build/thermal_network > docs/group-meeting/data/thermal-network.txt
gnuplot docs/group-meeting/plots.gnuplot
python3 docs/group-meeting/render.py
```

The report renderer requires `markdown-it-py`; it is an authoring dependency,
not a runtime dependency of the fusion library. Gnuplot produces the scientific
plot from the two CSVs. The renderer generates the two schematic SVGs and
the HTML from the Markdown, without online assets or execution of fusion code.

Compile `demo.cpp` against the installed public library, for example:

```sh
c++ -std=c++17 docs/group-meeting/demo.cpp \
  -I /absolute/install/prefix/include \
  /absolute/install/prefix/lib/libpb11.a -o /tmp/pb11-meeting-demo
/tmp/pb11-meeting-demo
```

Use the installation's actual library directory if it differs from `lib`.
The guide's example explicitly selects the legacy instantaneous source model.

## Evidence

`verification-20261025.json` records the observed source/coordinator identities,
154 matching repository file fingerprints from the existing build receipt, the
benchmark executable digest, and the minimal consumer compilation/run.
It records matching file names; the referenced original receipt contains
their individual digests. Raw outputs are in `data/`.

The current task adds documentation, data and presentation assets only. It
does not rerun the full CTest matrix, alter a nuclear model or mutate a host
calculation. The coordinator worktree already contains unrelated pending
changes. Any documentation milestone note must be append-only in STATUS.md,
preserving all prior bytes and the active checkpoint; DECISIONS/ISSUES/RUNS
and all other concurrent files remain outside this task. The observed host
HEAD is provenance, not a claim that the uncommitted D1064 working state is
represented by that commit alone.
