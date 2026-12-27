# Persistent activity in connectome-based spiking models of the Drosophila brain

Code and saved simulation results for the paper "Persistent activity can confound comparisons of connectome-based spiking models of the Drosophila brain" (Vinindu Siriwardhana, 2026).

The main finding: in one connectome-based model of the fly brain, a firing-rate cutoff missed a self-sustaining state. Comparing two model variants without checking for it made them look far more different than they were among trials that went quiet.

Claude (Anthropic) wrote this code under the author's direction. Checks are in `results/audit/`, `scripts/quiet_verify.py` and `scripts/equation_check.py`.

## Quick start: the main result, no downloads

Needs Python 3.13. Run everything from this folder.

```
pip install -r requirements.txt
python scripts/v2_quiet.py report     # 17 inputs: all trials 0.178, quiet trials 0.021
python scripts/quiet_paired.py        # paired drop 0.157 [0.053, 0.274]
python scripts/quiet_verify.py        # second implementation
python scripts/quiet_sensitivity.py   # other list sizes (Table 1) and limits, about 3 minutes
python scripts/fig_quiet.py           # Fig 1
python scripts/fig_timecourse.py      # Fig 2
python scripts/figures.py             # Figs 3 to 5
```

These read the saved spike counts of each trial in `data/derived/topk/v2/`.

## Tracing Figure 1 by hand

1. `data/derived/topk/v2/quiet_male_<input>_<stabiliser>.npz` holds one input. `C` is spikes per trial and cell during the last second of input, `i` the cell numbers, and `late` the activity 200 to 300 ms after the input ended, in spikes/s.
2. A trial is quiet if `late` is at most 2,000.
3. `scripts/v2_quiet.py report` ranks cells, compares the top 20 and writes `results/fix-topk-v2/quiet.csv`.
4. `scripts/fig_quiet.py` plots the columns `all` and `quiet` of that file.

## All three connectomes

The FlyWire cell table is not included, because its labels have no clear reuse licence. Rebuild it (about 100 MB of downloads):

```
python scripts/get_data.py fafb
python scripts/fafb_nodes.py
python scripts/v2_analyse.py A        # compare with results/fix-topk-v2/output_A.txt
python scripts/v2_analyse.py B        # variant with fixed tie-breaking
```

## Running the simulations again

Needs a C++ compiler with OpenMP, about 1.7 GB of downloads, 3 GB of disk space and 16 GB of memory. The program is named `lif.exe` on every system.

```
mkdir -p bin
g++ -O3 -march=native -fopenmp -static -o bin/lif.exe src/lif.cpp
python scripts/get_data.py
python scripts/export_net.py external/Drosophila_brain_model/Completeness_783.csv external/Drosophila_brain_model/Connectivity_783.parquet data/derived/net783.bin
python scripts/build_banc.py
python scripts/build_male.py
python scripts/pilot_build.py
python scripts/v2_quiet.py run 0      # also 1 and 2: the runs behind Fig 1
```

Finished runs are skipped, so move `data/derived/topk/v2` aside to repeat them. Other steps:

| Script | Purpose |
|---|---|
| `v2.py cal MAP` | Choose gain and depression strength (`fafb`, `banc` or `male`) |
| `v2.py test MAP`, `v2.py taste MAP` | Main runs |
| `v2_common.py MAP` | Runaway counts at equal mean input (Fig 4) |
| `v2_duration.py 0` (1, 2) | Runs with 2 s without input |
| `v2_timecourse.py run 0` (1, 2), then `check` | The same trials again, saved over time (Fig 2) |
| `topk_*.py`, `map_test.py`, `maps_verify.py` | First analysis, with the firing-rate cutoff. Superseded, kept for the record |
| `equation_check.py` | Solves the paper's equations 1 to 3 directly and compares every spike with the simulator (needs only `lif.exe`) |
| `match_types.py` | How the cell-type list was made |
| `replay_check.py` | Replay of the original authors' stored spikes. Needs their full repository and a v630 network made with `export_net.py` |

## What is where

- `results/fix-topk-v2/`: the results in the paper, and `design.md`, the rules written before each set of runs. The 2 s test, the paired interval and the sensitivity tests were not pre-specified.
- `results/fix-topk/`, `results/map-test/`: the first analysis. Its runaway rule missed the persistent state. Do not reuse its conclusions.
- `results/audit/`: scripts written by a separate AI agent to check the work. Some need files not included here.

## Naming

`fafb` is FlyWire v783, `banc` is BANC v888, `male` is male CNS v1.0. In the code, "fix" means stabiliser and "tire" means synaptic depression.

## Licences and sources

The code is under the MIT License (`LICENSE`). Data derived from the connectomes keeps its source's terms: see `DATA_SOURCES.md`.
