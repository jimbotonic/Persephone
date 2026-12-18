# Persephone

Epidemic Spread in Hierarchical Network Models

### Installation

Julia 1.12. The project file pulls [Adjacently](https://github.com/jimbotonic/Adjacently.jl)
from GitHub; from the repository root:

```
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

### Usage

Run from the repository root. Generated files go to `copenhagen/out/`.

| Script | What it does |
|---|---|
| `julia --project=. test/runtests.jl` | SEIR unit tests on small made-up contact streams, then checks on the Copenhagen files |
| `julia --project=. copenhagen/full-data.jl [rssi_min]` | Whole-period contact graph: statistics, MGS v3 and compressed BG files (decoded back and compared), drawing |
| `julia --project=. copenhagen/time-data.jl [rssi_min]` | SEIR epidemics, 100 seeded runs with a random seed person and 100 with the highest-PageRank person |
| `julia --project=. copenhagen/clusters.jl` | MCL and hierarchical clustering of the contact graph |

`rssi_min` (e.g. `-75`) keeps only detections at or above that signal strength in dBm.

The code is split into `copenhagen/data.jl`, which reads the Bluetooth data into a
contact stream of 5-minute bins, and `copenhagen/seir.jl`, which holds the model.
`data.jl` reads the raw `bt_symmetric.csv`, so it keeps the signal strength and the
full 28-day window; it reproduces the 2020 export `bt-detected-internal.csv` exactly.

#### Changes from the 2020 version

The 2020 figures in `copenhagen/plots/` came from a single unseeded run and are not
reproduced exactly by the current code:

- the simulation covers all 8,064 bins (the 2020 loop stopped at 8,000);
- a person is infectious for exactly the infectious period (the 2020 clock gave one bin more);
- the recorded counts include the state after the last bin;
- every run takes its random numbers from its own seeded generator.

The highest-PageRank seed is still study ID 13. It is chosen from the contacts of the
whole period, so that scenario uses contacts that happen after the epidemic starts.

### Data

`copenhagen/data/` holds the Bluetooth interaction data of the Copenhagen Networks Study
and files derived from it. These data are released under the MIT License, not under this
repository's GPL-3.0 licence; see [`copenhagen/data/LICENSE`](copenhagen/data/LICENSE).
If you use them, cite:

> Sapiezynski, P., Stopczynski, A., Lassen, D. D. & Lehmann, S. Interaction data from the
> Copenhagen Networks Study. *Scientific Data* 6, 315 (2019).
> https://doi.org/10.1038/s41597-019-0325-x

Dataset: https://doi.org/10.6084/m9.figshare.7267433
