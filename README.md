# SEATL XL

[![C++17](https://img.shields.io/badge/C%2B%2B-17-00599C?logo=cplusplus&logoColor=white)](#build)
[![OpenMP](https://img.shields.io/badge/parallel-OpenMP-2C7A7B)](#how-layer-12-works)
[![Python](https://img.shields.io/badge/benchmarks-Python%203-3776AB?logo=python&logoColor=white)](run_benchmarks.py)
[![Docker](https://img.shields.io/badge/deployment-Docker-2496ED?logo=docker&logoColor=white)](deployment/deploy.md)

A C++17 solver that finds **Super (a,d)-Edge-Antimagic Total Labelings (SEATL)** of complete bipartite graphs K<sub>m,n</sub> for d = 1. An 11-layer constraint solver handles small graphs. Larger graphs go to a 12th layer, a parallel tabu search that scores each candidate move in constant time.

In the recorded benchmark, every run from K<sub>7,7</sub> to K<sub>25,25</sub> produced a labeling that passed an independent check. The median time for K<sub>25,25</sub> (625 edges) was 47.40 s on 1 thread and 9.84 s on 8 threads.

## Contents

- [Problem definition](#problem-definition)
- [Benchmark results](#benchmark-results)
- [Build](#build)
- [Usage](#usage)
- [Architecture](#architecture)
- [How Layer 12 works](#how-layer-12-works)
- [Limitations](#limitations)
- [Project structure](#project-structure)
- [Deployment and integration](#deployment-and-integration)
- [Roadmap](#roadmap)

## Problem definition

For a complete bipartite graph K<sub>m,n</sub>:

- **Vertex labels:** the integers `{1, 2, ..., m+n}`, each used exactly once.
- **Edge labels:** the integers `{m+n+1, ..., m+n+mn}`, each used exactly once.
- **Edge weight:** `w(u, v) = label(u) + label(v) + label(uv)`.
- **Goal:** choose labels so that the edge weights are exactly `{a, a+1, ..., a+mn-1}`, with no gaps or repeats. This is the `d = 1` case.

## Benchmark results

Median wall-clock time over 5 runs per cell, as reported by the solver. All 90 runs were solved, and the benchmark script confirmed for each one that the edge weights were distinct and filled the target range.

| Graph | Edges | 1 thread | 8 threads | Speedup |
|---|---:|---:|---:|---:|
| K<sub>7,7</sub> | 49 | 2.78 ms | 1.03 ms | 2.70x |
| K<sub>10,10</sub> | 100 | 18.10 ms | 6.00 ms | 3.02x |
| K<sub>12,12</sub> | 144 | 52.38 ms | 15.32 ms | 3.42x |
| K<sub>12,15</sub> | 180 | 751.03 ms | 189.30 ms | 3.97x |
| K<sub>15,15</sub> | 225 | 313.10 ms | 119.93 ms | 2.61x |
| K<sub>18,18</sub> | 324 | 689.97 ms | 187.51 ms | 3.68x |
| K<sub>20,20</sub> | 400 | 3.91 s | 1.05 s | 3.72x |
| K<sub>22,22</sub> | 484 | 10.90 s | 2.65 s | 4.11x |
| K<sub>25,25</sub> | 625 | 47.40 s | 9.84 s | 4.82x |

How to read these numbers:

- **Environment.** A laptop with a 16-core, 24-thread Intel CPU and 32 GB of RAM, running Windows 11. The solver was built with g++ 15.2 and the OpenMP command under [Build](#build). Times will differ on other machines.
- **Same search each time.** The solver uses fixed random seeds, so the 5 runs measure timing variation. They do not measure the success rate over different random starts.
- **Speedup.** It ranges from 2.61x to 4.82x on 8 threads. [How Layer 12 works](#how-layer-12-works) explains why it stays below 8x.

The raw data is in [`seatl_benchmark_raw.csv`](seatl_benchmark_raw.csv) and the generated summary is in [`seatl_benchmark_results.md`](seatl_benchmark_results.md). To run the benchmark on your own machine, [build](#build) the solver and then run:

```bash
python3 run_benchmarks.py   # overwrites the two result files above
```

## Build

You need a C++17 compiler. OpenMP is optional, and without it the search runs on one thread.

```bash
# With OpenMP (recommended)
g++ -std=c++17 -O3 -fopenmp \
    seatl_solver.cpp seatl_solver_xl.cpp seatl_cli_xl.cpp \
    -o seatl_cli_xl

# Without OpenMP (single-threaded)
g++ -std=c++17 -O3 \
    seatl_solver.cpp seatl_solver_xl.cpp seatl_cli_xl.cpp \
    -o seatl_cli_xl
```

## Usage

```bash
./seatl_cli_xl M N [-t SECONDS] [-j THREADS] [--no-matrix | --matrix]
```

| Flag | Default | Description |
|---|---|---|
| `M N` | required | Part sizes, for example `20 20` for K<sub>20,20</sub> |
| `-t`, `--time SECONDS` | `60` | Time budget for the search |
| `-j THREADS` | auto | Threads for the tabu search, up to 16 |
| `--matrix` | on | Print the edge-weight matrix |
| `--no-matrix` | off | Leave the matrix out, which makes the output easier to parse |

```bash
# Solve K_{20,20} with a 60 s budget on 8 threads, without the matrix
./seatl_cli_xl 20 20 -t 60 -j 8 --no-matrix
```

The output lists the solve time, the status, search diagnostics, the vertex partition, and the label and weight of every edge. The exit code is `0` when a labeling is found, `1` when none is found and `2` for invalid arguments.

## Architecture

The solver picks a mode from the number of edges:

```mermaid
flowchart TD
    A["K_{m,n} and time budget"] --> B{"m * n > 30?"}
    B -- "no" --> C["Layers 1 to 11<br/>constraint solver"]
    B -- "yes" --> D["Generate seed partitions<br/>that give an integer a"]
    D --> E["Layer 12<br/>parallel tabu search on each seed"]
    E -- "solved" --> F["Labeling"]
    E -- "all seeds fail,<br/>time remains" --> C
    C --> G["Labeling, or no solution found"]
```

**Layers 1 to 11** (`seatl_solver.cpp`):

1. Master formula: computes `a` algebraically and rejects partitions where it is not an integer
2. AC-3 constraint propagation
3. Greedy initialization
4. Iterative-deepening depth-first search
5. Most-constrained-variable ordering
6. Memoization of failed states
7. Restarts with diversification
8. Least-constraining-value ordering
9. Target-slot propagation
10. Partition ordering
11. Local search with min-conflicts repair

**Layer 12** (`seatl_solver_xl.cpp`) avoids listing all `C(m+n, m)` vertex partitions. It tries a short list of seed partitions, starting with the block partition `{1..m}` and `{m+1..m+n}`, and runs a parallel tabu search on each one until a labeling is found.

## How Layer 12 works

For each seed partition, the solver runs a batch of 16 independently seeded attempts, shared between the available threads. Each attempt does the following:

```text
1. Shuffle the edge labels randomly onto the edges.
2. Score the assignment: count target weights that are missing or
   duplicated, and weights that fall outside the target range.
3. Repeat:
   a. Sample up to max(100, mn) random label swaps.
   b. Compute the score change of each swap in O(1).
   c. Apply the best swap that is not tabu. A tabu swap is allowed
      only if it beats the best score so far.
   d. Mark that swap as tabu for 50 iterations.
   e. Stop if the score is 0, because the labeling is valid.
   f. Reshuffle after a long run without improvement.
```

**Constant-time scoring.** Swapping the labels of two edges changes at most 4 weight slots: the old and new weight of each edge. The solver keeps a count of how many edges hit each weight, so it can work out the score change from those slots alone. Rescoring from scratch would visit all `mn` edges for every candidate, which is 400 edges for K<sub>20,20</sub>.

**Parallelism.** The 16 attempts are a fixed batch. The solver waits for all of them to finish, then returns the first success in the batch. The attempts take different amounts of time, so the longest one limits how much extra threads can help.

## Limitations

- The search is heuristic above 30 edges. "No solution found" means the solver ran out of time or options. It does not prove that no labeling exists.
- Only the `d = 1` case is covered.
- A successful attempt does not cancel the others in its batch, so the reported times include that extra work.
- K<sub>25,25</sub> is the largest graph in the recorded benchmark.

## Project structure

```text
.
|-- seatl_solver.hpp / .cpp        Layers 1 to 11
|-- seatl_solver_xl.hpp / .cpp     Layer 12 and mode selection
|-- seatl_cli_xl.cpp               Command-line entry point
|-- seatl_cli_xl                   Prebuilt Linux x86-64 binary
|-- run_benchmarks.py              Benchmark script that produced the results above
|-- bench.sh                       Earlier shell benchmark (expects ./seatl_bench.exe)
|-- seatl_benchmark_raw.csv        One row per benchmark run
|-- seatl_benchmark_results.md     Generated benchmark summary
`-- deployment/                    Dockerfile, Compose file and guide
```

## Deployment and integration

This repository contains the command-line solver only. It has no web frontend or HTTP API. A backend can run the CLI and parse its standard output, ideally with `--no-matrix`.

Container files are in `deployment/`, and [`deployment/deploy.md`](deployment/deploy.md) covers local use, remote hosts and calling the solver from a backend.

## Roadmap

Ideas for larger graphs:

1. **Genetic crossover:** combine good partial assignments from different workers
2. **Simulated annealing:** accept occasional worse moves to escape plateaus
3. **GPU acceleration:** score many candidate swaps in parallel
4. **SAT-based seed selection:** use constraint reasoning to pick better starting partitions
