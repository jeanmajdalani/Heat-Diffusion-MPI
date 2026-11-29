# Heat-Diffusion-MPI

Parallel 2D heat diffusion on the unit square with MPI over Tailscale
(Parallel Programming course project). Explicit scheme, alpha = 1,
Dirichlet boundaries.

## Status

| Part | Content | State |
| --- | --- | --- |
| 0 | Cluster (Ubuntu 24.04, Tailscale, SSH, Open MPI 4.1.6) | done (3 machines: `heat-jean`, `heat-node1`, `heat-node2`) |
| 1 | Serial solver + convergence study | done (observed order about 2.0, `results/convergence.csv`) |
| 2 | MPI 1D strips | done (bit-for-bit identical to serial, `tests/compare_all.sh strips`, 102/102) |
| 3 | MPI 2D blocks | done (identical to serial, `tests/compare_all.sh blocks` 102/102, `tests/halo_check.sh` 75/75) |
| 4 | Performance study | done (`results/`, model: `scripts/perf_model.py`) |

## Build

Requires a C++17 compiler and CMake. MPI is optional for the serial
solver and will be required for the MPI versions.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

Flags: `-O3 -ffp-contract=off` (needed so that results are identical
on x86-64 and ARM).

## Run

```bash
./build/heat --case 1 --N 64 --r 0.2 --steps 500 --out case1.bin
./build/heat --case 2 --N 64 --r 0.2 --steps 500 --out case2.bin
./build/heat --case V --N 32 --r 0.2 --T 0.05 --out V32.bin
python3 tests/test_serial.py
```
## Run with MPI (strips)

```bash
mpirun -np 4 ./build/heat --case 1 --N 256 --r 0.24 --steps 500 --decomp strips
tests/compare_all.sh strips
scripts/benchmark.sh -N "512 1024" -P "1 2 4 8" -R 3 -M "node slot"
```

Strips need P <= N-1. For MPI runs, `t_total`, `t_comp` and `t_comm` are the
maximum over ranks. On the cluster, use `-H cluster/hosts -I tailscale0`
(see `cluster/hosts.example`).

## Run with MPI (blocks) and on the cluster

```bash
mpirun -np 6 ./build/heat --case 1 --N 256 --r 0.24 --steps 500 --decomp blocks
tests/compare_all.sh blocks            # blocks against serial, bit for bit (102 cases)
tests/halo_check.sh                    # halo / topology test, prints "halo_check: 75/75 PASS"
```

`MPI_Dims_create` gives a P_y x P_x grid (P_y >= P_x); a prime P gives P x 1 (same as strips).
Corner ghost cells are never exchanged: the 5-point stencil does not read them.

Several VMs (from the machine that starts the job, here `heat-jean`; the repository must be
at the same commit and built at the same path on every VM):

```bash
cat cluster/hosts_three_names          # heat-jean / heat-node1 / heat-node2, slots=2
mpirun --hostfile cluster/hosts_three_names -np 6 --map-by node \
       --mca oob_tcp_if_include tailscale0 --mca btl_tcp_if_include tailscale0 --mca btl tcp,self \
       ./build/heat --case 1 --N 512 --r 0.24 --steps 500 --decomp blocks --out out.bin
```

Use host *names* in the hostfile (Open MPI 4.1.6 starts the remote daemons over SSH; known
host keys are stored by name). `--map-by node` spreads ranks round-robin over the machines,
`--map-by slot` fills one machine before the next. Never use `--oversubscribe` for timings.
Correctness on 3 machines: `results/correctness_three_machines.txt`.

Ping-pong (latency t_s and bandwidth, per pair of VMs):

```bash
mpicxx -O2 -o cluster/pingpong cluster/pingpong.cpp
mpirun --hostfile cluster/hosts_node1_node2 -np 2 --map-by node ./cluster/pingpong --budget 10 > results/pingpong_x.csv
```

`--budget S` limits the time spent per message size (seconds); `--max-bytes B` caps the largest message.
Output columns: `bytes,reps,t_oneway_s`. Fit t = t_s + bytes * t_w with `scripts/analyze_pingpong.py`.

Benchmark runner options (`scripts/benchmark.sh`): `-b` binary, `-H` hostfile, `-N` sizes, `-P` process counts,
`-R` repetitions (3 or more), `-S` steps, `-r` r value, `-D` decomposition(s), `-M` mapping(s) `node slot`,
`-c` case, `-I` network interface, `-o` output prefix, `-O` extra mpirun options.

Performance model and cluster summary:

```bash
python3 scripts/cluster_summary.py --results results --out results/cluster_summary.csv
python3 scripts/perf_model.py --results results --ts-us 1 --bw-gbs 10
```

## Command-line options

| Option | Meaning |
| --- | --- |
| `--case 1\|2\|V` | 1: four hot edges. 2: top and bottom edges at 1 (corners included), left and right at 0. V: verification problem sin(pi x) sin(pi y), exact solution known |
| `--N` | number of intervals per direction (grid is (N+1) x (N+1)) |
| `--r` | r = alpha*dt/h^2. Values above 0.25 are refused (unstable) |
| `--steps K` or `--T T` | exactly one of: fixed number of steps, or final time. With `--T`, dt is chosen so that T/dt is an integer and r is not exceeded |
| `--out file.bin` | optional output file for the final field |
| `--decomp serial\|strips\|blocks` | decomposition: `serial` (default), `strips` (MPI, 1D rows, run with `mpirun`), `blocks` (MPI, 2D Cartesian grid, run with `mpirun`) |

## Output

- Field file: (N+1)^2 IEEE-754 doubles, little-endian, row-major, i
  (x direction) varies fastest, no header. Boundary nodes included.
- Standard output: one `key=value` line, for example
  `decomp=serial P=1 N=64 steps=500 r=... dt=... T=... t_total=... t_comp=... t_comm=0`.
  Test V adds `err_inf` and `err_l2_h`.
- Timing covers the time-stepping loop only (no initialisation, error
  computation or output).

## Repository layout

| Path | Content |
| --- | --- |
| `src/heat.cpp` | main program (serial) |
| `src/heat_common.hpp` | options, time step, initialisation, output, error norms |
| `tests/test_serial.py` | cases 1, 2, V, stability check, convergence study |
| `scripts/`, `results/` | numerical experiments and their outputs |
| `solutions/` | written solutions of the background-notes Tasks |
| `llm_log/` | AI interaction log (required by the course) |
| `AGENTS.md` | AI logging rules |
| `src/heat_strips.hpp` | MPI strips decomposition |
| `src/heat_blocks.hpp` | MPI blocks decomposition (Cartesian communicator, strided column type) |
| `tests/halo_check.cpp`, `tests/halo_check.sh` | halo exchange and topology test (75 cases) |
| `scripts/decomposition_diagram.py`, `scripts/compare_decomp.py` | layout diagram, strips vs blocks comparison |
| `scripts/cluster_summary.py`, `scripts/perf_model.py` | cluster results aggregation, performance model |
| `results/` | raw CSV/logs of every experiment, figures (`model_*.png`, `decomposition.png`, ...) |
| `tests/compare_all.sh` | serial vs MPI comparison |
| `scripts/benchmark.sh` | benchmark runner (repetitions, node/slot mapping) |
| `scripts/heatmap.py`, `scripts/plot_unstable.py` | heat maps, instability figure |
| `tools/unstable_demo.cpp` | Task 6.7 instability experiment (r above 1/4) |
| `cluster/` | MPI hello world, ping-pong, hostfile template |

## Verification

`python3 tests/test_serial.py` checks boundary values, binary format,
rejection of r > 0.25 and the observed convergence order (about 2.0
for N = 16..256 at T = 0.05, r = 0.2).

## Team

- Jean Majdalani: serial solver, MPI strips, single-VM study, correctness evidence, halo tests, diagrams, integration.
- Yorgo Moussa: MPI blocks solver, written solutions and scientific summary.
- Ali Hassoun: cluster (Tailscale, SSH, hostfiles), ping-pong, multi-VM scaling campaign.

## AI use

All AI interactions are recorded in `llm_log/` (see `AGENTS.md`).
