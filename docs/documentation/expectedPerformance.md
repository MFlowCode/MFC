@page expectedPerformance Performance

This page covers optimization techniques for maximum performance with MFC and benchmark results across hardware platforms.

---

## Achieving Maximum Performance

### Case Optimization (Recommended)

The single most impactful optimization is **case optimization**, which can provide **up to 10x speedup** for both CPU and GPU runs.

Case optimization hard-codes your simulation parameters at compile time, which enables aggressive compiler optimizations (loop unrolling, constant propagation, dead code elimination).

**Basic usage:**
```shell
./mfc.sh run case.py --case-optimization -j 8
```

This automatically:
1. Generates optimized source code with your parameters hard-coded
2. Builds an optimized binary for your specific case
3. Runs the simulation with the optimized binary
4. Caches the build for repeated runs with the same parameters

**For batch jobs:**
```shell
./mfc.sh run case.py --case-optimization -j 8 -e batch -N 4 -n 8
```

**Build separately (optional):**
```shell
./mfc.sh build -i case.py --case-optimization -j 8
./mfc.sh run case.py
```

#### When to use case optimization

| Use Case | Recommended? |
|----------|--------------|
| Production simulations | **Yes** |
| Large-scale HPC runs | **Yes** |
| Benchmarking | **Yes** |
| Rapid iteration/debugging | No (rebuilds on parameter changes) |
| Parameter sweeps | No (many different configurations) |

### Other Optimization Flags

| Flag | Description |
|------|-------------|
| `--gpu` | Enable GPU acceleration |
| `-j N` | Parallel build with N threads |
| `--fastmath` | Faster (less precise) floating-point math |

### Profiling for Optimization

Use profiling tools to identify bottlenecks:

**NVIDIA GPUs:**
```shell
./mfc.sh run case.py --nsys    # Timeline profiling (Nsight Systems)
./mfc.sh run case.py --ncu     # Kernel profiling (Nsight Compute)
```

**AMD GPUs:**
```shell
./mfc.sh run case.py --rsys    # Timeline profiling (rocprof-systems)
./mfc.sh run case.py --rcu     # Kernel profiling (rocprof-compute)
```

See @ref running "Running" for detailed profiling instructions.

### Performance Checklist

Before running large simulations:

1. **Build with optimization:** Use `--case-optimization` for production runs
2. **Use GPU acceleration:** Build with `--gpu` on GPU systems
3. **Match ranks to hardware:** One MPI rank per GPU, or match CPU cores
4. **Verify GPU usage:** Check with `nvidia-smi` or `rocm-smi` during runs
5. **Profile first:** Run a short simulation with profiling to identify issues

---

## Benchmark Results

This section summarizes the results of benchmarking MFC on several CPUs and GPU devices.

### Figure of merit: Grind time performance

The following table outlines the observed grind time, which is the performance in nanoseconds per grid point (ns/gp) per equation (eq) per right-hand side (rhs) evaluation (lower is better).
We solve an example 3D, inviscid, 5-equation model problem with two advected species (8 PDEs) and 8M grid points (158-cubed uniform grid).
The numerics are WENO5 finite volume reconstruction and HLLC approximate Riemann solver.
This case is located in `examples/3D_performance_test`.
You can run it via `./mfc.sh run -n <num_processors> -j $(nproc) ./examples/3D_performance_test/case.py -t pre_process simulation --case-optimization` for CPU cases right after building MFC, which will build an optimized version of the code for this case and then execute it.
For benchmarking GPU devices, you will likely want to use `-n <num_gpus>` where `<num_gpus>` should likely be `1`.
If the above does not work on your machine, see the rest of this documentation for other ways to use the `./mfc.sh run` command.

Results are for MFC v4.9.3 (July 2024 release), though numbers have not changed meaningfully since then.
Similar performance is also seen for other problem configurations, such as the Euler equations (4 PDEs).
All results are for the compiler that gave the best performance.
Note:
* CPU results may be performed on CPUs with more cores than reported in the table. We report results for the best performance given the full processor die by checking the performance for different core counts on that device. CPU results are the best performance we achieved using a single socket (or die).
* GPU results are for a single GPU device. For single-precision (SP) GPUs, we performed computation in double-precision via conversion in compiler/software. These numbers are _not_ for single-precision computation. AMD MI250X and MI300A GPUs have multiple compute dies per socket, for which we report results for one _GCD_\* of the MI250X and the entire APU (6 XCDs) of the MI300A. However, one can quickly estimate full device runtime by dividing the grind time number by the number of GCDs on the device (the MI250X has 2 GCDs). We gratefully acknowledge LLNL, HPE/Cray, and AMD for permission to release MI300A performance numbers.

| Hardware                  | Details                   | Type          | Usage        | Grind Time [ns]  | Compiler             | Computer     |
| :---                      | :---                      | :---          | :---         | ----:            | :---                 | :---         |
| NVIDIA GH200              | GPU only                  | APU           | 1 GPU        | 0.32             | NVHPC 24.1           | GT Rogues Gallery  |
| NVIDIA H100 SXM5          |                           | GPU           | 1 GPU        | 0.38             | NVHPC 24.5           | GT ICE      |
| NVIDIA H100 PCIe          |                           | GPU           | 1 GPU        | 0.45             | NVHPC 24.5           | GT Rogues Gallery  |
| AMD MI300A                |                           | APU           | 1 APU        | 0.60             | CCE 18.0.0           | LLNL Tioga  |
| NVIDIA A100               |                           | GPU           | 1 GPU        | 0.62             | NVHPC 22.11          | GT Phoenix  |
| NVIDIA V100               |                           | GPU           | 1 GPU        | 0.99             | NVHPC 22.11          | GT Phoenix  |
| NVIDIA A30                |                           | GPU           | 1 GPU        | 1.1              | NVHPC 24.1           | GT Rogues Gallery  |
| AMD MI250X                |                           | GPU           | 1 _GCD_\*     | 1.1              | CCE 16.0.1           | OLCF Frontier  |
| AMD EPYC 9965             | Turin, Zen5c              | CPU           | 192 cores    | 1.2              | AOCC 5.0.0           | AMD Volcano    |
| AMD MI100                 |                           | GPU           | 1 GPU        | 1.4              | CCE 16.0.1           | Cray internal system |
| AMD EPYC 9755             | Turin, Zen5               | CPU           | 128 cores    | 1.4              | AOCC 5.0.0           | AMD Volcano    |
| Intel Xeon 6980P          | Granite Rapids            | CPU           | 128 cores    | 1.4              | Intel 2024.2         | Intel Endeavour   |
| NVIDIA L40S               | FP32-only GPU             | GPU           | 1 GPU        | 1.7              | NVHPC 24.5           | GT ICE  |
| AMD EPYC 9654             | Genoa, Zen4               | CPU           | 96 cores     | 1.7              | Intel 2021.9         | DOD Carpenter    |
| Intel Xeon 6960P          | Granite Rapids            | CPU           | 72 cores     | 1.7              | Intel 2024.2         | Intel AI Cloud   |
| NVIDIA P100               |                           | GPU           | 1 GPU        | 2.4              | NVHPC 23.5           | GT CSE Internal  |
| Intel Xeon 8592+          | Emerald Rapids            | CPU           | 64 cores     | 2.6              | Intel 2024.2         | Intel AI Cloud   |
| Intel Xeon 6900E          | Sierra Forest Adv., 2.8GHz Boost, 384 MiB L3    | CPU           | 192 cores     | 2.6       | Intel 2024.2         | Intel AI Cloud   |
| AMD EPYC 9534             | Genoa, Zen4               | CPU           | 64 cores     | 2.7              | GNU 12.3.0           | GT Phoenix  |
| AMD EPYC 9754             | Bergamo, Zen4c            | CPU           | 128 cores    | 2.7              | GNU 12.3.0           | AMD Internal    |
| NVIDIA A40                | FP32-only GPU             | GPU           | 1 GPU        | 3.3              | NVHPC 22.11          | NCSA Delta  |
| Intel Xeon Max 9468       | Sapphire Rapids HBM       | CPU           | 48 cores     | 3.5              | NVHPC 24.5           | GT Rogues Gallery  |
| NVIDIA Grace CPU          | Arm, Neoverse V2          | CPU           | 72 cores     | 3.7              | NVHPC 24.1           | GT Rogues Gallery  |
| NVIDIA RTX6000            | FP32-only GPU             | GPU           | 1 GPU        | 3.9              | NVHPC 22.11          | GT Phoenix  |
| AMD EPYC 7763             | Milan, Zen3               | CPU           | 64 cores     | 4.1              | GNU 11.4.0           | NCSA Delta  |
| Intel Xeon 6740E          | Sierra Forest             | CPU           | 92 cores     | 4.2              | Intel 2024.2         | Intel AI Cloud   |
| NVIDIA A10                | FP32-only GPU             | GPU           | 1 GPU        | 4.3              | NVHPC 24.1           | TAMU Faster |
| AMD EPYC 7713             | Milan, Zen3               | CPU           | 64 cores     | 5.0              | GNU 12.3.0           | GT Phoenix  |
| Intel Xeon 8480CL         | Sapphire Rapids           | CPU           | 56 cores     | 5.0              | NVHPC 24.5           | GT Phoenix  |
| Apple M5 Pro              |                           | CPU           | 18 cores     | 5.4              | GNU 15.2.0           | N/A         |
| Intel Xeon 6454S          | Sapphire Rapids           | CPU           | 32 cores     | 5.6              | NVHPC 24.5           | GT Rogues Gallery  |
| Intel Xeon 8462Y+         | Sapphire Rapids           | CPU           | 32 cores     | 6.2              | GNU 12.3.0           | GT ICE  |
| Intel Xeon 6548Y+         | Emerald Rapids            | CPU           | 32 cores     | 6.6              | Intel 2021.9         | GT ICE  |
| Intel Xeon 8352Y          | Ice Lake                  | CPU           | 32 cores     | 6.6              | NVHPC 24.5           | GT Rogues Gallery  |
| Ampere Altra Q80-28       | Arm, Neoverse-N1          | CPU           | 80 cores     | 6.8              | GNU 12.2.0           | OLCF Wombat        | 
| AMD EPYC 7513             | Milan, Zen3               | CPU           | 32 cores     | 7.4              | GNU 12.3.0           | GT ICE    |
| Intel Xeon 8268           | Cascade Lake              | CPU           | 24 cores     | 7.5              | Intel 2024.2         | TAMU ACES |
| AMD EPYC 7452             | Rome, Zen2                | CPU           | 32 cores     | 8.4              | GNU 12.3.0           | GT ICE    |
| NVIDIA T4                 | FP32-only GPU             | GPU           | 1 GPU        | 8.8              | NVHPC 24.1           | TAMU Faster       |
| Intel Xeon 8160           | Skylake                   | CPU           | 24 cores     | 8.9              | Intel 2024.0         | TACC Stampede3    |
| IBM Power10               |                           | CPU           | 24 cores     | 10               | GNU 13.3.1           | GT Rogues Gallery |
| AMD EPYC 7401             | Naples, Zen(1)            | CPU           | 24 cores     | 10               | GNU 10.3.1           | LLNL Corona  |
| Intel Xeon 6226           | Cascade Lake              | CPU           | 12 cores     | 17               | GNU 12.3.0           | GT ICE  |
| Apple M1 Max              |                           | CPU           | 10 cores     | 20               | GNU 14.1.0           | N/A     |
| IBM Power9                |                           | CPU           | 20 cores     | 21               | GNU 9.1.0            | OLCF Summit |
| Cavium ThunderX2          | Arm                       | CPU           | 32 cores     | 21               | GNU 13.2.0           | SBU Ookami |
| Arm Cortex-A78AE          | Arm, BlueField3           | CPU           | 16 cores     | 25               | NVHPC 24.5           | GT Rogues Gallery |
| Intel Xeon E5-2650V4      | Broadwell                 | CPU           | 12 cores     | 27               | NVHPC 23.5           | GT CSE Internal  |
| Apple M2                  |                           | CPU           |  8 cores     | 32               | GNU 14.1.0           | N/A     |
| Intel Xeon E7-4850V3      | Haswell                   | CPU           | 14 cores     | 34               | GNU 9.4.0            | GT CSE Internal  |
| Fujitsu A64FX             | Arm                       | CPU           | 48 cores     | 63               | GNU 13.2.0           | SBU Ookami |

All grind times are in nanoseconds (ns) per grid point (gp) per equation (eq) per right-hand side (rhs) evaluation (X ns/gp/eq/rhs). Lower is better.

## Weak scaling

Weak scaling results are obtained by increasing the problem size with the number of processes so that work per process remains constant.

### GPU weak scaling

MFC weak scales on multiple exascale GPU platforms with high efficiency:
- **LLNL El Capitan**: AMD MI300A APUs
- **OLCF Frontier**: AMD MI250X GPUs (65,536 GCDs, 87% of the machine, 96% efficiency)
- **CSCS Alps**: NVIDIA GH200 GPUs
- **ALCF Aurora**: Intel Data Center GPU Max 1550 (61,440 GPUs, 96% of the machine, 95% efficiency; see below)

\htmlonly
<picture>
  <source media="(prefers-color-scheme: dark)" srcset="../res/weakScaling/weakscaling-dark.svg"/>
  <source media="(prefers-color-scheme: light)" srcset="../res/weakScaling/weakscaling.svg"/>
  <img src="../res/weakScaling/weakscaling.svg" alt="Weak scaling on El Capitan, Frontier, Alps, and Aurora" style="width:60%"/>
</picture>
\endhtmlonly

### Intel Data Center GPU Max 1550 (ALCF Aurora)

MFC weak scales to 10,240 Aurora nodes (61,440 GPUs, about 96% of the machine) with 95% efficiency relative to 8 nodes.
The largest run has 972 billion grid cells (12047 x 10039 x 8031).

The case is `examples/scaling/benchmark.py` (3D, two-fluid 5-equation model, WENO5, HLLC) with `--case-optimization`, 20 time steps, one MPI rank per GPU (six per node, `ZE_FLAT_DEVICE_HIERARCHY=COMPOSITE`), built with ifx 2026.1 (`--gpu mp`) and run with Aurora's MPICH 5.0.
Time per right-hand-side evaluation (s/rhs, the maximum over ranks, from `time_data.dat`) should stay constant; efficiency is the 8-node time divided by the time at N nodes.
The base is 8 nodes rather than 1 so that every rank exchanges halos with ranks on other nodes, as at scale.
Each run writes its case directory, restart data included, to node-local `/tmp` with ``file_per_process = 'T'``.
GPU-aware MPI (``rdma_mpi = 'T'``) and host-staged MPI (``rdma_mpi = 'F'``) are both shown.

Results are for 16M grid cells per GPU (`--scaling weak --memory 32`):

| Nodes | GPUs | Grid cells | GPU-aware s/rhs | Efficiency | Host-staged s/rhs | Efficiency |
| ----: | ----: | ----: | ----: | ----: | ----: | ----: |
| 8 | 48 | 0.76B | 0.0908 | 100% | 0.0977 | 100% |
| 16 | 96 | 1.5B | 0.0916 | 99% | 0.1001 | 98% |
| 64 | 384 | 6.1B | 0.0943 | 96% | | |
| 256 | 1,536 | 24B | 0.0949 | 96% | 0.0984 | 99% |
| 512 | 3,072 | 49B | 0.0955 | 95% | 0.0988 | 99% |
| 1,024 | 6,144 | 97B | 0.0949 | 96% | 0.0997 | 98% |
| 2,048 | 12,288 | 194B | 0.0953 | 95% | 0.1026 | 95% |
| 4,096 | 24,576 | 389B | 0.0956 | 95% | 0.1034 | 95% |
| 8,192 | 49,152 | 777B | 0.0958 | 95% | | |
| 10,240 | 61,440 | 972B | 0.0960 | 95% | 0.1025 | 95% |

The 8- and 16-node times are the mean of two runs, which differed by less than 1%.
The 4,096-node GPU-aware time is the faster of two runs in the same job; the other took 0.0963 s/rhs (94%).
From 8 to 10,240 nodes the median rank's time grows only 2% with GPU-aware MPI (0.0896 to 0.0910 s/rhs) and not at all with host-staged MPI.
Most of the efficiency loss is the spread across GPUs: the slowest rank, which sets the pace, is 1-2% behind the median at 8 nodes and 4-8% behind at 4,096 nodes and above.
From 2,048 to 10,240 nodes the efficiency changes by less than 1%.
GPU-aware MPI is 3-9% faster than host-staged MPI.
On Intel GPUs, MFC pads GPU-aware MPI halo messages to a multiple of 64 KiB: Aurora's MPICH crashes (an `ofi_pipeline.c` assertion in `MPI_Waitall`) when the last 1 MiB pipeline chunk of a device message is only a few KiB, which uneven domain decompositions produce.
At 4,096 nodes, ROMIO's collective read of the grid files (`MPI_File_read_all` in `s_read_parallel_grid_data_files`) stalled for more than 10 minutes; at 2,048 nodes pre-processing took 14 s.
With the case directory on node-local storage, every rank can read its own copy: put `romio_cb_read disable` in a file and point the `ROMIO_HINTS` environment variable at it.
Pre-processing at 4,096 nodes then took 16 s.

### NVIDIA V100 GPU (historical)

MFC weak scales to (at least) 13,824 NVIDIA V100 GPUs on OLCF Summit with 97% efficiency.
This corresponds to 50% of the entire machine.

<img src="../res/weakScaling/summit.svg" style="height: 50%; width:50%; border-radius: 10pt"/>

### IBM Power9 CPU (historical)
MFC weak scales to 13,824 Power9 CPU cores on OLCF Summit to within 1% of ideal scaling.

<img src="../res/weakScaling/cpuScaling.svg" style="height: 50%; width:50%; border-radius: 10pt"/>

## Strong scaling

Strong scaling results are obtained by keeping the problem size constant and increasing the number of processes so that work per process decreases.

### NVIDIA V100 GPU

For these tests, the base case uses 8 GPUs with one MPI process per GPU.
The performance is analyzed at two problem sizes, 16M and 64M grid points, for which the "base case" uses 2M and 8M grid points per process.

#### 16M Grid Points

<img src="../res/strongScaling/strongScaling16.svg" style="width: 50%; border-radius: 10pt"/>

#### 64M Grid Points
<img src="../res/strongScaling/strongScaling64.svg" style="width: 50%; border-radius: 10pt"/>

### IBM Power9 CPU

CPU strong scaling tests are done with problem sizes of 16, 32, and 64M grid points, for which the base case uses 2, 4, and 8M cells per process.

<img src="../res/strongScaling/cpuStrongScaling.svg" style="width: 50%; border-radius: 10pt"/>
