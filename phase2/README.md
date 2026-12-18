# Phase II · Reproduce the experiments

Run from the repository root. Use the entire checkout. This directory supplies the common measurement harness for the two independent branches. The packing study uses `packing/` and the planner study uses `planning/`. Each works with the original [score model](../scores/README.md). The combined release includes both.

## Offline audit

~~~sh
python -B phase2/verify.py
python -B phase2/infer.py --cpu --h 8 --pattern pairs
~~~

The first command checks the release manifest and the branches present. It regenerates the CPU score queries, checks digests of the recorded CUDA outputs, verifies trial order, recomputes statistical summaries and rebuilds the figures. In the planning study it also replays the placement rules, live choices, arithmetic controls and a cache simulation. Pass `--legacy` to replay V1 through V5 as well. All are offline. Use Python with assertions enabled and NumPy. For the closest reproduction use the recorded Python 3.15.3 and NumPy 2.5.5. Other library versions may round differently or generate different streams.

## Working score evaluator

An input is an integer NumPy array of shape [N,4]. Each value contains three unsigned h-bit fields, least significant field first. Use h=7, 8 or 9, matching the V5 model used to encode the digits. This computes signed integer similarity scores. It is not a general GPU driver or a drop-in replacement for a neural network.

~~~sh
python -B phase2/infer.py --h 8 --method packed --pattern pairs
python -B phase2/infer.py --input requests.npy --h 9 --method packed --output scores.npy
python -B phase2/check_selector.py --cuda
~~~

Without an input file the evaluator uses 65,536 reproducible demonstration requests. It checks values, pads incomplete tiles, removes padding, decodes the 26-bit residue and compares every result to the integer CPU reference. A requested output must be a new file. The full reference check is intentionally outside the performance measurements. Use `--cpu` for a preview of the selected candidates and CPU scores. With fewer than 2,048 inputs the planning options fall back to the V5 packed kernel. The short demonstration is a correctness tool. A deployment would retain the selected module and buffers.

## Hardware and measurements

The recorded hardware is one NVIDIA RTX 4060 Laptop GPU, compute capability 8.9, 24 streaming multiprocessors, 32 MiB L2, 1,536 resident threads per SM, 65,536 registers per SM, 100 KiB shared capacity per SM and 48 KiB ordinary per-block limit. The captured build used Windows, PyTorch 2.15.0+cu132 and CUDA 13.2 with NVRTC. The runner has Windows and Linux library discovery. Only Windows was exercised. On Linux set `NVRTC_LIBRARY` if needed. Cross-target compilation tests compiler acceptance and resource reports. **Only the laptop supplied execution times.**

In each core panel use a non-default stream, fixed data and a GPU graph per method. Randomize cases, and randomize method order within a complete paired trial. After three warmups, the first five of twenty recorded blocks are available to a selector. The other fifteen supply evaluation medians. A device event surrounds sixteen graph-contained kernel calls on resident inputs, divided by sixteen. A separate host timer covers a pinned input copy, a single-launch graph, return to a pinned output and synchronization. It excludes Python data construction. The score-only comparison omits image encoding. The neural panel below includes it. Each method gets identical output precision, a separate output check after a sentinel fill and the same input values. Correctness checks run outside reported timers.

Each thread's input is four int32 codes and its output is one int32 score. A normal batch needs 20N bytes of query and output buffers plus a table. Input and output transfers are 16N and 4N bytes. The harness keeps multiple alternatives resident for comparison. Formula-based single-plan storage excludes graph memory, allocator overhead and other simultaneously loaded variants. GPU event timings include cache and clock effects. There is no application-level result cache in the direct lookup kernels. Ratios are paired within a trial or computed from held-out medians, as specified by each report. Intervals describe the sampled cases or repeated blocks on this device. They are exploratory, with no multiple-comparison adjustment.

### What the hardware probe established

The driver denied the [CUPTI counter probe](../probe_traffic.py) with status 35. The probe leaves driver permissions unchanged. The raw device metadata records that result. No hardware L1/L2 hit rate, DRAM transport measurement or achieved-occupancy reading is available. Requested bytes, simulated traffic, driver-calculated residency limits and compiler spill reports are labeled separately.

A [microbenchmark](calibrate.py) times a dependent pointer chain at 16 KiB, 4 MiB and 128 MiB and a 128 MiB device-to-device copy. Median single-load times from the [raw samples](memory.csv) were 18.2, 219.3 and 235.8 ns including the loop. Copy bandwidth was 224.6 GB/s counting both reads and writes. The nominal bus figure is about 256 GB/s using the reported 8,001 MHz memory clock, double data rate and a 128-bit bus. These probes describe the device under their own access patterns. They cannot convert geometric wire cost to kernel time.

## End-to-end neural panel

The image path starts from four grayscale uint8 images per query in pinned host memory. It transfers the images, applies the V5 normalization and frozen 784→256→128 ReLU encoder, projects onto 27 directions, traverses the three prefix trees, computes the identical score, returns the output and synchronizes. It has no top-1 classifier in the scoring path. The classifier remains a separate quality control. The catalog path instead starts with four image IDs per request and gathers precomputed codes from the fixed catalog. Its 10,000 cached int32 codes occupy 40,000 bytes per depth. Building the catalog is timed separately.

Two runs use FP64 (the original fitting convention) and FP32 for the encoder, with the same precision within every paired comparison. Both require identical codes to V5 for all 10,000 test images and exact scores in every timed batch. This equality was observed on the saved inputs. It is not guaranteed on a new image near a split. The indicator `frontend_peak_increment` records the increment in PyTorch's peak allocated bytes during encoder or gather warmup and capture, excluding the preallocated input, output and weights. It is not device-wide peak memory.

After three warmups, fifteen randomized blocks time the encoding and scoring graphs on-device, as well as the pinned-host-to-host call. Tables and weights are resident. The latency excludes graph construction and offline model fitting. The JIT startup experiment in the planning study measures a separate boundary. Offline replay can check the hashes derived from the stored codes. Reproducing the image-to-code step requires the original images and CUDA.

## New measurements

Use a CUDA-enabled PyTorch installation for GPU work. The original images are excluded. For a fresh neural run use an existing local MNIST directory or the [checksum-verifying downloader](../atg_gpu/digits.py).

~~~sh
python -B atg_gpu/digits.py --download --data mnist
python -B phase2/calibrate.py --out rerun
~~~

Branch-specific commands and results appear in each study's README. All new runs default to a separate `rerun/` tree. Compilers, memory hierarchies, power settings and scheduling differ across devices. Preserve new results separately and compare only matched measurements. The mathematical source and hardware audit are provided on the [planning branch](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/research/v6b-planning/planning).
