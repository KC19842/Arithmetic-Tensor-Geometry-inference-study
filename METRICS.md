# Operation counts and traffic

## What the driver exposed

The [counter diagnostic](results/traffic_probe.json) ran on the RTX 4060 Laptop GPU under the current user account. NVIDIA CUPTI initialized and returned the required buffer size. Reading the counter availability image returned **35, CUPTI_ERROR_INSUFFICIENT_PRIVILEGES**. Neither Nsight Compute nor Nsight Systems was on PATH. The probe did not request elevation or change driver settings. NVIDIA documents the [counter query](https://docs.nvidia.com/cupti/api/group__CUPTI__PROFILER__API.html) and the [permission error](https://developer.nvidia.com/nvidia-development-tools-solutions-err-nvgpuctrperm-cupti).

**Actual GPU DRAM traffic remains unmeasured.** The JSON field for hardware bytes is null. Physical memory bandwidth, cache behavior inside the GPU, energy use and any causal claims about those quantities remain unresolved. A software response-cache hit is unrelated to the GPU hardware cache hit rate.

## What the estimates mean

[metrics.py](metrics.py) traces a separate evaluation forward pass through the underlying PyTorch module. It counts dispatched ATen operations and operand sizes, with gradient tracking off. This pass belongs outside the timing window.

- **Operators** count tensor operations that compute a value or move data. A layout permutation or view contributes zero. A contiguous copy that materializes data counts as an operation. Empty allocations without initialization are excluded. These counts describe the computation represented in PyTorch. The number of CUDA launches can differ.
- **FLOPs** count two operations per dense multiply-accumulate, one additional addition per biased output, one operation per elementwise addition, and two per evaluation batch-normalization output using precomputed channel scale and shift. Convolution counts all kernel positions, including padding, using the input channels per group. Comparisons for ReLU and max pooling, index arithmetic, layout copies and channel coefficient setup contribute zero FLOPs under this convention. Library implementation details such as transform algorithms and Tensor Core tile padding can change executed instruction counts. Any unsupported arithmetic appears in `unknown_flop_ops`.
- **Logical read and write bytes** charge one read per tensor operand and one write per output of each counted operation. This includes weight and bias operands and any auxiliary outputs such as pooling indices. A repeated operand counts again. The estimate excludes unexposed temporaries, repeated reads inside a kernel, caches, prefetching and transaction alignment. It is neither a guaranteed upper bound nor a guaranteed lower bound on DRAM bytes.
- **Graph replay** can be profiled with `profile(model, x, graph_io=True)`. The model must be the eager source used for capture. The extra two operations each read and write their respective payload once, first the input copy and then the returned output clone. Host transfers and CPU cache lookup work are separate from the model estimate. A response-cache hit that bypasses the model incurs zero model forward operations.

## Reproduction

Run `python metrics.py` in this directory with the study environment for deterministic CPU checks covering dense matrix arithmetic, grouped convolutions, the packaged classifiers, folding and replay copies. Run `python probe_traffic.py` separately from measurements to recheck CUPTI access on the tested Windows x64 configuration. The diagnostic writes a new `results/traffic_probe.json`. A successful counter availability query alone does not measure traffic.
