# Research versions

Each completed update has its own branch. The default branch tracks the latest verified study. Earlier versions have separate legacy branches and permanent commit links. The two V7 studies start independently at V6. The combined release joins them and includes every earlier study.

| Version | Study | Snapshot |
|---|---|---|
| V7 | [Phase III combined](PHASE_III.md) | [Research branch](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/codex/v7-phase-iii) |
| V7A | [Conventional sampling](dispatch/README.md) | [Research branch](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/codex/v7a-dispatch) |
| V7B | [Arithmetic separability](separability/README.md) | [Research branch](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/codex/v7b-separability) |
| V6 | [Phase II combined](PHASE_II.md) | [Research branch](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/research/v6-phase-ii) · [Legacy branch](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/legacy/v6-phase-ii) · [Permanent commit](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/90ec8c1bf306a4b9fc61a7eea06eef008b601479) |
| V6A | [Conventional packing](packing/README.md) | [Research branch](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/research/v6a-packing) |
| V6B | [Placement and screening](planning/README.md) | [Research branch](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/research/v6b-planning) |
| V5 | [Learned scores](scores/README.md) | [Research branch](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/research/v5-learned-scores) · [Legacy branch](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/legacy/v5-learned-scores) · [Permanent commit](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/3e28d27808df9033b4154a96c3d37b735e994e0f) |
| V4 | [Exact modular factors](majority/README.md) | [Research branch](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/research/v4-majority-factors) · [Legacy branch](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/legacy/v4-majority-factors) · [Permanent commit](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/014b8067a624c6c168bdf8ffee7fb71868e17d99) |
| V3 | [Structured retrieval](retrieval/README.md) | [Research branch](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/research/v3-structured-retrieval) · [Legacy branch](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/legacy/v3-structured-retrieval) · [Permanent commit](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/11e5c2013df3317ae07cfd06d7088f62c4ac6867) |
| V2 | [GPU calibration](calibration/README.md) | [Legacy branch](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/legacy/v2-calibration) · [Permanent commit](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/d0428410e146eaabc6dd124a58ade5364b7a722d) |
| V1 | [Repeated inference](RESULTS.md) | [Legacy branch](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/legacy/v1-inference) · [Permanent commit](https://github.com/KC19842/Arithmetic-Tensor-Geometry-inference-study/tree/f39deb72cd69c24c06befc5058064626f2ae44f6) |

## Publishing a completed update

Start from the verified main commit. Keep the previous branch unchanged and record a legacy branch at the previous commit. Add the study in a separate folder, update this index and the overview, regenerate the manifests, and replay the evidence. Publish the new commit on a fresh research branch. Check its files before advancing main by fast-forward, then verify the new and legacy versions. Never force-update a snapshot.
