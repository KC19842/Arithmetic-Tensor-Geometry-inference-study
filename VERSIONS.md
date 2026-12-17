# Research versions

Each completed update has its own branch. The default branch tracks the latest verified study. Earlier versions have separate legacy branches and permanent commit links. Each version includes the preceding studies.

| Version | Study | Snapshot |
|---|---|---|
| V3 | [Structured retrieval](retrieval/README.md) | [Research branch](https://github.com/KC19842/atg-inference-study/tree/research/v3-structured-retrieval) |
| V2 | [GPU calibration](calibration/README.md) | [Legacy branch](https://github.com/KC19842/atg-inference-study/tree/legacy/v2-calibration) · [Permanent commit](https://github.com/KC19842/atg-inference-study/tree/d0428410e146eaabc6dd124a58ade5364b7a722d) |
| V1 | [Repeated inference](RESULTS.md) | [Legacy branch](https://github.com/KC19842/atg-inference-study/tree/legacy/v1-inference) · [Permanent commit](https://github.com/KC19842/atg-inference-study/tree/f39deb72cd69c24c06befc5058064626f2ae44f6) |

## Publishing a completed update

Start from the verified main commit. Keep the previous branch unchanged and record a legacy branch at the previous commit. Add the study in a separate folder, update this index and the overview, regenerate the manifests, and replay the evidence. Publish the new commit on a fresh research branch. Check its files before advancing main by fast-forward, then verify the new and legacy versions. Never force-update a snapshot.
