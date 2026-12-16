# Phase F: opt-in D1 inference alongside frozen B0

## Configuration and model

`trackGNN_downstream_context_cfg.py` defaults to the existing B0-only workflow.
Set `enableD1Inference=True` to schedule a second
`TrackGNNSeederInferenceProducer` instance using
`cms.FileInPath("PhysicsTools/data/trackGNN_promptspecific_seeder_1612.onnx")`.
The model path is only constructed in that enabled branch, so B0-only jobs do
not resolve or load the D1 file. Install the supplied model under
`PhysicsTools/data/` in the CMSSW source area. The existing B0 model
`trackGNN_seeder_innorm_2311.onnx` remains unchanged. Each module instance has
its own `GlobalCache<ONNXRuntime>` and model path.
The expected D1 model SHA-256 is
`a3c198f6fc7a29b290e386b6e3aa8f862a53e19fa201a9628b460557c929c618`; check
the deployed file with `sha256sum PhysicsTools/data/trackGNN_promptspecific_seeder_1612.onnx`.

D1 reuses the same inference module, graph construction, raw feature ordering,
transient-track validity and nonfinite replacement used by B0:

- `x_in`: `[1,N,22]` float32 raw node features.
- `edge_index`: `[1,2,E]` float32 integer-valued source rows followed by
  destination rows; the D1 ONNX graph performs the internal integer cast.
- `edge_attr`: `[1,E,14]` float32 raw directed-pair features.
- outputs: `node_logits[N]`, `edge_logits[E]`, and `node_embeddings[N,128]`.

No external normalization or NPZ ordering is applied. The compact graph to
original filtered-track and `trackPair` row maps are shared with B0. Empty or
invalid graphs produce aligned invalid rows with `-1` sentinels. D1 has no
truth-product dependency and is available for both MC and data.

`saveD1Embeddings=False` is independent of B0's `saveEmbeddings` setting.
D1 node and edge outputs are still computed when D1 embeddings are not saved.

## Output tables and frozen seed scoring

When enabled, the inference producer writes:

| Table/extension | Columns |
|---|---|
| `D1SeederNode` | `trackIdx`, `valid`, `logit`, `score` |
| `D1SeederEmbedding` (optional) | `trackIdx`, `valid`, `emb0` … `emb127` |
| `trackPair` extension | `d1SeederLogit`, `d1SeederScore`, `d1SeederValid` |

A separate `TrackGNND1SeedScoreProducer` extends the existing `Seed` table using
only its unchanged `edgeIdx12`/`edgeIdx21` references:

- `d1Logit12/21`, `d1Score12/21`, `d1Valid12/21` map the reciprocal D1 edge
  predictions into each frozen B0 seed row.
- `d1MeanLogit` is the arithmetic mean of the two D1 logits and `d1Score` is
  its sigmoid.
- `d1Valid` is true only when both referenced directions and the aggregate
  are valid. Invalid values use the existing `-1` sentinel convention.

The D1 extension does not modify B0 `Seed` membership, rank, score, fit, or
track-pair outputs, and it does not threshold, rerank, refill, or suppress
seeds. D1 scores retain prompt-D semantics; B0 score thresholds do not apply.

## Validation procedure

Build and run matched jobs from the same input file, conditions, event limit,
and all options other than D1 enablement and output name. Example using the
configured HZZc 4FS MiniAODv2 default input:

```bash
scram b -j 8
cmsRun PhysicsTools/SimpleVertexTable/test/trackGNN_downstream_context_cfg.py \
  isMC=True maxEvents=100 outfile=phaseF_b0_only.root enableD1Inference=False
cmsRun PhysicsTools/SimpleVertexTable/test/trackGNN_downstream_context_cfg.py \
  isMC=True maxEvents=100 outfile=phaseF_d1.root enableD1Inference=True saveD1Embeddings=False
python3 PhysicsTools/SimpleVertexTable/test/validate_d1_inference.py \
  phaseF_b0_only.root phaseF_d1.root --expect-embeddings no
```

To verify independent embedding saving, make a second D1-on output with
`saveD1Embeddings=True` and compare both D1-on files while checking B0
invariance against the D1-off output:

```bash
cmsRun PhysicsTools/SimpleVertexTable/test/trackGNN_downstream_context_cfg.py \
  isMC=True maxEvents=100 outfile=phaseF_d1_embeddings.root \
  enableD1Inference=True saveD1Embeddings=True
python3 PhysicsTools/SimpleVertexTable/test/validate_d1_inference.py \
  phaseF_b0_only.root phaseF_d1.root --expect-embeddings no \
  --embedding-toggle phaseF_d1_embeddings.root
```

A real-data smoke test must disable generator-only Phase E explicitly:

```bash
cmsRun PhysicsTools/SimpleVertexTable/test/trackGNN_downstream_context_cfg.py \
  inputFiles=file:MiniAOD_data.root isMC=False enableGenHiggsContext=False \
  maxEvents=100 outfile=phaseF_data_d1.root enableD1Inference=True \
  saveD1Embeddings=False
```

The validator matches event IDs, checks exact equality of every pre-existing
branch between B0-only and D1-on outputs, validates D1 node/embedding and edge
row alignment, verifies frozen seed edge identities and reciprocal logit
aggregation, checks sigmoid closure and missing-value behavior, and can compare
D1 predictions across the two embedding-saving settings. Run the existing
`validate_trackGNN_downstream_context.py` on both MC outputs as an additional
B0 integrity check.

The supplied parity fixture and ONNX file were not present in this checkout or
under the supplied `/uscms_data/.../src/PhysicsTools/data/` path at implementation
time. The reported standalone ONNXRuntime 1.21.0 parity results are therefore
not independently repeated here. Once the fixture is available, compare all
three output tensors with `rtol=1e-4, atol=1e-4`; this standalone check does not
replace the CMSSW D1-off/on validation above. CMSSW compilation and event-level
smoke tests must also run in the target CMSSW_15_1_1 area with the model
installed at `PhysicsTools/data/trackGNN_promptspecific_seeder_1612.onnx`.
