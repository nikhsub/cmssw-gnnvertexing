# Phase I.1: opt-in UParT V1 jet inference

## Configuration and dependencies

`trackGNN_downstream_context_cfg.py` now accepts `enableUParTInference=False`.
The default remains off and does not import or instantiate the UParT helper. Set
`enableUParTInference=True` to call `add_upart_v1_inference()` from
`upart_inference_cff.py`. This adds its own `upartPath`; it does not insert
modules into the B0/D1/track/Higgs context path and does not filter events.

The helper is ported from `vertexmod` commit
`31da66d3ba9b6996b16d80c41fd8120d72038ba7`. It uses the CMSSW 15_1_1
`RecoBTag.ONNXRuntime.pfUnifiedParticleTransformerAK4V1_cff` configuration and
model `RecoBTag/Combined/data/UParTAK4/PUPPI/V00/UParTAK4.onnx`. The standard
`updateJetCollection` utility clones the default `slimmedJetsPuppi` collection,
uses the offline PV, packed PF candidates, slimmed SVs, slimmed muons and
slimmed electrons, applies AK4 PUPPI L2Relative/L3Absolute corrections, and
runs the V1 raw tagger and combined-discriminator producers. CMSSW provides the
`SimplePATJetFlatTableProducer` plugin through `PhysicsTools/NanoAOD`.

Before the PAT update sequence, `PATJetSourceIndexProducer` copies each source
PAT jet and attaches the source collection position as the user integer
`upartSourceJetIdx`. `updateJetCollection` consumes this indexed copy. The
UParT table reads that user integer after all PAT updates, so it does not rely
on `originalObjectRef()` identity surviving the update chain. A source table
named `UParTSourceJet` records the full indexed input collection and its
pre-update kinematics for identity/range validation. The table producer's
direct `userInt()` access also makes a lost user integer fail the job instead
of quietly writing an invalid identity.

The model and tagger configuration are release-provided; this integration adds
one small C++ producer to preserve the source PAT jet index. The helper retains
the source defaults `pt > 2 GeV` and
`abs(eta) < 2.5`. The NanoAOD output keep rule is conditional on UParT being
enabled.

## `UParTJet` schema

Each `UParTJet` row is an updated PAT jet passing the source cut. The default
source collection is `slimmedJetsPuppi`.

- `pt`, `eta`, `phi`, `mass`: updated AK4 PUPPI jet kinematics.
- `jetIdx`, `jetIdxValid`: source collection position embedded as
  `upartSourceJetIdx` and retained through `updateJetCollection`. The index is
  event-local, unique, and refers to `slimmedJetsPuppi` by default; it is not
  the row number after the UParT table cut.
- Raw V1 output branches, copied from the release `flav_names`: `probb`,
  `probbb`, `problepb`, `probc`, `probs`, `probu`, `probd`, `probg`,
  `probele`, `probmu`, `probtaup1h0p`, `probtaup1h1p`, `probtaup1h2p`,
  `probtaup3h0p`, `probtaup3h1p`, `probtaum1h0p`, `probtaum1h1p`,
  `probtaum1h2p`, `probtaum3h0p`, `probtaum3h1p`, `ptcorr`, `ptreshigh`,
  `ptreslow`, `ptnu`, `probemudata`, `probemumc`, `probdimudata`,
  `probdimumc`, `probmutaudata`, `probmutaumc`.
- Combined discriminators: `BvsAll`, `CvsL`, `CvsB`, `QvsG`, `SvsUDG`,
  `SvsBC`, `TauVsJet`, `TauVsEle`, `TauVsMu`. The standard release spells the
  charm discriminators `CvsL`/`CvsB` (the corresponding CvL/CvB discriminators).
- `hadronFlavour`, `partonFlavour`, `isB`, `isC`, `isLight`, `isGluon`,
  `isUDS`: the source PAT jet's standard flavor labels and convenient flags.
- `hasGenJet`, `genJetIdxValid`, `genJetIdx`, `genJetPt`, `genJetEta`,
  `genJetPhi`, `genJetMass`: matched AK4 generator-jet information. Missing
  numeric generator-jet values use `-1`; flags are false and `genJetIdx=-1`.

`genJetIdx` is obtained from `genJetFwdRef().backRef().key()`. This follows the
CMSSW NanoAOD `jetMCTable` convention, where the back-reference key indexes
`slimmedGenJets` (the AK4 gen-jet collection). It does not index the merged
generator-particle collection. It is also not a GV row index: this `simplelabel`
GV table stores hadron vertex rows with merged-generator-particle `genPartIdx`
references and has no `genJetIdx` column. No direct equality between
`UParTJet_genJetIdx` and a GV index is meaningful.

`UParTSourceJet` has `sourceIdx`, `pt`, `eta`, `phi`, and `mass` for every
source PAT jet, before UParT corrections and table selection. Its `sourceIdx`
sequence must be exactly `0..n-1`; `UParTJet_jetIdx` is checked for range and
uniqueness against that sequence.

The tagger output names and discriminator definitions come from the CMSSW
release CFF; all entries in those lists are saved, so adding release-defined
scores does not require a hand-maintained branch list in the producer.

## Validation commands

Run both jobs on the same input, conditions and options. Only the UParT switch
and output path differ:

```bash
scram b -j 8

cmsRun PhysicsTools/SimpleVertexTable/test/trackGNN_downstream_context_cfg.py \
  inputFiles=file:HZZc_4FS_2018UL_MiniAODSIM.root isMC=True maxEvents=100 \
  outfile=phaseI1_upart_off.root enableUParTInference=False

cmsRun PhysicsTools/SimpleVertexTable/test/trackGNN_downstream_context_cfg.py \
  inputFiles=file:HZZc_4FS_2018UL_MiniAODSIM.root isMC=True maxEvents=100 \
  outfile=phaseI1_upart_on.root enableUParTInference=True

python3 PhysicsTools/SimpleVertexTable/test/validate_upart_inference.py \
  phaseI1_upart_off.root phaseI1_upart_on.root
```

The validator checks NaN-aware equality of all branches already present in the
UParT-off output, required raw score and combined-discriminator columns, finite
scores/kinematics, table row lengths, the configured pT/eta cut, source jet
identity range/uniqueness and source-order correspondence, and gen-jet
index/sentinel validity. Empty per-event jet tables are accepted. It requires
Python `uproot` and `awkward`.

For data use the same pair of commands with `isMC=False` and the same data input
file. UParT inference itself has no generator-truth dependency; flavor and
matched-gen-jet values follow the input PAT jets and can be absent on data.

## Validation status and source

Static Python compilation and `git diff --check` are performed for this port.
The current Codex environment has no `scram` or `cmsRun`, so CMSSW compilation,
UParT runtime score checks, empty-jet event execution, and the same-event
B0/D1/seed invariance smoke test must be run with the commands above in a
CMSSW_15_1_1 area. This document distinguishes those pending runtime checks
from static checks; it does not claim a CMSSW physics validation.
