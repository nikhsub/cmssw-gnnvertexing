# Reconstructed HZZ context (Phase B)

This adds an independent reconstructed `H→ZZ*→4ℓ` context path for 2018 UL
MiniAODv2. It writes context tables but never filters events. The graph, B0
seeder, embeddings, seed ranking and fits, existing context tables, and truth
labels remain on their existing path and retain their original input products.

## Electron identification and momentum corrections

The electron score is computed with the CMSSW 10_6_30
`mvaElectronID_Summer18UL_ID_ISO_cff.py` estimator, six categories, and official
weight files. The producer emits `...RawValues` and `...Values`; the latter is
`2/(1+exp(-2*raw))-1 = tanh(raw)`. The implementation applies the official raw
HZZ thresholds from the UL ID configuration:

| Category | Threshold on raw response | Equivalent normalized threshold |
|---|---:|---:|
| pt < 10, |etaSC| < 0.8 | 1.49603193295 | 0.9044286167 |
| pt < 10, 0.8 ≤ |etaSC| < 1.479 | 1.52414154008 | 0.9094166886 |
| pt < 10, |etaSC| ≥ 1.479 | 1.77694249574 | 0.9443653660 |
| pt ≥ 10, |etaSC| < 0.8 | 0.199463934736 | 0.1968600840 |
| pt ≥ 10, 0.8 ≤ |etaSC| < 1.479 | 0.076063564084 | 0.0759172100 |
| pt ≥ 10, |etaSC| ≥ 1.479 | -0.572118857519 | -0.5169136775 |

These are not Fall17V2 working points. Raw response and category are stored in
`CtxLepton`; `mvaScore` stores the normalized response. The category map is
keyed to original `slimmedElectrons`.

Electron four-vectors use the 2018 UL `calibratedPatElectrons` configuration
with correction file `Run2018_29Sep2020_RunFineEtaR9Gain`. Source and corrected
electron row counts must agree; source index is preserved. Muons use the
Rochester 2018 UL corrections. Data uses `kScaleDT`; simulation uses `kSpreadMC`
when a matched generator muon reference is available and otherwise uses
`kSmearMC` with an event/key-derived deterministic random value. The Rochester
implementation and `RoccoR2018UL.txt` payload are from CJLST/ZZAnalysis commit
`b63b938d03b8f2d36fe2712db8ff72bfa98f25c2`.

The MVA implementation was checked against CMSSW `MVAValueMapProducer.h` and
`mvaElectronID_Summer18UL_ID_ISO_cff.py` at the requested repository revision.
The producer transforms the raw MVA with tanh. The 2018 UL calibration file and
the corrected object producer are the NanoAOD 10_6 2018 UL setup.

The official six-category estimator uses the `ElectronMVAEstimatorRun2`
variable definition and its Summer18UL weight ROOT files. Its required PAT
electron information includes the supercluster and shower shapes, GSF and
closest CTF track quantities, conversion variables, energy-over-momentum
quantities, and PF photon/charged/neutral isolation. It also consumes
`fixedGridRhoFastjetAll`. The independent configuration supplies
`mvaEleID_Summer18UL_ID_ISO_producer_config` directly and requests only this
estimator, so the unrelated default MVA configurations do not add runtime
dependencies. The calibrated-electron module requires the MiniAOD
`reducedEgamma:reducedEBRecHits` and `reducedEgamma:reducedEERecHits` products
and the 2018 UL correction payload. Impact parameter significance requires the
`TransientTrackBuilder` EventSetup record.

## FSR and candidate construction

The producer uses MiniAOD `packedPFCandidates` directly so each accepted FSR
photon retains its exact packed-candidate key. It implements the CMSSW
`LeptonFSRProducer` isolation and electron-footprint behavior with HZZ
re-association to relaxed leptons:

- photon `pt ≥ 2 GeV`, `|eta| ≤ 2.4`, relative PF isolation `≤ 1.8`;
- packed-electron footprint veto by ProductID/key;
- association to the closest eligible lepton with `0.001 < ΔR < 0.5` and
  `ΔR/pt² < 0.012`;
- select the lowest-`ΔR/pt²` photon per lepton; subtract `ptγ/ptℓ` from relative
  isolation for `0.01 < ΔR < 0.3`, floored at zero; dress by four-vector sum.

Muon selection follows the CJLST signal selection: corrected `pt > 5 GeV`,
`|eta| < 2.4`, `|dxy| < 0.5 cm`, `|dz| < 1 cm`, `|SIP3D| < 4`, PF-muon or
high-pt ID above 200 GeV, and global-muon or tracker-muon with a matched station.
FSR-corrected relative isolation must be `< 0.35`. Electron selection uses
corrected `pt > 7 GeV`, `|eta| < 2.5`, the same dxy/dz/SIP limits, and the
Summer18 UL HZZ MVA ID, whose training includes isolation. Electron relative
isolation is stored diagnostically but is not an additional CJLST HZZ cut.

OSSF Z rows use dressed mass in the inclusive 12–120 GeV range. Four-lepton
pairings require dressed `mZ1 > 40 GeV` and `mZ1 ≤ 120 GeV`, leading and
subleading dressed lepton `pt > 20/10 GeV`, all pairwise `ΔR > 0.02`, and every
opposite-charge pair mass `> 4 GeV`. Same-flavor channels apply the CJLST
dressed alternate-pairing smart cut. Candidate rows failing these latter
cuts are retained with cut flags. The `m4l ≥ 70 GeV` baseline and configurable
inclusive signal window (default 105–140 GeV) are flags; neither rejects a row
or event. Arbitration follows CJLST: Z1 closest to 91.1876 GeV, then largest
Z2 daughter pt sum for a shared Z1. Exact ties use sorted source-lepton indices
for deterministic results.

## Tables and conventions

`CtxLepton` has one row for every input muon/electron when that input and the
electron MVA maps are valid. `sourceType` is 0 for `slimmedMuons`, 1 for
`slimmedElectrons`; `sourceIdx` is its original key and `sourceProductId` is
the event ProductID value. The table stores raw `pt`, corrected bare and
dressed four-vector components, dxy/dz/SIP3D, raw and FSR-corrected isolation,
MVA score/category, selection flags and FSR row reference.

`CtxFSRPhoton` stores the original packed-candidate key, linked lepton row,
isolation, `ΔR`, `ΔR/pt²`, selected flag and photon four-vector. `CtxZ` stores
the two lepton row references and bare/dressed four-vectors for every accepted
OSSF pair. `CtxHiggs` stores the two `CtxZ` row references, bare/dressed
four-vectors, selection cut flags, baseline/signal-window flags and best flag.
`CtxHiggsSummary` is an additional always-present singleton table with source
input validity, source collection sizes, candidate counts, signal-window
configuration and `bestHiggsIdx` (`-1` when no candidate is selected).

All references are event-local. Four-vector components and masses are in GeV;
dxy/dz are in cm; angles are radians. Unavailable float values use `-9999`,
unresolved indices/categories use `-1`, and booleans are integer 0/1 columns.
Events with no Higgs candidate still have `CtxHiggsSummary` and empty candidate
tables.

## CMSSW build and local validation

Run from the selected CMSSW_10_6_30 source area. The config retains the supplied
validation process and its GlobalTag `106X_upgrade2018_realistic_v16_L1v1`.
Supply a local HZZc or HZZb 4FS MiniAODSIM file using `inputFiles`; the checked-in
config's default file is a different sample.

```bash
cd "$CMSSW_BASE/src"
scram b -j 8

cmsRun PhysicsTools/SimpleVertexTable/test/simplelabel_pair_vertex_fit_validate_cfg.py \
  inputFiles=file:/path/to/HZZc_4FS_2018UL_MiniAODSIM.root \
  maxEvents=100 outfile=hzzc_context.root
python PhysicsTools/SimpleVertexTable/test/validate_higgs_context.py hzzc_context.root

cmsRun PhysicsTools/SimpleVertexTable/test/simplelabel_pair_vertex_fit_validate_cfg.py \
  inputFiles=file:/path/to/HZZb_4FS_2018UL_MiniAODSIM.root \
  maxEvents=100 outfile=hzzb_context.root
python PhysicsTools/SimpleVertexTable/test/validate_higgs_context.py hzzb_context.root
```

The integrity validator checks source-index ranges, raw/normalized MVA
consistency, FSR limits and packed indices, lepton/Z/Higgs four-vector closure,
candidate counts, and best-candidate references. Compare the output with
CJLST NanoAODv15 on the same events to validate physics selection and cutflow.
The validator requires Python `uproot`, `awkward`, and `numpy`.

## Reference revisions

- Phase A audited source: `simplelabel` commit
  `54ee7593bbde8c37bcfa934d9bc308ec85490708`.
- CMSSW APIs and configuration: `CMSSW_10_6_30`, with validation GlobalTag
  `106X_upgrade2018_realistic_v16_L1v1`.
- CJLST Run3 reference for the 2018 UL Rochester correction implementation
  and payload: ZZAnalysis commit
  `b63b938d03b8f2d36fe2712db8ff72bfa98f25c2`.

## Runtime checks still required

This environment does not provide `scram` or `cmsRun`, and no HZZc/HZZb 4FS
MiniAOD files were mounted. The Python files passed `py_compile`; C++ compilation,
product availability, calibration execution, FSR physics comparison, and HZZ
cutflow were not run. Confirm on the target files that reduced ECAL rechits,
electron associated packed-candidate references, muon gen references, and
generator matching for Rochester are present and usable. In particular, check
that the corrected PAT electron collection preserves one-to-one source order
and that the reference-based Rochester MC match agrees with the production
gen-muon matching convention before treating simulation output as validated.
