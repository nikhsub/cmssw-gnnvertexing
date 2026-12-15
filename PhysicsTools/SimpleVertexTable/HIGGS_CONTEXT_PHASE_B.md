# Reconstructed HZZ context (Phase B)

Phase B adds an independent reconstructed `H→ZZ*→4l` context path for 2018 UL
MiniAODv2. It writes event-local tables and never filters events. The
authoritative downstream config retains the existing graph cuts, B0 inference,
embeddings, seed fits, IVF/SV tables, PF/PV context, MC/data switches and truth
outputs. There is no jet or trigger selection, track association, four-lepton
vertex fit, generator context, mass constraint, or D1 inference in this phase.

## Reconstruction and reference behavior

Electron momenta come from the CMSSW_10_6_30 2018 UL
`calibratedPatElectrons` setup and `Run2018_29Sep2020_RunFineEtaR9Gain`
payload. The calibrator iterates the source sequence and emits a corresponding
row for each source electron; the producer requires equal source/calibrated
collection sizes and keeps the original source key. The official
`mvaElectronID_Summer18UL_ID_ISO_cff.py` estimator and weight files provide the
HZZ MVA. Its raw and transformed values are both saved; transformed values are
`tanh(raw)`. Categories use source electron pT and supercluster eta: pT `<10`
or `>=10`, crossed with `|etaSC|<0.8`, `[0.8,1.479)`, and `>=1.479`. The raw
HZZ thresholds are:

| Category | Raw response threshold |
|---|---:|
| pT<10, |etaSC|<0.8 | 1.49603193295 |
| pT<10, 0.8<=|etaSC|<1.479 | 1.52414154008 |
| pT<10, |etaSC|>=1.479 | 1.77694249574 |
| pT>=10, |etaSC|<0.8 | 0.199463934736 |
| pT>=10, 0.8<=|etaSC|<1.479 | 0.076063564084 |
| pT>=10, |etaSC|>=1.479 | -0.572118857519 |

These are not Fall17V2 working points. The MVA estimator uses the official
Summer18UL electron shower shape, track, conversion, PF isolation and rho
inputs. The producer uses official raw/category maps keyed to
`slimmedElectrons`. The calibration module requires MiniAOD reduced EB/EE
rechits and the 2018 UL calibration payload. An invalid or missing MVA map is
recorded, leaves electron rows without valid ID, and cannot produce selected
electron candidates.

Muons use the Rochester 2018 UL payload. As in CJLST, the Rochester correction
requires `mu.track()` and more than five tracker layers. MC uses `kSpreadMC`
when `mu.genParticle()` is nonnull, otherwise `kSmearMC`; data uses `kScaleDT`
for pT>2 GeV and |eta|<2.4, with identity correction outside the correction
domain. The MC smear uses an event/source-key derived deterministic random
number. Nonfinite or nonpositive correction factors fall back to identity and
are marked invalid. SIP3D uses the target release `TransientTrackBuilder` and
`IPTools::absoluteImpactParameter3D`; dxy, dz and SIP3D validity are explicit,
and invalid calculations cannot pass impact selection.

FSR reconstruction operates on `packedPFCandidates` and preserves original
packed-candidate keys. The target-release reference is
`MuonAnalysis/MuonAssociators/plugins/MuonFSRProducer.cc` at the
`CMSSW_10_6_30` tag, commit `c04fa510bb587b8ee3fa171888468f80de714fa8`. Its
photon-isolation calculation uses R=0.3, charged pions above 0.2 GeV outside
the safe inner cone, neutral photons/hadrons above 0.5 GeV outside 0.01, and
electron footprint matching by packed-candidate ProductID/key. The helper is
muon-only and has its own configurable association defaults; this producer
reuses the packed-candidate isolation and footprint rules while applying the
CJLST HZZ relaxed-lepton re-association to both muons and electrons. A
ProductID mismatch is an explicit configuration error.

HZZ re-association uses relaxed, SIP-valid leptons, photon pT>=2 GeV,
|eta|<=2.4, relative isolation<=1.8, `0.001<dR<0.5`, and `dR/pT²<0.012`; the
minimum `dR/pT²` photon is selected for each relaxed lepton. The corrected
relative isolation subtracts the scalar pT sum of every selected photon
within `0.01<dR<0.3` from `pfRelIso03_all`, then floors at zero, before applying
the muon isolation cut. The selected photon four-vector is added to its linked
lepton's corrected bare four-vector.

This all-photon sum is a documented deviation from pinned CJLST
`NanoAnalysis/python/lepFiller.py` at ZZAnalysis commit
`b63b938d03b8f2d36fe2712db8ff72bfa98f25c2`. That function loops over selected
photons but recomputes `max(0, originalIso - photonPt/leptonPt)` on each match,
overwriting the prior result; consequently only the last matching photon in
the loop contributes. Here all matching selected photons are accumulated,
consistent with the all-selected-photon requirement. The later
`CommonTools/RecoUtils/plugins/LeptonFSRProducer.cc` helper is not present at
the CMSSW_10_6_30 tag and is not treated as the target-release reference.

Signal leptons use corrected bare momentum. Muons require pT>5 GeV, |eta|<2.4,
|dxy|<0.5 cm, |dz|<1 cm, SIP3D<4, PF-muon or high-pT ID above 200 GeV, global
or tracker ID with a matched station, and FSR-corrected R03 isolation<0.35.
Electrons require pT>7 GeV, |eta|<2.5, the same impact cuts, and the official
Summer18UL HZZ MVA working point; the MVA includes isolation, so there is no
additional electron isolation cut.

OSSF Z rows require dressed mass strictly between 12 and 120 GeV. Four-lepton
candidates are retained after dressed Z1 mass strictly between 40 and 120 GeV.
At least one corrected
bare lepton must have pT>20 GeV and a distinct lepton pT>10 GeV. All bare
lepton pairs must have dR>0.02, and every opposite-charge bare pair must have
mass>4 GeV. The same-flavor smart cut uses dressed alternate pairings and
rejects when the alternate Z candidate is closer to nominal mZ than the
current Z1 and the alternate second mass is below 12 GeV. Z1 assignment uses
dressed masses, preserving enumerated pair order on an exact distance tie, as
in CJLST. Higgs reconstruction and the smart cut use dressed four-vectors.

Best candidate arbitration chooses the Z1 closest to 91.1876 GeV; candidates
with the same Z1 choose the largest corrected bare Z2 daughter pT sum.
Remaining ties use sorted `(sourceType,sourceIdx)` tuples. The 70 GeV
four-lepton baseline and configurable inclusive signal window (default
105–140 GeV) are flags, not filters. Events with no Higgs candidates remain
in output.

## Tables and missing values

- `CtxLepton`: original lepton collection row, `sourceType` (0 muon, 1
  electron), `sourceIdx`, ProductID numeric value plus `sourceProcessIndex` and
  `sourceProductIndex`, corrected bare/dressed p4, ID/isolation/IP values and
  diagnostic flags, FSR row index, MVA response/category and correction data.
- `CtxFSRPhoton`: packed-candidate key, associated `CtxLepton` row and type,
  isolation, dR, dR/pT², selected flag and p4.
- `CtxZ`: OSSF `CtxLepton` row references and bare/dressed p4.
- `CtxHiggs`: `CtxZ` references, bare/dressed p4, selection diagnostics,
  70 GeV and signal-window flags, and best-candidate flag.
- `CtxHiggsSummary`: always-present singleton with independent electron
  calibration/MVA validity, muon/FSR/PV validity, input sizes, candidate
  multiplicities, signal-window configuration and `bestHiggsIdx` (-1 if none).

Missing float values are `-9999`; unresolved indices/categories are `-1`; all
flags are integer 0/1. Validity columns distinguish missing inputs from failed
calculations and physics cuts. In particular, `passImpact` requires valid,
finite dxy/dz and finite SIP3D calculated with a positive finite uncertainty.
Electron rows are kept when source/calibrated row alignment exists even if the
MVA maps are absent; `validMVA=0` then prevents electron ID. All references are
event local; p4/mass use GeV, dxy/dz cm, and angles radians.

## Local build and validation commands

Run in a CMSSW_10_6_30 area with this package checked out at `simplelabel`. The
authoritative config defaults to the local file
`HZZc_4FS_2018UL_MiniAODSIM.root` and enables Higgs context.
`enableHiggsContext=False` disables only this independent path. Supply your
local HZZc/HZZb 4FS MiniAODSIM paths for the requested validation:

```bash
cd "$CMSSW_BASE/src"
scram b -j 8

cmsRun PhysicsTools/SimpleVertexTable/test/trackGNN_downstream_context_cfg.py \
  inputFiles=file:/path/to/HZZc_4FS_2018UL_MiniAODSIM.root \
  isMC=True maxEvents=100 outfile=hzzc_downstream_context.root
python PhysicsTools/SimpleVertexTable/test/validate_higgs_context.py hzzc_downstream_context.root

cmsRun PhysicsTools/SimpleVertexTable/test/trackGNN_downstream_context_cfg.py \
  inputFiles=file:/path/to/HZZb_4FS_2018UL_MiniAODSIM.root \
  isMC=True maxEvents=100 outfile=hzzb_downstream_context.root
python PhysicsTools/SimpleVertexTable/test/validate_higgs_context.py hzzb_downstream_context.root
```

The validator recalculates lepton ID/kinematics/IP selection, MVA categories
and transforms, OSSF and distinct-constituent identity, mass/pt/dR/QCD/smart
cuts, reciprocal FSR links, best-candidate arbitration, mass flags and
four-vector closure. It requires Python `uproot`, `awkward`, and `numpy`.

## Reference revisions and runtime status

- Phase A baseline: `simplelabel` commit
  `54ee7593bbde8c37bcfa934d9bc308ec85490708`.
- CMSSW APIs/configuration: `CMSSW_10_6_30`, GlobalTag
  `106X_upgrade2018_realistic_v16_L1v1`.
- CJLST Run 2 selection reference: NanoHcRun2 commit
  `b4b6fd6e1bee309c1f58ec6f3d8d1088e6224e69`, including `nanoZZ4lAnalysis.py`,
  `tools.py`, and `ZZFiller.py`.
- CJLST FSR isolation reference: ZZAnalysis commit
  `b63b938d03b8f2d36fe2712db8ff72bfa98f25c2`,
  `NanoAnalysis/python/lepFiller.py`.
- Rochester implementation/payload reference: ZZAnalysis commit
  `b63b938d03b8f2d36fe2712db8ff72bfa98f25c2`.
- Target-release FSR reference: CMSSW tag
  `CMSSW_10_6_30` (`c04fa510bb587b8ee3fa171888468f80de714fa8`),
  `MuonAnalysis/MuonAssociators/plugins/MuonFSRProducer.cc`. The post-release
  `CommonTools/RecoUtils/plugins/LeptonFSRProducer.cc` is absent from that tag.

Static inspection confirmed these APIs/configurations and the validator/config
syntax. This workspace does not have `scram`, `cmsRun`, uproot, awkward, or
HZZc/HZZb input files. Therefore compilation, cmsRun product availability,
physics cutflow, calibration and FSR comparison on events remain runtime checks
for the target release environment. In particular, verify the reduced ECAL
rechits, electron packed-candidate links and generator matching on the supplied
HZZc/HZZb MiniAOD files.
