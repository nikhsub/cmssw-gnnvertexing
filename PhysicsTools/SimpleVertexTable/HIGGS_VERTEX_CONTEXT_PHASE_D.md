# Phase D: four-lepton vertex and Higgs-relative geometry

`HiggsVertexContextProducer` adds three independent NanoAOD tables:
`CtxHiggsVertex` (one singleton row per event), `CtxTrackHiggs` (one row per
filtered graph track), and `CtxSeedHiggs` (one row per existing seed). It does
not filter events or modify the Higgs selection, graph, scores, embeddings,
seed fit, seed rank, SV tables, or truth labels.

Enable Phase D in `test/trackGNN_downstream_context_cfg.py` with
`enableHiggsVertexContext=True` (default). It requires both reconstructed HZZ
context and Phase C lepton-track links. Set `enableHiggsVertexContext=False`
to retain the earlier Phase C output without these tables.

## Four-track fit and track choice

The best candidate is read through `CtxHiggs.isBest`, then its four lepton rows
are resolved through `CtxHiggs.z1Idx/z2Idx` and `CtxZ.lepton1Idx/lepton2Idx`.
The fit uses the original PAT lepton references retained in `CtxLepton`:

- Electrons use the original `pat::Electron::gsfTrack()` GSF track.
- Muons use the original `pat::Muon::muonBestTrack()` reference. This is the
  PAT muon's selected best measurement (for example, a combined/global track
  for a global muon, or a tracker track for a tracker muon) and is the same
  reference Phase B used for muon impact-parameter selection. There is no
  fallback to an inner track when the selected best track is unavailable.

The `TransientTrackBuilder` creates transient tracks from those original
references. For CMSSW_15_1_X revision
`6580d0cd5b683e254d03cc215547fae57649f0fc`,
`TrackingTools/TransientTrack/interface/TransientTrackBuilder.h` and
`TrackingTools/TransientTrack/src/TransientTrackBuilder.cc` provide the
`build(const reco::TrackRef&)` and `build(const reco::GsfTrackRef&)` overloads;
the implementation constructs regular and GSF `TransientTrack` objects from
those refs. `RecoVertex/KalmanVertexFit/interface/KalmanVertexFitter.h` accepts
`std::vector<reco::TransientTrack>` directly. The producer checks each result's
`isValid()` before passing it to the fitter. These source/API checks establish
the supported construction path; the embedded-reference path still needs an
event-level run in the target release to confirm runtime validity and fit rate.
A `KalmanVertexFitter(false)` fits the four tracks without
smoothing, a primary-vertex constraint, or a Higgs-mass constraint. Filtered
graph tracks are never substituted into this fit. The fit is attempted only
with four valid, distinct original track references.

Duplicate detection uses ProductID/key only for persistent refs. For transient
refs, it compares the resolved track-object address within the current event;
default transient ProductID/key values are not treated as identities. This
does not identify the same physical track when two PAT objects contain separate
embedded copies of it. Such shared underlying tracks can remain undetected
unless persistent provenance is available, and the fit status only diagnoses
the reference/object identities observable by this producer.

`CtxHiggsVertex.fitStatus` codes are 0 missing essential input, 1 no best
Higgs candidate, 2 invalid Higgs/Z/lepton references, 3 missing original
lepton track, 4 duplicate original track references, 5 invalid source or
transient track, 6 invalid fitter result, 7 nonfinite/invalid fit numerics,
and 8 fit success. `missingInputMask`, `missingTrackMask`, `invalidTrackMask`,
and `duplicateTrackMask` retain the detailed causes. A valid fit position and
quality can coexist with `covarianceValid=0`; covariance-dependent geometry
then remains invalid. No primary vertex is substituted when the best Higgs or
four-track fit is unavailable.

All missing integer references use `-1`; missing float values use `-9999`.
The symmetric position covariance is stored by its six independent entries
`covXX`, `covXY`, `covXZ`, `covYY`, `covYZ`, and `covZZ` in cm². `fitValid`
describes finite fit position and quality; `covarianceValid` separately says
the six serialized float covariance entries are finite and positive
semidefinite under the shared exact principal-minor predicate on the serialized
float32 values. No scale-dependent tolerance or covariance regularization is
applied; invalid raw components are retained and covariance-dependent errors
are masked.
`probability`
has its own `probabilityValid` flag.

## `CtxTrackHiggs`

Rows are aligned with `filteredTracks` and the NanoAOD `track` table;
`trackIdx` is the row number. `dxy` and `dz` are signed `reco::Track` values
relative to the fitted four-lepton position. Their track-only uncertainties
and vertex-inclusive uncertainties are stored separately. The track-only
transverse uncertainty uses CMSSW `TrackBase::dxyError(point, zeroCovariance)`.
The vertex-inclusive transverse uncertainty uses
`TrackBase::dxyError(point, fittedCovariance)`. Since CMSSW's implementation
assumes zero cross-covariance between the track and reference vertex, the
inclusive value does not account for their actual correlation.

Track-only `dz` uncertainty is obtained by propagating the 5-parameter
`(q/p, lambda, phi, dxy, dsz)` TrackBase covariance through
`dz(point)=sec(lambda)*dsz-z+(x*cos(phi)+y*sin(phi))*tan(lambda)`. Its
vertex-inclusive counterpart adds the fitted vertex covariance through the
spatial gradient of that expression, again assuming zero track-vertex
cross-covariance. The absolute 3D impact parameter and uncertainty use
`IPTools::absoluteImpactParameter3D` with a zero-covariance reference vertex
for track-only error and the fitted vertex for vertex-inclusive error.
Significance is the absolute 3D IP divided by the vertex-inclusive error.

The four tracks used to define the Higgs vertex are also among the possible
`CtxTrackHiggs` rows. Their impact parameters relative to that fitted vertex
are correlated with the fit and must **not** be interpreted as unbiased or
independent measurements. Seed-fit tracks can also overlap the Higgs-fit
tracks. The output does not estimate these cross-correlations.

The exact overlap flag follows the full Phase C.1 conservative rule. A row is
`isHiggsLeptonTrack=1` only when its link has `exactMatchValid=1`,
`isAmbiguous=0`, `trackMappingValid=1`, `filteredMappingValid=1`, a
nonnegative `filteredTrackIdx`, and `nLeptonsOnFilteredTrack==1`. Ambiguous
constituent links are exposed as `higgsOverlapAmbiguous`; mapped filtered-track
collisions are exposed separately as `higgsOverlapCollision`. Neither
diagnostic promotes a row to an exact overlap. `nHiggsLeptonMatches` counts
distinct constituent rows that pass every conservative requirement. The seed
table carries corresponding ambiguity and collision masks. These flags do not
veto or remove tracks.

## `CtxSeedHiggs`

Rows align with the existing `Seed` table through `seedIdx`; the saved rank and
track indices are copied as references and are not recalculated. Displacements
point from the fitted four-lepton vertex to the existing two-track seed vertex.
The 2D and 3D uncertainties use the direction-projected covariance sum
`C_seed + C_Higgs`; significances divide displacement by that error. Pointing
cosines use the existing seed momentum. Seed/Higgs vertex cross-covariance is
not available, and some seed tracks may be shared with the four-lepton fit, so
these uncertainties are approximate independent-covariance propagation, not
unbiased correlated measurements. Position and cosine validity are distinct
from covariance-dependent uncertainty validity.

`higgsLeptonTrackMask`, `ambiguousHiggsLeptonMask`, and
`higgsLeptonCollisionMask` use bit 0 for `trk1Idx` and bit 1 for `trk2Idx`.
`hasHiggsLeptonTrack` is the OR of the conservative exact overlap flags;
`hasAmbiguousHiggsLeptonOverlap` and `hasHiggsLeptonCollision` retain the
respective diagnostics.

## Validation

In a configured CMSSW_15_1_1 area with the package in `$CMSSW_BASE/src`:

```bash
cd "$CMSSW_BASE/src"
scram b -j 8
cmsRun PhysicsTools/SimpleVertexTable/test/trackGNN_downstream_context_cfg.py \
  inputFiles=file:/path/to/HZZc_4FS_2018UL_MiniAODSIM.root \
  isMC=True maxEvents=4000 outfile=phased_hzzc.root \
  enableHiggsContext=True enableLeptonTrackLinks=True enableHiggsVertexContext=True
python3 PhysicsTools/SimpleVertexTable/test/validate_higgs_vertex_context.py phased_hzzc.root
python3 PhysicsTools/SimpleVertexTable/test/covariance_validity.py
```

Repeat with HZZb 4FS MiniAODv2 and a different output file. The validator
checks status/validity conventions, four-lepton source and Z references,
serialized fit covariance consistency, track and seed row alignment, the full
Phase C.1 overlap rule and ambiguity/collision diagnostics, seed references,
displacement/cosine numerics, and covariance-propagated seed errors. Distance
closure uses a `1e-7 cm` absolute tolerance (0.001 micron), with relative
tolerance for scale. No event filter is added, so events without a best Higgs candidate
remain in the output with invalid geometry flags and sentinels.

Compilation and physics validation still require running the commands above
in CMSSW_15_1_1 against both validation samples. Static API checks in the
source checkout do not establish runtime fit rates or numerical distributions.
