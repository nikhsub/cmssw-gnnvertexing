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
references. A `KalmanVertexFitter(false)` fits the four tracks without
smoothing, a primary-vertex constraint, or a Higgs-mass constraint. Filtered
graph tracks are never substituted into this fit. The fit is attempted only
with four valid, distinct original track references.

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
the serialized covariance is finite and positive semidefinite. `probability`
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

The exact overlap flag is conservative: a row is `isHiggsLeptonTrack=1` only
when a Phase C `exactMatchValid` link to one of the four Higgs leptons reaches
that filtered-track row and the Phase C link is not ambiguous. Ambiguous
constituent links are exposed separately as `higgsOverlapAmbiguous`; they do
not set the exact flag. `nHiggsLeptonMatches` counts distinct unambiguous
constituent lepton rows. These flags do not veto or remove tracks.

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

`higgsLeptonTrackMask` and `ambiguousHiggsLeptonMask` use bit 0 for `trk1Idx`
and bit 1 for `trk2Idx`. `hasHiggsLeptonTrack` is the OR of the conservative
exact overlap flags; `hasAmbiguousHiggsLeptonOverlap` reports possible overlap
from Phase C ambiguous links.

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
```

Repeat with HZZb 4FS MiniAODv2 and a different output file. The validator
checks status/validity conventions, four-lepton source and Z references,
fit covariance consistency, track and seed row alignment, overlap derivation,
seed references, displacement/cosine numerics, and covariance-propagated seed
errors. No event filter is added, so events without a best Higgs candidate
remain in the output with invalid geometry flags and sentinels.

Compilation and physics validation still require running the commands above
in CMSSW_15_1_1 against both validation samples. Static API checks in the
source checkout do not establish runtime fit rates or numerical distributions.
