# Phase C: reconstructed lepton to graph-track links

`TrackGNNLeptonTrackLinkProducer` writes an independent `CtxLeptonTrackLink`
NanoAOD table. It is a nonfiltering consumer: it does not remove leptons,
packed candidates, unpacked tracks, filtered graph tracks, graph edges, or any
existing context, score, fit, embedding, seed, or truth rows.

Enable it in `test/trackGNN_downstream_context_cfg.py` with
`enableLeptonTrackLinks=True` (the default). It requires
`enableHiggsContext=True`, because it links rows in `CtxLepton`. Set both
switches to false to disable the HZZ and link tables.

## Reference hierarchy

The table follows these event-local references, without kinematic promotion:

1. A `CtxLepton` row retains `sourceType`, `sourceIdx`, and the original PAT
   collection's ProductID components. `sourceType=0` refers to
   `slimmedMuons`; `sourceType=1` refers to `slimmedElectrons`.
2. The producer checks each PAT lepton's `sourceCandidatePtr(i)`. A reference
   whose ProductID and key identify `packedPFCandidates` or `lostTracks` is
   retained. Electron `associatedPackedPFCandidates()` refs are also retained
   to represent the electron footprint.
3. For an electron footprint, only a packed candidate with `abs(pdgId)==11`
   and the lepton's charge is classified as a charged-lepton PF candidate.
   Other footprint refs remain rows with `candidateRole=1`; they are never
   treated as the electron's track. If more than one supported lepton-like
   candidate ref exists, all such rows are flagged ambiguous. This PF-candidate
   role test is a reference-based PF-candidate classification, not a track-ref
   comparison. An exact PF-reference association does **not** establish
   identity with the original electron GSF track; this producer does not
   compare against `pat::Electron::gsfTrack()`.
4. `packedTrackIndex` or `lostTrackIndex` maps the original packed candidate to
   `unpackedTracksAndVertices`. `filteredTracks:filteredIndex` maps the
   unpacked `TrackRef` to the graph collection. Both mappings are exact
   ValueMap relations. A valid unpacked track mapped to `-1` by `filteredIndex`
   is explicitly status 1 (filtered out), distinct from status 2 (no unpacked
   track).
5. `CtxChargedPF` is joined by its exact `(sourceCollectionId, sourceIdx)` key;
   its row retains the same unpacked and filtered indices for cross-checking.

`sourceReferenceValid` describes only whether the candidate ProductID/key
resolves to the packed or lost-track input. It stays valid when a later map is
missing or contains an invalid index. For supported packed/lost candidate
keys, `exactMatchValid` means that valid source reference is classified as the
charged lepton PF candidate. It does not mean that the track survived
unpacking or graph filtering; consult `trackMappingValid`,
`filteredMappingValid`, and `missingLinkStatus` separately. Ambiguity counts
only distinct supported, valid lepton-candidate references; unsupported or
invalid references are not marked ambiguous. Electron footprint rows do not
get `exactMatchValid`. The diagnostic `deltaR` and `relativePtDifference`
never establish a link. No approximate fallback is emitted.

## Table schema

There can be multiple rows per `ctxLeptonIdx`, including multiple electron
footprint candidates and multiple candidate refs that satisfy the electron
PF-lepton identity check. If a lepton has no refs, one placeholder row is
written (`associationMethod=0`, `candidateRole=3`).

| Column | Meaning |
| --- | --- |
| `ctxLeptonIdx` | Row in `CtxLepton` |
| `sourceCollectionId` | 0 packed PF, 1 lost tracks, 2 another product, -1 no ref |
| `sourceProcessIndex`, `sourceProductIndex`, `sourceIdx` | Original candidate ProductID components and key; key is -1 when absent |
| `unpackedTrackIdx`, `filteredTrackIdx` | Indices in `unpackedTracksAndVertices` and filtered graph collection; -1 if unavailable |
| `nLeptonsOnFilteredTrack` | Number of distinct exact-matched `CtxLepton` rows on this graph track; greater than 1 diagnoses a collision, while all rows remain present |
| `chargedPFIdx` | Row in `CtxChargedPF`; -1 when no corresponding charged context row exists |
| `associationMethod` | 0 none, 1 PAT `sourceCandidatePtr`, 2 electron packed PF lepton candidate, 3 electron footprint candidate |
| `candidateRole` | 0 charged lepton PF candidate, 1 other electron footprint, 2 other PAT source, 3 placeholder |
| `sourceReferenceValid` | ProductID/key resolves to an in-range packed/lost candidate |
| `exactMatchValid` | Supported reference and lepton PF candidate role; independent of track filtering |
| `isAmbiguous` | More than one supported, valid lepton PF candidate ref for this lepton; only those valid rows are flagged |
| `trackMappingValid` | Source ValueMap resolves to an in-range unpacked track |
| `filteredMappingValid` | Filtered-index ValueMap was read; this remains true for a valid `-1` filtered-out value |
| `chargedPFMappingValid` | `chargedPFIdx` resolves by exact source key |
| `missingLinkStatus` | 0 graph track, 1 valid filtered-map value -1, 2 no unpacked track, 3 no candidate ref, 4 required map unavailable, 5 invalid map value/index, 6 footprint-only, 7 unsupported product |
| `candidatePdgId`, `candidateCharge`, `candidatePt`, `candidateEta`, `candidatePhi` | Source candidate values; identity/charge use 0 when unavailable, kinematics use -9999 |
| `deltaR`, `relativePtDifference` | Diagnostics only; -9999 if unavailable |

All integer indices use `-1` for missing. Floating kinematic and diagnostic
values use `-9999`. ProductID process/product components are 0 for a row with
no candidate reference. The producer throws `ProductNotFound` for required
collections/tables; an unavailable lost-track mapping is represented with
status 4 rather than being inferred from kinematics.

Downstream classes are derivable without redundant flags: any reconstructed
lepton is reached through `ctxLeptonIdx`; selected leptons are
`CtxLepton.passFull`; best-Higgs constituent leptons are reached through
`CtxHiggs.isBest -> z1Idx/z2Idx -> CtxZ.lepton1Idx/lepton2Idx`. Their graph
track rows are then obtained through valid `filteredTrackIdx` links.
If different lepton rows reach the same filtered graph row,
`nLeptonsOnFilteredTrack` reports the number of distinct lepton rows on every
exact mapped link. The association rows are retained; the diagnostic does not
choose a winner or alter graph tracks.

## Validation

From a configured CMSSW_15_1_1 area with this package checked out under
`$CMSSW_BASE/src`:

```bash
cd "$CMSSW_BASE/src"
scram b -j 8
cmsRun PhysicsTools/SimpleVertexTable/test/trackGNN_downstream_context_cfg.py \
  inputFiles=file:/path/to/HZZc_4FS_2018UL_MiniAODSIM.root \
  isMC=True maxEvents=4000 outfile=phasec_hzzc.root \
  enableHiggsContext=True enableLeptonTrackLinks=True
python3 PhysicsTools/SimpleVertexTable/test/validate_lepton_track_links.py phasec_hzzc.root
```

Repeat with `inputFiles=file:/path/to/HZZb_4FS_2018UL_MiniAODSIM.root` and a
different `outfile`. The validator checks row coverage, exact-match semantics,
one-to-many ambiguity flags, source identity consistency with `CtxChargedPF`,
unpacked and filtered track index ranges, statuses 1/4/5 for unpacked tracks
without a usable filtered index, footprint-only PF context joins, collision
multiplicity, and traversal from best-Higgs rows to selected lepton links.

The source-level contract is based on the CMSSW PAT `sourceCandidatePtr` and
electron `associatedPackedPFCandidates()` APIs, plus the package's existing
unpacker/filter ValueMaps. Runtime validation in CMSSW_15_1_1 remains needed
for the exact MiniAOD ProductID remapping in the target input files, map
availability in both HZZc and HZZb, and the observed frequency of multiple
electron PF candidates passing the PDG-ID/charge role test. This implementation
does not validate those runtime distributions by static inspection.

The reference audit was performed against the source in this checkout
(`simplelabel` at `448e41610c749d759a1ab46b64a52706d81e3e0b`). The relevant
implementations are `DataFormats/PatCandidates/src/Muon.cc` and
`Electron.cc`, `PhysicsTools/PatAlgos/plugins/PATMuonSlimmer.cc` and
`PATElectronSlimmer.cc`, `PhysicsTools/PatAlgos/plugins/TrackAndVertexUnpacker.cc`,
and `PhysicsTools/SimpleVertexTable/plugins/TrackFromVertexFilter.cc`. The
ValueMap contract is explicit in those producers: packed/lost source keys map
to unpacked keys, then unpacked `TrackRef` keys map to filtered indices with
`-1` for graph-filter exclusions. These source files' current-checkout
revisions are local to this repository history; verify they match the exact
CMSSW_15_1_1 runtime checkout before relying on release-specific API details.
