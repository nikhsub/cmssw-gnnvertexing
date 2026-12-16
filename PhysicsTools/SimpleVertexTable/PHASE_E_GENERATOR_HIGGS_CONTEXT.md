# Phase E: generator Higgs and associated charm context

## Scope and integration

`GenHiggsContextProducer` writes MC-only NanoAOD tables on the independent `genHiggsContextPath` in `test/trackGNN_downstream_context_cfg.py`. Set `enableGenHiggsContext=False` to disable it. It is scheduled by default for MC and does not filter events or change Phase B–D reconstruction, graph inputs, B0 inference, embeddings, seed fits/ranks, existing GV definitions, or existing track truth labels. It reads reconstructed Higgs context only for diagnostic reco/gen lepton matching.

The producer consumes `customMergedGenParticles`, the `CtxHiggs`/`CtxZ`/`CtxLepton` tables, GV and daughter tables, their existing track-match extension, `Seed`, the existing NanoAOD `track` table, and optionally `LHEEventProduct` from `externalLHEProducer`. It adds exact `genPartIdx` source identities to existing `GV`, `GVDaughters`, and `GVDirectDaughters` rows without changing their selection or matching algorithms.

## Audited identities and references

The repository merger configuration uses `prunedGenParticles` and `packedGenParticles`. The merged producer copies pruned rows, may insert synthetic rows for special orphan photon/pi-zero cases, drops packed status-1 duplicates by its particle identity/kinematic logic, appends remaining packed rows, and remaps mother/daughter links. Thus every `genPartIdx` here means an event-local row in `customMergedGenParticles`, not a pruned or packed key. The inspected upstream source was `GeneratorInterface/RivetInterface/plugins/MergedGenParticleProducer.cc` and its header at `CMSSW_15_1_X` revision `6580d0cd5b683e254d03cc215547fae57649f0fc`; compilation and runtime confirmation remain necessary in the exact `CMSSW_15_1_1` area.

The existing GV producer loops over this merged collection. Its NanoAOD table is named **`GV`**; `GVTable` is the EDM product instance label. `GV.genPartIdx` is therefore an exact merged-particle identity. `GVDaughters.genPartIdx` and `GVDaughters.hadronIndex` identify the daughter source and existing GV row. The `GVDaughters` match extension's `trkIdx` is the existing geometric GV-to-filtered-track match. Separately, the established `track.hadidx` column is the existing track truth convention. Phase E saves both values when available and never treats either as the other or changes their producers.

`TrackGenMatcher` also consumes `customMergedGenParticles`; its `genPartIdx` ValueMap records its existing geometric/kinematic match. It is not an ancestry assignment and is unchanged by Phase E.

## Tables and conventions

References are event-local, zero-based. Missing scalar indices use `-1`; invalid float values use `-9999`. Validity, ambiguity, and unresolved-reference columns qualify every optional relationship. Status flags are packed from `reco::GenStatusFlags` bits 0–14 as described by each table.

| Table | Contents |
|---|---|
| `GenHiggs` | Higgs same-PDG copy chains; first/last merged indices, p4, status flags, production/decay vertices, and ancestry/copy validity. |
| `GenZ` | Z copy chains including those without a unique Higgs parent; direct decay classification, direct tau-pair and tau-descendant diagnostics. |
| `GenLepton` | Higgs-associated-Z electron, muon, and tau copy chains, bare/dressed p4, vertices, source and ancestry refs. `decayClass`: 0 unresolved, 1/2 direct Z e/μ, 3 direct Z tau, 4/5 direct leptonic tau e/μ, 6/7 secondary e/μ, 8 secondary tau. `isDirectZDaughter` and `isDirectTauProduct` expose the direct relation separately. `nominalMatchEligible` requires a terminal status-1 e/μ, uniquely resolved Higgs/Z ancestry, and class 1, 2, 4, or 5. |
| `GenLeptonZLink` | Explicit many-to-many lepton/Z ancestry edges with tau ancestor and ambiguity. |
| `GenPhotonDressing` | Stable Higgs-Z-associated photon alternatives, candidate lepton/Z counts, decay-local hadron and incoming-beam ancestry counts, ancestry validity/ambiguity, nominal assignment, and ΔR. A status-4 incoming beam particle is recorded and terminates the decay-local ancestry walk; it is not treated as a hadron-decay ancestor. |
| `GenAssociatedCharm` | Every abs(PDG ID)=4 copy chain. Includes first-, last-, and uniquely identified hard-copy p4/status/flags; hard-copy multiplicity and individual rows in `GenAssociatedCharmHardCopies`; direct and transitive ancestry links; Higgs/bottom ancestor counts; copy-chain branching/cycle and unresolved-reference flags. `hardProcessRole` stays unresolved unless a record supports an exact incoming/outgoing assignment. `isAssociatedProductionCandidate` is only an offline diagnostic, not a truth label. |
| `GenAssociatedCharmHardCopies` | One row for every chain member flagged `isHardProcess`, with its own merged identity, p4, status and flags. Scalar hard-copy fields on `GenAssociatedCharm` are valid only for exactly one such row. |
| `GenCharmLHE` | Independent LHE charm rows with `lhePartIdx`, signed PDG ID, `ISTUP`, `MOTHUP`, p4, and role (incoming for -1, outgoing for 1/2). LHE positions are not merged-gen indices and are not asserted to map exactly onto shower/merged charm rows. |
| `GenParticleMetadata` / `GenParticleRelations` | Compact metadata and exact mother/daughter or unresolved-edge records for relevant H/Z/lepton/charm/hadron/photon ancestry nodes. These allow offline interpretation of merged indices without assuming that an index alone carries ancestry. Charm-descendant closure and adjacent relation nodes are retained. |
| `GenCharmHadron` / `GenCharmHadronCopies` | Charm-flavor hadron copy chains, including charmonia and hadrons with both charm and bottom flavor, with independent ancestry and descendant-link validity, copy branching/cycle and unresolved-reference diagnostics. `fromBottom`/`nBottomAncestors` report bottom-flavor ancestry; they do not alone establish decay from a bottom hadron. |
| `GenCharmHadronGV` | Exact charm-hadron-copy-member to GV rows, derived directly from the saved merged identities in `GV.genPartIdx`. This table exists independently of finding a charm-quark ancestor. `nGVMatches`, `gvMatchAmbiguous`, and the row table preserve zero, one, or multiple GV matches. |
| `GenCharmAncestry` | Many-to-many charm-quark-chain → descendant charm-hadron → GV rows. Association status: 0 hadron/one GV, 1 hadron/no GV, 2 no descendant hadron, 3 multiple GVs, 4 missing GV source identities. Multiple charm ancestors, copy branching/cycles and unresolved refs are separately available on hadron/quark rows. |
| `GenCharmRelations` | Charm-chain relation types: 0 first-copy direct mother, 1 last-copy direct daughter, 2 copy member, 3 transitive ancestor, 4 transitive descendant. Rows preserve individual merged identities. |
| `GenCharmTrackLink` | Propagates charm/hadron/GV ancestry through existing `GVDaughters.hadronIndex` and its extension's `trkIdx`. `trackHadronIdx` separately copies `track.hadidx` when available; it is not used to create the GV track association. |
| `GenCharmSeedLink` | Propagates a `GenCharmTrackLink` when its filtered track index equals `Seed.trk1Idx` or `Seed.trk2Idx`; `seedTrackSlot` identifies the endpoint. |
| `GenCharmSeedPair` | A seed row is listed when both endpoints independently have a `GenCharmTrackLink` to the same charm chain, hadron and existing GV row. This supports finding seeds whose two tracks share a charm-associated GV. |
| `GenRecoLeptonMatch` | Four best-reconstructed-Higgs constituent rows when a best reco candidate exists. Charge/flavor-compatible geometric diagnostic match to eligible GenLeptons; never an ancestry assertion. |
| `GenHiggsSummary` | One event-level row with missing-input mask, input validity and row counts. Bits 0–7: merged gen, reco context, GV identity, GVDaughters identity, daughter track-match extension, Seed, LHE product, and `track.hadidx`. |

### Lepton matching and dressing definitions

Reco matching uses the **bare** reco and gen lepton momenta, exact signed PDG ID and charge agreement, ΔR < `maxDeltaR` (default 0.1), and `abs(ptReco-ptGen)/ptGen < maxRelativePt` (default 0.5). The assignment is maximum-cardinality one-to-one; among assignments of that cardinality it minimizes the sum of `ΔR + 1e-6 × relativePtDifference`. Remaining exact-cost ties use lexicographic generator row indices in reconstructed constituent order, with unmatched represented by -1. Option counts and ambiguity are recorded before assignment. The validator independently rebuilds this edge graph and optimum from serialized momenta.

Nominal photon dressing uses stable status-1 photons with a resolved Higgs-associated Z ancestor. It picks the closest same-Z terminal status-1 e/μ inside `maxDeltaR` (default 0.1), with stable lepton-row tie breaking, and assigns each photon at most once. Leptons classified as direct leptonic tau decay products (classes 4/5) are eligible; secondary e/μ (classes 6/7) are not. The hadron-decay veto traverses decay-local ancestry from every member of the photon copy chain and stops a branch when it reaches a status-4 incoming beam particle. Such beam ancestors are separately counted, so an incoming proton in the unrestricted production ancestry does not veto the photon. Any non-beam hadron copy chain encountered before a beam boundary does veto it. `ancestryValid`, `ancestryAmbiguous`, the two ancestry counts, and the photon/lepton/Z alternatives remain available for diagnostics. Bare lepton momenta are stored independently; dressed four-vectors equal the bare vector plus the photons marked `nominalAssigned`.

This generator prescription intentionally differs from reconstructed Phase B.1 FSR. Phase B.1 uses packed PF photons with pT ≥ 2 GeV, |η| ≤ 2.4, relative isolation ≤ 1.8, and chooses by minimum ΔR/pT² subject to 0.001 < ΔR < 0.5 and ΔR/pT² < 0.012; its photon isolation and electron-footprint removal are reconstructed-object operations. Generator dressing has no PF isolation or electron footprint, uses a smaller default ΔR < 0.1 and closest-ΔR arbitration, and requires same-Z Higgs ancestry. It admits direct tau-decay e/μ by the nominal generator lepton definition, while reconstructed Phase B.1 FSR has no truth-level tau ancestry requirement. These definitions are retained as distinct reco and generator observables rather than forced into one prescription.

## Charm record and LHE limitations

HZZc 3FS and 4FS samples can encode different incoming/outgoing charm content. Merged `reco::GenParticle` rows and status flags do not provide a reliable universal incoming/outgoing label for every charm chain, so the producer does not infer one. When `LHEEventProduct` is present, `GenCharmLHE` gives an independent hard-process view using LHE `ISTUP` and `MOTHUP`; it intentionally does not claim an exact LHE-to-merged-particle match. Availability is file/config dependent: MiniAOD processing may not retain or schedule `externalLHEProducer`. `lheInputValid` and the missing mask record that condition, and missing LHE leaves the merged-generator output intact.


Charm multiplicity can exceed one because of hard production, radiation, shower copies, gluon splitting, and bottom decays. `isAssociatedProductionCandidate` is a broad stored diagnostic (hard/from-hard, no Higgs-decay or bottom ancestry, and shared ancestry with a Higgs), not a definitive associated-production label. `hasBottomAncestor` on a charm-quark chain and `GenCharmHadron.fromBottom` mean that a b quark or bottom-flavor hadron occurs somewhere in unrestricted mother ancestry. They do not distinguish a bottom quark used in production from a bottom hadron that decayed to the charm hadron, and must not be read as a definitive “from B-hadron decay” classification. Establishing that decay origin requires identifying the relevant bottom-hadron copy chain on the decay-local ancestry path; incoming beams and production-only b ancestors are separate evidence. Use individual first/last/hard-copy metadata, status flags, LHE alternatives, and ancestry to define sample-specific selections offline. Copy-graph branching and cycles, multiple charm ancestors, multiple GV matches, and unresolved references are preserved rather than collapsed into one asserted match. No nearest-ΔR ancestry assignment is made.

## Build and validation commands (CMSSW_15_1_1)

Run in a CMSSW_15_1_1 runtime area with this package and the 2018 UL conditions/configuration available:

```bash
scram b -j 8
```

The config defaults to HZZc 4FS. Replace example local file names with the available MiniAODv2 inputs:

```bash
cmsRun PhysicsTools/SimpleVertexTable/test/trackGNN_downstream_context_cfg.py inputFiles=file:HZZc_3FS_2018UL_MiniAODSIM.root maxEvents=4000 outfile=phaseE_hzzc3fs.root enableGenHiggsContext=True isMC=True
cmsRun PhysicsTools/SimpleVertexTable/test/trackGNN_downstream_context_cfg.py inputFiles=file:HZZc_4FS_2018UL_MiniAODSIM.root maxEvents=4000 outfile=phaseE_hzzc4fs.root enableGenHiggsContext=True isMC=True
cmsRun PhysicsTools/SimpleVertexTable/test/trackGNN_downstream_context_cfg.py inputFiles=file:HZZb_4FS_2018UL_MiniAODSIM.root maxEvents=4000 outfile=phaseE_hzzb4fs.root enableGenHiggsContext=True isMC=True
cmsRun PhysicsTools/SimpleVertexTable/test/trackGNN_downstream_context_cfg.py inputFiles=file:TTToHadronic_2018UL_MiniAODSIM.root maxEvents=4000 outfile=phaseE_tthad.root enableGenHiggsContext=True isMC=True
```

Validate each output:

```bash
python3 PhysicsTools/SimpleVertexTable/test/validate_gen_higgs_context.py phaseE_hzzc3fs.root
python3 PhysicsTools/SimpleVertexTable/test/validate_gen_higgs_context.py phaseE_hzzc4fs.root
python3 PhysicsTools/SimpleVertexTable/test/validate_gen_higgs_context.py phaseE_hzzb4fs.root
python3 PhysicsTools/SimpleVertexTable/test/validate_gen_higgs_context.py phaseE_tthad.root
```

The validator checks exact `GV` identities, saved ancestry edges, copy graph multiplicity/cycles, charm-hadron/GV association completeness independent of quark ancestors, LHE roles, distinct track truth conventions, both seed endpoints, photon dressing, terminal lepton eligibility, recomputed matching numerics and missing-input behavior. Compilation and physics validation must be run in the target CMSSW_15_1_1 runtime; this source checkout does not include that runtime or the referenced samples.
