# Phase E: generator Higgs and associated charm context

## Scope and integration

`GenHiggsContextProducer` adds MC-only NanoAOD flat tables on the independent `genHiggsContextPath` in `test/trackGNN_downstream_context_cfg.py`. Set `enableGenHiggsContext=False` to disable it. It requires `enableHiggsContext=True` because the output also includes best-reconstructed-Higgs lepton diagnostics. It is scheduled by default for MC. It does not filter events and does not change reconstructed lepton selection, graph tracks/edges, B0 inference, embeddings, seed selection/ranks/fits, existing generator vertex (GV) definitions, or track truth labels.

The producer consumes `customMergedGenParticles`, the Phase B `CtxHiggs`/`CtxZ`/`CtxLepton` tables, the existing `GVTable`/`GVDaughters` rows and GV-to-track extension, and the existing `Seed` table. The Phase B reco tables are read only for diagnostic lepton matching. New source-index columns in `GVTable`, `GVDaughters`, and `GVDirectDaughters` are additive and record their input `customMergedGenParticles` row. They do not alter GV selection or matching.

## Reference revisions

The in-repository audit and implementation base is `simplelabel` at `d21a62fcda14de1090a7802aafd0a5866852bdfa` (before Phase E edits). The upstream CMSSW merger source inspected was `GeneratorInterface/RivetInterface/plugins/MergedGenParticleProducer.cc` and its header at `CMSSW_15_1_X` revision `6580d0cd5b683e254d03cc215547fae57649f0fc`. The plugin API and event-level behavior still require compilation and runtime confirmation in the exact `CMSSW_15_1_1` release area. Existing `GVProducer`, `GVMatchProducer`, and `TrackGenMatcher` behavior was audited from the repository base revision above.

## Generator identity and existing truth audit

`PhysicsTools/SimpleVertexTable/python/mergedGenParticles.py` configures `GeneratorInterface/RivetInterface`'s `MergedGenParticleProducer` with `prunedGenParticles` and `packedGenParticles`. It copies the pruned collection, may insert synthetic rows for special orphan photon/pi-zero cases, drops packed status-1 duplicates by exact particle identity/kinematics, appends the remaining packed rows, and remaps mother/daughter references into the merged output. Consequently, an index into `customMergedGenParticles` is an event-local merged-output row; it is not generally the original pruned or packed key. All `genPartIdx` and `*GenPartIdx` columns in this phase use the merged-output index space.

`TrackGenMatcher` also consumes `customMergedGenParticles`; its `genPartIdx` `ValueMap<int>` stores the key of the chosen matched merged particle. The matcher is a geometric/kinematic match, not an ancestry assignment. Phase E neither changes nor reinterprets that label.

`GVProducer` consumes a `View<Candidate>` of `customMergedGenParticles`. Its loop index is the merged view row, and its daughter loop index is the same row space. The new `genPartIdx` columns make those identities explicit. `GVMatchProducer`'s `GVDaughtersMatchTable` is an extension of the `GVDaughters` table and adds the existing `trkIdx` match. The charm-to-track chain is therefore: exact merged-particle ancestry → exact charm-hadron GV source row → existing GVDaughters parent row → existing geometric daughter-to-track match → exact Seed table track-index reference. The last track match remains the pre-existing geometric GV match and is not promoted to exact generator ancestry.

## Tables and index conventions

All references are event-local. Table row indices are zero-based. A missing or non-unique scalar reference is `-1`; invalid floating-point kinematics or vertices use `-9999`. Validity and ambiguity flags are authoritative. Copy-chain `genPartIdx` is the last-copy merged-particle index; `firstCopyGenPartIdx` and `lastCopyGenPartIdx` retain both endpoints. Same-signed-PDG connected copy chains are collapsed once; multiple starts/ends or cycles are retained with `copyChainAmbiguous=1` and deterministic lowest-index endpoints.

| Table | Contents and important references |
|---|---|
| `GenHiggs` | One row per Higgs copy chain. Merged-particle first/last refs, first mother, last-copy p4/status flags, production vertex from first copy, decay vertex from terminal non-copy daughters, and validity/ambiguity bits. |
| `GenZ` | One row per Z copy chain, including Zs without a resolved Higgs parent. `higgsIdx=-1` unless exactly one Higgs copy chain is an ancestor. `decayClass`: 0 unclassified, 1 direct ee, 2 direct μμ, 3 direct ττ, 4 ττ with e descendants, 5 ττ with μ descendants, 6 both e and μ tau modes. `directTauPair` records the direct Z→ττ classification independently. |
| `GenLepton` | One row per Higgs-associated-Z e, μ, or τ copy chain. Contains signed PDG ID, charge, source/mother/Z/H/tau refs, production vertex, bare and photon-dressed p4, decay class, and ancestry/p4 validity. Tau rows and their e/μ descendants are both represented. |
| `GenLeptonZLink` | Explicit lepton-to-ancestral-Z many-to-many links, retaining tau ancestor identity and ambiguity. |
| `GenAssociatedCharm` | Every abs(PDG ID)=4 copy chain in the merged record, not one assumed associated quark. Stores p4/status, first/last and direct mother/daughter refs, Higgs/bottom ancestry counts, hard-process flags, shared Higgs-production ancestor diagnostic, separate mother-ancestry and daughter-link validity, and complete mother/daughter/copy/ancestry members in `GenCharmRelations`. |
| `GenCharmHadron` | Every generator particle copy chain whose PDG hadron digits contain charm, including charmonia and hadrons with both charm and bottom flavor. Stores bottom/Higgs/charm ancestry, exact GV rows obtained from source indices, and multiplicity/ambiguity. |
| `GenCharmAncestry` | Many-to-many charm-quark-chain to descendant charm-hadron and GV rows. `associationStatus`: 0 hadron plus one GV; 1 hadron without a GV; 2 no descendant charm hadron; 3 hadron maps to multiple GV rows; 4 the GV source-index input is unavailable. `fromBottom` is evaluated per hadron association. |
| `GenCharmRelations` | Relation types 0=first-copy direct mother, 1=last-copy direct daughter, 2=copy-chain member, 3=transitive ancestor, 4=transitive descendant. `genPartIdx` identifies the related merged generator row. |
| `GenCharmTrackLink` | Ancestry-linked charm/hadron/GV row to the existing `GVDaughters` row, its merged particle, and the existing `GVDaughtersMatchTable.trkIdx`. |
| `GenCharmSeedLink` | `GenCharmTrackLink` propagated by exact filtered-track index equality to `Seed.trk1Idx` or `Seed.trk2Idx`; slot 0/1 identifies the column. |
| `GenRecoLeptonMatch` | Four rows for the best reconstructed Higgs constituents when a best candidate exists. Geometric charge/flavor-compatible matching to GenLepton, greedy one-to-one by ΔR then relative pT difference and stable row indices. Records per-reco generator options, the assigned generator option count (or maximum competing candidate count when unmatched), ambiguity, ΔR, relative pT, and tau mediation. It is a diagnostic geometric association, not exact ancestry. |
| `GenHiggsSummary` | One event-level row. `inputMissingMask` bits 0–5 indicate missing merged gen, reconstructed HZZ tables, exact GV source indices, exact GVDaughters source indices, GV track-match extension, and Seed table. Counts describe every new row table. |

The geometric reco/gen match uses bare momenta, exact signed PDG ID and charge agreement, ΔR < `maxDeltaR` (default 0.1), and `abs(ptReco-ptGen)/ptGen < maxRelativePt` (default 0.5). It is one-to-one but greedy, with deterministic ties. Unmatched references and matching qualities use `-1` and `-9999` respectively.

Generator photon dressing is deliberately simple and inspectable: stable status-1 photons with a resolved Higgs-associated Z ancestor are assigned at most once to the closest same-Z generator electron or muon within ΔR < `maxDeltaR`. A tie/competing eligible lepton sets `dressingAmbiguous`; `nDressedPhotons` and dressed p4 retain the outcome. Photons are not assigned to taus, and no isolation or generator fiducial requirement is imposed. This is not claimed to reproduce a particular generator-level HZZ dressing prescription.

## Charm interpretation and record limitations

`GenAssociatedCharm` retains all c and cbar copy chains and exposes alternative ancestry ingredients rather than claiming that a record has one unique associated charm. `isAssociatedProductionCandidate` is a diagnostic requiring hard/from-hard status, no Higgs-decay ancestry, no bottom ancestry, and a shared ancestry node with a Higgs. It is not a production truth definition; use the stored flags, counts, and `GenCharmRelations` to evaluate sample-specific alternatives offline.

HZZc 3FS and 4FS records can encode different incoming/outgoing charm content. The available record also depends on generator and shower conventions: incoming partons may be absent or represented differently, hard-process flags are generator-defined, gluon splitting can produce multiple charm chains, radiation and shower copies can create several related chains, and bottom decays can yield secondary charm hadrons. A prompt charm hadron is not automatically an associated-production charm. Bottom ancestry is recorded separately and never discarded. Cycles, missing mother/daughter references, multiple possible ancestors, and non-unique copy chains set validity/ambiguity flags; absent ancestry is not inferred from ΔR.

A merged collection with no Higgs, no charm quarks, or no eligible GV rows yields empty corresponding tables while retaining the event and the singleton summary. This module handles invalid/missing consumed handles without filtering. The upstream merged-generator producer itself still requires its configured MiniAOD generator inputs; files that omit those source products may fail upstream before this module runs and require a suitable source configuration.

## Build and validation commands (CMSSW_15_1_1)

Run in a CMSSW_15_1_1 runtime area with this package checked out and the usual 2018 UL conditions/configuration available:

```bash
scram b -j 8
```

Run each sample class using its local MiniAODv2 file (or replace the `file:` name with the site's XRootD URI). The configuration defaults to HZZc 4FS. These four invocations cover HZZc 3FS, HZZc 4FS, HZZb 4FS, and hadronic ttbar while keeping generator context enabled:

```bash
cmsRun PhysicsTools/SimpleVertexTable/test/trackGNN_downstream_context_cfg.py inputFiles=file:HZZc_3FS_2018UL_MiniAODSIM.root maxEvents=4000 outfile=phaseE_hzzc3fs.root enableGenHiggsContext=True isMC=True
cmsRun PhysicsTools/SimpleVertexTable/test/trackGNN_downstream_context_cfg.py inputFiles=file:HZZc_4FS_2018UL_MiniAODSIM.root maxEvents=4000 outfile=phaseE_hzzc4fs.root enableGenHiggsContext=True isMC=True
cmsRun PhysicsTools/SimpleVertexTable/test/trackGNN_downstream_context_cfg.py inputFiles=file:HZZb_4FS_2018UL_MiniAODSIM.root maxEvents=4000 outfile=phaseE_hzzb4fs.root enableGenHiggsContext=True isMC=True
cmsRun PhysicsTools/SimpleVertexTable/test/trackGNN_downstream_context_cfg.py inputFiles=file:TTToHadronic_2018UL_MiniAODSIM.root maxEvents=4000 outfile=phaseE_tthad.root enableGenHiggsContext=True isMC=True
```

Validate each output with:

```bash
python3 PhysicsTools/SimpleVertexTable/test/validate_gen_higgs_context.py phaseE_hzzc3fs.root
python3 PhysicsTools/SimpleVertexTable/test/validate_gen_higgs_context.py phaseE_hzzc4fs.root
python3 PhysicsTools/SimpleVertexTable/test/validate_gen_higgs_context.py phaseE_hzzb4fs.root
python3 PhysicsTools/SimpleVertexTable/test/validate_gen_higgs_context.py phaseE_tthad.root
```

The input file names above are examples; use the actual local HZZc/HZZb/ttbar MiniAODv2 files. Test separate samples because generator ancestry and charm multiplicities vary by production setup. The validator checks table counts, references, p4 validity/sentinels, copy-chain identity relations, ancestry/status consistency, one-to-one matching, existing GV daughter/track extension consistency, Seed index propagation, and missing-input flags.
