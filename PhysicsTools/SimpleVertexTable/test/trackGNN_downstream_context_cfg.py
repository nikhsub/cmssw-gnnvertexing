"""Produce frozen GNN top-K seeds plus jet-independent PF/PV/SV event context."""
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing

options = VarParsing("analysis")
options.maxEvents = 100
options.register("outfile", "trackGNN_downstream_context.root",
                 VarParsing.multiplicity.singleton, VarParsing.varType.string,
                 "Output NanoAOD ROOT file")
options.register("isMC", True, VarParsing.multiplicity.singleton,
                 VarParsing.varType.bool, "Input is simulated MC")
options.register("maxSeeds", 128, VarParsing.multiplicity.singleton,
                 VarParsing.varType.int, "Maximum number of selected physical pairs fitted per event")
options.register("saveEmbeddings", True, VarParsing.multiplicity.singleton,
                 VarParsing.varType.bool, "Write the 128D GNN track embedding table")
options.register("enableD1Inference", False, VarParsing.multiplicity.singleton,
                 VarParsing.varType.bool, "Run the opt-in prompt-D ONNX model alongside frozen B0")
options.register("saveD1Embeddings", False, VarParsing.multiplicity.singleton,
                 VarParsing.varType.bool, "Write the independent 128D prompt-D D1 embedding table")
options.register("enableUParTInference", False, VarParsing.multiplicity.singleton,
                 VarParsing.varType.bool, "Run independent UParT AK4 PUPPI V1 jet inference and save jet scores")
options.register("minChargedPt", 0.1, VarParsing.multiplicity.singleton,
                 VarParsing.varType.float, "Minimum charged PF candidate pT [GeV]")
options.register("minNeutralPt", 0.1, VarParsing.multiplicity.singleton,
                 VarParsing.varType.float, "Minimum neutral PF candidate pT [GeV]")
options.register("maxPFAbsEta", 3.0, VarParsing.multiplicity.singleton,
                 VarParsing.varType.float, "Maximum absolute PF candidate eta")
options.register("enableHiggsContext", True, VarParsing.multiplicity.singleton,
                 VarParsing.varType.bool, "Run the independent reconstructed HZZ context path")
options.register("enableLeptonTrackLinks", True, VarParsing.multiplicity.singleton,
                 VarParsing.varType.bool, "Write exact reconstructed lepton-to-track association rows")
options.register("enableHiggsVertexContext", True, VarParsing.multiplicity.singleton,
                 VarParsing.varType.bool, "Fit the best four-lepton vertex and write Higgs-relative track/seed geometry")
options.register("enableGenHiggsContext", True, VarParsing.multiplicity.singleton,
                 VarParsing.varType.bool, "Write MC generator Higgs, associated charm ancestry, and reco/gen lepton associations")
options.register("higgsSignalMassMin", 105.0, VarParsing.multiplicity.singleton,
                 VarParsing.varType.float, "Inclusive lower edge of the Higgs signal window [GeV]")
options.register("higgsSignalMassMax", 140.0, VarParsing.multiplicity.singleton,
                 VarParsing.varType.float, "Inclusive upper edge of the Higgs signal window [GeV]")
options.parseArguments()
if options.enableLeptonTrackLinks and not options.enableHiggsContext:
    raise ValueError("enableLeptonTrackLinks requires enableHiggsContext (CtxLepton)")
if options.enableHiggsVertexContext and not (options.enableHiggsContext and options.enableLeptonTrackLinks):
    raise ValueError("enableHiggsVertexContext requires enableHiggsContext and enableLeptonTrackLinks")
if options.enableGenHiggsContext and not options.isMC:
    raise ValueError("enableGenHiggsContext is MC-only; use enableGenHiggsContext=False for data")
if options.enableGenHiggsContext and not options.enableHiggsContext:
    raise ValueError("enableGenHiggsContext requires enableHiggsContext for reconstructed-to-generator lepton diagnostics")

# Default validation input is the local HZZc 4FS MiniAODv2 sample. Override it
# with inputFiles=... for HZZb or a remote file.
default_input = "file:HZZc_4FS_2018UL_MiniAODSIM.root"
input_files = options.inputFiles if options.inputFiles else [default_input]

process = cms.Process("GNNCONTEXT")
process.load("Configuration.StandardSequences.Services_cff")
process.load("FWCore.MessageService.MessageLogger_cfi")
process.load("Configuration.StandardSequences.MagneticField_cff")
process.load("TrackingTools.TransientTrack.TransientTrackBuilder_cfi")
process.load("Configuration.StandardSequences.GeometryRecoDB_cff")
process.load("Configuration.StandardSequences.FrontierConditions_GlobalTag_cff")
if options.isMC:
    process.GlobalTag.globaltag = cms.string("106X_upgrade2018_realistic_v16_L1v1")
else:
    process.GlobalTag.globaltag = cms.string("106X_dataRun2_v35")

process.maxEvents = cms.untracked.PSet(input=cms.untracked.int32(options.maxEvents))
process.source = cms.Source("PoolSource", fileNames=cms.untracked.vstring(*input_files))

from PhysicsTools.SimpleVertexTable.sv_reco_cff import (
    custom_sv_tracks_training,
    trackPairFeatures,
    trackGNNSeederInference,
    trackGNND1SeedScore,
    trackGNNSeedProducer,
    trackGNNPFContext,
    trackGNNVertexContext,
    trackGNNLeptonTrackLink,
    trackGNNHiggsVertexContext,
    trackGNNGenHiggsContext,
    svTable,
)

if options.isMC:
    from PhysicsTools.SimpleVertexTable.mergedGenParticles import customMergedGenParticles
    process.customMergedGenParticles = customMergedGenParticles

# This installs the standard unpacking, filtering, TrackVertexVars, track table,
# and MC matching module definitions. We explicitly schedule them below so seed
# production and context extraction remain independent of generator truth.
process = custom_sv_tracks_training(process, isMC=options.isMC)

# Preserve the exact validated AssociationGNN graph cuts and disable legacy
# all-pair fitting. Only TrackGNNSeedProducer fits its selected top-K pairs.
process.trackPairFeatures = trackPairFeatures.clone(
    maxDR=cms.double(1.5),
    maxDEta=cms.double(9999.0),
    maxDPhi=cms.double(9999.0),
    maxPairEta=cms.double(9999.0),
    maxInvMass=cms.double(5.0),
    maxDca=cms.double(0.1),
    enableTwoTrackVertexFit=cms.bool(False),
    enableVertexFitTiming=cms.bool(False),
)
process.trackGNNSeederInference = trackGNNSeederInference.clone(
    saveEmbeddings=cms.bool(options.saveEmbeddings),
)
if options.enableD1Inference:
    # Instantiate the FileInPath only when D1 is enabled. B0-only jobs do not
    # resolve, load, or require the prompt-D model file.
    process.trackGNNSeederInferenceD1 = trackGNNSeederInference.clone(
        model_path=cms.FileInPath("PhysicsTools/data/trackGNN_promptspecific_seeder_1612.onnx"),
        saveEmbeddings=cms.bool(options.saveD1Embeddings),
        outputPrefix=cms.string("D1Seeder"),
        edgeColumnPrefix=cms.string("d1Seeder"),
    )
    process.trackGNND1SeedScore = trackGNND1SeedScore.clone()
process.trackGNNSeedProducer = trackGNNSeedProducer.clone(maxSeeds=cms.uint32(options.maxSeeds))
process.trackGNNPFContext = trackGNNPFContext.clone(
    minChargedPt=cms.double(options.minChargedPt),
    minNeutralPt=cms.double(options.minNeutralPt),
    maxPFAbsEta=cms.double(options.maxPFAbsEta),
)
process.trackGNNVertexContext = trackGNNVertexContext.clone()
process.trackGNNLeptonTrackLink = trackGNNLeptonTrackLink.clone()
process.trackGNNHiggsVertexContext = trackGNNHiggsVertexContext.clone()
process.trackGNNGenHiggsContext = trackGNNGenHiggsContext.clone()

# Reconstructed HZZ tables are optional and run on their own non-filtering path.
if options.enableHiggsContext:
    from PhysicsTools.SimpleVertexTable.higgs_context_cff import add_higgs_context
    process = add_higgs_context(
        process,
        isMC=options.isMC,
        signalMassMin=options.higgsSignalMassMin,
        signalMassMax=options.higgsSignalMassMax,
    )

# UParT owns a separate updateJetCollection task and output path. It does not
# alter the track graph, B0/D1 inference or seed producer configuration.
if options.enableUParTInference:
    from PhysicsTools.SimpleVertexTable.upart_inference_cff import add_upart_v1_inference
    process = add_upart_v1_inference(process)

# This is the established slimmedSecondaryVertices table with the same 2-sigma
# displacement selection and source-daughter mappings used by the earlier
# validation workflow. CtxSV separately retains the complete source collection.
process.standardSVTable = svTable.clone(
    src=cms.InputTag("unpackedTracksAndVertices", "secondary"),
    pvSrc=cms.InputTag("unpackedTracksAndVertices"),
    filteredTrackIndex=cms.InputTag("filteredTracks", "filteredIndex"),
    sourceSecondaryVertices=cms.InputTag("slimmedSecondaryVertices"),
    unpackedTracks=cms.InputTag("unpackedTracksAndVertices"),
    packedTrackIndex=cms.InputTag("unpackedTracksAndVertices", "packedTrackIndex"),
    lostTrackIndex=cms.InputTag("unpackedTracksAndVertices", "lostTrackIndex"),
    dlenSigMin=cms.double(2.0),
)

if options.isMC:
    from PhysicsTools.SimpleVertexTable.genVertices import custom_GV_producer
    process = custom_GV_producer(process, collection="track")
    from PhysicsTools.SimpleVertexTable.sv_reco_cff import trackPairLabels
    process.trackPairLabels = trackPairLabels.clone()
    process.gvMatchTable.pvSrc = cms.InputTag("unpackedTracksAndVertices")
    process.gvMatchTable.secondaryVertices = cms.InputTag("unpackedTracksAndVertices", "secondary")
    process.gvMatchTable.sourceSecondaryVertices = cms.InputTag("slimmedSecondaryVertices")
    process.gvMatchTable.tracks = cms.InputTag("filteredTracks")
    process.gvMatchTable.dlenSigMin = cms.double(2.0)

modules = (
    process.unpackedTracksAndVertices
    * process.filteredTracks
    * process.trackVertexVars
    * process.trackPairFeatures
    * process.trackGNNSeederInference
    * process.trackGNNSeedProducer
    * process.trackGNNPFContext
    * process.trackGNNVertexContext
    * process.standardSVTable
)
if options.enableD1Inference:
    # D1 runs on the shared graph and frozen Seed rows before MC-only truth
    # producers are appended to this path.
    modules = modules * process.trackGNNSeederInferenceD1 * process.trackGNND1SeedScore
if options.isMC:
    modules = (
        process.customMergedGenParticles
        * modules
        * process.trackGenMatch
        * process.trackTable
        * process.genVertexTable
        * process.trackPairLabels
        * process.gvMatchTable
    )
else:
    modules = modules * process.trackTable
process.contextPath = cms.Path(modules)
if options.enableLeptonTrackLinks:
    # A separate path keeps the established graph/context path composition intact.
    # Product dependencies order this after CtxLepton and CtxChargedPF producers.
    process.leptonTrackLinkPath = cms.Path(process.trackGNNLeptonTrackLink)
if options.enableHiggsVertexContext:
    process.higgsVertexContextPath = cms.Path(process.trackGNNHiggsVertexContext)
if options.enableGenHiggsContext:
    process.genHiggsContextPath = cms.Path(process.trackGNNGenHiggsContext)

output_commands = [
    "drop *",
    "keep nanoaodFlatTable_trackTable_*_*",
    "keep nanoaodFlatTable_trackPairFeatures_*_*",
    "keep nanoaodFlatTable_trackGNNSeederInference_*_*",
    "keep nanoaodFlatTable_trackGNNSeedProducer_*_*",
    "keep nanoaodFlatTable_trackGNNPFContext_*_*",
    "keep nanoaodFlatTable_trackGNNVertexContext_*_*",
    "keep nanoaodFlatTable_standardSVTable_*_*",
]
if options.enableHiggsContext:
    output_commands.append("keep nanoaodFlatTable_higgsContextProducer_*_*")
if options.enableLeptonTrackLinks:
    output_commands.append("keep nanoaodFlatTable_trackGNNLeptonTrackLink_*_*")
if options.enableHiggsVertexContext:
    output_commands.append("keep nanoaodFlatTable_trackGNNHiggsVertexContext_*_*")
if options.enableGenHiggsContext:
    output_commands.append("keep nanoaodFlatTable_trackGNNGenHiggsContext_*_*")
if options.enableD1Inference:
    output_commands += [
        "keep nanoaodFlatTable_trackGNNSeederInferenceD1_*_*",
        "keep nanoaodFlatTable_trackGNND1SeedScore_*_*",
    ]
if options.enableUParTInference:
    output_commands += [
        "keep nanoaodFlatTable_upartJetTable_*_*",
        "keep nanoaodFlatTable_upartSourceJetTable_*_*",
    ]
if options.isMC:
    output_commands += [
        "keep nanoaodFlatTable_genVertexTable_*_*",
        "keep nanoaodFlatTable_trackPairLabels_track_*",
        "keep nanoaodFlatTable_trackPairLabels_trackPair_*",
        "keep nanoaodFlatTable_gvMatchTable_*_*",
    ]

process.nanoOut = cms.OutputModule(
    "NanoAODOutputModule",
    fileName=cms.untracked.string(options.outfile),
    outputCommands=cms.untracked.vstring(*output_commands),
)
process.end = cms.EndPath(process.nanoOut)
