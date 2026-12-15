import FWCore.ParameterSet.Config as cms

from RecoEgamma.ElectronIdentification.ElectronMVAValueMapProducer_cfi import electronMVAValueMapProducer
from RecoEgamma.ElectronIdentification.Identification.mvaElectronID_Summer18UL_ID_ISO_cff import (
    mvaEleID_Summer18UL_ID_ISO_producer_config,
)
from RecoEgamma.EgammaTools.calibratedEgammas_cff import calibratedPatElectrons as _calibratedPatElectrons


# Summer18 UL official HZZ MVA, keyed to slimmedElectrons. MVAValueMapProducer
# writes both RawValues and Values. Values = 2/(1+exp(-2*raw))-1 = tanh(raw).
ctxElectronMVAValueMapProducer = electronMVAValueMapProducer.clone(
    src=cms.InputTag("slimmedElectrons"),
    mvaConfigurations=cms.VPSet(mvaEleID_Summer18UL_ID_ISO_producer_config),
)

# The Run 2 UL electron energy calibration used by NanoAOD for 2018. Produce a
# calibrated PAT collection in source row order while retaining slimmedElectron
# identities by original key.
ctxCalibratedElectrons = _calibratedPatElectrons.clone(
    src=cms.InputTag("slimmedElectrons"),
    produceCalibratedObjs=cms.bool(True),
    correctionFile=cms.string(
        "EgammaAnalysis/ElectronTools/data/ScalesSmearings/Run2018_29Sep2020_RunFineEtaR9Gain"
    ),
)

higgsContextProducer = cms.EDProducer(
    "HiggsContextProducer",
    electrons=cms.InputTag("slimmedElectrons"),
    correctedElectrons=cms.InputTag("ctxCalibratedElectrons"),
    muons=cms.InputTag("slimmedMuons"),
    packedPFCandidates=cms.InputTag("packedPFCandidates"),
    primaryVertices=cms.InputTag("offlineSlimmedPrimaryVertices"),
    electronMvaRaw=cms.InputTag(
        "ctxElectronMVAValueMapProducer",
        "ElectronMVAEstimatorRun2Summer18ULIdIsoRawValues",
    ),
    electronMvaCategory=cms.InputTag(
        "ctxElectronMVAValueMapProducer",
        "ElectronMVAEstimatorRun2Summer18ULIdIsoCategories",
    ),
    isMC=cms.bool(True),
    signalMassMin=cms.double(105.0),
    signalMassMax=cms.double(140.0),
    rochesterFile=cms.FileInPath(
        "PhysicsTools/SimpleVertexTable/data/RoccoR2018UL.txt"
    ),
)


def add_higgs_context(process, isMC=True, signalMassMin=105.0, signalMassMax=140.0):
    """Add the independent HZZ context path; it never filters events."""
    process.ctxElectronMVAValueMapProducer = ctxElectronMVAValueMapProducer
    process.ctxCalibratedElectrons = ctxCalibratedElectrons
    process.higgsContextProducer = higgsContextProducer.clone(
        isMC=cms.bool(isMC),
        signalMassMin=cms.double(signalMassMin),
        signalMassMax=cms.double(signalMassMax),
    )
    process.higgsContextPath = cms.Path(
        process.ctxElectronMVAValueMapProducer
        * process.ctxCalibratedElectrons
        * process.higgsContextProducer
    )
    return process
