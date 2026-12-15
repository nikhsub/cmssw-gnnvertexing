#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <random>
#include <string>
#include <tuple>
#include <vector>

#include "DataFormats/Common/interface/Handle.h"
#include "DataFormats/Common/interface/ValueMap.h"
#include "DataFormats/Math/interface/deltaR.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "DataFormats/PatCandidates/interface/Electron.h"
#include "DataFormats/PatCandidates/interface/GenericParticle.h"
#include "DataFormats/PatCandidates/interface/Muon.h"
#include "DataFormats/PatCandidates/interface/PackedCandidate.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/VertexReco/interface/Vertex.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/global/EDProducer.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "FWCore/Utilities/interface/FileInPath.h"
#include "RecoVertex/VertexPrimitives/interface/TransientVertex.h"
#include "TrackingTools/IPTools/interface/IPTools.h"
#include "TrackingTools/Records/interface/TransientTrackRecord.h"
#include "TrackingTools/TransientTrack/interface/TransientTrack.h"
#include "TrackingTools/TransientTrack/interface/TransientTrackBuilder.h"

#include "PhysicsTools/SimpleVertexTable/plugins/RoccoR.h"

namespace {
  constexpr float kMissing = -9999.f;
  constexpr double kZMass = 91.1876;
  constexpr std::array<double, 6> kMvaRawCuts{{1.49603193295,
                                               1.52414154008,
                                               1.77694249574,
                                               0.199463934736,
                                               0.076063564084,
                                               -0.572118857519}};

  struct Lepton {
    int sourceType = 0;  // 0 muon, 1 electron
    int sourceIndex = -1;
    unsigned int sourceProductId = 0;
    unsigned int sourceProcessIndex = 0, sourceProductIndex = 0;
    int pdgId = 0;
    int charge = 0;
    reco::Candidate::LorentzVector bare;
    reco::Candidate::LorentzVector dressed;
    double rawPt = 0., rawEta = kMissing, mvaEtaSC = kMissing;
    double dxy = kMissing, dz = kMissing, sip3d = kMissing;
    double isoCharged = kMissing, isoNeutral = kMissing, isoPhoton = kMissing, isoPU = kMissing;
    double isoRaw = kMissing, isoFsr = kMissing;
    double mvaRaw = kMissing, mvaScore = kMissing;
    int mvaCategory = -1;
    int fsrIndex = -1;
    double muonCorrectionFactor = 1.;
    int validP4 = 0, validDxy = 0, validDz = 0, validSIP = 0, validIsolation = 0;
    int validMVA = 0, correctionApplied = 0, passFSRAssociation = 0;
    int isPFMuon = 0, isGlobalMuon = 0, isTrackerMuon = 0, matchedStations = 0, highPtId = 0;
    int passKinematic = 0, passImpact = 0, passId = 0, passIsolation = 0, passFull = 0;
  };

  struct FSR {
    int packedIndex = -1;
    int leptonIndex = -1;
    int leptonType = -1;
    float relIso = kMissing;
    float dr = kMissing;
    float drEt2 = kMissing;
    int selected = 0;
    reco::Candidate::LorentzVector p4;
  };

  struct ZCand {
    int l1 = -1, l2 = -1;
    reco::Candidate::LorentzVector bare, dressed;
  };

  struct HCand {
    int z1 = -1, z2 = -1;
    reco::Candidate::LorentzVector bare, dressed;
    int passPt = 0, passDR = 0, passQCD = 0, passSmart = 0, selected = 0;
  };

  reco::Candidate::LorentzVector dress(const reco::Candidate::LorentzVector& p4,
                                       const reco::Candidate::LorentzVector* photon) {
    return photon ? p4 + *photon : p4;
  }

  void addP4(nanoaod::FlatTable& table,
             const std::string& prefix,
             const std::vector<reco::Candidate::LorentzVector>& p4,
             const std::string& doc) {
    std::vector<float> px, py, pz, energy, mass;
    px.reserve(p4.size()); py.reserve(p4.size()); pz.reserve(p4.size()); energy.reserve(p4.size()); mass.reserve(p4.size());
    for (const auto& v : p4) {
      px.push_back(v.px()); py.push_back(v.py()); pz.push_back(v.pz()); energy.push_back(v.energy()); mass.push_back(v.mass());
    }
    table.addColumn<float>(prefix + "Px", px, doc + " x momentum [GeV]");
    table.addColumn<float>(prefix + "Py", py, doc + " y momentum [GeV]");
    table.addColumn<float>(prefix + "Pz", pz, doc + " z momentum [GeV]");
    table.addColumn<float>(prefix + "Energy", energy, doc + " energy [GeV]");
    table.addColumn<float>(prefix + "Mass", mass, doc + " invariant mass [GeV]");
  }

  bool validP4(const reco::Candidate::LorentzVector& p4) {
    return std::isfinite(p4.px()) && std::isfinite(p4.py()) && std::isfinite(p4.pz()) && std::isfinite(p4.energy()) &&
           std::isfinite(p4.mass()) && p4.energy() > 0.;
  }
}

class HiggsContextProducer : public edm::global::EDProducer<> {
public:
  explicit HiggsContextProducer(const edm::ParameterSet& cfg)
      : electronsToken_(consumes<pat::ElectronCollection>(cfg.getParameter<edm::InputTag>("electrons"))),
        correctedElectronsToken_(consumes<pat::ElectronCollection>(cfg.getParameter<edm::InputTag>("correctedElectrons"))),
        muonsToken_(consumes<pat::MuonCollection>(cfg.getParameter<edm::InputTag>("muons"))),
        packedToken_(consumes<pat::PackedCandidateCollection>(cfg.getParameter<edm::InputTag>("packedPFCandidates"))),
        verticesToken_(consumes<reco::VertexCollection>(cfg.getParameter<edm::InputTag>("primaryVertices"))),
        mvaRawToken_(consumes<edm::ValueMap<float>>(cfg.getParameter<edm::InputTag>("electronMvaRaw"))),
        mvaCategoryToken_(consumes<edm::ValueMap<int>>(cfg.getParameter<edm::InputTag>("electronMvaCategory"))),
        ttBuilderToken_(esConsumes<TransientTrackBuilder, TransientTrackRecord>(edm::ESInputTag("", "TransientTrackBuilder"))),
        isMC_(cfg.getParameter<bool>("isMC")),
        signalMassMin_(cfg.getParameter<double>("signalMassMin")),
        signalMassMax_(cfg.getParameter<double>("signalMassMax")),
        roccor_(cfg.getParameter<edm::FileInPath>("rochesterFile").fullPath()) {
    if (!std::isfinite(signalMassMin_) || !std::isfinite(signalMassMax_) || signalMassMin_ > signalMassMax_)
      throw cms::Exception("Configuration") << "Higgs signal window must have finite, ordered inclusive bounds";
    produces<nanoaod::FlatTable>("CtxLepton");
    produces<nanoaod::FlatTable>("CtxFSRPhoton");
    produces<nanoaod::FlatTable>("CtxZ");
    produces<nanoaod::FlatTable>("CtxHiggs");
    produces<nanoaod::FlatTable>("CtxHiggsSummary");
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription d;
    d.add<edm::InputTag>("electrons", edm::InputTag("slimmedElectrons"));
    d.add<edm::InputTag>("correctedElectrons", edm::InputTag("ctxCalibratedElectrons"));
    d.add<edm::InputTag>("muons", edm::InputTag("slimmedMuons"));
    d.add<edm::InputTag>("packedPFCandidates", edm::InputTag("packedPFCandidates"));
    d.add<edm::InputTag>("primaryVertices", edm::InputTag("offlineSlimmedPrimaryVertices"));
    d.add<edm::InputTag>("electronMvaRaw", edm::InputTag("ctxElectronMVAValueMapProducer", "ElectronMVAEstimatorRun2Summer18ULIdIsoRawValues"));
    d.add<edm::InputTag>("electronMvaCategory", edm::InputTag("ctxElectronMVAValueMapProducer", "ElectronMVAEstimatorRun2Summer18ULIdIsoCategories"));
    d.add<bool>("isMC", true);
    d.add<double>("signalMassMin", 105.);
    d.add<double>("signalMassMax", 140.);
    d.add<edm::FileInPath>("rochesterFile", edm::FileInPath("PhysicsTools/SimpleVertexTable/data/RoccoR2018UL.txt"));
    descriptions.add("higgsContextProducer", d);
  }

  void produce(edm::StreamID, edm::Event& event, const edm::EventSetup& setup) const override {
    const auto electrons = event.getHandle(electronsToken_);
    const auto correctedElectrons = event.getHandle(correctedElectronsToken_);
    const auto muons = event.getHandle(muonsToken_);
    const auto packed = event.getHandle(packedToken_);
    const auto vertices = event.getHandle(verticesToken_);
    const auto mvaRaw = event.getHandle(mvaRawToken_);
    const auto mvaCategory = event.getHandle(mvaCategoryToken_);

    const bool electronRowAlignmentValid = electrons.isValid() && correctedElectrons.isValid() &&
                                           electrons->size() == correctedElectrons->size();
    const bool electronMvaInputsValid = mvaRaw.isValid() && mvaCategory.isValid();
    const bool electronInputs = electronRowAlignmentValid && electronMvaInputsValid;
    const bool muonInputs = muons.isValid();
    const bool photonInputs = packed.isValid();
    const bool pvValid = vertices.isValid() && !vertices->empty() && !vertices->front().isFake() &&
                         std::isfinite(vertices->front().x()) && std::isfinite(vertices->front().y()) && std::isfinite(vertices->front().z());
    const reco::Vertex* pv = pvValid ? &vertices->front() : nullptr;
    const auto& ttBuilder = setup.getData(ttBuilderToken_);

    std::vector<Lepton> leptons;
    if (muonInputs) {
      for (std::size_t i = 0; i < muons->size(); ++i) {
        const auto& mu = (*muons)[i];
        Lepton l;
        l.sourceType = 0; l.sourceIndex = i; l.sourceProductId = muons.id().id();
        l.sourceProcessIndex = muons.id().processIndex(); l.sourceProductIndex = muons.id().productIndex();
        l.pdgId = mu.pdgId(); l.charge = mu.charge(); l.rawPt = mu.pt(); l.rawEta = mu.eta();
        l.isPFMuon = mu.isPFMuon(); l.isGlobalMuon = mu.isGlobalMuon(); l.isTrackerMuon = mu.isTrackerMuon();
        l.matchedStations = mu.numberOfMatchedStations();
        const auto* trk = mu.muonBestTrack().isNonnull() && mu.muonBestTrack().isAvailable() ? mu.muonBestTrack().get() : nullptr;
        if (trk && pv) {
          l.dxy = trk->dxy(pv->position()); l.validDxy = std::isfinite(l.dxy);
          l.dz = trk->dz(pv->position()); l.validDz = std::isfinite(l.dz);
          const auto ip = IPTools::absoluteImpactParameter3D(ttBuilder.build(mu.muonBestTrack()), *pv);
          if (ip.first && std::isfinite(ip.second.value()) && std::isfinite(ip.second.error()) && ip.second.error() > 0.) {
            l.sip3d = std::abs(ip.second.value() / ip.second.error());
            l.validSIP = std::isfinite(l.sip3d);
          }
        }
        l.bare = correctedMuonP4(mu, event, i, l.muonCorrectionFactor, l.correctionApplied);
        l.validP4 = validP4(l.bare);
        const auto iso = mu.pfIsolationR03();
        l.isoCharged = iso.sumChargedHadronPt; l.isoNeutral = iso.sumNeutralHadronEt;
        l.isoPhoton = iso.sumPhotonEt; l.isoPU = iso.sumPUPt;
        l.validIsolation = std::isfinite(l.isoCharged) && std::isfinite(l.isoNeutral) && std::isfinite(l.isoPhoton) && std::isfinite(l.isoPU) && l.validP4 && l.bare.pt() > 0.;
        if (l.validIsolation)
          l.isoRaw = (l.isoCharged + std::max(0., l.isoNeutral + l.isoPhoton - 0.5 * l.isoPU)) / l.bare.pt();
        l.dressed = l.bare;
        l.passKinematic = l.validP4 && l.bare.pt() > 5. && std::abs(l.bare.eta()) < 2.4;
        l.passImpact = l.validDxy && l.validDz && l.validSIP && std::abs(l.dxy) < 0.5 && std::abs(l.dz) < 1. && l.sip3d < 4.;
        const bool highPt = l.bare.pt() > 200. &&
                            (mu.passed(reco::Muon::CutBasedIdGlobalHighPt) || mu.passed(reco::Muon::CutBasedIdTrkHighPt));
        l.highPtId = highPt;
        l.passId = (l.isPFMuon || highPt) && (l.isGlobalMuon || (l.isTrackerMuon && l.matchedStations > 0));
        l.passFSRAssociation = l.passKinematic && l.passImpact &&
                               (l.isGlobalMuon || (l.isTrackerMuon && l.matchedStations > 0));
        leptons.push_back(l);
      }
    }
    if (electronRowAlignmentValid) {
      for (std::size_t i = 0; i < electrons->size(); ++i) {
        const auto& el = (*electrons)[i];
        const auto& cel = (*correctedElectrons)[i];
        Lepton l;
        l.sourceType = 1; l.sourceIndex = i; l.sourceProductId = electrons.id().id();
        l.sourceProcessIndex = electrons.id().processIndex(); l.sourceProductIndex = electrons.id().productIndex();
        l.pdgId = el.pdgId(); l.charge = el.charge(); l.rawPt = el.pt(); l.rawEta = el.eta();
        if (el.superCluster().isNonnull()) l.mvaEtaSC = el.superCluster()->eta();
        l.bare = cel.p4(); l.dressed = l.bare;
        l.validP4 = validP4(l.bare); l.correctionApplied = l.validP4;
        const auto track = el.gsfTrack();
        if (track.isNonnull() && track.isAvailable() && pv) {
          l.dxy = track->dxy(pv->position()); l.validDxy = std::isfinite(l.dxy);
          l.dz = track->dz(pv->position()); l.validDz = std::isfinite(l.dz);
          const auto ip = IPTools::absoluteImpactParameter3D(ttBuilder.build(track), *pv);
          if (ip.first && std::isfinite(ip.second.value()) && std::isfinite(ip.second.error()) && ip.second.error() > 0.) {
            l.sip3d = std::abs(ip.second.value() / ip.second.error());
            l.validSIP = std::isfinite(l.sip3d);
          }
        }
        const auto iso = el.pfIsolationVariables();
        l.isoCharged = iso.sumChargedHadronPt; l.isoNeutral = iso.sumNeutralHadronEt;
        l.isoPhoton = iso.sumPhotonEt; l.isoPU = iso.sumPUPt;
        l.validIsolation = std::isfinite(l.isoCharged) && std::isfinite(l.isoNeutral) && std::isfinite(l.isoPhoton) && std::isfinite(l.isoPU) && l.validP4 && l.bare.pt() > 0.;
        if (l.validIsolation)
          l.isoRaw = (l.isoCharged + std::max(0., l.isoNeutral + l.isoPhoton - 0.5 * l.isoPU)) / l.bare.pt();
        if (electronMvaInputsValid) {
          const edm::Ptr<pat::Electron> ptr(electrons, i);
          l.mvaRaw = (*mvaRaw)[ptr];
          l.mvaCategory = (*mvaCategory)[ptr];
        }
        l.validMVA = electronMvaInputsValid && l.mvaCategory >= 0 && l.mvaCategory < 6 && std::isfinite(l.mvaRaw) && std::isfinite(l.mvaEtaSC);
        if (l.validMVA) l.mvaScore = std::tanh(l.mvaRaw);
        l.passKinematic = l.validP4 && l.bare.pt() > 7. && std::abs(l.bare.eta()) < 2.5;
        l.passImpact = l.validDxy && l.validDz && l.validSIP && std::abs(l.dxy) < 0.5 && std::abs(l.dz) < 1. && l.sip3d < 4.;
        l.passId = l.validMVA && l.mvaRaw > kMvaRawCuts[l.mvaCategory];
        l.passFSRAssociation = l.passKinematic && l.passImpact;
        leptons.push_back(l);
      }
    }

    std::vector<FSR> fsr;
    if (photonInputs && pv) buildFSR(packed, electrons.isValid() ? &*electrons : nullptr, leptons, fsr);
    for (std::size_t i = 0; i < fsr.size(); ++i) {
      auto& l = leptons[fsr[i].leptonIndex];
      if (l.fsrIndex < 0 || fsr[i].drEt2 < fsr[l.fsrIndex].drEt2) {
        if (l.fsrIndex >= 0) fsr[l.fsrIndex].selected = 0;
        l.fsrIndex = i;
        fsr[i].selected = 1;
        l.dressed = l.bare + fsr[i].p4;
      }
    }
    for (auto& l : leptons) {
      if (l.validIsolation) {
        double fsrPtInCone = 0.;
        for (const auto& f : fsr) {
          if (!f.selected) continue;
          const double dr = reco::deltaR(l.bare.eta(), l.bare.phi(), f.p4.eta(), f.p4.phi());
          if (dr > 0.01 && dr < 0.3)
            fsrPtInCone += f.p4.pt();
        }
        // Subtract all selected photons from pfRelIso03_all, then floor at zero.
        l.isoFsr = std::max(0., l.isoRaw - fsrPtInCone / l.bare.pt());
      }
      if (l.sourceType == 0) {
        l.passIsolation = l.validIsolation && std::isfinite(l.isoFsr) && l.isoFsr >= 0. && l.isoFsr < 0.35;
        l.passFull = l.passKinematic && l.passImpact && l.passId && l.passIsolation;
      } else {
        // Isolation enters the Summer18UL HZZ MVA; no second cut is applied.
        l.passIsolation = 1;  // The electron HZZ MVA is the isolation selection.
        l.passFull = l.passKinematic && l.passImpact && l.passId && l.passIsolation;
      }
    }

    std::vector<ZCand> zs;
    for (std::size_t i = 0; i < leptons.size(); ++i) {
      const auto& a = leptons[i];
      if (!a.passFull) continue;
      for (std::size_t j = i + 1; j < leptons.size(); ++j) {
        const auto& b = leptons[j];
        if (!b.passFull || a.pdgId != -b.pdgId) continue;
        const auto dressed = a.dressed + b.dressed;
        if (dressed.mass() <= 12. || dressed.mass() >= 120.) continue;
        const bool swap = a.pdgId > 0;  // CJLST places the positive-charge daughter first.
        zs.push_back({swap ? static_cast<int>(j) : static_cast<int>(i),
                      swap ? static_cast<int>(i) : static_cast<int>(j),
                      a.bare + b.bare, dressed});
      }
    }

    std::vector<HCand> hs;
    for (std::size_t i = 0; i < zs.size(); ++i) {
      for (std::size_t j = i + 1; j < zs.size(); ++j) {
        const auto& za = zs[i]; const auto& zb = zs[j];
        if (za.l1 == zb.l1 || za.l1 == zb.l2 || za.l2 == zb.l1 || za.l2 == zb.l2) continue;
        int z1 = i, z2 = j;
        const double da = std::abs(za.dressed.mass() - kZMass);
        const double db = std::abs(zb.dressed.mass() - kZMass);
        // CJLST changes the enumerated order only when the second pair is closer.
        if (db < da) std::swap(z1, z2);
        const auto& z1c = zs[z1]; const auto& z2c = zs[z2];
        if (z1c.dressed.mass() <= 40. || z1c.dressed.mass() >= 120.) continue;

        const std::array<int, 4> li{{z1c.l1, z1c.l2, z2c.l1, z2c.l2}};
        HCand h; h.z1 = z1; h.z2 = z2;
        h.bare = z1c.bare + z2c.bare; h.dressed = z1c.dressed + z2c.dressed;
        std::array<double, 4> pts{};
        for (int k = 0; k < 4; ++k) pts[k] = leptons[li[k]].bare.pt();
        std::sort(pts.begin(), pts.end());
        h.passPt = pts[3] > 20. && pts[2] > 10.;

        h.passDR = 1; h.passQCD = 1;
        for (int a = 0; a < 4; ++a) {
          for (int b = a + 1; b < 4; ++b) {
            const auto& la = leptons[li[a]]; const auto& lb = leptons[li[b]];
            if (reco::deltaR(la.bare.eta(), la.bare.phi(), lb.bare.eta(), lb.bare.phi()) <= 0.02) h.passDR = 0;
            if (la.charge * lb.charge < 0 && (la.bare + lb.bare).mass() <= 4.) h.passQCD = 0;
          }
        }

        h.passSmart = 1;
        bool fourSameFlavor = true;
        for (int k = 1; k < 4; ++k) fourSameFlavor &= std::abs(leptons[li[k]].pdgId) == std::abs(leptons[li[0]].pdgId);
        if (fourSameFlavor) {
          int alt1a = li[0], alt1b = li[3], alt2a = li[1], alt2b = li[2];
          if (leptons[li[0]].pdgId == -leptons[li[2]].pdgId) {
            alt1a = li[0]; alt1b = li[2]; alt2a = li[1]; alt2b = li[3];
          }
          const double alt1 = (leptons[alt1a].dressed + leptons[alt1b].dressed).mass();
          const double alt2 = (leptons[alt2a].dressed + leptons[alt2b].dressed).mass();
          const bool alt1First = std::abs(alt1 - kZMass) < std::abs(alt2 - kZMass);
          const double mZa = alt1First ? alt1 : alt2;
          const double mZb = alt1First ? alt2 : alt1;
          h.passSmart = !(std::abs(mZa - kZMass) < std::abs(z1c.dressed.mass() - kZMass) && mZb < 12.);
        }
        h.selected = h.passPt && h.passDR && h.passQCD && h.passSmart;
        hs.push_back(h);
      }
    }

    const auto best = chooseBest(hs, zs, leptons);
    putLeptonTable(event, leptons);
    putFsrTable(event, fsr);
    putZTable(event, zs);
    putHiggsTables(event, hs, zs, best, electronInputs, electronRowAlignmentValid, electronMvaInputsValid,
                   muonInputs, photonInputs, pvValid,
                   leptons.size(), fsr.size(), std::count_if(leptons.begin(), leptons.end(), [](const Lepton& x) { return x.passFull; }),
                   electrons.isValid() ? electrons->size() : 0,
                   muons.isValid() ? muons->size() : 0,
                   packed.isValid() ? packed->size() : 0);
  }

private:
  const edm::EDGetTokenT<pat::ElectronCollection> electronsToken_;
  const edm::EDGetTokenT<pat::ElectronCollection> correctedElectronsToken_;
  const edm::EDGetTokenT<pat::MuonCollection> muonsToken_;
  const edm::EDGetTokenT<pat::PackedCandidateCollection> packedToken_;
  const edm::EDGetTokenT<reco::VertexCollection> verticesToken_;
  const edm::EDGetTokenT<edm::ValueMap<float>> mvaRawToken_;
  const edm::EDGetTokenT<edm::ValueMap<int>> mvaCategoryToken_;
  const edm::ESGetToken<TransientTrackBuilder, TransientTrackRecord> ttBuilderToken_;
  const bool isMC_;
  const double signalMassMin_, signalMassMax_;
  const RoccoR roccor_;

  reco::Candidate::LorentzVector correctedMuonP4(const pat::Muon& mu,
                                                  const edm::Event& event,
                                                  std::size_t idx,
                                                  double& correctionFactor,
                                                  int& correctionValid) const {
    const double pt = mu.pt();
    correctionFactor = 1.; correctionValid = 0;
    const auto track = mu.track();
    if (track.isNonnull()) {
      const int nLayers = track->hitPattern().trackerLayersWithMeasurement();
      if (isMC_ && nLayers > 5) {
        const auto gen = mu.genParticle();
        if (gen) {
          correctionFactor = roccor_.kSpreadMC(mu.charge(), pt, mu.eta(), mu.phi(), gen->pt());
        } else {
          // A stable event/key seed makes the Rochester smearing reproducible across streams.
          std::uint64_t seed = event.id().event() ^ (static_cast<std::uint64_t>(event.id().run()) << 32) ^
                               (static_cast<std::uint64_t>(event.luminosityBlock()) << 16) ^ idx;
          seed ^= seed >> 30; seed *= 0xbf58476d1ce4e5b9ULL; seed ^= seed >> 27; seed *= 0x94d049bb133111ebULL; seed ^= seed >> 31;
          const double u = (static_cast<double>(seed & 0xFFFFFFFFULL) + 0.5) / 4294967296.0;
          correctionFactor = roccor_.kSmearMC(mu.charge(), pt, mu.eta(), mu.phi(), nLayers, u);
        }
        correctionValid = std::isfinite(correctionFactor) && correctionFactor > 0.;
      } else if (!isMC_ && nLayers > 5 && pt > 2. && std::abs(mu.eta()) < 2.4) {
        correctionFactor = roccor_.kScaleDT(mu.charge(), pt, mu.eta(), mu.phi());
        correctionValid = std::isfinite(correctionFactor) && correctionFactor > 0.;
      }
    }
    if (!correctionValid) correctionFactor = 1.;
    const double px = mu.px() * correctionFactor, py = mu.py() * correctionFactor, pz = mu.pz() * correctionFactor;
    const double mass = mu.mass();
    const double energy = std::sqrt(px * px + py * py + pz * pz + mass * mass);
    return reco::Candidate::LorentzVector(px, py, pz, energy);
  }

  static bool electronFootprint(const pat::PackedCandidateRef& ref, const pat::ElectronCollection* electrons) {
    if (!electrons) return false;
    for (const auto& el : *electrons) {
      for (const auto& cand : el.associatedPackedPFCandidates())
        if (cand.isAvailable()) {
          if (cand.id() != ref.id())
            throw cms::Exception("Configuration")
                << "Electron associatedPackedPFCandidates ProductID does not match packedPFCandidates";
          if (cand.key() == ref.key()) return true;
        }
    }
    return false;
  }

  static double photonIsolation(const pat::PackedCandidate& photon, const pat::PackedCandidateCollection& packed) {
    double sum = 0.;
    for (const auto& c : packed) {
      const double dr2 = reco::deltaR2(photon.eta(), photon.phi(), c.eta(), c.phi());
      if (dr2 > 0.09 || dr2 < 1.e-8) continue;
      if (c.charge() != 0 && std::abs(c.pdgId()) == 211 && c.pt() > 0.2 && dr2 > 1.e-8) sum += c.pt();
      else if (c.charge() == 0 && (std::abs(c.pdgId()) == 22 || std::abs(c.pdgId()) == 130) && c.pt() > 0.5 && dr2 > 1.e-4) sum += c.pt();
    }
    return sum / std::max(photon.pt(), 1.e-6);
  }

  static void buildFSR(const edm::Handle<pat::PackedCandidateCollection>& packedHandle,
                       const pat::ElectronCollection* sourceElectrons,
                       std::vector<Lepton>& leptons,
                       std::vector<FSR>& output) {
    const auto& packed = *packedHandle;
    for (std::size_t ip = 0; ip < packed.size(); ++ip) {
      const auto& p = packed[ip];
      if (std::abs(p.pdgId()) != 22 || p.pt() < 2. || std::abs(p.eta()) > 2.4) continue;
      const double iso = photonIsolation(p, packed);
      if (iso > 1.8) continue;
      const pat::PackedCandidateRef pref(packedHandle, ip);
      if (electronFootprint(pref, sourceElectrons)) continue;
      double minDR = 0.5;
      int closest = -1;
      double closestDR = -1.;
      for (std::size_t il = 0; il < leptons.size(); ++il) {
        auto& l = leptons[il];
        if (!l.passFSRAssociation) continue;
        if ((l.sourceType == 0 && (l.bare.pt() < 5. || std::abs(l.bare.eta()) > 2.4)) ||
            (l.sourceType == 1 && (l.bare.pt() < 7. || std::abs(l.bare.eta()) > 2.5))) continue;
        const double dr = reco::deltaR(l.bare.eta(), l.bare.phi(), p.eta(), p.phi());
        if (dr < minDR && dr > 0.001 && dr / p.pt() / p.pt() < 0.012) {
          minDR = dr; closest = il; closestDR = dr;
        }
      }
      if (closest < 0) continue;
      const double drEt2 = closestDR / p.pt() / p.pt();
      FSR f; f.packedIndex = ip; f.leptonIndex = closest; f.leptonType = leptons[closest].sourceType;
      f.relIso = iso; f.dr = closestDR; f.drEt2 = drEt2; f.p4 = p.p4();
      output.push_back(f);
    }
  }

  static int chooseBest(const std::vector<HCand>& hs, const std::vector<ZCand>& zs, const std::vector<Lepton>& leptons) {
    int best = -1;
    for (std::size_t i = 0; i < hs.size(); ++i) {
      if (!hs[i].selected) continue;
      if (best < 0) { best = i; continue; }
      const auto& a = hs[i]; const auto& b = hs[best];
      const auto& az1 = zs[a.z1]; const auto& bz1 = zs[b.z1];
      const double ma = az1.dressed.mass(), mb = bz1.dressed.mass();
      const double da = std::abs(ma - kZMass), db = std::abs(mb - kZMass);
      const auto sameZ1 = (az1.l1 == bz1.l1 && az1.l2 == bz1.l2);
      if (sameZ1) {
        const auto& az2 = zs[a.z2]; const auto& bz2 = zs[b.z2];
        // CJLST arbitration uses the corrected bare daughter pT sum for Z2.
        const double apt = leptons[az2.l1].bare.pt() + leptons[az2.l2].bare.pt();
        const double bpt = leptons[bz2.l1].bare.pt() + leptons[bz2.l2].bare.pt();
        if (apt > bpt) { best = i; continue; }
        if (apt < bpt) continue;
      } else {
        if (da < db) { best = i; continue; }
        if (da > db) continue;
      }
      const auto key = [&](const HCand& h) {
        std::array<std::pair<int, int>, 4> k{{
            {leptons[zs[h.z1].l1].sourceType, leptons[zs[h.z1].l1].sourceIndex},
            {leptons[zs[h.z1].l2].sourceType, leptons[zs[h.z1].l2].sourceIndex},
            {leptons[zs[h.z2].l1].sourceType, leptons[zs[h.z2].l1].sourceIndex},
            {leptons[zs[h.z2].l2].sourceType, leptons[zs[h.z2].l2].sourceIndex}}};
        std::sort(k.begin(), k.end()); return k;
      };
      if (key(a) < key(b)) best = i;
    }
    return best;
  }

  void putLeptonTable(edm::Event& event, const std::vector<Lepton>& l) const {
    auto t = std::make_unique<nanoaod::FlatTable>(l.size(), "CtxLepton", false, false);
    std::vector<int> sourceType, sourceIdx, sourceProductId, sourceProcessIndex, sourceProductIndex, pdgId, charge;
    std::vector<int> passKinematic, passImpact, passId, passIsolation, passFull, passFSR, category, fsrIdx;
    std::vector<int> validP4Col, validDxy, validDz, validSIP, validIso, validMVA, correctionValid;
    std::vector<int> isPF, isGlobal, isTracker, nStations, highPtId;
    std::vector<float> dxy, dz, sip, isoRaw, isoFsr, isoCharged, isoNeutral, isoPhoton, isoPU, mvaRaw, mvaScore, rawPt, rawEta, mvaEtaSC, correctionFactor;
    std::vector<reco::Candidate::LorentzVector> bare, dressed;
    for (const auto& x : l) {
      sourceType.push_back(x.sourceType); sourceIdx.push_back(x.sourceIndex); sourceProductId.push_back(x.sourceProductId);
      sourceProcessIndex.push_back(x.sourceProcessIndex); sourceProductIndex.push_back(x.sourceProductIndex);
      pdgId.push_back(x.pdgId); charge.push_back(x.charge); passKinematic.push_back(x.passKinematic); passImpact.push_back(x.passImpact);
      passId.push_back(x.passId); passIsolation.push_back(x.passIsolation); passFull.push_back(x.passFull);
      passFSR.push_back(x.passFSRAssociation); category.push_back(x.mvaCategory);
      validP4Col.push_back(x.validP4); validDxy.push_back(x.validDxy); validDz.push_back(x.validDz); validSIP.push_back(x.validSIP);
      validIso.push_back(x.validIsolation); validMVA.push_back(x.validMVA); correctionValid.push_back(x.correctionApplied);
      isPF.push_back(x.isPFMuon); isGlobal.push_back(x.isGlobalMuon); isTracker.push_back(x.isTrackerMuon);
      nStations.push_back(x.matchedStations); highPtId.push_back(x.highPtId);
      fsrIdx.push_back(x.fsrIndex); dxy.push_back(x.dxy); dz.push_back(x.dz); sip.push_back(x.sip3d);
      isoRaw.push_back(x.isoRaw); isoFsr.push_back(x.isoFsr); isoCharged.push_back(x.isoCharged); isoNeutral.push_back(x.isoNeutral);
      isoPhoton.push_back(x.isoPhoton); isoPU.push_back(x.isoPU); mvaRaw.push_back(x.mvaRaw); mvaScore.push_back(x.mvaScore);
      rawPt.push_back(x.rawPt); rawEta.push_back(x.rawEta); mvaEtaSC.push_back(x.mvaEtaSC); correctionFactor.push_back(x.muonCorrectionFactor);
      bare.push_back(x.bare); dressed.push_back(x.dressed);
    }
    t->addColumn<int>("sourceType", sourceType, "0=slimmedMuons, 1=slimmedElectrons");
    t->addColumn<int>("sourceIdx", sourceIdx, "Original key in the source lepton collection");
    t->addColumn<int>("sourceProductId", sourceProductId, "Original edm ProductID numeric value for same-event exact association");
    t->addColumn<int>("sourceProcessIndex", sourceProcessIndex, "Original edm ProductID processIndex");
    t->addColumn<int>("sourceProductIndex", sourceProductIndex, "Original edm ProductID productIndex");
    t->addColumn<int>("pdgId", pdgId, "PDG ID"); t->addColumn<int>("charge", charge, "Electric charge");
    t->addColumn<int>("passKinematic", passKinematic, "Pass baseline pt and eta"); t->addColumn<int>("passImpact", passImpact, "Pass dxy, dz, SIP3D");
    t->addColumn<int>("passId", passId, "Pass muon ID or 2018 UL HZZ electron MVA ID");
    t->addColumn<int>("passIsolation", passIsolation, "Pass isolation (electron HZZ MVA isolation is included in passId)");
    t->addColumn<int>("passFull", passFull, "Pass complete CJLST signal lepton selection");
    t->addColumn<int>("passFSRAssociation", passFSR, "Pass relaxed lepton selection used to re-associate FSR");
    t->addColumn<int>("validP4", validP4Col, "Bare momentum components are finite and have positive energy");
    t->addColumn<int>("validDxy", validDxy, "dxy was calculated and is finite");
    t->addColumn<int>("validDz", validDz, "dz was calculated and is finite");
    t->addColumn<int>("validSIP3D", validSIP, "SIP3D was calculated with finite value and positive finite uncertainty");
    t->addColumn<int>("validIsolation", validIso, "All PF isolation components are finite and pT is positive");
    t->addColumn<int>("validMVA", validMVA, "Electron MVA category and response are available and finite");
    t->addColumn<int>("momentumCorrectionValid", correctionValid, "Muon Rochester or electron calibration was applied with valid inputs");
    t->addColumn<float>("momentumCorrectionFactor", correctionFactor, "Muon Rochester scale factor; 1 for electrons or unapplied corrections");
    t->addColumn<int>("isPFMuon", isPF, "Input pat::Muon PF flag");
    t->addColumn<int>("isGlobalMuon", isGlobal, "Input pat::Muon global flag");
    t->addColumn<int>("isTrackerMuon", isTracker, "Input pat::Muon tracker flag");
    t->addColumn<int>("matchedStations", nStations, "Input muon matched stations");
    t->addColumn<int>("highPtId", highPtId, "Pass high-pT global or tracker ID above 200 GeV");
    t->addColumn<float>("rawPt", rawPt, "Source MiniAOD pt before momentum correction [GeV]");
    t->addColumn<float>("rawEta", rawEta, "Source MiniAOD eta before momentum correction");
    t->addColumn<float>("mvaEtaSC", mvaEtaSC, "Electron supercluster eta used for MVA category");
    t->addColumn<float>("dxy", dxy, "Signed dxy to first good PV [cm]"); t->addColumn<float>("dz", dz, "Signed dz to first good PV [cm]");
    t->addColumn<float>("sip3d", sip, "Absolute 3D impact parameter significance to first good PV");
    t->addColumn<float>("iso03", isoRaw, "PF relative isolation before FSR correction");
    t->addColumn<float>("iso03FsrCorr", isoFsr, "PF relative isolation after selected FSR subtraction");
    t->addColumn<float>("isoCharged", isoCharged, "R=0.3 charged PF isolation component [GeV]");
    t->addColumn<float>("isoNeutral", isoNeutral, "R=0.3 neutral hadron PF isolation component [GeV]");
    t->addColumn<float>("isoPhoton", isoPhoton, "R=0.3 photon PF isolation component [GeV]");
    t->addColumn<float>("isoPU", isoPU, "R=0.3 delta-beta pileup isolation component [GeV]");
    t->addColumn<int>("mvaCategory", category, "Official Summer18UL-ID-ISO category, -1 when unavailable");
    t->addColumn<float>("mvaRaw", mvaRaw, "Raw ElectronMVAEstimatorRun2Summer18ULIdIso response");
    t->addColumn<float>("mvaScore", mvaScore, "Normalized score tanh(mvaRaw), matching NanoAOD mvaHZZIso");
    t->addColumn<int>("fsrPhotonIdx", fsrIdx, "CtxFSRPhoton row, -1 when none");
    addP4(*t, "bare", bare, "Corrected bare lepton four-vector"); addP4(*t, "dressed", dressed, "FSR-dressed lepton four-vector");
    event.put(std::move(t), "CtxLepton");
  }

  void putFsrTable(edm::Event& event, const std::vector<FSR>& f) const {
    auto t = std::make_unique<nanoaod::FlatTable>(f.size(), "CtxFSRPhoton", false, false);
    std::vector<int> packedIdx, leptonIdx, leptonType, isSelected; std::vector<float> iso, dr, drEt2; std::vector<reco::Candidate::LorentzVector> p4;
    for (const auto& x : f) { packedIdx.push_back(x.packedIndex); leptonIdx.push_back(x.leptonIndex); leptonType.push_back(x.leptonType); isSelected.push_back(x.selected); iso.push_back(x.relIso); dr.push_back(x.dr); drEt2.push_back(x.drEt2); p4.push_back(x.p4); }
    t->addColumn<int>("packedCandidateIdx", packedIdx, "Exact key in packedPFCandidates");
    t->addColumn<int>("leptonIdx", leptonIdx, "CtxLepton row"); t->addColumn<int>("leptonType", leptonType, "Source type of associated lepton");
    t->addColumn<int>("isSelected", isSelected, "Chosen lowest-dR/pt2 photon for associated lepton");
    t->addColumn<float>("relIso03", iso, "PF relative photon isolation [R=0.3]"); t->addColumn<float>("dR", dr, "Lepton-photon deltaR");
    t->addColumn<float>("dROverEt2", drEt2, "Lepton-photon deltaR divided by photon pt squared [GeV^-2]");
    addP4(*t, "p4", p4, "Original packed photon four-vector"); event.put(std::move(t), "CtxFSRPhoton");
  }

  void putZTable(edm::Event& event, const std::vector<ZCand>& z) const {
    auto t = std::make_unique<nanoaod::FlatTable>(z.size(), "CtxZ", false, false);
    std::vector<int> l1, l2; std::vector<reco::Candidate::LorentzVector> bare, dressed;
    for (const auto& x : z) { l1.push_back(x.l1); l2.push_back(x.l2); bare.push_back(x.bare); dressed.push_back(x.dressed); }
    t->addColumn<int>("lepton1Idx", l1, "CtxLepton row"); t->addColumn<int>("lepton2Idx", l2, "CtxLepton row");
    addP4(*t, "bare", bare, "Bare Z candidate four-vector"); addP4(*t, "dressed", dressed, "Dressed Z candidate four-vector");
    event.put(std::move(t), "CtxZ");
  }

  void putHiggsTables(edm::Event& event, const std::vector<HCand>& h, const std::vector<ZCand>& z, int best,
                      bool eleValid, bool electronRowsValid, bool electronMvaValid,
                      bool muValid, bool fsrValid, bool pvValid,
                      std::size_t nLeptons, std::size_t nFSR, std::size_t nSelectedLeptons,
                      std::size_t nSourceElectrons, std::size_t nSourceMuons, std::size_t nPackedPF) const {
    auto t = std::make_unique<nanoaod::FlatTable>(h.size(), "CtxHiggs", false, false);
    std::vector<int> z1, z2, passPt, passDR, passQCD, passSmart, selected, pass70, inWindow, isBest;
    std::vector<float> m4l, m4lBare; std::vector<reco::Candidate::LorentzVector> bare, dressed;
    int nSelected = 0;
    for (std::size_t i = 0; i < h.size(); ++i) {
      const auto& x = h[i]; z1.push_back(x.z1); z2.push_back(x.z2); passPt.push_back(x.passPt); passDR.push_back(x.passDR);
      passQCD.push_back(x.passQCD); passSmart.push_back(x.passSmart); selected.push_back(x.selected); isBest.push_back(best == static_cast<int>(i));
      pass70.push_back(x.dressed.mass() >= 70.); inWindow.push_back(x.dressed.mass() >= signalMassMin_ && x.dressed.mass() <= signalMassMax_);
      m4l.push_back(x.dressed.mass()); m4lBare.push_back(x.bare.mass()); bare.push_back(x.bare); dressed.push_back(x.dressed);
      nSelected += x.selected;
    }
    t->addColumn<int>("z1Idx", z1, "CtxZ row closest to nominal Z mass"); t->addColumn<int>("z2Idx", z2, "CtxZ row");
    t->addColumn<int>("passLeptonPt", passPt, "At least one bare lepton pT>20 GeV and a distinct lepton pT>10 GeV");
    t->addColumn<int>("passMinDeltaR", passDR, "All lepton pairs have bare deltaR>0.02");
    t->addColumn<int>("passOppositeChargeMass", passQCD, "All opposite-charge bare pair masses are >4 GeV");
    t->addColumn<int>("passSmartCut", passSmart, "Pass dressed alternative-pairing smart cut");
    t->addColumn<int>("isSelected", selected, "Passes HZZ four-lepton candidate selection; baseline mass remains a flag");
    t->addColumn<int>("passM4l70", pass70, "Dressed four-lepton mass is at least 70 GeV");
    t->addColumn<int>("inHiggsSignalWindow", inWindow, "Dressed mass lies in configurable inclusive signal window");
    t->addColumn<int>("isBest", isBest, "Deterministically arbitrated best selected candidate");
    t->addColumn<float>("mass", m4l, "Dressed four-lepton mass [GeV]"); t->addColumn<float>("massBare", m4lBare, "Bare four-lepton mass [GeV]");
    addP4(*t, "bare", bare, "Bare H candidate four-vector"); addP4(*t, "dressed", dressed, "Dressed H candidate four-vector");
    event.put(std::move(t), "CtxHiggs");

    auto s = std::make_unique<nanoaod::FlatTable>(1, "CtxHiggsSummary", true, false);
    s->addColumn<int>("electronInputsValid", std::vector<int>{eleValid}, "Source/corrected electrons and Summer18 UL MVA maps available");
    s->addColumn<int>("electronCalibrationRowsValid", std::vector<int>{electronRowsValid}, "Source and calibrated electron row counts agree");
    s->addColumn<int>("electronMvaInputsValid", std::vector<int>{electronMvaValid}, "Summer18 UL raw/category ValueMaps available");
    s->addColumn<int>("muonInputsValid", std::vector<int>{muValid}, "slimmed muons available");
    s->addColumn<int>("fsrInputsValid", std::vector<int>{fsrValid}, "packedPFCandidates available");
    s->addColumn<int>("primaryVertexValid", std::vector<int>{pvValid}, "A nonfake first offlineSlimmedPrimaryVertex is available");
    s->addColumn<int>("nLeptonInput", std::vector<int>{static_cast<int>(nLeptons)}, "Number of input lepton rows written to CtxLepton");
    s->addColumn<int>("nLeptonSelected", std::vector<int>{static_cast<int>(nSelectedLeptons)}, "Number of leptons passing full HZZ selection");
    s->addColumn<int>("nFSRPhoton", std::vector<int>{static_cast<int>(nFSR)}, "Number of reconstructed and re-associated FSR photons");
    s->addColumn<int>("nSourceElectrons", std::vector<int>{static_cast<int>(nSourceElectrons)}, "Original slimmedElectrons collection size");
    s->addColumn<int>("nSourceMuons", std::vector<int>{static_cast<int>(nSourceMuons)}, "Original slimmedMuons collection size");
    s->addColumn<int>("nPackedPFCandidates", std::vector<int>{static_cast<int>(nPackedPF)}, "Original packedPFCandidates collection size");
    s->addColumn<int>("nZ", std::vector<int>{static_cast<int>(z.size())}, "Number of accepted dressed OSSF pairs strictly between 12 and 120 GeV");
    s->addColumn<int>("nHiggsCandidates", std::vector<int>{nSelected}, "Number of HZZ candidates passing candidate cuts");
    s->addColumn<int>("nHiggsPairings", std::vector<int>{static_cast<int>(h.size())}, "Number of candidate pairings with Z1>=40 GeV before remaining cuts");
    s->addColumn<int>("bestHiggsIdx", std::vector<int>{best}, "CtxHiggs row of best candidate; -1 if none");
    s->addColumn<float>("signalMassMin", std::vector<float>{static_cast<float>(signalMassMin_)}, "Inclusive signal window lower edge [GeV]");
    s->addColumn<float>("signalMassMax", std::vector<float>{static_cast<float>(signalMassMax_)}, "Inclusive signal window upper edge [GeV]");
    event.put(std::move(s), "CtxHiggsSummary");
  }
};

DEFINE_FWK_MODULE(HiggsContextProducer);
