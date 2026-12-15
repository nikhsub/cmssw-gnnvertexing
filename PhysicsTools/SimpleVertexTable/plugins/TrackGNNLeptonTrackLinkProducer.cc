#include "FWCore/Framework/interface/stream/EDProducer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"

#include "DataFormats/Common/interface/Handle.h"
#include "DataFormats/Common/interface/Ref.h"
#include "DataFormats/Common/interface/ValueMap.h"
#include "DataFormats/Candidate/interface/CandidateFwd.h"
#include "DataFormats/Math/interface/deltaR.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "DataFormats/PatCandidates/interface/Electron.h"
#include "DataFormats/PatCandidates/interface/Muon.h"
#include "DataFormats/PatCandidates/interface/PackedCandidate.h"
#include "DataFormats/TrackReco/interface/Track.h"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <map>
#include <memory>
#include <set>
#include <tuple>
#include <vector>

namespace {
  constexpr float kMissing = -9999.f;

  // Missing-link status codes, stored per row:
  // 0=filtered graph track available, 1=valid unpacked track excluded by filtering,
  // 2=source candidate has no unpacked track, 3=no candidate reference,
  // 4=required mapping unavailable, 5=invalid/out-of-range mapping,
  // 6=electron footprint-only candidate, 7=unsupported source collection.
  enum MissingStatus { kGraphTrack = 0, kFilteredOut = 1, kNoUnpacked = 2, kNoCandidateRef = 3,
                       kMapUnavailable = 4, kInvalidMapping = 5, kFootprintOnly = 6, kUnsupportedSource = 7 };
  // Method codes: 0=no reference, 1=PAT sourceCandidatePtr, 2=electron associated
  // packed PF lepton candidate, 3=other electron associated packed footprint candidate.
  enum AssociationMethod { kNoMethod = 0, kPatSourceRef = 1, kElectronPFLepton = 2, kElectronFootprint = 3 };
  // Candidate role codes: 0=charged lepton PF candidate, 1=other electron footprint,
  // 2=other PAT source candidate, 3=no candidate row.
  enum CandidateRole { kLeptonCandidate = 0, kOtherFootprint = 1, kOtherSourceCandidate = 2, kNoCandidate = 3 };

  struct CandidateLink {
    unsigned int processIndex = 0;
    unsigned int productIndex = 0;
    unsigned int key = 0;
    int collectionId = -1;  // 0=packedPFCandidates, 1=lostTracks, 2=other product
    int method = kNoMethod;
    int role = kOtherSourceCandidate;
    int hasCandidate = 0;
    int pdgId = 0;
    int charge = 0;
    double pt = kMissing;
    double eta = kMissing;
    double phi = kMissing;
    double deltaR = kMissing;
    double relativePtDifference = kMissing;
  };

  using CandidateIdentity = std::tuple<unsigned int, unsigned int, unsigned int>;

  CandidateIdentity identity(const edm::ProductID& id, unsigned int key) {
    return std::make_tuple(static_cast<unsigned int>(id.processIndex()),
                           static_cast<unsigned int>(id.productIndex()), key);
  }

  int sourceCollection(const edm::ProductID& id,
                       const edm::Handle<pat::PackedCandidateCollection>& packed,
                       const edm::Handle<pat::PackedCandidateCollection>& lost) {
    if (packed.isValid() && id == packed.id()) return 0;
    if (lost.isValid() && id == lost.id()) return 1;
    return 2;
  }

  void setCandidateData(CandidateLink& link, const reco::Candidate* candidate, int leptonPdgId, int leptonCharge) {
    if (!candidate) return;
    link.hasCandidate = 1;
    link.pdgId = candidate->pdgId();
    link.charge = candidate->charge();
    link.pt = candidate->pt();
    link.eta = candidate->eta();
    link.phi = candidate->phi();
    if (std::abs(candidate->pdgId()) == std::abs(leptonPdgId) && candidate->charge() == leptonCharge)
      link.role = kLeptonCandidate;
  }

  reco::Candidate::LorentzVector tableP4(const nanoaod::FlatTable& table, size_t row) {
    return reco::Candidate::LorentzVector(table.columnData<float>(table.columnIndex("barePx"))[row],
                                          table.columnData<float>(table.columnIndex("barePy"))[row],
                                          table.columnData<float>(table.columnIndex("barePz"))[row],
                                          table.columnData<float>(table.columnIndex("bareEnergy"))[row]);
  }
}

class TrackGNNLeptonTrackLinkProducer : public edm::stream::EDProducer<> {
public:
  explicit TrackGNNLeptonTrackLinkProducer(const edm::ParameterSet& config)
      : muonsToken_(consumes<pat::MuonCollection>(config.getParameter<edm::InputTag>("muons"))),
        electronsToken_(consumes<pat::ElectronCollection>(config.getParameter<edm::InputTag>("electrons"))),
        packedToken_(consumes<pat::PackedCandidateCollection>(config.getParameter<edm::InputTag>("packedCandidates"))),
        lostToken_(mayConsume<pat::PackedCandidateCollection>(config.getParameter<edm::InputTag>("lostTracks"))),
        unpackedTracksToken_(consumes<reco::TrackCollection>(config.getParameter<edm::InputTag>("unpackedTracks"))),
        filteredTracksToken_(consumes<reco::TrackCollection>(config.getParameter<edm::InputTag>("filteredTracks"))),
        packedTrackIndexToken_(consumes<edm::ValueMap<int>>(config.getParameter<edm::InputTag>("packedTrackIndex"))),
        lostTrackIndexToken_(mayConsume<edm::ValueMap<int>>(config.getParameter<edm::InputTag>("lostTrackIndex"))),
        filteredTrackIndexToken_(consumes<edm::ValueMap<int>>(config.getParameter<edm::InputTag>("filteredTrackIndex"))),
        leptonTableToken_(consumes<nanoaod::FlatTable>(config.getParameter<edm::InputTag>("leptonTable"))),
        chargedPFTableToken_(consumes<nanoaod::FlatTable>(config.getParameter<edm::InputTag>("chargedPFTable"))) {
    produces<nanoaod::FlatTable>("CtxLeptonTrackLink");
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("muons", edm::InputTag("slimmedMuons"));
    desc.add<edm::InputTag>("electrons", edm::InputTag("slimmedElectrons"));
    desc.add<edm::InputTag>("packedCandidates", edm::InputTag("packedPFCandidates"));
    desc.add<edm::InputTag>("lostTracks", edm::InputTag("lostTracks"));
    desc.add<edm::InputTag>("unpackedTracks", edm::InputTag("unpackedTracksAndVertices"));
    desc.add<edm::InputTag>("filteredTracks", edm::InputTag("filteredTracks"));
    desc.add<edm::InputTag>("packedTrackIndex", edm::InputTag("unpackedTracksAndVertices", "packedTrackIndex"));
    desc.add<edm::InputTag>("lostTrackIndex", edm::InputTag("unpackedTracksAndVertices", "lostTrackIndex"));
    desc.add<edm::InputTag>("filteredTrackIndex", edm::InputTag("filteredTracks", "filteredIndex"));
    desc.add<edm::InputTag>("leptonTable", edm::InputTag("higgsContextProducer", "CtxLepton"));
    desc.add<edm::InputTag>("chargedPFTable", edm::InputTag("trackGNNPFContext", "CtxChargedPF"));
    descriptions.add("trackGNNLeptonTrackLinkProducer", desc);
  }

private:
  void produce(edm::Event& event, const edm::EventSetup&) override {
    edm::Handle<pat::MuonCollection> muons;
    edm::Handle<pat::ElectronCollection> electrons;
    edm::Handle<pat::PackedCandidateCollection> packed, lost;
    edm::Handle<reco::TrackCollection> unpackedTracks, filteredTracks;
    edm::Handle<edm::ValueMap<int>> packedTrackIndex, lostTrackIndex, filteredTrackIndex;
    edm::Handle<nanoaod::FlatTable> leptonTable, chargedPFTable;
    event.getByToken(muonsToken_, muons);
    event.getByToken(electronsToken_, electrons);
    event.getByToken(packedToken_, packed);
    event.getByToken(lostToken_, lost);
    event.getByToken(unpackedTracksToken_, unpackedTracks);
    event.getByToken(filteredTracksToken_, filteredTracks);
    event.getByToken(packedTrackIndexToken_, packedTrackIndex);
    event.getByToken(lostTrackIndexToken_, lostTrackIndex);
    event.getByToken(filteredTrackIndexToken_, filteredTrackIndex);
    event.getByToken(leptonTableToken_, leptonTable);
    event.getByToken(chargedPFTableToken_, chargedPFTable);
    if (!muons.isValid() || !electrons.isValid() || !packed.isValid() || !unpackedTracks.isValid() ||
        !filteredTracks.isValid() || !leptonTable.isValid() || !chargedPFTable.isValid())
      throw cms::Exception("ProductNotFound")
          << "TrackGNNLeptonTrackLinkProducer requires original leptons, packed candidates, tracks, CtxLepton, and CtxChargedPF";

    const auto leptonSourceType = leptonTable->columnData<int>(leptonTable->columnIndex("sourceType"));
    const auto leptonSourceIdx = leptonTable->columnData<int>(leptonTable->columnIndex("sourceIdx"));
    const auto leptonProductId = leptonTable->columnData<int>(leptonTable->columnIndex("sourceProductId"));
    const auto leptonProcessIndex = leptonTable->columnData<int>(leptonTable->columnIndex("sourceProcessIndex"));
    const auto leptonProductIndex = leptonTable->columnData<int>(leptonTable->columnIndex("sourceProductIndex"));
    const auto leptonPdgId = leptonTable->columnData<int>(leptonTable->columnIndex("pdgId"));
    const auto leptonCharge = leptonTable->columnData<int>(leptonTable->columnIndex("charge"));
    const auto leptonValidP4 = leptonTable->columnData<int>(leptonTable->columnIndex("validP4"));
    const auto chargedSourceCollection = chargedPFTable->columnData<int>(chargedPFTable->columnIndex("sourceCollectionId"));
    const auto chargedSourceIdx = chargedPFTable->columnData<int>(chargedPFTable->columnIndex("sourceIdx"));
    std::map<std::pair<int, int>, int> chargedPFRowBySource;
    for (size_t row = 0; row < chargedPFTable->size(); ++row) {
      if (!chargedPFRowBySource.emplace(std::make_pair(chargedSourceCollection[row], chargedSourceIdx[row]),
                                        static_cast<int>(row)).second)
        throw cms::Exception("DuplicatePFIdentity") << "CtxChargedPF contains duplicate source collection/key";
    }

    std::vector<int> leptonIdxOut, sourceCollectionOut, sourceProcessIndexOut, sourceProductIndexOut, sourceIdxOut;
    std::vector<int> unpackedIdxOut, filteredIdxOut, chargedPFIdxOut, methodOut, roleOut;
    std::vector<int> sourceRefValidOut, exactMatchValidOut, ambiguousOut, trackMappingValidOut;
    std::vector<int> filteredMappingValidOut, chargedPFMappingValidOut, missingStatusOut;
    std::vector<int> candidatePdgIdOut, candidateChargeOut;
    std::vector<float> candidatePtOut, candidateEtaOut, candidatePhiOut, deltaROut, relPtDifferenceOut;

    const size_t nLeptons = leptonTable->size();
    if (leptonSourceType.size() != nLeptons || leptonSourceIdx.size() != nLeptons ||
        leptonProductId.size() != nLeptons || leptonProcessIndex.size() != nLeptons ||
        leptonProductIndex.size() != nLeptons || leptonPdgId.size() != nLeptons || leptonCharge.size() != nLeptons ||
        leptonValidP4.size() != nLeptons)
      throw cms::Exception("TableSizeMismatch") << "CtxLepton source identity columns have inconsistent sizes";

    for (size_t il = 0; il < nLeptons; ++il) {
      const int type = leptonSourceType[il];
      const int srcIdx = leptonSourceIdx[il];
      const int pdgId = leptonPdgId[il];
      const int charge = leptonCharge[il];
      if (type != 0 && type != 1)
        throw cms::Exception("InvalidLeptonSource") << "CtxLepton sourceType must be 0 (muon) or 1 (electron)";
      const edm::ProductID sourceLeptonId = type == 0 ? muons.id() : electrons.id();
      if (srcIdx < 0 || static_cast<size_t>(srcIdx) >= (type == 0 ? muons->size() : electrons->size()) ||
          leptonProductId[il] != static_cast<int>(sourceLeptonId.id()) ||
          leptonProcessIndex[il] != static_cast<int>(sourceLeptonId.processIndex()) ||
          leptonProductIndex[il] != static_cast<int>(sourceLeptonId.productIndex()))
        throw cms::Exception("InvalidLeptonSource") << "CtxLepton row does not point to its original PAT lepton";

      std::map<CandidateIdentity, CandidateLink> links;
      const auto addPtr = [&](const reco::CandidatePtr& ptr, int method) {
        if (ptr.isNull()) return;
        CandidateLink link;
        link.processIndex = ptr.id().processIndex();
        link.productIndex = ptr.id().productIndex();
        link.key = static_cast<unsigned int>(ptr.key());
        link.collectionId = sourceCollection(ptr.id(), packed, lost);
        link.method = method;
        link.role = kOtherSourceCandidate;
        const reco::Candidate* candidate = ptr.isAvailable() ? ptr.get() : nullptr;
        if (!candidate && link.collectionId == 0 && link.key < packed->size()) candidate = &(*packed)[link.key];
        if (!candidate && link.collectionId == 1 && lost.isValid() && link.key < lost->size()) candidate = &(*lost)[link.key];
        setCandidateData(link, candidate, pdgId, charge);
        if (method == kPatSourceRef && link.role != kLeptonCandidate) link.role = kOtherSourceCandidate;
        const auto id = identity(ptr.id(), link.key);
        auto found = links.find(id);
        if (found == links.end() || (method == kPatSourceRef && found->second.method != kPatSourceRef))
          links[id] = link;
      };

      if (type == 0) {
        const auto& muon = (*muons)[srcIdx];
        for (size_t isource = 0; isource < muon.numberOfSourceCandidatePtrs(); ++isource)
          addPtr(muon.sourceCandidatePtr(isource), kPatSourceRef);
      } else {
        const auto& electron = (*electrons)[srcIdx];
        for (size_t isource = 0; isource < electron.numberOfSourceCandidatePtrs(); ++isource)
          addPtr(electron.sourceCandidatePtr(isource), kPatSourceRef);
        for (const auto& ref : electron.associatedPackedPFCandidates()) {
          CandidateLink link;
          link.processIndex = ref.id().processIndex();
          link.productIndex = ref.id().productIndex();
          link.key = static_cast<unsigned int>(ref.key());
          link.collectionId = sourceCollection(ref.id(), packed, lost);
          link.method = kElectronFootprint;
          link.role = kOtherFootprint;
          const reco::Candidate* candidate = ref.isAvailable() ? ref.get() : nullptr;
          if (!candidate && link.collectionId == 0 && link.key < packed->size()) candidate = &(*packed)[link.key];
          if (!candidate && link.collectionId == 1 && lost.isValid() && link.key < lost->size()) candidate = &(*lost)[link.key];
          setCandidateData(link, candidate, pdgId, charge);
          link.method = link.role == kLeptonCandidate ? kElectronPFLepton : kElectronFootprint;
          if (link.role != kLeptonCandidate) link.role = kOtherFootprint;
          const auto id = identity(ref.id(), link.key);
          auto found = links.find(id);
          // Preserve the footprint-only role even when sourceCandidatePtr also
          // exposes the same ref. Keep the PAT-source method for a candidate
          // identified as the electron PF lepton itself.
          if (found == links.end() || link.role == kOtherFootprint ||
              (found->second.method != kPatSourceRef && link.method == kElectronPFLepton))
            links[id] = link;
        }
      }

      if (links.empty()) {
        CandidateLink missing;
        missing.role = kNoCandidate;
        links.emplace(CandidateIdentity(0, 0, 0), missing);
      }
      size_t nExactTrackCandidates = 0;
      for (const auto& item : links) {
        const auto& link = item.second;
        const bool sourceKeyValid = link.collectionId == 0
                                        ? link.key < packed->size()
                                        : (link.collectionId == 1 && lost.isValid() && link.key < lost->size());
        if (link.role == kLeptonCandidate && sourceKeyValid) ++nExactTrackCandidates;
      }
      const bool ambiguous = nExactTrackCandidates > 1;
      const auto leptonP4 = tableP4(*leptonTable, il);
      const double leptonPt = leptonP4.pt();

      for (const auto& item : links) {
        const auto& link = item.second;
        int unpackedIdx = -1, filteredIdx = -1, chargedPFIdx = -1;
        int sourceRefValid = (link.collectionId == 0 && link.key < packed->size()) ||
                             (link.collectionId == 1 && lost.isValid() && link.key < lost->size());
        int trackMappingValid = 0, filteredMappingValid = 0, chargedPFMappingValid = 0;
        int missingStatus = kNoCandidateRef;
        if (link.method == kNoMethod) {
          missingStatus = kNoCandidateRef;
        } else if (link.role == kOtherFootprint) {
          missingStatus = kFootprintOnly;
        } else if (link.collectionId < 0 || link.collectionId > 1) {
          missingStatus = kUnsupportedSource;
        } else {
          const size_t sourceSize = link.collectionId == 0 ? packed->size() : (lost.isValid() ? lost->size() : 0);
          const bool sourceAvailable = link.collectionId == 0 ? packed.isValid() : lost.isValid();
          if (!sourceAvailable || link.key >= sourceSize) {
            missingStatus = kInvalidMapping;
            sourceRefValid = 0;
          } else {
            const bool sourceMapAvailable = link.collectionId == 0 ? packedTrackIndex.isValid() : lostTrackIndex.isValid();
            if (!sourceMapAvailable) {
              missingStatus = kMapUnavailable;
            } else {
              const auto sourceRef = link.collectionId == 0
                                         ? edm::Ref<pat::PackedCandidateCollection>(packed, link.key)
                                         : edm::Ref<pat::PackedCandidateCollection>(lost, link.key);
              const auto& sourceMap = link.collectionId == 0 ? packedTrackIndex : lostTrackIndex;
              if (!sourceMap->contains(sourceRef.id())) {
                missingStatus = kMapUnavailable;
              } else {
                unpackedIdx = (*sourceMap)[sourceRef];
                if (unpackedIdx == -1) {
                  missingStatus = kNoUnpacked;
                } else if (unpackedIdx < -1) {
                  unpackedIdx = -1;
                  missingStatus = kInvalidMapping;
                } else if (static_cast<size_t>(unpackedIdx) >= unpackedTracks->size()) {
                  unpackedIdx = -1;
                  missingStatus = kInvalidMapping;
                } else {
                  trackMappingValid = 1;
                  const reco::TrackRef unpackedRef(unpackedTracks, static_cast<unsigned int>(unpackedIdx));
                  if (!filteredTrackIndex.isValid() || !filteredTrackIndex->contains(unpackedRef.id())) {
                    missingStatus = kMapUnavailable;
                  } else {
                    filteredMappingValid = 1;
                    filteredIdx = (*filteredTrackIndex)[unpackedRef];
                    if (filteredIdx == -1) {
                      missingStatus = kFilteredOut;
                    } else if (filteredIdx < -1 || static_cast<size_t>(filteredIdx) >= filteredTracks->size()) {
                      filteredIdx = -1;
                      missingStatus = kInvalidMapping;
                      filteredMappingValid = 0;
                    } else {
                      missingStatus = kGraphTrack;
                    }
                  }
                }
              }
            }
          }
        }
        if (link.collectionId == 0 || link.collectionId == 1) {
          const auto found = chargedPFRowBySource.find(std::make_pair(link.collectionId, static_cast<int>(link.key)));
          if (found != chargedPFRowBySource.end()) {
            chargedPFIdx = found->second;
            chargedPFMappingValid = 1;
          }
        }
        const bool exactMatch = link.role == kLeptonCandidate && sourceRefValid;
        double dr = kMissing, relPtDiff = kMissing;
        if (link.hasCandidate && leptonValidP4[il] && std::isfinite(link.eta) && std::isfinite(link.phi) && std::isfinite(leptonP4.eta()) &&
            std::isfinite(leptonP4.phi()))
          dr = reco::deltaR(link.eta, link.phi, leptonP4.eta(), leptonP4.phi());
        if (link.hasCandidate && leptonValidP4[il] && leptonPt > 0. && std::isfinite(link.pt))
          relPtDiff = std::abs(link.pt - leptonPt) / leptonPt;

        leptonIdxOut.push_back(static_cast<int>(il));
        sourceCollectionOut.push_back(link.collectionId);
        sourceProcessIndexOut.push_back(static_cast<int>(link.processIndex));
        sourceProductIndexOut.push_back(static_cast<int>(link.productIndex));
        sourceIdxOut.push_back(link.method == kNoMethod ? -1 : static_cast<int>(link.key));
        unpackedIdxOut.push_back(unpackedIdx); filteredIdxOut.push_back(filteredIdx); chargedPFIdxOut.push_back(chargedPFIdx);
        methodOut.push_back(link.method); roleOut.push_back(link.role);
        sourceRefValidOut.push_back(sourceRefValid); exactMatchValidOut.push_back(exactMatch ? 1 : 0);
        ambiguousOut.push_back(ambiguous && exactMatch ? 1 : 0);
        trackMappingValidOut.push_back(trackMappingValid); filteredMappingValidOut.push_back(filteredMappingValid);
        chargedPFMappingValidOut.push_back(chargedPFMappingValid); missingStatusOut.push_back(missingStatus);
        candidatePdgIdOut.push_back(link.hasCandidate ? link.pdgId : 0);
        candidateChargeOut.push_back(link.hasCandidate ? link.charge : 0);
        candidatePtOut.push_back(std::isfinite(link.pt) ? static_cast<float>(link.pt) : kMissing);
        candidateEtaOut.push_back(std::isfinite(link.eta) ? static_cast<float>(link.eta) : kMissing);
        candidatePhiOut.push_back(std::isfinite(link.phi) ? static_cast<float>(link.phi) : kMissing);
        deltaROut.push_back(std::isfinite(dr) ? static_cast<float>(dr) : kMissing);
        relPtDifferenceOut.push_back(std::isfinite(relPtDiff) ? static_cast<float>(relPtDiff) : kMissing);
      }
    }

    // Keep every lepton-link row. Diagnose shared graph rows by counting
    // distinct exact-matched CtxLepton rows, so duplicate candidate refs from
    // one lepton do not look like a cross-lepton collision.
    std::map<int, std::set<int>> leptonsByFilteredTrack;
    for (size_t row = 0; row < filteredIdxOut.size(); ++row) {
      if (exactMatchValidOut[row] && filteredIdxOut[row] >= 0)
        leptonsByFilteredTrack[filteredIdxOut[row]].insert(leptonIdxOut[row]);
    }
    std::vector<int> filteredTrackLeptonMultiplicityOut(filteredIdxOut.size(), 0);
    for (size_t row = 0; row < filteredIdxOut.size(); ++row) {
      if (!exactMatchValidOut[row] || filteredIdxOut[row] < 0) continue;
      filteredTrackLeptonMultiplicityOut[row] =
          static_cast<int>(leptonsByFilteredTrack[filteredIdxOut[row]].size());
    }

    auto table = std::make_unique<nanoaod::FlatTable>(leptonIdxOut.size(), "CtxLeptonTrackLink", false);
#define ADD_LINK(TYPE, NAME, DATA, DOC) table->addColumn<TYPE>(NAME, DATA, DOC)
    ADD_LINK(int, "ctxLeptonIdx", leptonIdxOut, "row index in CtxLepton");
    ADD_LINK(int, "sourceCollectionId", sourceCollectionOut, "0=packedPFCandidates, 1=lostTracks, 2=other product, -1=no candidate ref");
    ADD_LINK(int, "sourceProcessIndex", sourceProcessIndexOut, "processIndex of original candidate ProductID");
    ADD_LINK(int, "sourceProductIndex", sourceProductIndexOut, "productIndex of original candidate ProductID");
    ADD_LINK(int, "sourceIdx", sourceIdxOut, "key in original candidate collection; -1 when absent");
    ADD_LINK(int, "unpackedTrackIdx", unpackedIdxOut, "index in unpackedTracksAndVertices; -1 when not mapped");
    ADD_LINK(int, "filteredTrackIdx", filteredIdxOut, "index in filteredTracks/NanoAOD track table; -1 when absent or filtered out");
    ADD_LINK(int, "nLeptonsOnFilteredTrack", filteredTrackLeptonMultiplicityOut, "number of distinct exact-matched CtxLepton rows on this filtered track; values >1 diagnose collisions");
    ADD_LINK(int, "chargedPFIdx", chargedPFIdxOut, "row in CtxChargedPF; -1 if candidate is outside that context table");
    ADD_LINK(int, "associationMethod", methodOut, "0=none, 1=PAT sourceCandidatePtr, 2=electron PF lepton candidate, 3=electron footprint candidate");
    ADD_LINK(int, "candidateRole", roleOut, "0=lepton PF track candidate, 1=other electron footprint, 2=other PAT source candidate, 3=no candidate row");
    ADD_LINK(int, "sourceReferenceValid", sourceRefValidOut, "candidate ProductID/key resolves to packedPFCandidates or lostTracks");
    ADD_LINK(int, "exactMatchValid", exactMatchValidOut, "exact source ref identifies a PF lepton candidate; independent of graph filtering");
    ADD_LINK(int, "isAmbiguous", ambiguousOut, "more than one exact lepton-track candidate ref for this CtxLepton row");
    ADD_LINK(int, "trackMappingValid", trackMappingValidOut, "source ValueMap points to an in-range unpacked track");
    ADD_LINK(int, "filteredMappingValid", filteredMappingValidOut, "filteredIndex ValueMap was valid, including an expected -1 exclusion");
    ADD_LINK(int, "chargedPFMappingValid", chargedPFMappingValidOut, "source candidate has a CtxChargedPF row");
    ADD_LINK(int, "missingLinkStatus", missingStatusOut, "0=graph track, 1=filtered out, 2=no unpacked track, 3=no source ref, 4=map unavailable, 5=invalid mapping, 6=footprint only, 7=unsupported product");
    ADD_LINK(int, "candidatePdgId", candidatePdgIdOut, "source candidate PDG ID; 0 if unavailable");
    ADD_LINK(int, "candidateCharge", candidateChargeOut, "source candidate charge; 0 if unavailable");
    ADD_LINK(float, "candidatePt", candidatePtOut, "source candidate pT [GeV]");
    ADD_LINK(float, "candidateEta", candidateEtaOut, "source candidate eta");
    ADD_LINK(float, "candidatePhi", candidatePhiOut, "source candidate phi [rad]");
    ADD_LINK(float, "deltaR", deltaROut, "diagnostic dR between candidate and corrected bare lepton; not used as an association");
    ADD_LINK(float, "relativePtDifference", relPtDifferenceOut, "diagnostic abs(candidate pT-lepton pT)/lepton pT; not used as an association");
#undef ADD_LINK
    event.put(std::move(table), "CtxLeptonTrackLink");
  }

  edm::EDGetTokenT<pat::MuonCollection> muonsToken_;
  edm::EDGetTokenT<pat::ElectronCollection> electronsToken_;
  edm::EDGetTokenT<pat::PackedCandidateCollection> packedToken_;
  edm::EDGetTokenT<pat::PackedCandidateCollection> lostToken_;
  edm::EDGetTokenT<reco::TrackCollection> unpackedTracksToken_;
  edm::EDGetTokenT<reco::TrackCollection> filteredTracksToken_;
  edm::EDGetTokenT<edm::ValueMap<int>> packedTrackIndexToken_;
  edm::EDGetTokenT<edm::ValueMap<int>> lostTrackIndexToken_;
  edm::EDGetTokenT<edm::ValueMap<int>> filteredTrackIndexToken_;
  edm::EDGetTokenT<nanoaod::FlatTable> leptonTableToken_;
  edm::EDGetTokenT<nanoaod::FlatTable> chargedPFTableToken_;
};

DEFINE_FWK_MODULE(TrackGNNLeptonTrackLinkProducer);
