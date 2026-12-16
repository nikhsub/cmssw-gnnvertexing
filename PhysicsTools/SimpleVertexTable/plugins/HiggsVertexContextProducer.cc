#include "FWCore/Framework/interface/stream/EDProducer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/Utilities/interface/Exception.h"

#include "DataFormats/Common/interface/Handle.h"
#include "DataFormats/GsfTrackReco/interface/GsfTrack.h"
#include "DataFormats/Math/interface/Point3D.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "DataFormats/PatCandidates/interface/Electron.h"
#include "DataFormats/PatCandidates/interface/Muon.h"
#include "DataFormats/TrackReco/interface/Track.h"
#include "DataFormats/TrackReco/interface/TrackFwd.h"
#include "DataFormats/VertexReco/interface/Vertex.h"
#include "RecoVertex/KalmanVertexFit/interface/KalmanVertexFitter.h"
#include "RecoVertex/VertexPrimitives/interface/ConvertError.h"
#include "TrackingTools/IPTools/interface/IPTools.h"
#include "TrackingTools/Records/interface/TransientTrackRecord.h"
#include "TrackingTools/TransientTrack/interface/TransientTrack.h"
#include "TrackingTools/TransientTrack/interface/TransientTrackBuilder.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <exception>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <tuple>
#include <vector>

#include "TMath.h"

namespace {
  constexpr float kInvalid = -9999.f;

  enum MissingInputBits : int {
    kMissingHiggsTable = 1 << 0,
    kMissingZTable = 1 << 1,
    kMissingLeptonTable = 1 << 2,
    kMissingMuons = 1 << 3,
    kMissingElectrons = 1 << 4,
    kMissingLeptonTrackLinks = 1 << 5,
    kMissingFilteredTracks = 1 << 6,
    kMissingSeeds = 1 << 7
  };

  enum FitStatus : int {
    kMissingFitInput = 0,
    kNoBestHiggs = 1,
    kInvalidCandidateRefs = 2,
    kMissingLeptonTracks = 3,
    kDuplicateLeptonTracks = 4,
    kInvalidTransientTracks = 5,
    kInvalidVertexFit = 6,
    kInvalidFitNumerics = 7,
    kFitSuccess = 8
  };

  // Persistent refs are identified by their event ProductID/key. Embedded PAT
  // refs can be transient and carry identical default IDs/keys for different
  // objects, so those use the resolved track object's address instead.
  using TrackIdentity = std::tuple<unsigned int, unsigned int, unsigned int, unsigned int, std::uintptr_t>;

  TrackIdentity identity(const edm::ProductID& id, unsigned int key, const reco::Track* object, bool transient) {
    if (!transient && id.isValid())
      return std::make_tuple(0U, id.processIndex(), id.productIndex(), key, std::uintptr_t{0});
    return std::make_tuple(1U, 0U, 0U, 0U, reinterpret_cast<std::uintptr_t>(object));
  }

  bool finiteCovariance(const reco::Vertex::Error& covariance) {
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        if (!std::isfinite(covariance(i, j))) return false;
    return true;
  }

  bool positiveSemidefinite(const reco::Vertex::Error& covariance) {
    if (!finiteCovariance(covariance)) return false;
    const double xx = covariance(0, 0), xy = covariance(0, 1), xz = covariance(0, 2);
    const double yy = covariance(1, 1), yz = covariance(1, 2), zz = covariance(2, 2);
    const double scale = std::max({std::abs(xx), std::abs(yy), std::abs(zz), 1.e-30});
    const double tolerance2 = 1.e-10 * scale * scale;
    const double tolerance3 = tolerance2 * scale;
    const double minorXY = xx * yy - xy * xy;
    const double minorXZ = xx * zz - xz * xz;
    const double minorYZ = yy * zz - yz * yz;
    const double determinant = xx * yy * zz + 2. * xy * xz * yz - xx * yz * yz - yy * xz * xz - zz * xy * xy;
    return xx >= 0. && yy >= 0. && zz >= 0. && minorXY >= -tolerance2 && minorXZ >= -tolerance2 &&
           minorYZ >= -tolerance2 && determinant >= -tolerance3;
  }

  bool finitePosition(const reco::Vertex::Point& point) {
    return std::isfinite(point.x()) && std::isfinite(point.y()) && std::isfinite(point.z());
  }

  struct LeptonTrack {
    const reco::Track* track = nullptr;
    reco::TransientTrack transient;
    TrackIdentity id{0, 0, 0, 0, 0};
    bool referenceValid = false;
    bool transientValid = false;
  };

  struct HiggsVertex {
    int higgsIdx = -1;
    std::array<int, 4> leptonIdx{{-1, -1, -1, -1}};
    int fitValid = 0;
    int fitStatus = kMissingFitInput;
    int nInputTracks = 4;
    int nUsableTracks = 0;
    int missingInputMask = 0;
    int missingTrackMask = 0;
    int invalidTrackMask = 0;
    int duplicateTrackMask = 0;
    int covarianceValid = 0;
    int probabilityValid = 0;
    float x = kInvalid, y = kInvalid, z = kInvalid;
    std::array<float, 6> covariance{{kInvalid, kInvalid, kInvalid, kInvalid, kInvalid, kInvalid}};
    float chi2 = kInvalid, ndof = kInvalid, probability = kInvalid;
  };

  struct ImpactGeometry {
    int dxyValid = 0, dzValid = 0;
    int dxyTrackErrorValid = 0, dxyErrorInclusiveValid = 0;
    int dzTrackErrorValid = 0, dzErrorInclusiveValid = 0;
    int ip3dValid = 0, ip3dTrackErrorValid = 0, ip3dErrorInclusiveValid = 0, ip3dSignificanceValid = 0;
    float dxy = kInvalid, dz = kInvalid;
    float dxyTrackError = kInvalid, dxyErrorInclusive = kInvalid;
    float dzTrackError = kInvalid, dzErrorInclusive = kInvalid;
    float ip3d = kInvalid, ip3dTrackError = kInvalid, ip3dErrorInclusive = kInvalid, ip3dSignificance = kInvalid;
  };

  bool storeFinite(double value, float& output) {
    if (!std::isfinite(value) || !std::isfinite(static_cast<float>(value))) return false;
    output = static_cast<float>(value);
    return true;
  }

  // Propagate the TrackBase (q/p, lambda, phi, dxy, dsz) covariance through
  // dz(point)=sec(lambda)*dsz-z+(x*cos(phi)+y*sin(phi))*tan(lambda).
  double trackOnlyDzVariance(const reco::Track& track, const reco::Track::Point& point) {
    const double lambda = track.lambda();
    const double phi = track.phi();
    const double cosine = std::cos(lambda);
    if (!std::isfinite(cosine) || std::abs(cosine) < 1.e-12) return -1.;
    const double secant = 1. / cosine;
    const double tangent = std::tan(lambda);
    const double along = point.x() * std::cos(phi) + point.y() * std::sin(phi);
    const std::array<double, 5> jacobian{{0., track.dsz() * secant * tangent + along * secant * secant,
                                         (-point.x() * std::sin(phi) + point.y() * std::cos(phi)) * tangent,
                                         0., secant}};
    double variance = 0.;
    for (int i = 0; i < 5; ++i)
      for (int j = 0; j < 5; ++j)
        variance += jacobian[i] * track.covariance(i, j) * jacobian[j];
    return variance;
  }

  double vertexDzVariance(const reco::Vertex::Error& covariance, const reco::Track& track) {
    const double lambda = track.lambda(), phi = track.phi();
    const double tangent = std::tan(lambda);
    const std::array<double, 3> gradient{{std::cos(phi) * tangent, std::sin(phi) * tangent, -1.}};
    double variance = 0.;
    for (int i = 0; i < 3; ++i)
      for (int j = 0; j < 3; ++j)
        variance += gradient[i] * covariance(i, j) * gradient[j];
    return variance;
  }

  ImpactGeometry impactGeometry(const reco::Track& track,
                                const reco::TransientTrack& transient,
                                const reco::Vertex& vertex,
                                bool vertexCovarianceValid) {
    ImpactGeometry out;
    const auto& point = vertex.position();
    if (!finitePosition(point) || !std::isfinite(track.pt()) || track.pt() <= 0.) return out;
    out.dxyValid = storeFinite(track.dxy(point), out.dxy);
    out.dzValid = storeFinite(track.dz(point), out.dz);

    reco::Vertex::Error zeroCovariance;
    zeroCovariance(0, 0) = 0.; zeroCovariance(0, 1) = 0.; zeroCovariance(0, 2) = 0.;
    zeroCovariance(1, 0) = 0.; zeroCovariance(1, 1) = 0.; zeroCovariance(1, 2) = 0.;
    zeroCovariance(2, 0) = 0.; zeroCovariance(2, 1) = 0.; zeroCovariance(2, 2) = 0.;

    const double dxyTrackError = track.dxyError(point, zeroCovariance);
    if (dxyTrackError >= 0. && storeFinite(dxyTrackError, out.dxyTrackError)) out.dxyTrackErrorValid = 1;
    if (vertexCovarianceValid) {
      const double dxyInclusive = track.dxyError(point, vertex.covariance());
      if (dxyInclusive >= 0. && storeFinite(dxyInclusive, out.dxyErrorInclusive)) out.dxyErrorInclusiveValid = 1;
    }
    const double dzTrackVariance = trackOnlyDzVariance(track, point);
    const bool dzTrackVarianceValid = std::isfinite(dzTrackVariance) && dzTrackVariance >= 0.;
    if (dzTrackVarianceValid && storeFinite(std::sqrt(dzTrackVariance), out.dzTrackError))
      out.dzTrackErrorValid = 1;
    if (vertexCovarianceValid) {
      const double dzVertexVariance = vertexDzVariance(vertex.covariance(), track);
      const bool dzVertexVarianceValid = std::isfinite(dzVertexVariance) && dzVertexVariance >= 0.;
      const double dzInclusiveVariance = dzTrackVariance + dzVertexVariance;
      if (dzTrackVarianceValid && dzVertexVarianceValid && dzInclusiveVariance >= 0. &&
          std::isfinite(dzInclusiveVariance) &&
          storeFinite(std::sqrt(dzInclusiveVariance), out.dzErrorInclusive))
        out.dzErrorInclusiveValid = 1;
    }

    if (transient.isValid()) {
      const reco::Vertex::Error& covariance = vertex.covariance();
      reco::Vertex zeroVertex(point, zeroCovariance, vertex.chi2(), vertex.ndof(), 0);
      const auto ipTrackOnly = IPTools::absoluteImpactParameter3D(transient, zeroVertex);
      if (ipTrackOnly.first) {
        if (storeFinite(ipTrackOnly.second.value(), out.ip3d)) out.ip3dValid = 1;
        if (ipTrackOnly.second.error() >= 0. && storeFinite(ipTrackOnly.second.error(), out.ip3dTrackError))
          out.ip3dTrackErrorValid = 1;
      }
      if (vertexCovarianceValid) {
        const auto ipInclusive = IPTools::absoluteImpactParameter3D(transient, vertex);
        if (ipInclusive.first && ipInclusive.second.error() > 0. &&
            storeFinite(ipInclusive.second.error(), out.ip3dErrorInclusive)) {
          out.ip3dErrorInclusiveValid = 1;
          if (!out.ip3dValid && storeFinite(ipInclusive.second.value(), out.ip3d)) out.ip3dValid = 1;
          if (out.ip3dValid && storeFinite(out.ip3d / out.ip3dErrorInclusive, out.ip3dSignificance))
            out.ip3dSignificanceValid = 1;
        }
      }
    }
    return out;
  }

  struct SeedGeometry {
    int positionValid = 0, uncertaintyValid = 0, lxyErrorValid = 0, l3dErrorValid = 0;
    int cosine2DValid = 0, cosine3DValid = 0;
    int higgsOverlapValid = 0, hasHiggsLeptonTrack = 0, hasAmbiguousLeptonOverlap = 0;
    int higgsLeptonTrackMask = 0, ambiguousLeptonTrackMask = 0;
    float lxy = kInvalid, lxyError = kInvalid, lxySignificance = kInvalid;
    float l3d = kInvalid, l3dError = kInvalid, l3dSignificance = kInvalid;
    float cosPointing2D = kInvalid, cosPointing3D = kInvalid;
  };

  SeedGeometry seedGeometry(double seedX, double seedY, double seedZ,
                            const reco::Vertex::Error& seedCovariance, bool seedCovarianceValid,
                            double seedPt, double seedEta, double seedPhi,
                            const reco::Vertex& higgsVertex, bool higgsCovarianceValid) {
    SeedGeometry out;
    if (!finitePosition(higgsVertex.position()) || !std::isfinite(seedX) || !std::isfinite(seedY) ||
        !std::isfinite(seedZ))
      return out;
    const double dx = seedX - higgsVertex.x();
    const double dy = seedY - higgsVertex.y();
    const double dz = seedZ - higgsVertex.z();
    const double lxy = std::hypot(dx, dy);
    const double l3d = std::sqrt(dx * dx + dy * dy + dz * dz);
    float serializedLxy = kInvalid, serializedL3d = kInvalid;
    if (!storeFinite(lxy, serializedLxy) || !storeFinite(l3d, serializedL3d)) return out;
    out.lxy = serializedLxy;
    out.l3d = serializedL3d;
    out.positionValid = 1;

    if (seedCovarianceValid && higgsCovarianceValid && lxy > 0. && l3d > 0.) {
      const auto& hcov = higgsVertex.covariance();
      const double ux = dx / lxy, uy = dy / lxy;
      const double ux3 = dx / l3d, uy3 = dy / l3d, uz3 = dz / l3d;
      const double varXY = ux * ux * (seedCovariance(0, 0) + hcov(0, 0)) +
                           2. * ux * uy * (seedCovariance(0, 1) + hcov(0, 1)) +
                           uy * uy * (seedCovariance(1, 1) + hcov(1, 1));
      const double var3D = ux3 * ux3 * (seedCovariance(0, 0) + hcov(0, 0)) +
                           2. * ux3 * uy3 * (seedCovariance(0, 1) + hcov(0, 1)) +
                           2. * ux3 * uz3 * (seedCovariance(0, 2) + hcov(0, 2)) +
                           uy3 * uy3 * (seedCovariance(1, 1) + hcov(1, 1)) +
                           2. * uy3 * uz3 * (seedCovariance(1, 2) + hcov(1, 2)) +
                           uz3 * uz3 * (seedCovariance(2, 2) + hcov(2, 2));
      const double eXY = varXY >= 0. ? std::sqrt(varXY) : -1.;
      const double e3D = var3D >= 0. ? std::sqrt(var3D) : -1.;
      float serializedEXY = kInvalid, serializedSigXY = kInvalid;
      if (eXY > 0. && storeFinite(eXY, serializedEXY) && storeFinite(lxy / eXY, serializedSigXY)) {
        out.lxyError = serializedEXY;
        out.lxySignificance = serializedSigXY;
        out.lxyErrorValid = 1;
      }
      float serializedE3D = kInvalid, serializedSig3D = kInvalid;
      if (e3D > 0. && storeFinite(e3D, serializedE3D) && storeFinite(l3d / e3D, serializedSig3D)) {
        out.l3dError = serializedE3D;
        out.l3dSignificance = serializedSig3D;
        out.l3dErrorValid = 1;
      }
      out.uncertaintyValid = out.lxyErrorValid && out.l3dErrorValid;
    }

    if (std::isfinite(seedPt) && seedPt > 0. && std::isfinite(seedEta) && std::isfinite(seedPhi)) {
      const double px = seedPt * std::cos(seedPhi);
      const double py = seedPt * std::sin(seedPhi);
      const double pz = seedPt * std::sinh(seedEta);
      const double momentum = std::sqrt(px * px + py * py + pz * pz);
      if (lxy > 0. && storeFinite(std::clamp((dx * px + dy * py) / (lxy * seedPt), -1., 1.), out.cosPointing2D))
        out.cosine2DValid = 1;
      if (l3d > 0. && momentum > 0. &&
          storeFinite(std::clamp((dx * px + dy * py + dz * pz) / (l3d * momentum), -1., 1.), out.cosPointing3D))
        out.cosine3DValid = 1;
    }
    return out;
  }
}

class HiggsVertexContextProducer : public edm::stream::EDProducer<> {
public:
  explicit HiggsVertexContextProducer(const edm::ParameterSet& config)
      : muonsToken_(consumes<pat::MuonCollection>(config.getParameter<edm::InputTag>("muons"))),
        electronsToken_(consumes<pat::ElectronCollection>(config.getParameter<edm::InputTag>("electrons"))),
        higgsToken_(consumes<nanoaod::FlatTable>(config.getParameter<edm::InputTag>("higgsTable"))),
        zToken_(consumes<nanoaod::FlatTable>(config.getParameter<edm::InputTag>("zTable"))),
        leptonToken_(consumes<nanoaod::FlatTable>(config.getParameter<edm::InputTag>("leptonTable"))),
        leptonLinksToken_(consumes<nanoaod::FlatTable>(config.getParameter<edm::InputTag>("leptonTrackLinks"))),
        tracksToken_(consumes<reco::TrackCollection>(config.getParameter<edm::InputTag>("filteredTracks"))),
        seedsToken_(consumes<nanoaod::FlatTable>(config.getParameter<edm::InputTag>("seedTable"))),
        transientTrackBuilderToken_(esConsumes<TransientTrackBuilder, TransientTrackRecord>(
            edm::ESInputTag("", "TransientTrackBuilder"))),
        fitter_(false) {
    produces<nanoaod::FlatTable>("CtxHiggsVertex");
    produces<nanoaod::FlatTable>("CtxTrackHiggs");
    produces<nanoaod::FlatTable>("CtxSeedHiggs");
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("muons", edm::InputTag("slimmedMuons"));
    desc.add<edm::InputTag>("electrons", edm::InputTag("slimmedElectrons"));
    desc.add<edm::InputTag>("higgsTable", edm::InputTag("higgsContextProducer", "CtxHiggs"));
    desc.add<edm::InputTag>("zTable", edm::InputTag("higgsContextProducer", "CtxZ"));
    desc.add<edm::InputTag>("leptonTable", edm::InputTag("higgsContextProducer", "CtxLepton"));
    desc.add<edm::InputTag>("leptonTrackLinks", edm::InputTag("trackGNNLeptonTrackLink", "CtxLeptonTrackLink"));
    desc.add<edm::InputTag>("filteredTracks", edm::InputTag("filteredTracks"));
    desc.add<edm::InputTag>("seedTable", edm::InputTag("trackGNNSeedProducer", "Seed"));
    descriptions.add("higgsVertexContextProducer", desc);
  }

private:
  void produce(edm::Event& event, const edm::EventSetup& setup) override {
    edm::Handle<pat::MuonCollection> muons;
    edm::Handle<pat::ElectronCollection> electrons;
    edm::Handle<nanoaod::FlatTable> higgsTable, zTable, leptonTable, leptonLinks, seeds;
    edm::Handle<reco::TrackCollection> tracks;
    event.getByToken(muonsToken_, muons);
    event.getByToken(electronsToken_, electrons);
    event.getByToken(higgsToken_, higgsTable);
    event.getByToken(zToken_, zTable);
    event.getByToken(leptonToken_, leptonTable);
    event.getByToken(leptonLinksToken_, leptonLinks);
    event.getByToken(tracksToken_, tracks);
    event.getByToken(seedsToken_, seeds);

    HiggsVertex fit;
    if (!higgsTable.isValid()) fit.missingInputMask |= kMissingHiggsTable;
    if (!zTable.isValid()) fit.missingInputMask |= kMissingZTable;
    if (!leptonTable.isValid()) fit.missingInputMask |= kMissingLeptonTable;
    if (!muons.isValid()) fit.missingInputMask |= kMissingMuons;
    if (!electrons.isValid()) fit.missingInputMask |= kMissingElectrons;
    if (!leptonLinks.isValid()) fit.missingInputMask |= kMissingLeptonTrackLinks;
    if (!tracks.isValid()) fit.missingInputMask |= kMissingFilteredTracks;
    if (!seeds.isValid()) fit.missingInputMask |= kMissingSeeds;

    const bool essentialFitInputs = higgsTable.isValid() && zTable.isValid() && leptonTable.isValid() &&
                                    muons.isValid() && electrons.isValid();
    std::set<int> constituentLeptons;
    bool bestHiggsFound = false;
    if (!essentialFitInputs) {
      fit.fitStatus = kMissingFitInput;
    } else {
      const auto bestFlags = higgsTable->columnData<int>(higgsTable->columnIndex("isBest"));
        std::vector<int> bestIndices;
      for (size_t i = 0; i < higgsTable->size(); ++i)
        if (bestFlags[i]) bestIndices.push_back(static_cast<int>(i));
      if (bestIndices.empty()) {
        fit.fitStatus = kNoBestHiggs;
      } else if (bestIndices.size() != 1) {
        fit.fitStatus = kInvalidCandidateRefs;
      } else {
        bestHiggsFound = true;
        fit.higgsIdx = bestIndices.front();
        const auto hZ1 = higgsTable->columnData<int>(higgsTable->columnIndex("z1Idx"));
        const auto hZ2 = higgsTable->columnData<int>(higgsTable->columnIndex("z2Idx"));
        const int zIndices[] = {hZ1[fit.higgsIdx], hZ2[fit.higgsIdx]};
        const auto zL1 = zTable->columnData<int>(zTable->columnIndex("lepton1Idx"));
        const auto zL2 = zTable->columnData<int>(zTable->columnIndex("lepton2Idx"));
        bool candidateIndicesValid = true;
        for (int zIndex : zIndices) {
          if (zIndex < 0 || static_cast<size_t>(zIndex) >= zTable->size()) {
            candidateIndicesValid = false;
            continue;
          }
          constituentLeptons.insert(zL1[zIndex]);
          constituentLeptons.insert(zL2[zIndex]);
        }
        // Fill in canonical order directly and validate all four references.
        if (candidateIndicesValid) {
          size_t slot = 0;
          for (int zIndex : zIndices) {
            fit.leptonIdx[slot++] = zL1[zIndex];
            fit.leptonIdx[slot++] = zL2[zIndex];
          }
        }
        candidateIndicesValid = candidateIndicesValid && constituentLeptons.size() == 4;
        for (int index : fit.leptonIdx)
          candidateIndicesValid = candidateIndicesValid && index >= 0 && static_cast<size_t>(index) < leptonTable->size();
        if (!candidateIndicesValid) {
          fit.fitStatus = kInvalidCandidateRefs;
        } else {
          const auto sourceType = leptonTable->columnData<int>(leptonTable->columnIndex("sourceType"));
          const auto sourceIdx = leptonTable->columnData<int>(leptonTable->columnIndex("sourceIdx"));
          const auto sourceProductId = leptonTable->columnData<int>(leptonTable->columnIndex("sourceProductId"));
          const auto sourceProcessIndex = leptonTable->columnData<int>(leptonTable->columnIndex("sourceProcessIndex"));
          const auto sourceProductIndex = leptonTable->columnData<int>(leptonTable->columnIndex("sourceProductIndex"));
          std::array<LeptonTrack, 4> leptonTracks;
          for (size_t i = 0; i < 4; ++i) {
            const int li = fit.leptonIdx[i];
            const int type = sourceType[li];
            const int key = sourceIdx[li];
            if ((type != 0 && type != 1) || key < 0) {
              fit.invalidTrackMask |= 1 << i;
              continue;
            }
            const edm::ProductID expectedId = type == 0 ? muons.id() : electrons.id();
            if (sourceProductId[li] != static_cast<int>(expectedId.id()) ||
                sourceProcessIndex[li] != static_cast<int>(expectedId.processIndex()) ||
                sourceProductIndex[li] != static_cast<int>(expectedId.productIndex()) ||
                static_cast<size_t>(key) >= (type == 0 ? muons->size() : electrons->size())) {
              fit.invalidTrackMask |= 1 << i;
              continue;
            }
            try {
              if (type == 0) {
                const auto ref = (*muons)[key].muonBestTrack();
                if (ref.isNonnull() && ref.isAvailable()) {
                  leptonTracks[i].track = ref.get();
                  leptonTracks[i].id = identity(ref.id(), ref.key(), ref.get(), ref.isTransient());
                  leptonTracks[i].referenceValid = true;
                  // CMSSW_15_1_X provides build(const TrackRef&) and
                  // build(const GsfTrackRef&); both produce TransientTracks
                  // accepted by KalmanVertexFitter::vertex(vector<TransientTrack>).
                  leptonTracks[i].transient = setup.getData(transientTrackBuilderToken_).build(ref);
                }
              } else {
                const auto ref = (*electrons)[key].gsfTrack();
                if (ref.isNonnull() && ref.isAvailable()) {
                  leptonTracks[i].track = ref.get();
                  leptonTracks[i].id = identity(ref.id(), ref.key(), ref.get(), ref.isTransient());
                  leptonTracks[i].referenceValid = true;
                  leptonTracks[i].transient = setup.getData(transientTrackBuilderToken_).build(ref);
                }
              }
            } catch (const std::exception&) {
              // Keep the original ref validity separate from transient-track
              // construction failure; the latter is reported as invalidTrack.
            }
            if (!leptonTracks[i].referenceValid || !leptonTracks[i].track) {
              fit.missingTrackMask |= 1 << i;
              continue;
            }
            if (!leptonTracks[i].transient.isValid()) {
              fit.invalidTrackMask |= 1 << i;
              continue;
            }
            leptonTracks[i].transientValid = true;
          }
          std::map<TrackIdentity, int> firstTrackForIdentity;
          for (size_t i = 0; i < 4; ++i) {
            if (!leptonTracks[i].referenceValid) continue;
            auto inserted = firstTrackForIdentity.emplace(leptonTracks[i].id, static_cast<int>(i));
            if (inserted.second && leptonTracks[i].transientValid) {
              ++fit.nUsableTracks;
            } else if (!inserted.second) {
              fit.duplicateTrackMask |= (1 << i) | (1 << inserted.first->second);
            }
          }
          if (fit.missingTrackMask) {
            fit.fitStatus = kMissingLeptonTracks;
          } else if (fit.duplicateTrackMask) {
            fit.fitStatus = kDuplicateLeptonTracks;
          } else if (fit.invalidTrackMask || fit.nUsableTracks != 4) {
            fit.fitStatus = kInvalidTransientTracks;
          } else {
            std::vector<reco::TransientTrack> transientTracks;
            transientTracks.reserve(4);
            for (const auto& leptonTrack : leptonTracks) transientTracks.push_back(leptonTrack.transient);
            try {
              const auto fitted = fitter_.vertex(transientTracks);
              if (!fitted.isValid()) {
                fit.fitStatus = kInvalidVertexFit;
              } else {
                const auto fittedPosition = fitted.position();
                const auto fittedCovariance = RecoVertex::convertError(fitted.error());
                const double chi2 = fitted.totalChiSquared();
                const double ndof = fitted.degreesOfFreedom();
                if (!std::isfinite(fittedPosition.x()) || !std::isfinite(fittedPosition.y()) ||
                    !std::isfinite(fittedPosition.z()) || !std::isfinite(chi2) || chi2 < 0. ||
                    !std::isfinite(ndof) || ndof <= 0. ||
                    !storeFinite(fittedPosition.x(), fit.x) || !storeFinite(fittedPosition.y(), fit.y) ||
                    !storeFinite(fittedPosition.z(), fit.z) || !storeFinite(chi2, fit.chi2) ||
                    !storeFinite(ndof, fit.ndof)) {
                  fit.fitStatus = kInvalidFitNumerics;
                } else {
                  fit.fitValid = 1;
                  fit.fitStatus = kFitSuccess;
                  const double covarianceValues[] = {fittedCovariance(0, 0), fittedCovariance(0, 1),
                                                     fittedCovariance(0, 2), fittedCovariance(1, 1),
                                                     fittedCovariance(1, 2), fittedCovariance(2, 2)};
                  bool covarianceFinite = true;
                  for (double value : covarianceValues) covarianceFinite = covarianceFinite && std::isfinite(value) &&
                                                                            std::isfinite(static_cast<float>(value));
                  if (covarianceFinite) {
                    for (size_t i = 0; i < fit.covariance.size(); ++i)
                      fit.covariance[i] = static_cast<float>(covarianceValues[i]);
                    reco::Vertex::Error serializedCovariance;
                    serializedCovariance(0, 0) = fit.covariance[0]; serializedCovariance(0, 1) = fit.covariance[1];
                    serializedCovariance(0, 2) = fit.covariance[2]; serializedCovariance(1, 0) = fit.covariance[1];
                    serializedCovariance(1, 1) = fit.covariance[3]; serializedCovariance(1, 2) = fit.covariance[4];
                    serializedCovariance(2, 0) = fit.covariance[2]; serializedCovariance(2, 1) = fit.covariance[4];
                    serializedCovariance(2, 2) = fit.covariance[5];
                    fit.covarianceValid = positiveSemidefinite(serializedCovariance);
                  }
                  const int ndofInt = static_cast<int>(std::lround(ndof));
                  if (ndofInt > 0 && std::abs(ndof - ndofInt) < 1.e-6) {
                    fit.probabilityValid = storeFinite(TMath::Prob(chi2, ndofInt), fit.probability);
                  }
                }
              }
            } catch (const std::exception&) {
              fit.fitStatus = kInvalidFitNumerics;
              fit.fitValid = 0;
            }
          }
        }
      }
    }

    reco::Vertex fitVertex;
    if (fit.fitValid) {
      reco::Vertex::Error covariance;
      for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j) covariance(i, j) = 0.;
      if (fit.covarianceValid) {
        covariance(0, 0) = fit.covariance[0]; covariance(0, 1) = fit.covariance[1]; covariance(0, 2) = fit.covariance[2];
        covariance(1, 0) = fit.covariance[1]; covariance(1, 1) = fit.covariance[3]; covariance(1, 2) = fit.covariance[4];
        covariance(2, 0) = fit.covariance[2]; covariance(2, 1) = fit.covariance[4]; covariance(2, 2) = fit.covariance[5];
      }
      fitVertex = reco::Vertex(reco::Vertex::Point(fit.x, fit.y, fit.z), covariance, fit.chi2, fit.ndof, 4);
    }

    std::set<int> constituentSet;
    if (bestHiggsFound && fit.fitStatus != kInvalidCandidateRefs && fit.leptonIdx[0] >= 0 &&
        fit.leptonIdx[1] >= 0 && fit.leptonIdx[2] >= 0 && fit.leptonIdx[3] >= 0)
      constituentSet.insert(fit.leptonIdx.begin(), fit.leptonIdx.end());
    std::map<int, std::set<int>> unambiguousLeptonsByTrack;
    std::map<int, std::set<int>> ambiguousLeptonsByTrack;
    std::map<int, std::set<int>> collidingLeptonsByTrack;
    if (leptonLinks.isValid() && tracks.isValid() && bestHiggsFound) {
      const auto linkLepton = leptonLinks->columnData<int>(leptonLinks->columnIndex("ctxLeptonIdx"));
      const auto linkTrack = leptonLinks->columnData<int>(leptonLinks->columnIndex("filteredTrackIdx"));
      const auto linkMultiplicity = leptonLinks->columnData<int>(leptonLinks->columnIndex("nLeptonsOnFilteredTrack"));
      const auto linkExact = leptonLinks->columnData<int>(leptonLinks->columnIndex("exactMatchValid"));
      const auto linkAmbiguous = leptonLinks->columnData<int>(leptonLinks->columnIndex("isAmbiguous"));
      const auto linkTrackMappingValid = leptonLinks->columnData<int>(leptonLinks->columnIndex("trackMappingValid"));
      const auto linkFilteredMappingValid = leptonLinks->columnData<int>(leptonLinks->columnIndex("filteredMappingValid"));
      for (size_t row = 0; row < leptonLinks->size(); ++row) {
        const int li = linkLepton[row], ti = linkTrack[row];
        if (!linkExact[row] || ti < 0 || static_cast<size_t>(ti) >= tracks->size() || !constituentSet.count(li)) continue;
        if (linkAmbiguous[row]) ambiguousLeptonsByTrack[ti].insert(li);
        if (linkMultiplicity[row] > 1) collidingLeptonsByTrack[ti].insert(li);
        if (!linkAmbiguous[row] && linkTrackMappingValid[row] && linkFilteredMappingValid[row] &&
            linkMultiplicity[row] == 1)
          unambiguousLeptonsByTrack[ti].insert(li);
      }
    }
    const bool overlapInputsValid = bestHiggsFound && constituentSet.size() == 4 && leptonLinks.isValid() && tracks.isValid();

    std::vector<int> trackIdxOut, trackHiggsVertexValidOut;
    std::vector<float> trackDxyOut, trackDzOut, trackDxyTrackErrorOut, trackDxyInclusiveErrorOut;
    std::vector<float> trackDzTrackErrorOut, trackDzInclusiveErrorOut;
    std::vector<float> trackIP3DOut, trackIP3DTrackErrorOut, trackIP3DInclusiveErrorOut, trackIP3DSigOut;
    std::vector<int> trackDxyValidOut, trackDzValidOut, trackDxyTrackErrorValidOut, trackDxyInclusiveErrorValidOut;
    std::vector<int> trackDzTrackErrorValidOut, trackDzInclusiveErrorValidOut;
    std::vector<int> trackIP3DValidOut, trackIP3DTrackErrorValidOut, trackIP3DInclusiveErrorValidOut, trackIP3DSigValidOut;
    std::vector<int> trackOverlapValidOut, trackOverlapOut, trackOverlapAmbiguousOut, trackOverlapCollisionOut;
    std::vector<int> trackConstituentMultiplicityOut;
    const size_t nTracks = tracks.isValid() ? tracks->size() : 0;
    for (size_t i = 0; i < nTracks; ++i) {
      ImpactGeometry geometry;
      if (fit.fitValid) {
        try {
          const auto transient = setup.getData(transientTrackBuilderToken_).build((*tracks)[i]);
          geometry = impactGeometry((*tracks)[i], transient, fitVertex, fit.covarianceValid);
        } catch (const std::exception&) {
          // Keep explicit invalid sentinels for this track row.
        }
      }
      trackIdxOut.push_back(static_cast<int>(i)); trackHiggsVertexValidOut.push_back(fit.fitValid);
      trackDxyOut.push_back(geometry.dxy); trackDzOut.push_back(geometry.dz);
      trackDxyTrackErrorOut.push_back(geometry.dxyTrackError); trackDxyInclusiveErrorOut.push_back(geometry.dxyErrorInclusive);
      trackDzTrackErrorOut.push_back(geometry.dzTrackError); trackDzInclusiveErrorOut.push_back(geometry.dzErrorInclusive);
      trackIP3DOut.push_back(geometry.ip3d); trackIP3DTrackErrorOut.push_back(geometry.ip3dTrackError);
      trackIP3DInclusiveErrorOut.push_back(geometry.ip3dErrorInclusive); trackIP3DSigOut.push_back(geometry.ip3dSignificance);
      trackDxyValidOut.push_back(geometry.dxyValid); trackDzValidOut.push_back(geometry.dzValid);
      trackDxyTrackErrorValidOut.push_back(geometry.dxyTrackErrorValid); trackDxyInclusiveErrorValidOut.push_back(geometry.dxyErrorInclusiveValid);
      trackDzTrackErrorValidOut.push_back(geometry.dzTrackErrorValid); trackDzInclusiveErrorValidOut.push_back(geometry.dzErrorInclusiveValid);
      trackIP3DValidOut.push_back(geometry.ip3dValid); trackIP3DTrackErrorValidOut.push_back(geometry.ip3dTrackErrorValid);
      trackIP3DInclusiveErrorValidOut.push_back(geometry.ip3dErrorInclusiveValid); trackIP3DSigValidOut.push_back(geometry.ip3dSignificanceValid);
      trackOverlapValidOut.push_back(overlapInputsValid);
      const bool hasExactOverlap = unambiguousLeptonsByTrack.count(static_cast<int>(i));
      const bool hasAmbiguousOverlap = ambiguousLeptonsByTrack.count(static_cast<int>(i));
      const bool hasCollision = collidingLeptonsByTrack.count(static_cast<int>(i));
      trackOverlapOut.push_back(hasExactOverlap);
      trackOverlapAmbiguousOut.push_back(hasAmbiguousOverlap);
      trackOverlapCollisionOut.push_back(hasCollision);
      trackConstituentMultiplicityOut.push_back(hasExactOverlap ?
          static_cast<int>(unambiguousLeptonsByTrack[static_cast<int>(i)].size()) : 0);
    }

    std::vector<int> seedIdxOut, seedRankOut, seedHiggsIdxOut, seedTrk1Out, seedTrk2Out;
    std::vector<int> seedPositionValidOut, seedUncertaintyValidOut, seedLxyErrorValidOut, seedL3DErrorValidOut;
    std::vector<int> seedCos2DValidOut, seedCos3DValidOut;
    std::vector<float> seedLxyOut, seedLxyErrorOut, seedLxySigOut, seedL3DOut, seedL3DErrorOut, seedL3DSigOut;
    std::vector<float> seedCos2DOut, seedCos3DOut;
    std::vector<int> seedOverlapValidOut, seedHasOverlapOut, seedHasAmbiguousOverlapOut, seedHasCollisionOut;
    std::vector<int> seedOverlapMaskOut, seedAmbiguousMaskOut, seedCollisionMaskOut;
    const size_t nSeeds = seeds.isValid() ? seeds->size() : 0;
    for (size_t i = 0; i < nSeeds; ++i) {
      const auto rank = seeds->columnData<int>(seeds->columnIndex("rank"));
      const auto trk1 = seeds->columnData<int>(seeds->columnIndex("trk1Idx"));
      const auto trk2 = seeds->columnData<int>(seeds->columnIndex("trk2Idx"));
      const auto fitValid = seeds->columnData<int>(seeds->columnIndex("vtxFitValid"));
      const auto covValid = seeds->columnData<int>(seeds->columnIndex("vtxCovarianceValid"));
      const auto vx = seeds->columnData<float>(seeds->columnIndex("vtxX"));
      const auto vy = seeds->columnData<float>(seeds->columnIndex("vtxY"));
      const auto vz = seeds->columnData<float>(seeds->columnIndex("vtxZ"));
      const auto cxx = seeds->columnData<float>(seeds->columnIndex("vtxCovXX"));
      const auto cxy = seeds->columnData<float>(seeds->columnIndex("vtxCovXY"));
      const auto cxz = seeds->columnData<float>(seeds->columnIndex("vtxCovXZ"));
      const auto cyy = seeds->columnData<float>(seeds->columnIndex("vtxCovYY"));
      const auto cyz = seeds->columnData<float>(seeds->columnIndex("vtxCovYZ"));
      const auto czz = seeds->columnData<float>(seeds->columnIndex("vtxCovZZ"));
      const auto pt = seeds->columnData<float>(seeds->columnIndex("pt"));
      const auto eta = seeds->columnData<float>(seeds->columnIndex("eta"));
      const auto phi = seeds->columnData<float>(seeds->columnIndex("phi"));
      reco::Vertex::Error seedCovariance;
      seedCovariance(0, 0) = cxx[i]; seedCovariance(0, 1) = cxy[i]; seedCovariance(0, 2) = cxz[i];
      seedCovariance(1, 0) = cxy[i]; seedCovariance(1, 1) = cyy[i]; seedCovariance(1, 2) = cyz[i];
      seedCovariance(2, 0) = cxz[i]; seedCovariance(2, 1) = cyz[i]; seedCovariance(2, 2) = czz[i];
      const bool seedPositionValid = fitValid[i] && std::isfinite(vx[i]) && std::isfinite(vy[i]) &&
                                     std::isfinite(vz[i]) && vx[i] > kInvalid && vy[i] > kInvalid && vz[i] > kInvalid;
      const bool seedCovarianceIsValid = covValid[i] && positiveSemidefinite(seedCovariance);
      SeedGeometry geometry;
      if (fit.fitValid && seedPositionValid) {
        geometry = seedGeometry(vx[i], vy[i], vz[i], seedCovariance, seedCovarianceIsValid,
                                pt[i], eta[i], phi[i], fitVertex, fit.covarianceValid);
      }
      int overlapMask = 0, ambiguousMask = 0, collisionMask = 0;
      bool seedTrackRefsValid = tracks.isValid();
      for (int sub = 0; sub < 2; ++sub) {
        const int trackIdx = sub == 0 ? trk1[i] : trk2[i];
        if (!tracks.isValid() || trackIdx < 0 || static_cast<size_t>(trackIdx) >= nTracks) {
          seedTrackRefsValid = false;
          continue;
        }
        if (trackOverlapOut[trackIdx]) overlapMask |= 1 << sub;
        if (trackOverlapAmbiguousOut[trackIdx]) ambiguousMask |= 1 << sub;
        if (trackOverlapCollisionOut[trackIdx]) collisionMask |= 1 << sub;
      }
      seedIdxOut.push_back(static_cast<int>(i)); seedRankOut.push_back(rank[i]);
      seedHiggsIdxOut.push_back(fit.higgsIdx);
      seedTrk1Out.push_back(trk1[i]); seedTrk2Out.push_back(trk2[i]);
      seedPositionValidOut.push_back(geometry.positionValid); seedUncertaintyValidOut.push_back(geometry.uncertaintyValid);
      seedLxyErrorValidOut.push_back(geometry.lxyErrorValid); seedL3DErrorValidOut.push_back(geometry.l3dErrorValid);
      seedCos2DValidOut.push_back(geometry.cosine2DValid); seedCos3DValidOut.push_back(geometry.cosine3DValid);
      seedLxyOut.push_back(geometry.lxy); seedLxyErrorOut.push_back(geometry.lxyError); seedLxySigOut.push_back(geometry.lxySignificance);
      seedL3DOut.push_back(geometry.l3d); seedL3DErrorOut.push_back(geometry.l3dError); seedL3DSigOut.push_back(geometry.l3dSignificance);
      seedCos2DOut.push_back(geometry.cosPointing2D); seedCos3DOut.push_back(geometry.cosPointing3D);
      seedOverlapValidOut.push_back(overlapInputsValid && seedTrackRefsValid); seedHasOverlapOut.push_back(overlapMask != 0);
      seedHasAmbiguousOverlapOut.push_back(ambiguousMask != 0); seedOverlapMaskOut.push_back(overlapMask);
      seedAmbiguousMaskOut.push_back(ambiguousMask); seedCollisionMaskOut.push_back(collisionMask);
      seedHasCollisionOut.push_back(collisionMask != 0);
    }

    auto vertexTable = std::make_unique<nanoaod::FlatTable>(1, "CtxHiggsVertex", true);
#define ADD_VERTEX(TYPE, NAME, VALUE, DOC) vertexTable->addColumn<TYPE>(NAME, std::vector<TYPE>{VALUE}, DOC)
    ADD_VERTEX(int, "higgsIdx", fit.higgsIdx, "Best CtxHiggs row, or -1 if absent");
    for (int i = 0; i < 4; ++i)
      vertexTable->addColumn<int>("lepton" + std::to_string(i) + "Idx", std::vector<int>{fit.leptonIdx[i]},
                                  "CtxLepton constituent row in Z1 then Z2 order");
    ADD_VERTEX(int, "fitValid", fit.fitValid, "1 when the unconstrained four-track vertex fit returned finite position and quality");
    ADD_VERTEX(int, "fitStatus", fit.fitStatus, "0 missing fit input, 1 no best Higgs, 2 invalid candidate refs, 3 missing lepton tracks, 4 duplicate track refs, 5 invalid source/transient track, 6 invalid fit, 7 invalid numerics, 8 success");
    ADD_VERTEX(int, "nInputTracks", fit.nInputTracks, "Four original lepton tracks required");
    ADD_VERTEX(int, "nUsableTracks", fit.nUsableTracks, "Distinct original PAT lepton tracks with valid transient tracks");
    ADD_VERTEX(int, "missingInputMask", fit.missingInputMask, "Bits: Higgs, Z, lepton, muon, electron, links, filtered tracks, Seed input");
    ADD_VERTEX(int, "missingTrackMask", fit.missingTrackMask, "Bit i set when constituent lepton i has no available original PAT track");
    ADD_VERTEX(int, "invalidTrackMask", fit.invalidTrackMask, "Bit i set for an invalid source identity or transient track");
    ADD_VERTEX(int, "duplicateTrackMask", fit.duplicateTrackMask, "Bits mark constituent slots sharing an original PAT track reference");
    ADD_VERTEX(int, "covarianceValid", fit.covarianceValid, "Fit covariance is finite and positive semidefinite");
    ADD_VERTEX(int, "probabilityValid", fit.probabilityValid, "Fit probability is finite and ndof is a positive integer");
    ADD_VERTEX(float, "x", fit.x, "Fitted x [cm]"); ADD_VERTEX(float, "y", fit.y, "Fitted y [cm]"); ADD_VERTEX(float, "z", fit.z, "Fitted z [cm]");
    ADD_VERTEX(float, "covXX", fit.covariance[0], "Fit covariance xx [cm^2]"); ADD_VERTEX(float, "covXY", fit.covariance[1], "Fit covariance xy [cm^2]");
    ADD_VERTEX(float, "covXZ", fit.covariance[2], "Fit covariance xz [cm^2]"); ADD_VERTEX(float, "covYY", fit.covariance[3], "Fit covariance yy [cm^2]");
    ADD_VERTEX(float, "covYZ", fit.covariance[4], "Fit covariance yz [cm^2]"); ADD_VERTEX(float, "covZZ", fit.covariance[5], "Fit covariance zz [cm^2]");
    ADD_VERTEX(float, "chi2", fit.chi2, "Unconstrained four-track Kalman fit chi-square");
    ADD_VERTEX(float, "ndof", fit.ndof, "Unconstrained four-track Kalman fit degrees of freedom");
    ADD_VERTEX(float, "probability", fit.probability, "Chi-square fit probability");
#undef ADD_VERTEX
    event.put(std::move(vertexTable), "CtxHiggsVertex");

    auto trackTable = std::make_unique<nanoaod::FlatTable>(nTracks, "CtxTrackHiggs", false);
#define ADD_TRACK(TYPE, NAME, DATA, DOC) trackTable->addColumn<TYPE>(NAME, DATA, DOC)
    ADD_TRACK(int, "trackIdx", trackIdxOut, "Row index aligned with filteredTracks/NanoAOD track");
    ADD_TRACK(int, "higgsVertexValid", trackHiggsVertexValidOut, "CtxHiggsVertex fitValid");
    ADD_TRACK(float, "dxy", trackDxyOut, "Signed track dxy relative to CtxHiggsVertex [cm]");
    ADD_TRACK(float, "dz", trackDzOut, "Signed track dz relative to CtxHiggsVertex [cm]");
    ADD_TRACK(int, "dxyValid", trackDxyValidOut, "dxy is finite"); ADD_TRACK(int, "dzValid", trackDzValidOut, "dz is finite");
    ADD_TRACK(float, "dxyTrackError", trackDxyTrackErrorOut, "Track-only dxy uncertainty [cm]");
    ADD_TRACK(float, "dxyErrorInclusive", trackDxyInclusiveErrorOut, "Track and fitted-vertex dxy uncertainty [cm], zero cross-correlation assumption");
    ADD_TRACK(float, "dzTrackError", trackDzTrackErrorOut, "Track-only dz uncertainty from TrackBase covariance propagation [cm]");
    ADD_TRACK(float, "dzErrorInclusive", trackDzInclusiveErrorOut, "Track and fitted-vertex dz uncertainty [cm], zero cross-correlation assumption");
    ADD_TRACK(int, "dxyTrackErrorValid", trackDxyTrackErrorValidOut, "Track-only dxy uncertainty valid");
    ADD_TRACK(int, "dxyErrorInclusiveValid", trackDxyInclusiveErrorValidOut, "Inclusive dxy uncertainty valid");
    ADD_TRACK(int, "dzTrackErrorValid", trackDzTrackErrorValidOut, "Track-only dz uncertainty valid");
    ADD_TRACK(int, "dzErrorInclusiveValid", trackDzInclusiveErrorValidOut, "Inclusive dz uncertainty valid");
    ADD_TRACK(float, "ip3d", trackIP3DOut, "Absolute 3D impact parameter from transient-track extrapolation [cm]");
    ADD_TRACK(float, "ip3dTrackError", trackIP3DTrackErrorOut, "Track-only 3D IP uncertainty [cm]");
    ADD_TRACK(float, "ip3dErrorInclusive", trackIP3DInclusiveErrorOut, "Track and fitted-vertex 3D IP uncertainty [cm]");
    ADD_TRACK(float, "ip3dSignificance", trackIP3DSigOut, "ip3d / vertex-inclusive uncertainty");
    ADD_TRACK(int, "ip3dValid", trackIP3DValidOut, "3D impact parameter valid");
    ADD_TRACK(int, "ip3dTrackErrorValid", trackIP3DTrackErrorValidOut, "Track-only 3D IP uncertainty valid");
    ADD_TRACK(int, "ip3dErrorInclusiveValid", trackIP3DInclusiveErrorValidOut, "Vertex-inclusive 3D IP uncertainty valid");
    ADD_TRACK(int, "ip3dSignificanceValid", trackIP3DSigValidOut, "3D IP significance valid");
    ADD_TRACK(int, "higgsOverlapValid", trackOverlapValidOut, "Best Higgs and exact Phase C link inputs are available");
    ADD_TRACK(int, "isHiggsLeptonTrack", trackOverlapOut, "Unique exact Phase C link to one of the four best-Higgs leptons");
    ADD_TRACK(int, "higgsOverlapAmbiguous", trackOverlapAmbiguousOut, "An ambiguous exact Phase C constituent link also identifies this track");
    ADD_TRACK(int, "higgsOverlapCollision", trackOverlapCollisionOut, "More than one distinct exact-matched lepton maps to this filtered track");
    ADD_TRACK(int, "nHiggsLeptonMatches", trackConstituentMultiplicityOut, "Distinct best-Higgs lepton rows passing all conservative Phase C.1 overlap requirements");
#undef ADD_TRACK
    event.put(std::move(trackTable), "CtxTrackHiggs");

    auto seedTable = std::make_unique<nanoaod::FlatTable>(nSeeds, "CtxSeedHiggs", false);
#define ADD_SEED(TYPE, NAME, DATA, DOC) seedTable->addColumn<TYPE>(NAME, DATA, DOC)
    ADD_SEED(int, "seedIdx", seedIdxOut, "Row index in existing Seed table");
    ADD_SEED(int, "rank", seedRankOut, "Existing Seed rank; not recomputed");
    ADD_SEED(int, "higgsIdx", seedHiggsIdxOut, "Best CtxHiggs row used as the reference, or -1 if absent");
    ADD_SEED(int, "trk1Idx", seedTrk1Out, "Existing filtered graph track index");
    ADD_SEED(int, "trk2Idx", seedTrk2Out, "Existing filtered graph track index");
    ADD_SEED(int, "positionValid", seedPositionValidOut, "Seed fit and four-lepton vertex positions are valid");
    ADD_SEED(int, "uncertaintyValid", seedUncertaintyValidOut, "Both seed and Higgs covariance permit displacement uncertainties");
    ADD_SEED(int, "lxyErrorValid", seedLxyErrorValidOut, "Transverse displacement uncertainty and significance valid");
    ADD_SEED(int, "l3dErrorValid", seedL3DErrorValidOut, "3D displacement uncertainty and significance valid");
    ADD_SEED(float, "lxy", seedLxyOut, "Transverse displacement from four-lepton vertex to existing seed vertex [cm]");
    ADD_SEED(float, "lxyError", seedLxyErrorOut, "Uncertainty from summed seed and Higgs covariances [cm]");
    ADD_SEED(float, "lxySignificance", seedLxySigOut, "lxy / lxyError");
    ADD_SEED(float, "l3d", seedL3DOut, "3D displacement from four-lepton vertex to existing seed vertex [cm]");
    ADD_SEED(float, "l3dError", seedL3DErrorOut, "Uncertainty from summed seed and Higgs covariances [cm]");
    ADD_SEED(float, "l3dSignificance", seedL3DSigOut, "l3d / l3dError");
    ADD_SEED(float, "cosPointing2D", seedCos2DOut, "Transverse pointing cosine using existing seed momentum");
    ADD_SEED(float, "cosPointing3D", seedCos3DOut, "3D pointing cosine using existing seed momentum");
    ADD_SEED(int, "cosPointing2DValid", seedCos2DValidOut, "Transverse pointing cosine valid");
    ADD_SEED(int, "cosPointing3DValid", seedCos3DValidOut, "3D pointing cosine valid");
    ADD_SEED(int, "higgsOverlapValid", seedOverlapValidOut, "Best-Higgs constituent classification inputs are available");
    ADD_SEED(int, "hasHiggsLeptonTrack", seedHasOverlapOut, "Either existing seed track is a unique exact Higgs-lepton track");
    ADD_SEED(int, "hasAmbiguousHiggsLeptonOverlap", seedHasAmbiguousOverlapOut, "Either seed track has an ambiguous constituent link");
    ADD_SEED(int, "hasHiggsLeptonCollision", seedHasCollisionOut, "Either seed track has a filtered-track collision with a best-Higgs lepton");
    ADD_SEED(int, "higgsLeptonTrackMask", seedOverlapMaskOut, "Bit 0/1: trk1/trk2 has a unique exact Higgs-lepton link");
    ADD_SEED(int, "ambiguousHiggsLeptonMask", seedAmbiguousMaskOut, "Bit 0/1: trk1/trk2 has an ambiguous Higgs-lepton link");
    ADD_SEED(int, "higgsLeptonCollisionMask", seedCollisionMaskOut, "Bit 0/1: trk1/trk2 has a mapped multi-lepton collision");
#undef ADD_SEED
    event.put(std::move(seedTable), "CtxSeedHiggs");
  }

  edm::EDGetTokenT<pat::MuonCollection> muonsToken_;
  edm::EDGetTokenT<pat::ElectronCollection> electronsToken_;
  edm::EDGetTokenT<nanoaod::FlatTable> higgsToken_, zToken_, leptonToken_, leptonLinksToken_, seedsToken_;
  edm::EDGetTokenT<reco::TrackCollection> tracksToken_;
  edm::ESGetToken<TransientTrackBuilder, TransientTrackRecord> transientTrackBuilderToken_;
  KalmanVertexFitter fitter_;
};

DEFINE_FWK_MODULE(HiggsVertexContextProducer);
