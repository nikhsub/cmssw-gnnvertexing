#include "FWCore/Framework/interface/stream/EDProducer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"

#include "DataFormats/Common/interface/Handle.h"
#include "DataFormats/HepMCCandidate/interface/GenParticle.h"
#include "DataFormats/Math/interface/deltaR.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"
#include "SimDataFormats/GeneratorProducts/interface/LHEEventProduct.h"

#include <algorithm>
#include <cmath>
#include <functional>
#include <limits>
#include <cstddef>
#include <map>
#include <memory>
#include <numeric>
#include <queue>
#include <set>
#include <string>
#include <tuple>
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {
  constexpr float kMissing = -9999.f;

  int statusBits(const reco::GenStatusFlags& f) {
    return (f.isPrompt() << 0) | (f.isDecayedLeptonHadron() << 1) | (f.isTauDecayProduct() << 2) |
           (f.isPromptTauDecayProduct() << 3) | (f.isDirectTauDecayProduct() << 4) |
           (f.isDirectPromptTauDecayProduct() << 5) | (f.isDirectHadronDecayProduct() << 6) |
           (f.isHardProcess() << 7) | (f.fromHardProcess() << 8) | (f.isHardProcessTauDecayProduct() << 9) |
           (f.isDirectHardProcessTauDecayProduct() << 10) | (f.fromHardProcessBeforeFSR() << 11) |
           (f.isFirstCopy() << 12) | (f.isLastCopy() << 13) | (f.isLastCopyBeforeFSR() << 14);
  }

  bool hasBottomFlavor(int pdgId) {
    const int id = std::abs(pdgId);
    if (id == 5) return true;
    if (id < 100 || id >= 1000000000) return false;
    return (id / 10) % 10 == 5 || (id / 100) % 10 == 5 || (id / 1000) % 10 == 5;
  }

  bool hasCharmFlavor(int pdgId) {
    const int id = std::abs(pdgId);
    if (id < 100 || id >= 1000000000) return false;
    return (id / 10) % 10 == 4 || (id / 100) % 10 == 4 || (id / 1000) % 10 == 4;
  }

  bool isHadronPdg(int pdgId) {
    const int id = std::abs(pdgId);
    return id >= 100 && id < 1000000000;
  }

  // HepMC/GenParticle status 4 denotes an incoming beam particle. Beam
  // protons can occur in the stored production ancestry of every final-state
  // photon, but are not hadron-decay parents for photon dressing.
  bool isIncomingBeamParticle(const reco::GenParticle& particle) {
    return particle.status() == 4;
  }

  bool finiteP4(const reco::Candidate::LorentzVector& p4) {
    return std::isfinite(p4.px()) && std::isfinite(p4.py()) && std::isfinite(p4.pz()) && std::isfinite(p4.energy());
  }

  struct CopyChain {
    int pdgId = 0;
    std::vector<int> members;
    int first = -1;
    int last = -1;
    int ambiguous = 0;
    int branching = 0;
    int cycle = 0;
  };

  class GenGraph {
  public:
    explicit GenGraph(const reco::GenParticleCollection& input)
        : particles(input), mothers(input.size()), daughters(input.size()), unresolvedMother(input.size(), 0),
          unresolvedDaughter(input.size(), 0), chainOf(input.size(), -1) {
      std::unordered_map<const reco::Candidate*, int> index;
      index.reserve(input.size());
      for (size_t i = 0; i < input.size(); ++i) index.emplace(&input[i], static_cast<int>(i));
      for (size_t i = 0; i < input.size(); ++i) {
        const auto& p = input[i];
        for (size_t j = 0; j < p.numberOfMothers(); ++j) {
          const auto found = index.find(p.mother(j));
          if (found != index.end()) {
            mothers[i].push_back(found->second);
            daughters[found->second].push_back(static_cast<int>(i));
          } else unresolvedMother[i] = 1;
        }
        // Some input records expose daughter edges more completely than the
        // reciprocal mother list. Merge both views without duplicating edges.
        for (size_t j = 0; j < p.numberOfDaughters(); ++j) {
          const auto found = index.find(p.daughter(j));
          if (found != index.end()) {
            daughters[i].push_back(found->second);
            mothers[found->second].push_back(static_cast<int>(i));
          } else unresolvedDaughter[i] = 1;
        }
      }
      for (auto& v : mothers) { std::sort(v.begin(), v.end()); v.erase(std::unique(v.begin(), v.end()), v.end()); }
      for (auto& v : daughters) { std::sort(v.begin(), v.end()); v.erase(std::unique(v.begin(), v.end()), v.end()); }

      std::vector<int> parent(input.size());
      std::iota(parent.begin(), parent.end(), 0);
      auto root = [&parent](int i) {
        int r = i;
        while (parent[r] != r) r = parent[r];
        while (parent[i] != i) { const int next = parent[i]; parent[i] = r; i = next; }
        return r;
      };
      for (size_t i = 0; i < input.size(); ++i) {
        for (int m : mothers[i]) {
          if (input[m].pdgId() != input[i].pdgId()) continue;
          const int a = root(static_cast<int>(i)), b = root(m);
          if (a != b) parent[std::max(a, b)] = std::min(a, b);
        }
      }
      std::map<int, std::vector<int>> groups;
      for (size_t i = 0; i < input.size(); ++i) groups[root(static_cast<int>(i))].push_back(static_cast<int>(i));
      for (auto& entry : groups) {
        CopyChain chain;
        chain.members = std::move(entry.second);
        chain.pdgId = input[chain.members.front()].pdgId();
        std::set<int> starts, ends;
        const std::unordered_set<int> memberSet(chain.members.begin(), chain.members.end());
        for (int i : chain.members) {
          bool hasSameMother = false, hasSameDaughter = false;
          for (int m : mothers[i]) hasSameMother |= memberSet.count(m) && input[m].pdgId() == chain.pdgId;
          for (int d : daughters[i]) hasSameDaughter |= memberSet.count(d) && input[d].pdgId() == chain.pdgId;
          if (!hasSameMother) starts.insert(i);
          if (!hasSameDaughter) ends.insert(i);
        }
        chain.first = starts.empty() ? chain.members.front() : *starts.begin();
        chain.last = ends.empty() ? chain.members.back() : *ends.begin();
        chain.ambiguous = starts.size() != 1 || ends.size() != 1;
        std::map<int, int> indegree, outdegree;
        for (int i : chain.members) { indegree[i] = 0; outdegree[i] = 0; }
        for (int i : chain.members) for (int d : daughters[i]) {
          if (memberSet.count(d) && input[d].pdgId() == chain.pdgId) {
            ++outdegree[i]; ++indegree[d];
          }
        }
        std::queue<int> roots;
        for (int i : chain.members) {
          if (outdegree[i] > 1 || indegree[i] > 1) chain.branching = 1;
          if (indegree[i] == 0) roots.push(i);
        }
        int visited = 0;
        while (!roots.empty()) {
          const int i = roots.front(); roots.pop(); ++visited;
          for (int d : daughters[i]) if (memberSet.count(d) && input[d].pdgId() == chain.pdgId)
            if (--indegree[d] == 0) roots.push(d);
        }
        chain.cycle = visited != static_cast<int>(chain.members.size());
        chain.ambiguous |= chain.branching || chain.cycle;
        const int chainIndex = static_cast<int>(chains.size());
        for (int i : chain.members) chainOf[i] = chainIndex;
        chains.push_back(std::move(chain));
      }
    }

    std::vector<int> ancestorParticles(int chainIdx) const { return traverse(chainIdx, true); }
    std::vector<int> descendantParticles(int chainIdx) const { return traverse(chainIdx, false); }

    std::set<int> ancestorChains(int chainIdx) const {
      std::set<int> out;
      for (int p : ancestorParticles(chainIdx)) if (chainOf[p] != chainIdx) out.insert(chainOf[p]);
      return out;
    }
    std::set<int> descendantChains(int chainIdx) const {
      std::set<int> out;
      for (int p : descendantParticles(chainIdx)) if (chainOf[p] != chainIdx) out.insert(chainOf[p]);
      return out;
    }
    bool ancestryResolved(int chainIdx) const {
      for (int i : chains.at(chainIdx).members) if (unresolvedMother[i]) return false;
      for (int i : ancestorParticles(chainIdx)) if (unresolvedMother[i]) return false;
      return true;
    }
    bool descendantsResolved(int chainIdx) const {
      for (int i : chains.at(chainIdx).members) if (unresolvedDaughter[i]) return false;
      for (int i : descendantParticles(chainIdx))
        if (unresolvedDaughter[i] || unresolvedMother[i]) return false;
      return true;
    }
    const reco::GenParticleCollection& particles;
    std::vector<std::vector<int>> mothers, daughters;
    std::vector<unsigned char> unresolvedMother, unresolvedDaughter;
    std::vector<CopyChain> chains;
    std::vector<int> chainOf;

  private:
    std::vector<int> traverse(int chainIdx, bool up) const {
      std::vector<int> result;
      std::queue<int> pending;
      std::vector<unsigned char> seen(particles.size(), 0);
      const auto& chain = chains.at(chainIdx);
      for (int i : chain.members) {
        const auto& next = up ? mothers[i] : daughters[i];
        for (int j : next) if (!seen[j]) { seen[j] = 1; pending.push(j); }
      }
      while (!pending.empty()) {
        const int current = pending.front(); pending.pop();
        result.push_back(current);
        const auto& next = up ? mothers[current] : daughters[current];
        for (int j : next) if (!seen[j]) { seen[j] = 1; pending.push(j); }
      }
      return result;
    }
  };

  template <typename Row, typename T, typename Getter>
  void addColumn(nanoaod::FlatTable& table, const std::string& name, const std::vector<Row>& rows,
                 Getter getter, const std::string& doc) {
    std::vector<T> values;
    values.reserve(rows.size());
    for (const auto& row : rows) values.push_back(static_cast<T>(getter(row)));
    table.addColumn<T>(name, values, doc);
  }

  struct Vertex3 {
    float x = kMissing, y = kMissing, z = kMissing;
    int valid = 0;
    int ambiguous = 0;
  };

  Vertex3 productionVertex(const reco::GenParticle& p) {
    Vertex3 v;
    if (std::isfinite(p.vx()) && std::isfinite(p.vy()) && std::isfinite(p.vz())) {
      v.x = p.vx(); v.y = p.vy(); v.z = p.vz(); v.valid = 1;
    }
    return v;
  }

  Vertex3 decayVertex(const GenGraph& graph, const CopyChain& chain) {
    Vertex3 out;
    std::vector<int> children;
    for (int d : graph.daughters[chain.last]) if (graph.chainOf[d] != graph.chainOf[chain.last]) children.push_back(d);
    if (children.empty()) return out;
    const auto& first = graph.particles[children.front()];
    if (!std::isfinite(first.vx()) || !std::isfinite(first.vy()) || !std::isfinite(first.vz())) return out;
    out.x = first.vx(); out.y = first.vy(); out.z = first.vz(); out.valid = 1;
    for (int d : children) {
      const auto& p = graph.particles[d];
      if (!std::isfinite(p.vx()) || !std::isfinite(p.vy()) || !std::isfinite(p.vz()) ||
          std::abs(p.vx() - out.x) > 1.e-4 || std::abs(p.vy() - out.y) > 1.e-4 || std::abs(p.vz() - out.z) > 1.e-4)
        out.ambiguous = 1;
    }
    return out;
  }

  struct HiggsRow {
    int gen = -1, first = -1, last = -1, mother = -1, pdgId = 25, status = 0, flags = 0;
    int copyAmbiguous = 0, productionValid = 0, decayValid = 0, decayAmbiguous = 0, ancestryValid = 0, p4Valid = 0;
    int hard = 0, fromHard = 0;
    reco::Candidate::LorentzVector p4;
    Vertex3 production, decay;
  };
  struct ZRow {
    int gen = -1, first = -1, last = -1, mother = -1, higgs = -1, higgsAncestors = 0;
    int higgsAmbiguous = 0, higgsAncestryValid = 0, pdgId = 23, status = 0, flags = 0, decayClass = 0, decayAmbiguous = 0, p4Valid = 0;
    int directTau = 0, tauToE = 0, tauToMu = 0;
    reco::Candidate::LorentzVector p4;
  };
  struct LeptonRow {
    int gen = -1, first = -1, last = -1, mother = -1, pdgId = 0, charge = 0, z = -1, higgs = -1, tau = -1;
    int status = 0, flags = 0, decayClass = 0, ancestryValid = 0, ancestryAmbiguous = 0, p4Valid = 0, dressedP4Valid = 0;
    int terminalStatus1 = 0, nominalMatchEligible = 0, isDirectZDaughter = 0, isDirectTauProduct = 0;
    int nPhotons = 0, dressingAmbiguous = 0;
    Vertex3 production;
    reco::Candidate::LorentzVector bare, dressed;
  };
  struct CharmRow {
    int gen = -1, first = -1, last = -1, mother = -1, daughter = -1, pdgId = 4, status = 0, flags = 0;
    int nMothers = 0, nDaughters = 0, hard = 0, fromHard = 0, higgs = -1, nHiggsAncestors = 0;
    int bottom = -1, hasBottom = 0, commonHiggsAncestor = -1, hasCommonHiggsAncestor = 0;
    int associatedCandidate = 0, copyAmbiguous = 0, copyBranching = 0, copyCycle = 0, unresolvedReference = 0;
    int hardGen = -1, hardStatus = -1, hardFlags = 0, nHardCopies = 0, hardRole = 0, hardRoleValid = 0;
    int firstStatus = 0, firstFlags = 0, lastFlags = 0, firstP4Valid = 0, hardP4Valid = 0;
    int vertexValid = 0, ancestryValid = 0, descendantsValid = 0, ancestryAmbiguous = 0, p4Valid = 0;
    int nBottomAncestors = 0;
    reco::Candidate::LorentzVector p4, firstP4, lastP4, hardP4;
    Vertex3 vertex;
  };
  struct CharmHadronRow {
    int gen = -1, first = -1, last = -1, pdgId = 0, status = 0, flags = 0;
    int bottom = -1, fromBottom = 0, higgs = -1, hasCharmAncestor = 0, gv = -1, nGV = 0, gvAmbiguous = 0;
    int copyAmbiguous = 0, copyBranching = 0, copyCycle = 0, unresolvedReference = 0;
    int vertexValid = 0, ancestryValid = 0, descendantsValid = 0, ancestryAmbiguous = 0, p4Valid = 0;
    int nBottomAncestors = 0, nHiggsAncestors = 0;
    int nCharmAncestors = 0, multipleCharmAncestors = 0;
    reco::Candidate::LorentzVector p4;
    Vertex3 vertex;
    std::vector<int> gvRows;
  };
  struct CharmAncestryRow { int charm = -1, hadron = -1, gv = -1, status = 0, fromBottom = 0, ambiguous = 0; };
  struct CharmRelationRow { int charm = -1, gen = -1, relation = 0, relationIndex = -1; };
  struct CharmHardCopyRow { int charm = -1, gen = -1, status = 0, flags = 0, p4Valid = 0; reco::Candidate::LorentzVector p4; };
  struct LeptonZLinkRow { int lepton = -1, z = -1, tauGen = -1, ambiguous = 0; };
  struct CharmTrackLinkRow { int charm = -1, hadron = -1, gv = -1, daughter = -1, gen = -1, track = -1, trackHadronIdx = -1; };
  struct CharmSeedLinkRow { int charm = -1, hadron = -1, gv = -1, daughter = -1, track = -1, seed = -1, slot = -1; };
  struct CharmHadronGVRow { int hadron = -1, gv = -1, sourceGenPartIdx = -1; };
  struct CharmHadronCopyRow { int hadron = -1, gen = -1; };
  struct CharmSeedPairRow { int charm = -1, hadron = -1, gv = -1, seed = -1, track1 = -1, track2 = -1; };
  struct PhotonDressingRow {
    int gen = -1, z = -1, lepton = -1, nOptions = 0, nZOptions = 0;
    int nHadronAncestors = 0, nBeamAncestors = 0, hadronDecay = 0;
    int ancestryValid = 0, ancestryAmbiguous = 0, nominalAssigned = 0;
    float dr = kMissing;
  };
  struct GenMetaRow {
    int gen = -1, pdgId = 0, status = 0, flags = 0, copyChainIdx = -1;
    int nMothers = 0, nDaughters = 0, unresolvedMother = 0, unresolvedDaughter = 0, p4Valid = 0, vertexValid = 0;
    reco::Candidate::LorentzVector p4;
    Vertex3 vertex;
  };
  struct GenRelationRow { int src = -1, dst = -1, type = 0; };
  struct LHECharmRow { int lhe = -1, pdgId = 0, status = 0, role = 0, mother1 = -1, mother2 = -1; reco::Candidate::LorentzVector p4; int p4Valid = 0; };
  struct RecoMatchRow {
    int higgs = -1, reco = -1, genLepton = -1, gen = -1, z = -1, matched = 0, ambiguous = 0, tauMediated = 0;
    int nGenOptions = 0, nRecoOptions = 0;
    float dr = kMissing, relPt = kMissing;
  };
  struct SummaryRow {
    int inputMask = 0, genValid = 0, recoValid = 0, gvValid = 0, gvDaughtersValid = 0, gvTrackMatchValid = 0, seedValid = 0;
    int trackTruthValid = 0, lheValid = 0;
    int nGenParticles = 0, nHiggs = 0, nZ = 0, nLeptons = 0, nCharm = 0, nCharmHadrons = 0;
    int nCharmAssociations = 0, nCharmGVTracks = 0, nCharmSeeds = 0, nRecoMatches = 0;
    int nCharmHadronGV = 0, nCharmHadronCopies = 0, nCharmHardCopies = 0, nCharmSeedPairs = 0, nGenParticleMetadata = 0;
    int nLHEParticles = -1;
    int nGenParticleRelations = 0, nCharmLHE = 0, nPhotonDressing = 0;
  };
}

class GenHiggsContextProducer : public edm::stream::EDProducer<> {
public:
  explicit GenHiggsContextProducer(const edm::ParameterSet& cfg)
      : genToken_(consumes<reco::GenParticleCollection>(cfg.getParameter<edm::InputTag>("genParticles"))),
        higgsToken_(consumes<nanoaod::FlatTable>(cfg.getParameter<edm::InputTag>("recoHiggsTable"))),
        zToken_(consumes<nanoaod::FlatTable>(cfg.getParameter<edm::InputTag>("recoZTable"))),
        leptonToken_(consumes<nanoaod::FlatTable>(cfg.getParameter<edm::InputTag>("recoLeptonTable"))),
        gvToken_(consumes<nanoaod::FlatTable>(cfg.getParameter<edm::InputTag>("gvTable"))),
        gvDaughtersToken_(consumes<nanoaod::FlatTable>(cfg.getParameter<edm::InputTag>("gvDaughtersTable"))),
        gvDaughterMatchesToken_(consumes<nanoaod::FlatTable>(cfg.getParameter<edm::InputTag>("gvDaughterMatches"))),
        seedToken_(consumes<nanoaod::FlatTable>(cfg.getParameter<edm::InputTag>("seedTable"))),
        trackTruthToken_(mayConsume<nanoaod::FlatTable>(cfg.getParameter<edm::InputTag>("trackTruthTable"))),
        lheToken_(mayConsume<LHEEventProduct>(cfg.getParameter<edm::InputTag>("lheEvent"))),
        maxDeltaR_(cfg.getParameter<double>("maxDeltaR")), maxRelativePt_(cfg.getParameter<double>("maxRelativePt")) {
    produces<nanoaod::FlatTable>("GenHiggs"); produces<nanoaod::FlatTable>("GenZ");
    produces<nanoaod::FlatTable>("GenLepton"); produces<nanoaod::FlatTable>("GenLeptonZLink");
    produces<nanoaod::FlatTable>("GenAssociatedCharm"); produces<nanoaod::FlatTable>("GenCharmHadron");
    produces<nanoaod::FlatTable>("GenCharmAncestry"); produces<nanoaod::FlatTable>("GenCharmRelations");
    produces<nanoaod::FlatTable>("GenCharmTrackLink"); produces<nanoaod::FlatTable>("GenCharmSeedLink");
    produces<nanoaod::FlatTable>("GenCharmHadronGV"); produces<nanoaod::FlatTable>("GenCharmHadronCopies");
    produces<nanoaod::FlatTable>("GenAssociatedCharmHardCopies");
    produces<nanoaod::FlatTable>("GenCharmSeedPair"); produces<nanoaod::FlatTable>("GenParticleMetadata");
    produces<nanoaod::FlatTable>("GenParticleRelations"); produces<nanoaod::FlatTable>("GenCharmLHE");
    produces<nanoaod::FlatTable>("GenPhotonDressing");
    produces<nanoaod::FlatTable>("GenRecoLeptonMatch"); produces<nanoaod::FlatTable>("GenHiggsSummary");
  }

  static void fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
    edm::ParameterSetDescription desc;
    desc.add<edm::InputTag>("genParticles", edm::InputTag("customMergedGenParticles"));
    desc.add<edm::InputTag>("recoHiggsTable", edm::InputTag("higgsContextProducer", "CtxHiggs"));
    desc.add<edm::InputTag>("recoZTable", edm::InputTag("higgsContextProducer", "CtxZ"));
    desc.add<edm::InputTag>("recoLeptonTable", edm::InputTag("higgsContextProducer", "CtxLepton"));
    desc.add<edm::InputTag>("gvTable", edm::InputTag("genVertexTable", "GVTable"));
    desc.add<edm::InputTag>("gvDaughtersTable", edm::InputTag("genVertexTable", "GVDaughtersTable"));
    desc.add<edm::InputTag>("gvDaughterMatches", edm::InputTag("gvMatchTable", "GVDaughtersMatchTable"));
    desc.add<edm::InputTag>("seedTable", edm::InputTag("trackGNNSeedProducer", "Seed"));
    desc.add<edm::InputTag>("trackTruthTable", edm::InputTag("trackPairLabels", "track"));
    desc.add<edm::InputTag>("lheEvent", edm::InputTag("externalLHEProducer"));
    desc.add<double>("maxDeltaR", 0.1); desc.add<double>("maxRelativePt", 0.5);
    descriptions.add("genHiggsContextProducer", desc);
  }

private:
  void produce(edm::Event& event, const edm::EventSetup&) override {
    edm::Handle<reco::GenParticleCollection> gen;
    edm::Handle<nanoaod::FlatTable> recoH, recoZ, recoL, gv, gvDau, gvDauMatch, seeds, trackTruth;
    edm::Handle<LHEEventProduct> lhe;
    event.getByToken(genToken_, gen); event.getByToken(higgsToken_, recoH); event.getByToken(zToken_, recoZ);
    event.getByToken(leptonToken_, recoL); event.getByToken(gvToken_, gv); event.getByToken(gvDaughtersToken_, gvDau);
    event.getByToken(gvDaughterMatchesToken_, gvDauMatch); event.getByToken(seedToken_, seeds);
    event.getByToken(trackTruthToken_, trackTruth); event.getByToken(lheToken_, lhe);
    SummaryRow summary;
    if (!gen.isValid()) summary.inputMask |= 1 << 0;
    if (!recoH.isValid() || !recoZ.isValid() || !recoL.isValid()) summary.inputMask |= 1 << 1;
    if (!gv.isValid() || gv->columnIndex("genPartIdx") < 0) summary.inputMask |= 1 << 2;
    if (!gvDau.isValid() || gvDau->columnIndex("genPartIdx") < 0) summary.inputMask |= 1 << 3;
    if (!gvDauMatch.isValid() || gvDauMatch->columnIndex("trkIdx") < 0 ||
        (gvDau.isValid() && gvDauMatch.isValid() && gvDau->size() != gvDauMatch->size())) summary.inputMask |= 1 << 4;
    if (!seeds.isValid()) summary.inputMask |= 1 << 5;
    if (!lhe.isValid()) summary.inputMask |= 1 << 6;
    summary.genValid = gen.isValid(); summary.recoValid = !(summary.inputMask & (1 << 1));
    summary.gvValid = !(summary.inputMask & (1 << 2)); summary.gvDaughtersValid = !(summary.inputMask & (1 << 3));
    summary.gvTrackMatchValid = !(summary.inputMask & (1 << 4)); summary.seedValid = seeds.isValid();
    summary.trackTruthValid = trackTruth.isValid() && trackTruth->columnIndex("hadidx") >= 0;
    summary.lheValid = lhe.isValid();
    if (!summary.trackTruthValid) summary.inputMask |= 1 << 7;
    summary.nGenParticles = gen.isValid() ? static_cast<int>(gen->size()) : 0;

    std::vector<HiggsRow> higgsRows;
    std::vector<ZRow> zRows;
    std::vector<LeptonRow> leptonRows;
    std::vector<LeptonZLinkRow> leptonZLinks;
    std::vector<CharmRow> charmRows;
    std::vector<CharmHadronRow> charmHadronRows;
    std::vector<CharmAncestryRow> charmAncestryRows;
    std::vector<CharmRelationRow> charmRelationRows;
    std::vector<CharmHardCopyRow> charmHardCopyRows;
    std::vector<CharmTrackLinkRow> charmTrackLinks;
    std::vector<CharmSeedLinkRow> charmSeedLinks;
    std::vector<CharmHadronGVRow> charmHadronGVRows;
    std::vector<CharmHadronCopyRow> charmHadronCopyRows;
    std::vector<CharmSeedPairRow> charmSeedPairRows;
    std::vector<GenMetaRow> genMetaRows;
    std::vector<GenRelationRow> genRelationRows;
    std::vector<LHECharmRow> lheCharmRows;
    std::vector<PhotonDressingRow> photonDressingRows;
    std::vector<RecoMatchRow> recoMatches;
    if (lhe.isValid()) {
      const auto& hepeup = lhe->hepeup();
      summary.nLHEParticles = std::max(0, hepeup.NUP);
      const size_t nup = std::min({static_cast<size_t>(std::max(0, hepeup.NUP)), hepeup.IDUP.size(),
                                   hepeup.ISTUP.size(), hepeup.MOTHUP.size(), hepeup.PUP.size()});
      for (size_t i = 0; i < nup; ++i) {
        if (std::abs(hepeup.IDUP[i]) != 4) continue;
        LHECharmRow row;
        row.lhe = static_cast<int>(i); row.pdgId = hepeup.IDUP[i]; row.status = hepeup.ISTUP[i];
        row.role = row.status == -1 ? 1 : (row.status == 1 || row.status == 2) ? 2 : 0;
        row.mother1 = hepeup.MOTHUP[i].first > 0 ? hepeup.MOTHUP[i].first - 1 : -1;
        row.mother2 = hepeup.MOTHUP[i].second > 0 ? hepeup.MOTHUP[i].second - 1 : -1;
        row.p4 = reco::Candidate::LorentzVector(hepeup.PUP[i][0], hepeup.PUP[i][1], hepeup.PUP[i][2], hepeup.PUP[i][3]);
        row.p4Valid = finiteP4(row.p4);
        lheCharmRows.push_back(row);
      }
    }
    if (gen.isValid()) {
      const GenGraph graph(*gen);
      std::vector<int> higgsRowForChain(graph.chains.size(), -1);
      std::vector<int> zRowForChain(graph.chains.size(), -1);
      std::vector<int> charmRowForChain(graph.chains.size(), -1);

      for (size_t c = 0; c < graph.chains.size(); ++c) {
        const auto& chain = graph.chains[c];
        if (std::abs(chain.pdgId) != 25) continue;
        const auto& p = graph.particles[chain.last];
        HiggsRow row;
        row.gen = chain.last; row.first = chain.first; row.last = chain.last; row.pdgId = chain.pdgId;
        row.status = p.status(); row.flags = 0; row.p4 = p.p4(); row.copyAmbiguous = chain.ambiguous;
        row.p4Valid = finiteP4(row.p4); row.ancestryValid = graph.ancestryResolved(static_cast<int>(c));
        row.production = productionVertex(graph.particles[chain.first]); row.decay = decayVertex(graph, chain);
        row.productionValid = row.production.valid; row.decayValid = row.decay.valid; row.decayAmbiguous = row.decay.ambiguous;
        for (int i : chain.members) { row.flags |= statusBits(graph.particles[i].statusFlags()); row.hard |= graph.particles[i].statusFlags().isHardProcess(); row.fromHard |= graph.particles[i].statusFlags().fromHardProcess(); }
        if (!graph.mothers[chain.first].empty()) row.mother = graph.mothers[chain.first].front();
        higgsRowForChain[c] = static_cast<int>(higgsRows.size()); higgsRows.push_back(row);
      }

      for (size_t c = 0; c < graph.chains.size(); ++c) {
        const auto& chain = graph.chains[c];
        if (std::abs(chain.pdgId) != 23) continue;
        const auto& p = graph.particles[chain.last];
        ZRow row;
        row.gen = chain.last; row.first = chain.first; row.last = chain.last; row.pdgId = chain.pdgId;
        row.status = p.status(); row.flags = 0; row.p4 = p.p4(); row.higgsAmbiguous = chain.ambiguous;
        row.p4Valid = finiteP4(row.p4); row.higgsAncestryValid = graph.ancestryResolved(static_cast<int>(c));
        if (!graph.mothers[chain.first].empty()) row.mother = graph.mothers[chain.first].front();
        const auto ancestors = graph.ancestorChains(static_cast<int>(c));
        std::set<int> higgsAncestors;
        for (int a : ancestors) if (higgsRowForChain[a] >= 0) higgsAncestors.insert(higgsRowForChain[a]);
        row.higgsAncestors = static_cast<int>(higgsAncestors.size());
        if (higgsAncestors.size() == 1) row.higgs = *higgsAncestors.begin();
        row.higgsAmbiguous |= higgsAncestors.size() > 1 || !row.higgsAncestryValid;
        for (int i : chain.members) row.flags |= statusBits(graph.particles[i].statusFlags());
        int nE = 0, nMu = 0, nTau = 0;
        for (int d : graph.daughters[chain.last]) {
          if (graph.chainOf[d] == static_cast<int>(c)) continue;
          const int id = std::abs(graph.particles[d].pdgId());
          if (id == 11) ++nE; else if (id == 13) ++nMu; else if (id == 15) ++nTau;
        }
        if (nE == 2 && nMu == 0 && nTau == 0) row.decayClass = 1;
        else if (nMu == 2 && nE == 0 && nTau == 0) row.decayClass = 2;
        else if (nTau == 2 && nE == 0 && nMu == 0) { row.decayClass = 3; row.directTau = 1; }
        else row.decayAmbiguous = 1;
        zRowForChain[c] = static_cast<int>(zRows.size()); zRows.push_back(row);
      }

      // Keep one GenLepton row per same-PDG chain. Direct taus and their
      // descendant e/mu are both represented, with explicit ancestry links.
      for (size_t c = 0; c < graph.chains.size(); ++c) {
        const auto& chain = graph.chains[c];
        const int absId = std::abs(chain.pdgId);
        if (absId != 11 && absId != 13 && absId != 15) continue;
        const auto ancestors = graph.ancestorChains(static_cast<int>(c));
        std::set<int> zAncestors;
        for (int a : ancestors) if (zRowForChain[a] >= 0 &&
                                     (zRows[zRowForChain[a]].higgsAncestors > 0 || !zRows[zRowForChain[a]].higgsAncestryValid))
          zAncestors.insert(zRowForChain[a]);
        if (zAncestors.empty()) continue;
        std::set<int> tauAncestors;
        for (int a : ancestors) if (std::abs(graph.chains[a].pdgId) == 15) tauAncestors.insert(a);
        const auto& p = graph.particles[chain.last];
        LeptonRow row;
        row.gen = chain.last; row.first = chain.first; row.last = chain.last; row.pdgId = chain.pdgId;
        row.mother = graph.mothers[chain.first].empty() ? -1 : graph.mothers[chain.first].front();
        row.charge = p.charge(); row.status = p.status(); row.flags = 0; row.bare = p.p4(); row.dressed = row.bare;
        row.p4Valid = finiteP4(row.bare); row.production = productionVertex(graph.particles[chain.first]);
        row.ancestryValid = graph.ancestryResolved(static_cast<int>(c));
        row.ancestryAmbiguous = chain.ambiguous || zAncestors.size() != 1 || tauAncestors.size() > 1 || !row.ancestryValid;
        bool directZ = false, directTauProduct = false;
        for (int m : graph.mothers[chain.first]) {
          if (zRowForChain[graph.chainOf[m]] >= 0) directZ = true;
          if (std::abs(graph.particles[m].pdgId()) == 15) directTauProduct = true;
        }
        for (int i : chain.members) directTauProduct |= graph.particles[i].statusFlags().isDirectTauDecayProduct();
        if (zAncestors.size() == 1) {
          row.z = *zAncestors.begin(); row.higgs = zRows[row.z].higgs;
          row.ancestryValid &= zRows[row.z].higgsAncestryValid && zRows[row.z].higgsAncestors == 1 && row.higgs >= 0;
          row.ancestryAmbiguous |= zRows[row.z].higgsAmbiguous;
        }
        if (tauAncestors.size() == 1) row.tau = graph.chains[*tauAncestors.begin()].last;
        row.isDirectZDaughter = directZ;
        row.isDirectTauProduct = directTauProduct && tauAncestors.size() == 1;
        row.terminalStatus1 = (absId == 11 || absId == 13) && p.status() == 1;
        if (!row.ancestryValid || zAncestors.size() != 1) row.decayClass = 0;
        else if (absId == 15) row.decayClass = directZ ? 3 : 8;
        else if (directZ) row.decayClass = absId == 11 ? 1 : 2;
        else if (row.isDirectTauProduct) row.decayClass = absId == 11 ? 4 : 5;
        else row.decayClass = absId == 11 ? 6 : 7;
        row.nominalMatchEligible = row.terminalStatus1 && row.ancestryValid && row.higgs >= 0 &&
                                   (row.decayClass == 1 || row.decayClass == 2 || row.decayClass == 4 || row.decayClass == 5);
        for (int i : chain.members) row.flags |= statusBits(graph.particles[i].statusFlags());
        const int leptonRow = static_cast<int>(leptonRows.size());
        leptonRows.push_back(row);
        for (int z : zAncestors) {
          int tauGen = row.tau;
          leptonZLinks.push_back({leptonRow, z, tauGen,
                                  zAncestors.size() > 1 || tauAncestors.size() > 1 ||
                                      !row.ancestryValid || zRows[z].higgsAmbiguous});
        }
      }

      // Stable photons with a Higgs-associated Z ancestry are retained for
      // diagnostics. Hadron-decay photons are excluded from nominal dressing.
      for (size_t c = 0; c < graph.chains.size(); ++c) {
        const auto& photonChain = graph.chains[c];
        const auto& photon = graph.particles[photonChain.last];
        if (std::abs(photonChain.pdgId) != 22 || photon.status() != 1 || !finiteP4(photon.p4())) continue;
        const auto zAnc = graph.ancestorChains(static_cast<int>(c));
        std::set<int> zRowsForPhoton;
        for (int a : zAnc) if (zRowForChain[a] >= 0 && zRows[zRowForChain[a]].higgsAncestors > 0 &&
                                zRows[zRowForChain[a]].higgsAncestryValid)
          zRowsForPhoton.insert(zRowForChain[a]);
        if (zRowsForPhoton.empty()) continue;
        std::set<int> hadronDecayAncestorChains, beamAncestorChains;
        std::queue<int> decayLocalAncestors;
        std::vector<unsigned char> visitedAncestor(gen->size(), 0);
        for (int member : photonChain.members)
          for (int mother : graph.mothers[member]) decayLocalAncestors.push(mother);
        while (!decayLocalAncestors.empty()) {
          const int a = decayLocalAncestors.front();
          decayLocalAncestors.pop();
          if (visitedAncestor[a]) continue;
          visitedAncestor[a] = 1;
          const auto& ancestor = graph.particles[a];
          if (isIncomingBeamParticle(ancestor)) {
            beamAncestorChains.insert(graph.chainOf[a]);
            continue;
          }
          if (isHadronPdg(ancestor.pdgId())) hadronDecayAncestorChains.insert(graph.chainOf[a]);
          for (int mother : graph.mothers[a]) decayLocalAncestors.push(mother);
        }
        const bool hadronDecay = !hadronDecayAncestorChains.empty();
        PhotonDressingRow diagnostic;
        diagnostic.gen = photonChain.last;
        diagnostic.z = zRowsForPhoton.size() == 1 ? *zRowsForPhoton.begin() : -1;
        diagnostic.nZOptions = static_cast<int>(zRowsForPhoton.size());
        diagnostic.nHadronAncestors = static_cast<int>(hadronDecayAncestorChains.size());
        diagnostic.nBeamAncestors = static_cast<int>(beamAncestorChains.size());
        diagnostic.hadronDecay = hadronDecay;
        diagnostic.ancestryValid = graph.ancestryResolved(static_cast<int>(c));
        diagnostic.ancestryAmbiguous = photonChain.ambiguous || !diagnostic.ancestryValid || zRowsForPhoton.size() > 1;
        for (int zRow : zRowsForPhoton) diagnostic.ancestryAmbiguous |= zRows[zRow].higgsAmbiguous;
        int chosen = -1;
        double bestDr = maxDeltaR_;
        for (size_t l = 0; l < leptonRows.size(); ++l) {
          auto& lr = leptonRows[l];
          if (!lr.nominalMatchEligible || lr.z < 0 || !zRowsForPhoton.count(lr.z)) continue;
          const double dr = reco::deltaR(lr.bare.eta(), lr.bare.phi(), photon.eta(), photon.phi());
          if (!std::isfinite(dr) || dr >= maxDeltaR_) continue;
          ++diagnostic.nOptions;
          if (dr < bestDr || (dr == bestDr && static_cast<int>(l) < chosen)) { bestDr = dr; chosen = static_cast<int>(l); }
        }
        if (chosen >= 0 && !hadronDecay && zRowsForPhoton.size() == 1) {
          diagnostic.lepton = chosen;
          diagnostic.dr = bestDr;
          diagnostic.nominalAssigned = 1;
          leptonRows[chosen].dressed += photon.p4();
          ++leptonRows[chosen].nPhotons;
          if (diagnostic.nOptions > 1) leptonRows[chosen].dressingAmbiguous = 1;
        } else if (chosen >= 0) {
          diagnostic.lepton = chosen;
          diagnostic.dr = bestDr;
        }
        photonDressingRows.push_back(diagnostic);
      }
      for (auto& lepton : leptonRows) lepton.dressedP4Valid = finiteP4(lepton.dressed);

      // Mark Z decays with tau-mediated electron and muon descendants.
      for (const auto& lepton : leptonRows) if (lepton.z >= 0) {
        if (lepton.decayClass == 4) zRows[lepton.z].tauToE = 1;
        if (lepton.decayClass == 5) zRows[lepton.z].tauToMu = 1;
      }
      for (auto& z : zRows) {
        if (z.directTau && (z.tauToE || z.tauToMu)) z.decayClass = z.tauToE && z.tauToMu ? 6 : z.tauToE ? 4 : 5;
      }

      // Charm-quark copy chains. All candidates are retained; the flags let
      // downstream selections distinguish hard-process, H-decay, bottom and
      // shared-production ancestry without a single-quark assumption.
      for (size_t c = 0; c < graph.chains.size(); ++c) {
        const auto& chain = graph.chains[c];
        if (std::abs(chain.pdgId) != 4) continue;
        const auto& p = graph.particles[chain.last];
        CharmRow row;
        row.gen = chain.last; row.first = chain.first; row.last = chain.last; row.pdgId = chain.pdgId;
        row.status = p.status(); row.copyAmbiguous = chain.ambiguous; row.p4 = p.p4(); row.vertex = productionVertex(graph.particles[chain.first]);
        row.copyBranching = chain.branching; row.copyCycle = chain.cycle;
        row.p4Valid = finiteP4(row.p4); row.ancestryValid = graph.ancestryResolved(static_cast<int>(c));
        row.descendantsValid = graph.descendantsResolved(static_cast<int>(c));
        row.ancestryAmbiguous = chain.ambiguous || !row.ancestryValid || !row.descendantsValid;
        row.unresolvedReference = !row.ancestryValid || !row.descendantsValid;
        const auto& firstParticle = graph.particles[chain.first];
        row.firstP4 = firstParticle.p4(); row.firstStatus = firstParticle.status();
        row.firstP4Valid = finiteP4(row.firstP4); row.firstFlags = statusBits(firstParticle.statusFlags()); row.lastFlags = statusBits(p.statusFlags());
        std::vector<int> hardCopies;
        for (int i : chain.members) if (graph.particles[i].statusFlags().isHardProcess()) hardCopies.push_back(i);
        row.nHardCopies = static_cast<int>(hardCopies.size());
        for (int hardGen : hardCopies) {
          CharmHardCopyRow hardRow;
          hardRow.charm = static_cast<int>(charmRows.size()); hardRow.gen = hardGen;
          hardRow.status = graph.particles[hardGen].status(); hardRow.flags = statusBits(graph.particles[hardGen].statusFlags());
          hardRow.p4 = graph.particles[hardGen].p4(); hardRow.p4Valid = finiteP4(hardRow.p4);
          charmHardCopyRows.push_back(hardRow);
        }
        if (hardCopies.size() == 1) {
          row.hardGen = hardCopies.front();
          const auto& hp = graph.particles[row.hardGen];
          row.hardP4 = hp.p4(); row.hardStatus = hp.status(); row.hardFlags = statusBits(hp.statusFlags());
          row.hardP4Valid = finiteP4(row.hardP4);
        }
        row.vertexValid = row.vertex.valid;
        row.nMothers = static_cast<int>(graph.mothers[chain.first].size()); row.nDaughters = static_cast<int>(graph.daughters[chain.last].size());
        if (row.nMothers) row.mother = graph.mothers[chain.first].front();
        if (row.nDaughters) row.daughter = graph.daughters[chain.last].front();
        const auto ancestors = graph.ancestorChains(static_cast<int>(c));
        std::set<int> hAnc;
        for (int a : ancestors) if (higgsRowForChain[a] >= 0) hAnc.insert(higgsRowForChain[a]);
        row.nHiggsAncestors = hAnc.size(); if (hAnc.size() == 1) row.higgs = *hAnc.begin();
        row.hard = 0; row.fromHard = 0; row.flags = 0;
        for (int i : chain.members) { const auto& sf = graph.particles[i].statusFlags(); row.hard |= sf.isHardProcess(); row.fromHard |= sf.fromHardProcess(); row.flags |= statusBits(sf); }
        std::set<int> bottomAncestors;
        for (int a : graph.ancestorParticles(static_cast<int>(c))) if (graph.chainOf[a] != static_cast<int>(c) && hasBottomFlavor(graph.particles[a].pdgId())) {
          row.hasBottom = 1; bottomAncestors.insert(graph.chainOf[a]); if (row.bottom < 0) row.bottom = a;
        }
        row.nBottomAncestors = static_cast<int>(bottomAncestors.size());
        std::set<int> higgsParents;
        for (int h = 0; h < static_cast<int>(higgsRows.size()); ++h) {
          const int hg = graph.chainOf[higgsRows[h].first];
          const auto ha = graph.ancestorChains(hg);
          for (int a : ancestors) if (ha.count(a)) higgsParents.insert(a);
        }
        if (!higgsParents.empty()) { row.hasCommonHiggsAncestor = 1; row.commonHiggsAncestor = graph.chains[*higgsParents.begin()].last; }
        row.ancestryAmbiguous |= row.nHiggsAncestors > 1 || row.nBottomAncestors > 1;
        row.associatedCandidate = (row.hard || row.fromHard) && row.nHiggsAncestors == 0 &&
                                  !row.hasBottom && row.hasCommonHiggsAncestor && row.ancestryValid && row.descendantsValid;
        for (int i : chain.members) charmRelationRows.push_back({static_cast<int>(charmRows.size()), i, 2, i});
        for (int m : graph.mothers[chain.first]) charmRelationRows.push_back({static_cast<int>(charmRows.size()), m, 0, m});
        for (int d : graph.daughters[chain.last]) charmRelationRows.push_back({static_cast<int>(charmRows.size()), d, 1, d});
        for (int a : graph.ancestorParticles(static_cast<int>(c)))
          if (graph.chainOf[a] != static_cast<int>(c)) charmRelationRows.push_back({static_cast<int>(charmRows.size()), a, 3, a});
        for (int d : graph.descendantParticles(static_cast<int>(c)))
          if (graph.chainOf[d] != static_cast<int>(c)) charmRelationRows.push_back({static_cast<int>(charmRows.size()), d, 4, d});
        charmRowForChain[c] = static_cast<int>(charmRows.size()); charmRows.push_back(row);
      }

      std::map<int, std::vector<int>> gvRowsByGen;
      std::vector<int> gvGenByRow;
      if (summary.gvValid) {
        const auto gvGen = gv->columnData<int>(gv->columnIndex("genPartIdx"));
        gvGenByRow.assign(gvGen.begin(), gvGen.end());
        for (size_t i = 0; i < gv->size(); ++i) if (gvGen[i] >= 0) gvRowsByGen[gvGen[i]].push_back(static_cast<int>(i));
      }
      std::vector<int> charmHadronRowForChain(graph.chains.size(), -1);
      for (size_t c = 0; c < graph.chains.size(); ++c) {
        const auto& chain = graph.chains[c];
        if (!hasCharmFlavor(chain.pdgId)) continue;
        const auto& p = graph.particles[chain.last];
        CharmHadronRow row;
        row.gen = chain.last; row.first = chain.first; row.last = chain.last; row.pdgId = chain.pdgId;
        row.status = p.status(); row.flags = statusBits(p.statusFlags()); row.p4 = p.p4(); row.copyAmbiguous = chain.ambiguous;
        row.copyBranching = chain.branching; row.copyCycle = chain.cycle;
        row.p4Valid = finiteP4(row.p4); row.ancestryValid = graph.ancestryResolved(static_cast<int>(c));
        row.descendantsValid = graph.descendantsResolved(static_cast<int>(c));
        row.unresolvedReference = !row.ancestryValid || !row.descendantsValid;
        row.ancestryAmbiguous = chain.ambiguous || row.unresolvedReference;
        row.vertex = productionVertex(graph.particles[chain.first]); row.vertexValid = row.vertex.valid;
        std::set<int> bottomAncestors, higgsAncestors;
        for (int a : graph.ancestorParticles(static_cast<int>(c))) {
          if (graph.chainOf[a] == static_cast<int>(c)) continue;
          if (hasBottomFlavor(graph.particles[a].pdgId())) { row.fromBottom = 1; bottomAncestors.insert(graph.chainOf[a]); if (row.bottom < 0) row.bottom = a; }
          if (std::abs(graph.particles[a].pdgId()) == 4) { row.hasCharmAncestor = 1; }
          if (std::abs(graph.particles[a].pdgId()) == 25) { higgsAncestors.insert(graph.chainOf[a]); if (row.higgs < 0) row.higgs = a; }
        }
        row.nBottomAncestors = static_cast<int>(bottomAncestors.size());
        row.nHiggsAncestors = static_cast<int>(higgsAncestors.size());
        std::set<int> charmAncestors;
        for (int a : graph.ancestorParticles(static_cast<int>(c)))
          if (graph.chainOf[a] != static_cast<int>(c) && std::abs(graph.particles[a].pdgId()) == 4)
            charmAncestors.insert(graph.chainOf[a]);
        row.nCharmAncestors = static_cast<int>(charmAncestors.size());
        row.multipleCharmAncestors = row.nCharmAncestors > 1;
        row.ancestryAmbiguous |= row.nBottomAncestors > 1 || row.nHiggsAncestors > 1;
        for (int i : chain.members) {
          const auto found = gvRowsByGen.find(i);
          if (found != gvRowsByGen.end()) row.gvRows.insert(row.gvRows.end(), found->second.begin(), found->second.end());
        }
        std::sort(row.gvRows.begin(), row.gvRows.end()); row.gvRows.erase(std::unique(row.gvRows.begin(), row.gvRows.end()), row.gvRows.end());
        row.nGV = static_cast<int>(row.gvRows.size()); row.gvAmbiguous = row.nGV > 1;
        if (row.nGV == 1) row.gv = row.gvRows.front();
        row.ancestryAmbiguous |= row.multipleCharmAncestors;
        const int hadronRow = static_cast<int>(charmHadronRows.size());
        for (int member : chain.members) charmHadronCopyRows.push_back({hadronRow, member});
        for (int gvRow : row.gvRows) charmHadronGVRows.push_back({hadronRow, gvRow, gvRow >= 0 && static_cast<size_t>(gvRow) < gvGenByRow.size() ? gvGenByRow[gvRow] : -1});
        charmHadronRowForChain[c] = hadronRow; charmHadronRows.push_back(std::move(row));
      }

      std::vector<std::set<int>> hadronsByCharm(charmRows.size());
      for (size_t h = 0; h < charmHadronRows.size(); ++h) {
        const int chain = graph.chainOf[charmHadronRows[h].first];
        for (int a : graph.ancestorChains(chain)) if (charmRowForChain[a] >= 0) hadronsByCharm[charmRowForChain[a]].insert(static_cast<int>(h));
      }
      for (size_t c = 0; c < charmRows.size(); ++c) {
        if (hadronsByCharm[c].empty()) {
          charmAncestryRows.push_back({static_cast<int>(c), -1, -1, 2, 0,
                                       charmRows[c].copyAmbiguous || charmRows[c].ancestryAmbiguous});
          continue;
        }
        for (int h : hadronsByCharm[c]) {
          const auto& hadron = charmHadronRows[h];
          if (!summary.gvValid) charmAncestryRows.push_back({static_cast<int>(c), h, -1, 4, hadron.fromBottom,
                                                             hadron.copyAmbiguous || hadron.ancestryAmbiguous || charmRows[c].ancestryAmbiguous});
          else if (hadron.gvRows.empty()) charmAncestryRows.push_back({static_cast<int>(c), h, -1, 1, hadron.fromBottom,
                                                                 hadron.copyAmbiguous || hadron.ancestryAmbiguous || charmRows[c].ancestryAmbiguous});
          else for (int gvIdx : hadron.gvRows)
            charmAncestryRows.push_back({static_cast<int>(c), h, gvIdx, hadron.gvRows.size() > 1 ? 3 : 0,
                                         hadron.fromBottom, hadron.copyAmbiguous || hadron.ancestryAmbiguous ||
                                             charmRows[c].ancestryAmbiguous || hadron.gvRows.size() > 1});
        }
      }

      // Propagate exact GV ancestry through existing GVDaughters and their
      // existing track-match extension. No new track-to-gen assignment is made.
      if (summary.gvDaughtersValid && summary.gvTrackMatchValid) {
        const auto hadIdx = gvDau->columnData<int>(gvDau->columnIndex("hadronIndex"));
        const auto genIdx = gvDau->columnData<int>(gvDau->columnIndex("genPartIdx"));
        const auto trkIdx = gvDauMatch->columnData<int>(gvDauMatch->columnIndex("trkIdx"));
        std::vector<int> trackHadIdx;
        if (summary.trackTruthValid) {
          const auto sourceHadIdx = trackTruth->columnData<int>(trackTruth->columnIndex("hadidx"));
          trackHadIdx.assign(sourceHadIdx.begin(), sourceHadIdx.end());
        }
        for (const auto& relation : charmAncestryRows) {
          if (relation.hadron < 0 || relation.gv < 0) continue;
          for (size_t d = 0; d < gvDau->size(); ++d) {
            if (hadIdx[d] != relation.gv || trkIdx[d] < 0) continue;
            const int hadidx = trkIdx[d] < static_cast<int>(trackHadIdx.size()) ? trackHadIdx[trkIdx[d]] : -1;
            charmTrackLinks.push_back({relation.charm, relation.hadron, relation.gv, static_cast<int>(d), genIdx[d], trkIdx[d], hadidx});
          }
        }
      }
      if (seeds.isValid()) {
        const auto t1 = seeds->columnData<int>(seeds->columnIndex("trk1Idx"));
        const auto t2 = seeds->columnData<int>(seeds->columnIndex("trk2Idx"));
        std::set<std::tuple<int, int, int, int, int, int>> seedPairSeen;
        for (const auto& link : charmTrackLinks) for (size_t s = 0; s < seeds->size(); ++s) {
          if (t1[s] == link.track) charmSeedLinks.push_back({link.charm, link.hadron, link.gv, link.daughter, link.track, static_cast<int>(s), 0});
          if (t2[s] == link.track) charmSeedLinks.push_back({link.charm, link.hadron, link.gv, link.daughter, link.track, static_cast<int>(s), 1});
        }
        for (size_t s = 0; s < seeds->size(); ++s) {
          for (const auto& first : charmTrackLinks) {
            if (first.track != t1[s]) continue;
            for (const auto& second : charmTrackLinks) {
              if (second.track != t2[s] || first.charm != second.charm || first.hadron != second.hadron || first.gv != second.gv) continue;
              const auto key = std::make_tuple(first.charm, first.hadron, first.gv, static_cast<int>(s), t1[s], t2[s]);
              if (seedPairSeen.insert(key).second)
                charmSeedPairRows.push_back({first.charm, first.hadron, first.gv, static_cast<int>(s), t1[s], t2[s]});
            }
          }
        }
      }

      if (summary.recoValid) buildRecoMatches(*recoH, *recoZ, *recoL, zRows, leptonRows, recoMatches);

      std::set<int> relevantParticles;
      for (size_t c = 0; c < graph.chains.size(); ++c) {
        const auto& chain = graph.chains[c];
        const int absId = std::abs(chain.pdgId);
        bool photonForHiggsZ = false;
        if (absId == 22 && graph.particles[chain.last].status() == 1)
          for (int a : graph.ancestorChains(static_cast<int>(c)))
            photonForHiggsZ |= zRowForChain[a] >= 0 && zRows[zRowForChain[a]].higgsAncestors > 0;
        if (!(absId == 25 || absId == 23 || absId == 4 || absId == 11 || absId == 13 || absId == 15 ||
              hasCharmFlavor(chain.pdgId) || photonForHiggsZ)) continue;
        for (int member : chain.members) relevantParticles.insert(member);
        for (int ancestor : graph.ancestorParticles(static_cast<int>(c))) relevantParticles.insert(ancestor);
        if (absId == 4 || hasCharmFlavor(chain.pdgId))
          for (int descendant : graph.descendantParticles(static_cast<int>(c))) relevantParticles.insert(descendant);
      }
      const std::vector<int> seedRelevant(relevantParticles.begin(), relevantParticles.end());
      for (int i : seedRelevant) {
        for (int m : graph.mothers[i]) relevantParticles.insert(m);
        for (int d : graph.daughters[i]) relevantParticles.insert(d);
      }
      for (int i : relevantParticles) {
        const auto& p = graph.particles[i];
        GenMetaRow meta;
        meta.gen = i; meta.pdgId = p.pdgId(); meta.status = p.status(); meta.flags = statusBits(p.statusFlags());
        meta.copyChainIdx = graph.chainOf[i]; meta.nMothers = graph.mothers[i].size(); meta.nDaughters = graph.daughters[i].size();
        meta.unresolvedMother = graph.unresolvedMother[i]; meta.unresolvedDaughter = graph.unresolvedDaughter[i];
        meta.p4 = p.p4(); meta.p4Valid = finiteP4(meta.p4); meta.vertex = productionVertex(p); meta.vertexValid = meta.vertex.valid;
        genMetaRows.push_back(meta);
        for (int m : graph.mothers[i]) if (relevantParticles.count(m)) genRelationRows.push_back({i, m, 0});
        for (int d : graph.daughters[i]) if (relevantParticles.count(d)) genRelationRows.push_back({i, d, 1});
        if (graph.unresolvedMother[i]) genRelationRows.push_back({i, -1, 2});
        if (graph.unresolvedDaughter[i]) genRelationRows.push_back({i, -1, 3});
      }
    }
    summary.nHiggs = higgsRows.size(); summary.nZ = zRows.size(); summary.nLeptons = leptonRows.size();
    summary.nCharm = charmRows.size(); summary.nCharmHadrons = charmHadronRows.size();
    summary.nCharmAssociations = charmAncestryRows.size(); summary.nCharmGVTracks = charmTrackLinks.size();
    summary.nCharmSeeds = charmSeedLinks.size(); summary.nRecoMatches = recoMatches.size();
    summary.nCharmHadronGV = charmHadronGVRows.size(); summary.nCharmHadronCopies = charmHadronCopyRows.size();
    summary.nCharmHardCopies = charmHardCopyRows.size();
    summary.nCharmSeedPairs = charmSeedPairRows.size(); summary.nGenParticleMetadata = genMetaRows.size();
    summary.nGenParticleRelations = genRelationRows.size(); summary.nCharmLHE = lheCharmRows.size();
    summary.nPhotonDressing = photonDressingRows.size();

    putHiggs(event, higgsRows); putZ(event, zRows); putLeptons(event, leptonRows); putLeptonZLinks(event, leptonZLinks);
    putCharm(event, charmRows); putCharmHadrons(event, charmHadronRows); putCharmAncestry(event, charmAncestryRows);
    putCharmRelations(event, charmRelationRows); putCharmTracks(event, charmTrackLinks); putCharmSeeds(event, charmSeedLinks);
    putCharmHadronGV(event, charmHadronGVRows); putCharmHadronCopies(event, charmHadronCopyRows);
    putCharmHardCopies(event, charmHardCopyRows);
    putCharmSeedPairs(event, charmSeedPairRows); putGenMetadata(event, genMetaRows); putGenRelations(event, genRelationRows);
    putLHECharm(event, lheCharmRows); putPhotonDressing(event, photonDressingRows);
    putRecoMatches(event, recoMatches); putSummary(event, summary);
  }

  void buildRecoMatches(const nanoaod::FlatTable& h, const nanoaod::FlatTable& z,
                        const nanoaod::FlatTable& l, const std::vector<ZRow>& genZ,
                        const std::vector<LeptonRow>& genLeptons, std::vector<RecoMatchRow>& out) const {
    const auto best = h.columnData<int>(h.columnIndex("isBest"));
    int higgsIdx = -1;
    for (size_t i = 0; i < h.size(); ++i) if (best[i]) { higgsIdx = static_cast<int>(i); break; }
    if (higgsIdx < 0) return;
    const auto hZ1 = h.columnData<int>(h.columnIndex("z1Idx")); const auto hZ2 = h.columnData<int>(h.columnIndex("z2Idx"));
    const auto zL1 = z.columnData<int>(z.columnIndex("lepton1Idx")); const auto zL2 = z.columnData<int>(z.columnIndex("lepton2Idx"));
    std::vector<int> recoRows;
    for (int zi : {hZ1[higgsIdx], hZ2[higgsIdx]}) {
      if (zi < 0 || static_cast<size_t>(zi) >= z.size()) return;
      recoRows.push_back(zL1[zi]); recoRows.push_back(zL2[zi]);
    }
    const auto pdg = l.columnData<int>(l.columnIndex("pdgId")); const auto charge = l.columnData<int>(l.columnIndex("charge"));
    const auto recoP4Valid = l.columnData<int>(l.columnIndex("validP4"));
    const auto barePx = l.columnData<float>(l.columnIndex("barePx")); const auto barePy = l.columnData<float>(l.columnIndex("barePy"));
    const auto barePz = l.columnData<float>(l.columnIndex("barePz")); const auto bareE = l.columnData<float>(l.columnIndex("bareEnergy"));
    struct Edge { double dr, relPt; int r, g; };
    std::vector<Edge> edges;
    std::vector<int> recoDegree(recoRows.size(), 0), genDegree(genLeptons.size(), 0);
    for (size_t ri = 0; ri < recoRows.size(); ++ri) {
      const int rr = recoRows[ri]; if (rr < 0 || static_cast<size_t>(rr) >= l.size() || !recoP4Valid[rr]) continue;
      const reco::Candidate::LorentzVector rp4(barePx[rr], barePy[rr], barePz[rr], bareE[rr]);
      const double rpt = rp4.pt();
      for (size_t gi = 0; gi < genLeptons.size(); ++gi) {
        const auto& g = genLeptons[gi];
        if (!g.nominalMatchEligible || g.z < 0 || g.higgs < 0 || !g.p4Valid) continue;
        if (g.pdgId != pdg[rr] || g.charge != charge[rr] || !(rpt > 0.) || !(g.bare.pt() > 0.)) continue;
        const double dr = reco::deltaR(rp4.eta(), rp4.phi(), g.bare.eta(), g.bare.phi());
        const double rel = std::abs(rpt - g.bare.pt()) / g.bare.pt();
        if (std::isfinite(dr) && std::isfinite(rel) && dr < maxDeltaR_ && rel < maxRelativePt_) {
          edges.push_back({dr, rel, static_cast<int>(ri), static_cast<int>(gi)});
          ++recoDegree[ri]; ++genDegree[gi];
        }
      }
    }
    std::vector<std::vector<Edge>> byReco(recoRows.size());
    for (const auto& edge : edges) byReco[edge.r].push_back(edge);
    for (auto& options : byReco) std::sort(options.begin(), options.end(), [](const Edge& a, const Edge& b) {
      const double ca = a.dr + 1.e-6 * a.relPt;
      const double cb = b.dr + 1.e-6 * b.relPt;
      if (ca != cb) return ca < cb;
      if (a.dr != b.dr) return a.dr < b.dr;
      if (a.relPt != b.relPt) return a.relPt < b.relPt;
      return a.g < b.g;
    });

    // Four reconstructed rows make a bounded exhaustive assignment practical.
    // Maximize cardinality first, then minimize sum(DeltaR + 1e-6*relativePt).
    std::vector<int> assignment(recoRows.size(), -1), bestAssignment(recoRows.size(), -1);
    std::vector<double> assignmentDr(recoRows.size(), 0.), assignmentRel(recoRows.size(), 0.);
    std::vector<double> bestDr(recoRows.size(), kMissing), bestRel(recoRows.size(), kMissing);
    std::set<int> usedGen;
    int bestCardinality = -1;
    double bestCost = std::numeric_limits<double>::infinity();
    std::function<void(size_t, int, double)> search = [&](size_t ri, int cardinality, double cost) {
      if (cardinality + static_cast<int>(recoRows.size() - ri) < bestCardinality) return;
      if (ri == recoRows.size()) {
        bool better = cardinality > bestCardinality || (cardinality == bestCardinality && cost < bestCost);
        if (!better && cardinality == bestCardinality && cost == bestCost)
          better = std::lexicographical_compare(assignment.begin(), assignment.end(), bestAssignment.begin(), bestAssignment.end());
        if (better) {
          bestCardinality = cardinality; bestCost = cost; bestAssignment = assignment;
          bestDr = assignmentDr; bestRel = assignmentRel;
        }
        return;
      }
      assignment[ri] = -1; assignmentDr[ri] = 0.; assignmentRel[ri] = 0.;
      search(ri + 1, cardinality, cost);
      for (const auto& edge : byReco[ri]) {
        if (usedGen.count(edge.g)) continue;
        usedGen.insert(edge.g); assignment[ri] = edge.g;
        assignmentDr[ri] = edge.dr; assignmentRel[ri] = edge.relPt;
        search(ri + 1, cardinality + 1, cost + edge.dr + 1.e-6 * edge.relPt);
        usedGen.erase(edge.g);
      }
      assignment[ri] = -1;
    };
    search(0, 0, 0.);
    for (size_t ri = 0; ri < recoRows.size(); ++ri) {
      RecoMatchRow row;
      row.higgs = higgsIdx; row.reco = recoRows[ri]; row.nGenOptions = recoDegree[ri];
      row.nRecoOptions = 0;
      for (const auto& edge : byReco[ri]) row.nRecoOptions = std::max(row.nRecoOptions, genDegree[edge.g]);
      row.ambiguous = recoDegree[ri] > 1 || row.nRecoOptions > 1;
      int gen = bestAssignment[ri];
      if (gen >= 0) {
        row.genLepton = gen; row.gen = genLeptons[gen].gen; row.z = genLeptons[gen].z; row.matched = 1;
        row.tauMediated = genLeptons[gen].decayClass == 4 || genLeptons[gen].decayClass == 5;
        row.dr = bestDr[ri]; row.relPt = bestRel[ri]; row.nRecoOptions = genDegree[gen]; row.ambiguous |= genDegree[gen] > 1;
      }
      out.push_back(row);
    }
  }

  static std::unique_ptr<nanoaod::FlatTable> emptyTable(const std::string& name, size_t size = 0) {
    return std::make_unique<nanoaod::FlatTable>(size, name, false, false);
  }

  void putHiggs(edm::Event& e, const std::vector<HiggsRow>& r) const {
    auto t = emptyTable("GenHiggs", r.size());
#define GC(T,N,F,D) addColumn<HiggsRow,T>(*t,N,r,F,D)
    GC(int,"genPartIdx",[](const auto&x){return x.gen;},"last-copy row in mergedGenParticles");
    GC(int,"firstCopyGenPartIdx",[](const auto&x){return x.first;},"first-copy row in mergedGenParticles"); GC(int,"lastCopyGenPartIdx",[](const auto&x){return x.last;},"last-copy row in mergedGenParticles");
    GC(int,"motherGenPartIdx",[](const auto&x){return x.mother;},"first mother of first-copy Higgs, or -1"); GC(int,"pdgId",[](const auto&x){return x.pdgId;},"signed PDG ID");
    GC(int,"status",[](const auto&x){return x.status;},"status of last copy"); GC(int,"statusFlags",[](const auto&x){return x.flags;},"packed reco::GenStatusFlags bits 0-14"); GC(int,"ancestryValid",[](const auto&x){return x.ancestryValid;},"all traversed mother references resolve in mergedGenParticles"); GC(int,"p4Valid",[](const auto&x){return x.p4Valid;},"finite four-momentum components");
    GC(int,"copyChainAmbiguous",[](const auto&x){return x.copyAmbiguous;},"multiple/no unique first or last copy in the same-PDG component");
    GC(int,"productionVertexValid",[](const auto&x){return x.productionValid;},"finite production vertex of first copy"); GC(float,"productionX",[](const auto&x){return x.production.x;},"production x [cm]"); GC(float,"productionY",[](const auto&x){return x.production.y;},"production y [cm]"); GC(float,"productionZ",[](const auto&x){return x.production.z;},"production z [cm]");
    GC(int,"decayVertexValid",[](const auto&x){return x.decayValid;},"finite first non-copy daughter vertex"); GC(int,"decayVertexAmbiguous",[](const auto&x){return x.decayAmbiguous;},"terminal daughter vertices disagree or are unresolved"); GC(float,"decayX",[](const auto&x){return x.decay.x;},"decay x [cm]"); GC(float,"decayY",[](const auto&x){return x.decay.y;},"decay y [cm]"); GC(float,"decayZ",[](const auto&x){return x.decay.z;},"decay z [cm]");
    GC(int,"isHardProcess",[](const auto&x){return x.hard;},"OR of same-PDG chain hard-process flags"); GC(int,"fromHardProcess",[](const auto&x){return x.fromHard;},"OR of same-PDG chain from-hard-process flags");
    GC(float,"px",[](const auto&x){return x.p4Valid?x.p4.px():kMissing;},"last-copy px [GeV]"); GC(float,"py",[](const auto&x){return x.p4Valid?x.p4.py():kMissing;},"last-copy py [GeV]"); GC(float,"pz",[](const auto&x){return x.p4Valid?x.p4.pz():kMissing;},"last-copy pz [GeV]"); GC(float,"energy",[](const auto&x){return x.p4Valid?x.p4.energy():kMissing;},"last-copy energy [GeV]"); GC(float,"mass",[](const auto&x){return x.p4Valid?x.p4.mass():kMissing;},"last-copy mass [GeV]");
#undef GC
    e.put(std::move(t),"GenHiggs");
  }

  void putZ(edm::Event& e, const std::vector<ZRow>& r) const {
    auto t = emptyTable("GenZ", r.size());
#define GC(T,N,F,D) addColumn<ZRow,T>(*t,N,r,F,D)
    GC(int,"genPartIdx",[](const auto&x){return x.gen;},"last-copy row in mergedGenParticles"); GC(int,"firstCopyGenPartIdx",[](const auto&x){return x.first;},"first-copy row"); GC(int,"lastCopyGenPartIdx",[](const auto&x){return x.last;},"last-copy row");
    GC(int,"motherGenPartIdx",[](const auto&x){return x.mother;},"first mother of first-copy Z, or -1"); GC(int,"higgsIdx",[](const auto&x){return x.higgs;},"unique parent row in GenHiggs, or -1"); GC(int,"nHiggsAncestors",[](const auto&x){return x.higgsAncestors;},"number of distinct Higgs copy chains in ancestry"); GC(int,"higgsAncestryAmbiguous",[](const auto&x){return x.higgsAmbiguous;},"copy or Higgs ancestry is ambiguous");
    GC(int,"pdgId",[](const auto&x){return x.pdgId;},"signed PDG ID"); GC(int,"status",[](const auto&x){return x.status;},"status of last copy"); GC(int,"statusFlags",[](const auto&x){return x.flags;},"packed status flags bits 0-14"); GC(int,"higgsAncestryValid",[](const auto&x){return x.higgsAncestryValid;},"all traversed mother references resolve"); GC(int,"p4Valid",[](const auto&x){return x.p4Valid;},"finite four-momentum components"); GC(int,"directTauPair",[](const auto&x){return x.directTau;},"terminal Z daughters include a tau pair"); GC(int,"decayClass",[](const auto&x){return x.decayClass;},"0 other/ambiguous, 1 ee, 2 mumu, 3 tautau, 4 tautau->e, 5 tautau->mu, 6 both tau modes"); GC(int,"decayAmbiguous",[](const auto&x){return x.decayAmbiguous;},"direct daughters do not uniquely classify the decay"); GC(int,"hasTauElectron",[](const auto&x){return x.tauToE;},"has a tau-mediated electron descendant"); GC(int,"hasTauMuon",[](const auto&x){return x.tauToMu;},"has a tau-mediated muon descendant");
    GC(float,"px",[](const auto&x){return x.p4Valid?x.p4.px():kMissing;},"last-copy px [GeV]"); GC(float,"py",[](const auto&x){return x.p4Valid?x.p4.py():kMissing;},"last-copy py [GeV]"); GC(float,"pz",[](const auto&x){return x.p4Valid?x.p4.pz():kMissing;},"last-copy pz [GeV]"); GC(float,"energy",[](const auto&x){return x.p4Valid?x.p4.energy():kMissing;},"last-copy energy [GeV]"); GC(float,"mass",[](const auto&x){return x.p4Valid?x.p4.mass():kMissing;},"last-copy mass [GeV]");
#undef GC
    e.put(std::move(t),"GenZ");
  }

  void putLeptons(edm::Event& e, const std::vector<LeptonRow>& r) const {
    auto t = emptyTable("GenLepton", r.size());
#define GC(T,N,F,D) addColumn<LeptonRow,T>(*t,N,r,F,D)
    GC(int,"genPartIdx",[](const auto&x){return x.gen;},"last-copy row in mergedGenParticles"); GC(int,"firstCopyGenPartIdx",[](const auto&x){return x.first;},"first-copy row in mergedGenParticles"); GC(int,"lastCopyGenPartIdx",[](const auto&x){return x.last;},"last-copy row in mergedGenParticles"); GC(int,"zIdx",[](const auto&x){return x.z;},"unique ancestral GenZ row or -1"); GC(int,"higgsIdx",[](const auto&x){return x.higgs;},"unique ancestral GenHiggs row or -1"); GC(int,"tauAncestorGenPartIdx",[](const auto&x){return x.tau;},"unique tau ancestor row or -1"); GC(int,"motherGenPartIdx",[](const auto&x){return x.mother;},"first mother of first copy or -1"); GC(int,"pdgId",[](const auto&x){return x.pdgId;},"signed PDG ID"); GC(int,"charge",[](const auto&x){return x.charge;},"electric charge"); GC(int,"status",[](const auto&x){return x.status;},"status of last copy"); GC(int,"statusFlags",[](const auto&x){return x.flags;},"packed status flags bits 0-14"); GC(int,"terminalStatus1",[](const auto&x){return x.terminalStatus1;},"last-copy status equals 1 for electron/muon"); GC(int,"nominalMatchEligible",[](const auto&x){return x.nominalMatchEligible;},"terminal status-1 direct-Z or direct leptonic-tau e/mu"); GC(int,"isDirectZDaughter",[](const auto&x){return x.isDirectZDaughter;},"direct generator mother belongs to the Z copy chain"); GC(int,"isDirectTauProduct",[](const auto&x){return x.isDirectTauProduct;},"direct tau daughter from graph edge/status flag"); GC(int,"p4Valid",[](const auto&x){return x.p4Valid;},"finite bare four-momentum"); GC(int,"dressedP4Valid",[](const auto&x){return x.dressedP4Valid;},"finite photon-dressed four-momentum"); GC(int,"decayClass",[](const auto&x){return x.decayClass;},"0 unresolved, 1 direct Z e, 2 direct Z mu, 3 direct Z tau, 4 direct tau->e, 5 direct tau->mu, 6 secondary e, 7 secondary mu, 8 secondary tau"); GC(int,"ancestryValid",[](const auto&x){return x.ancestryValid;},"all traversed mother references resolve and a Higgs-associated Z path exists"); GC(int,"ancestryAmbiguous",[](const auto&x){return x.ancestryAmbiguous;},"copy, Z or tau ancestry is ambiguous or unresolved");
    GC(float,"barePx",[](const auto&x){return x.p4Valid?x.bare.px():kMissing;},"bare px [GeV]"); GC(float,"barePy",[](const auto&x){return x.p4Valid?x.bare.py():kMissing;},"bare py [GeV]"); GC(float,"barePz",[](const auto&x){return x.p4Valid?x.bare.pz():kMissing;},"bare pz [GeV]"); GC(float,"bareEnergy",[](const auto&x){return x.p4Valid?x.bare.energy():kMissing;},"bare energy [GeV]"); GC(float,"bareMass",[](const auto&x){return x.p4Valid?x.bare.mass():kMissing;},"bare mass [GeV]");
    GC(float,"dressedPx",[](const auto&x){return x.dressedP4Valid?x.dressed.px():kMissing;},"photon-dressed px [GeV]"); GC(float,"dressedPy",[](const auto&x){return x.dressedP4Valid?x.dressed.py():kMissing;},"photon-dressed py [GeV]"); GC(float,"dressedPz",[](const auto&x){return x.dressedP4Valid?x.dressed.pz():kMissing;},"photon-dressed pz [GeV]"); GC(float,"dressedEnergy",[](const auto&x){return x.dressedP4Valid?x.dressed.energy():kMissing;},"photon-dressed energy [GeV]"); GC(float,"dressedMass",[](const auto&x){return x.dressedP4Valid?x.dressed.mass():kMissing;},"photon-dressed mass [GeV]"); GC(int,"productionVertexValid",[](const auto&x){return x.production.valid;},"finite production vertex of first copy"); GC(float,"productionX",[](const auto&x){return x.production.x;},"production x [cm]"); GC(float,"productionY",[](const auto&x){return x.production.y;},"production y [cm]"); GC(float,"productionZ",[](const auto&x){return x.production.z;},"production z [cm]"); GC(int,"nDressedPhotons",[](const auto&x){return x.nPhotons;},"stable photons assigned within DeltaR 0.1"); GC(int,"dressingAmbiguous",[](const auto&x){return x.dressingAmbiguous;},"a dressed photon had multiple eligible leptons");
#undef GC
    e.put(std::move(t),"GenLepton");
  }

  void putLeptonZLinks(edm::Event& e, const std::vector<LeptonZLinkRow>& r) const {
    auto t = emptyTable("GenLeptonZLink", r.size());
    addColumn<LeptonZLinkRow,int>(*t,"genLeptonIdx",r,[](const auto&x){return x.lepton;},"GenLepton row"); addColumn<LeptonZLinkRow,int>(*t,"genZIdx",r,[](const auto&x){return x.z;},"ancestral GenZ row"); addColumn<LeptonZLinkRow,int>(*t,"tauAncestorGenPartIdx",r,[](const auto&x){return x.tauGen;},"tau ancestor merged generator row, or -1"); addColumn<LeptonZLinkRow,int>(*t,"ancestryAmbiguous",r,[](const auto&x){return x.ambiguous;},"multiple Z or tau ancestor paths");
    e.put(std::move(t),"GenLeptonZLink");
  }

  void putCharm(edm::Event& e, const std::vector<CharmRow>& r) const {
    auto t = emptyTable("GenAssociatedCharm", r.size());
#define GC(T,N,F,D) addColumn<CharmRow,T>(*t,N,r,F,D)
    GC(int,"genPartIdx",[](const auto&x){return x.gen;},"last-copy row in mergedGenParticles"); GC(int,"firstCopyGenPartIdx",[](const auto&x){return x.first;},"first-copy row"); GC(int,"lastCopyGenPartIdx",[](const auto&x){return x.last;},"last-copy row"); GC(int,"pdgId",[](const auto&x){return x.pdgId;},"signed charm-quark PDG ID"); GC(int,"status",[](const auto&x){return x.status;},"status of last copy"); GC(int,"statusFlags",[](const auto&x){return x.flags;},"OR of same-copy-chain status flags");
    GC(int,"motherGenPartIdx",[](const auto&x){return x.mother;},"first mother of first copy; complete links in GenCharmRelations"); GC(int,"daughterGenPartIdx",[](const auto&x){return x.daughter;},"first daughter of last copy; complete links in GenCharmRelations"); GC(int,"nMothers",[](const auto&x){return x.nMothers;},"direct mothers of first copy"); GC(int,"nDaughters",[](const auto&x){return x.nDaughters;},"direct daughters of last copy"); GC(int,"isHardProcess",[](const auto&x){return x.hard;},"OR of same-copy-chain hard-process flags"); GC(int,"fromHardProcess",[](const auto&x){return x.fromHard;},"OR of same-copy-chain from-hard-process flags");
    GC(int,"firstCopyStatus",[](const auto&x){return x.firstStatus;},"first-copy generator status"); GC(int,"firstCopyStatusFlags",[](const auto&x){return x.firstFlags;},"first-copy packed status flags bits 0-14"); GC(int,"lastCopyStatusFlags",[](const auto&x){return x.lastFlags;},"last-copy packed status flags bits 0-14"); GC(int,"hardProcessGenPartIdx",[](const auto&x){return x.hardGen;},"unique isHardProcess copy, or -1"); GC(int,"nHardProcessCopies",[](const auto&x){return x.nHardCopies;},"number of same-PDG chain entries flagged isHardProcess"); GC(int,"hardProcessStatus",[](const auto&x){return x.hardStatus;},"unique hard-copy status or -1"); GC(int,"hardProcessStatusFlags",[](const auto&x){return x.hardFlags;},"unique hard-copy packed status flags"); GC(int,"hardProcessRole",[](const auto&x){return x.hardRole;},"0 unresolved; compare separate GenCharmLHE records"); GC(int,"hardProcessRoleValid",[](const auto&x){return x.hardRoleValid;},"merged-particle incoming/outgoing role is not inferred without exact record support"); GC(int,"firstCopyP4Valid",[](const auto&x){return x.firstP4Valid;},"finite first-copy four-momentum"); GC(int,"hardProcessP4Valid",[](const auto&x){return x.hardP4Valid;},"finite unique hard-copy four-momentum");
    GC(int,"higgsIdx",[](const auto&x){return x.higgs;},"unique Higgs ancestor row or -1"); GC(int,"nHiggsAncestors",[](const auto&x){return x.nHiggsAncestors;},"distinct Higgs copy-chain ancestors"); GC(int,"bottomAncestorGenPartIdx",[](const auto&x){return x.bottom;},"first reachable bottom quark/hadron ancestor or -1"); GC(int,"nBottomAncestors",[](const auto&x){return x.nBottomAncestors;},"distinct bottom copy-chain ancestors"); GC(int,"hasBottomAncestor",[](const auto&x){return x.hasBottom;},"any bottom quark/hadron in ancestry"); GC(int,"commonHiggsProductionAncestorGenPartIdx",[](const auto&x){return x.commonHiggsAncestor;},"first common ancestor of charm and Higgs, or -1"); GC(int,"hasCommonHiggsProductionAncestor",[](const auto&x){return x.hasCommonHiggsAncestor;},"charm and Higgs share an ancestry node"); GC(int,"isAssociatedProductionCandidate",[](const auto&x){return x.associatedCandidate;},"hard/from-hard charm with no Higgs-decay or bottom ancestry and a shared Higgs-production ancestor; diagnostic only"); GC(int,"copyChainAmbiguous",[](const auto&x){return x.copyAmbiguous;},"multiple/no unique first or last copy"); GC(int,"copyChainBranching",[](const auto&x){return x.copyBranching;},"same-PDG copy subgraph has branching in/out degree"); GC(int,"copyChainCycle",[](const auto&x){return x.copyCycle;},"same-PDG copy subgraph contains a cycle"); GC(int,"unresolvedReference",[](const auto&x){return x.unresolvedReference;},"mother/daughter reference was not resolvable in merged collection"); GC(int,"ancestryValid",[](const auto&x){return x.ancestryValid;},"all traversed mother references resolve"); GC(int,"descendantLinksValid",[](const auto&x){return x.descendantsValid;},"all traversed daughter references resolve"); GC(int,"ancestryAmbiguous",[](const auto&x){return x.ancestryAmbiguous;},"multiple Higgs/bottom ancestors or unresolved ancestry"); GC(int,"p4Valid",[](const auto&x){return x.p4Valid;},"finite last-copy four-momentum components"); GC(int,"productionVertexValid",[](const auto&x){return x.vertexValid;},"finite production vertex");
    GC(float,"productionX",[](const auto&x){return x.vertex.x;},"production x [cm]"); GC(float,"productionY",[](const auto&x){return x.vertex.y;},"production y [cm]"); GC(float,"productionZ",[](const auto&x){return x.vertex.z;},"production z [cm]"); GC(float,"firstPx",[](const auto&x){return x.firstP4Valid?x.firstP4.px():kMissing;},"first-copy px [GeV]"); GC(float,"firstPy",[](const auto&x){return x.firstP4Valid?x.firstP4.py():kMissing;},"first-copy py [GeV]"); GC(float,"firstPz",[](const auto&x){return x.firstP4Valid?x.firstP4.pz():kMissing;},"first-copy pz [GeV]"); GC(float,"firstEnergy",[](const auto&x){return x.firstP4Valid?x.firstP4.energy():kMissing;},"first-copy energy [GeV]"); GC(float,"hardPx",[](const auto&x){return x.hardP4Valid?x.hardP4.px():kMissing;},"unique hard-copy px [GeV]"); GC(float,"hardPy",[](const auto&x){return x.hardP4Valid?x.hardP4.py():kMissing;},"unique hard-copy py [GeV]"); GC(float,"hardPz",[](const auto&x){return x.hardP4Valid?x.hardP4.pz():kMissing;},"unique hard-copy pz [GeV]"); GC(float,"hardEnergy",[](const auto&x){return x.hardP4Valid?x.hardP4.energy():kMissing;},"unique hard-copy energy [GeV]"); GC(float,"px",[](const auto&x){return x.p4Valid?x.p4.px():kMissing;},"last-copy px [GeV]"); GC(float,"py",[](const auto&x){return x.p4Valid?x.p4.py():kMissing;},"last-copy py [GeV]"); GC(float,"pz",[](const auto&x){return x.p4Valid?x.p4.pz():kMissing;},"last-copy pz [GeV]"); GC(float,"energy",[](const auto&x){return x.p4Valid?x.p4.energy():kMissing;},"last-copy energy [GeV]"); GC(float,"mass",[](const auto&x){return x.p4Valid?x.p4.mass():kMissing;},"last-copy mass [GeV]");
#undef GC
    e.put(std::move(t),"GenAssociatedCharm");
  }

  void putCharmHadrons(edm::Event& e, const std::vector<CharmHadronRow>& r) const {
    auto t = emptyTable("GenCharmHadron", r.size());
#define GC(T,N,F,D) addColumn<CharmHadronRow,T>(*t,N,r,F,D)
    GC(int,"genPartIdx",[](const auto&x){return x.gen;},"last-copy row in mergedGenParticles"); GC(int,"firstCopyGenPartIdx",[](const auto&x){return x.first;},"first-copy row"); GC(int,"lastCopyGenPartIdx",[](const auto&x){return x.last;},"last-copy row"); GC(int,"pdgId",[](const auto&x){return x.pdgId;},"signed charm-hadron PDG ID"); GC(int,"status",[](const auto&x){return x.status;},"status of last copy"); GC(int,"statusFlags",[](const auto&x){return x.flags;},"last-copy status flags"); GC(int,"ancestryValid",[](const auto&x){return x.ancestryValid;},"all traversed mother references resolve"); GC(int,"descendantLinksValid",[](const auto&x){return x.descendantsValid;},"all traversed daughter references resolve"); GC(int,"ancestryAmbiguous",[](const auto&x){return x.ancestryAmbiguous;},"copy or ancestry is ambiguous or unresolved"); GC(int,"copyChainBranching",[](const auto&x){return x.copyBranching;},"same-PDG copy subgraph branches"); GC(int,"copyChainCycle",[](const auto&x){return x.copyCycle;},"same-PDG copy subgraph contains a cycle"); GC(int,"unresolvedReference",[](const auto&x){return x.unresolvedReference;},"mother/daughter references were unresolved"); GC(int,"p4Valid",[](const auto&x){return x.p4Valid;},"finite four-momentum components"); GC(int,"bottomAncestorGenPartIdx",[](const auto&x){return x.bottom;},"bottom quark/hadron ancestor or -1"); GC(int,"fromBottom",[](const auto&x){return x.fromBottom;},"hadron has bottom ancestry"); GC(int,"nBottomAncestors",[](const auto&x){return x.nBottomAncestors;},"distinct bottom copy-chain ancestors"); GC(int,"nHiggsAncestors",[](const auto&x){return x.nHiggsAncestors;},"distinct Higgs copy-chain ancestors"); GC(int,"higgsAncestorGenPartIdx",[](const auto&x){return x.higgs;},"first Higgs ancestor generator index or -1"); GC(int,"hasCharmQuarkAncestor",[](const auto&x){return x.hasCharmAncestor;},"a charm-quark ancestor is reachable"); GC(int,"nCharmAncestors",[](const auto&x){return x.nCharmAncestors;},"distinct charm-quark copy-chain ancestors"); GC(int,"multipleCharmAncestors",[](const auto&x){return x.multipleCharmAncestors;},"more than one charm-quark ancestor chain"); GC(int,"gvIdx",[](const auto&x){return x.gv;},"unique exact GV row or -1"); GC(int,"nGVMatches",[](const auto&x){return x.nGV;},"number of GV rows mapped from copy-chain generator indices"); GC(int,"gvMatchAmbiguous",[](const auto&x){return x.gvAmbiguous;},"more than one exact GV row maps to this copy chain"); GC(int,"copyChainAmbiguous",[](const auto&x){return x.copyAmbiguous;},"multiple/no unique first or last copy"); GC(int,"productionVertexValid",[](const auto&x){return x.vertexValid;},"finite production vertex");
    GC(float,"productionX",[](const auto&x){return x.vertex.x;},"production x [cm]"); GC(float,"productionY",[](const auto&x){return x.vertex.y;},"production y [cm]"); GC(float,"productionZ",[](const auto&x){return x.vertex.z;},"production z [cm]"); GC(float,"px",[](const auto&x){return x.p4Valid?x.p4.px():kMissing;},"last-copy px [GeV]"); GC(float,"py",[](const auto&x){return x.p4Valid?x.p4.py():kMissing;},"last-copy py [GeV]"); GC(float,"pz",[](const auto&x){return x.p4Valid?x.p4.pz():kMissing;},"last-copy pz [GeV]"); GC(float,"energy",[](const auto&x){return x.p4Valid?x.p4.energy():kMissing;},"last-copy energy [GeV]"); GC(float,"mass",[](const auto&x){return x.p4Valid?x.p4.mass():kMissing;},"last-copy mass [GeV]");
#undef GC
    e.put(std::move(t),"GenCharmHadron");
  }

  void putCharmAncestry(edm::Event& e, const std::vector<CharmAncestryRow>& r) const {
    auto t = emptyTable("GenCharmAncestry", r.size());
    addColumn<CharmAncestryRow,int>(*t,"genCharmIdx",r,[](const auto&x){return x.charm;},"GenAssociatedCharm row"); addColumn<CharmAncestryRow,int>(*t,"genCharmHadronIdx",r,[](const auto&x){return x.hadron;},"GenCharmHadron row, or -1"); addColumn<CharmAncestryRow,int>(*t,"gvIdx",r,[](const auto&x){return x.gv;},"existing GVTable row, or -1"); addColumn<CharmAncestryRow,int>(*t,"associationStatus",r,[](const auto&x){return x.status;},"0 hadron+unique GV, 1 hadron without GV, 2 no hadron, 3 multiple GV rows, 4 GV identity input unavailable"); addColumn<CharmAncestryRow,int>(*t,"fromBottom",r,[](const auto&x){return x.fromBottom;},"associated charm hadron has bottom ancestry"); addColumn<CharmAncestryRow,int>(*t,"ancestryAmbiguous",r,[](const auto&x){return x.ambiguous;},"copy or GV ancestry is ambiguous");
    e.put(std::move(t),"GenCharmAncestry");
  }

  void putCharmRelations(edm::Event& e, const std::vector<CharmRelationRow>& r) const {
    auto t = emptyTable("GenCharmRelations", r.size());
    addColumn<CharmRelationRow,int>(*t,"genCharmIdx",r,[](const auto&x){return x.charm;},"GenAssociatedCharm row"); addColumn<CharmRelationRow,int>(*t,"genPartIdx",r,[](const auto&x){return x.gen;},"related mergedGenParticles row"); addColumn<CharmRelationRow,int>(*t,"relationType",r,[](const auto&x){return x.relation;},"0 direct mother of first copy, 1 direct daughter of last copy, 2 copy-chain member, 3 transitive ancestor, 4 transitive descendant"); addColumn<CharmRelationRow,int>(*t,"relationIndex",r,[](const auto&x){return x.relationIndex;},"generator row identity; preserves every relation");
    e.put(std::move(t),"GenCharmRelations");
  }

  void putCharmTracks(edm::Event& e, const std::vector<CharmTrackLinkRow>& r) const {
    auto t = emptyTable("GenCharmTrackLink", r.size());
    addColumn<CharmTrackLinkRow,int>(*t,"genCharmIdx",r,[](const auto&x){return x.charm;},"GenAssociatedCharm row"); addColumn<CharmTrackLinkRow,int>(*t,"genCharmHadronIdx",r,[](const auto&x){return x.hadron;},"GenCharmHadron row"); addColumn<CharmTrackLinkRow,int>(*t,"gvIdx",r,[](const auto&x){return x.gv;},"existing GV row"); addColumn<CharmTrackLinkRow,int>(*t,"gvDaughterIdx",r,[](const auto&x){return x.daughter;},"existing GVDaughtersTable row"); addColumn<CharmTrackLinkRow,int>(*t,"genPartIdx",r,[](const auto&x){return x.gen;},"exact generator daughter index"); addColumn<CharmTrackLinkRow,int>(*t,"trackIdx",r,[](const auto&x){return x.track;},"GVDaughters_trkIdx matched filtered track index"); addColumn<CharmTrackLinkRow,int>(*t,"trackHadronIdx",r,[](const auto&x){return x.trackHadronIdx;},"separate existing track.hadidx truth convention, or -1");
    e.put(std::move(t),"GenCharmTrackLink");
  }

  void putCharmSeeds(edm::Event& e, const std::vector<CharmSeedLinkRow>& r) const {
    auto t = emptyTable("GenCharmSeedLink", r.size());
    addColumn<CharmSeedLinkRow,int>(*t,"genCharmIdx",r,[](const auto&x){return x.charm;},"GenAssociatedCharm row"); addColumn<CharmSeedLinkRow,int>(*t,"genCharmHadronIdx",r,[](const auto&x){return x.hadron;},"GenCharmHadron row"); addColumn<CharmSeedLinkRow,int>(*t,"gvIdx",r,[](const auto&x){return x.gv;},"existing GV row"); addColumn<CharmSeedLinkRow,int>(*t,"gvDaughterIdx",r,[](const auto&x){return x.daughter;},"existing GVDaughtersTable row"); addColumn<CharmSeedLinkRow,int>(*t,"trackIdx",r,[](const auto&x){return x.track;},"filtered track index"); addColumn<CharmSeedLinkRow,int>(*t,"seedIdx",r,[](const auto&x){return x.seed;},"existing Seed row"); addColumn<CharmSeedLinkRow,int>(*t,"seedTrackSlot",r,[](const auto&x){return x.slot;},"0=trk1Idx, 1=trk2Idx");
    e.put(std::move(t),"GenCharmSeedLink");
  }

  void putCharmHadronGV(edm::Event& e, const std::vector<CharmHadronGVRow>& r) const {
    auto t = emptyTable("GenCharmHadronGV", r.size());
    addColumn<CharmHadronGVRow,int>(*t,"genCharmHadronIdx",r,[](const auto&x){return x.hadron;},"GenCharmHadron row independent of charm-quark ancestry");
    addColumn<CharmHadronGVRow,int>(*t,"gvIdx",r,[](const auto&x){return x.gv;},"exact GVTable row found through merged-gen source identity");
    addColumn<CharmHadronGVRow,int>(*t,"gvGenPartIdx",r,[](const auto&x){return x.sourceGenPartIdx;},"GV source merged-gen row");
    e.put(std::move(t),"GenCharmHadronGV");
  }

  void putCharmHadronCopies(edm::Event& e, const std::vector<CharmHadronCopyRow>& r) const {
    auto t = emptyTable("GenCharmHadronCopies", r.size());
    addColumn<CharmHadronCopyRow,int>(*t,"genCharmHadronIdx",r,[](const auto&x){return x.hadron;},"GenCharmHadron row");
    addColumn<CharmHadronCopyRow,int>(*t,"genPartIdx",r,[](const auto&x){return x.gen;},"merged-gen member of the hadron same-PDG copy component");
    e.put(std::move(t),"GenCharmHadronCopies");
  }

  void putCharmHardCopies(edm::Event& e, const std::vector<CharmHardCopyRow>& r) const {
    auto t = emptyTable("GenAssociatedCharmHardCopies", r.size());
#define GC(T,N,F,D) addColumn<CharmHardCopyRow,T>(*t,N,r,F,D)
    GC(int,"genCharmIdx",[](const auto&x){return x.charm;},"GenAssociatedCharm row"); GC(int,"genPartIdx",[](const auto&x){return x.gen;},"individual isHardProcess merged-gen row");
    GC(int,"status",[](const auto&x){return x.status;},"hard-copy generator status"); GC(int,"statusFlags",[](const auto&x){return x.flags;},"hard-copy packed status flags"); GC(int,"p4Valid",[](const auto&x){return x.p4Valid;},"finite hard-copy four-momentum");
    GC(float,"px",[](const auto&x){return x.p4Valid?x.p4.px():kMissing;},"hard-copy px [GeV]"); GC(float,"py",[](const auto&x){return x.p4Valid?x.p4.py():kMissing;},"hard-copy py [GeV]"); GC(float,"pz",[](const auto&x){return x.p4Valid?x.p4.pz():kMissing;},"hard-copy pz [GeV]"); GC(float,"energy",[](const auto&x){return x.p4Valid?x.p4.energy():kMissing;},"hard-copy energy [GeV]");
#undef GC
    e.put(std::move(t),"GenAssociatedCharmHardCopies");
  }

  void putCharmSeedPairs(edm::Event& e, const std::vector<CharmSeedPairRow>& r) const {
    auto t = emptyTable("GenCharmSeedPair", r.size());
    addColumn<CharmSeedPairRow,int>(*t,"genCharmIdx",r,[](const auto&x){return x.charm;},"GenAssociatedCharm row");
    addColumn<CharmSeedPairRow,int>(*t,"genCharmHadronIdx",r,[](const auto&x){return x.hadron;},"GenCharmHadron row");
    addColumn<CharmSeedPairRow,int>(*t,"gvIdx",r,[](const auto&x){return x.gv;},"common existing GV row for both endpoints");
    addColumn<CharmSeedPairRow,int>(*t,"seedIdx",r,[](const auto&x){return x.seed;},"existing Seed row");
    addColumn<CharmSeedPairRow,int>(*t,"track1Idx",r,[](const auto&x){return x.track1;},"Seed.trk1Idx with existing GVDaughters_trkIdx association");
    addColumn<CharmSeedPairRow,int>(*t,"track2Idx",r,[](const auto&x){return x.track2;},"Seed.trk2Idx with existing GVDaughters_trkIdx association");
    e.put(std::move(t),"GenCharmSeedPair");
  }

  void putGenMetadata(edm::Event& e, const std::vector<GenMetaRow>& r) const {
    auto t = emptyTable("GenParticleMetadata", r.size());
#define GC(T,N,F,D) addColumn<GenMetaRow,T>(*t,N,r,F,D)
    GC(int,"genPartIdx",[](const auto&x){return x.gen;},"merged-generator row identity");
    GC(int,"pdgId",[](const auto&x){return x.pdgId;},"signed PDG ID"); GC(int,"status",[](const auto&x){return x.status;},"generator status");
    GC(int,"statusFlags",[](const auto&x){return x.flags;},"packed status flags bits 0-14"); GC(int,"copyChainIdx",[](const auto&x){return x.copyChainIdx;},"event-local same-PDG copy component");
    GC(int,"nMothers",[](const auto&x){return x.nMothers;},"resolved direct mothers"); GC(int,"nDaughters",[](const auto&x){return x.nDaughters;},"resolved direct daughters");
    GC(int,"unresolvedMother",[](const auto&x){return x.unresolvedMother;},"one or more mother references are outside merged collection"); GC(int,"unresolvedDaughter",[](const auto&x){return x.unresolvedDaughter;},"one or more daughter references are outside merged collection");
    GC(int,"p4Valid",[](const auto&x){return x.p4Valid;},"finite four-momentum"); GC(float,"px",[](const auto&x){return x.p4Valid?x.p4.px():kMissing;},"px [GeV]"); GC(float,"py",[](const auto&x){return x.p4Valid?x.p4.py():kMissing;},"py [GeV]"); GC(float,"pz",[](const auto&x){return x.p4Valid?x.p4.pz():kMissing;},"pz [GeV]"); GC(float,"energy",[](const auto&x){return x.p4Valid?x.p4.energy():kMissing;},"energy [GeV]");
    GC(int,"productionVertexValid",[](const auto&x){return x.vertexValid;},"finite vertex"); GC(float,"vx",[](const auto&x){return x.vertex.x;},"production x [cm]"); GC(float,"vy",[](const auto&x){return x.vertex.y;},"production y [cm]"); GC(float,"vz",[](const auto&x){return x.vertex.z;},"production z [cm]");
#undef GC
    e.put(std::move(t),"GenParticleMetadata");
  }

  void putGenRelations(edm::Event& e, const std::vector<GenRelationRow>& r) const {
    auto t = emptyTable("GenParticleRelations", r.size());
    addColumn<GenRelationRow,int>(*t,"srcGenPartIdx",r,[](const auto&x){return x.src;},"source merged-generator row");
    addColumn<GenRelationRow,int>(*t,"dstGenPartIdx",r,[](const auto&x){return x.dst;},"mother/daughter merged-generator row, or -1 if unresolved");
    addColumn<GenRelationRow,int>(*t,"relationType",r,[](const auto&x){return x.type;},"0=mother edge, 1=daughter edge, 2=unresolved mother, 3=unresolved daughter");
    e.put(std::move(t),"GenParticleRelations");
  }

  void putLHECharm(edm::Event& e, const std::vector<LHECharmRow>& r) const {
    auto t = emptyTable("GenCharmLHE", r.size());
#define GC(T,N,F,D) addColumn<LHECharmRow,T>(*t,N,r,F,D)
    GC(int,"lhePartIdx",[](const auto&x){return x.lhe;},"index in the event LHEEventProduct particle list"); GC(int,"pdgId",[](const auto&x){return x.pdgId;},"signed charm PDG ID");
    GC(int,"lheStatus",[](const auto&x){return x.status;},"Les Houches ISTUP status"); GC(int,"role",[](const auto&x){return x.role;},"1=incoming ISTUP -1, 2=outgoing ISTUP 1/2, 0=other/unresolved");
    GC(int,"mother1LHEIdx",[](const auto&x){return x.mother1;},"first LHE mother index, or -1"); GC(int,"mother2LHEIdx",[](const auto&x){return x.mother2;},"second LHE mother index, or -1"); GC(int,"p4Valid",[](const auto&x){return x.p4Valid;},"finite LHE p4");
    GC(float,"px",[](const auto&x){return x.p4Valid?x.p4.px():kMissing;},"px [GeV]"); GC(float,"py",[](const auto&x){return x.p4Valid?x.p4.py():kMissing;},"py [GeV]"); GC(float,"pz",[](const auto&x){return x.p4Valid?x.p4.pz():kMissing;},"pz [GeV]"); GC(float,"energy",[](const auto&x){return x.p4Valid?x.p4.energy():kMissing;},"energy [GeV]");
#undef GC
    e.put(std::move(t),"GenCharmLHE");
  }

  void putPhotonDressing(edm::Event& e, const std::vector<PhotonDressingRow>& r) const {
    auto t = emptyTable("GenPhotonDressing", r.size());
    addColumn<PhotonDressingRow,int>(*t,"genPartIdx",r,[](const auto&x){return x.gen;},"merged-gen photon index");
    addColumn<PhotonDressingRow,int>(*t,"genZIdx",r,[](const auto&x){return x.z;},"unique Higgs-associated GenZ row, or -1");
    addColumn<PhotonDressingRow,int>(*t,"genLeptonIdx",r,[](const auto&x){return x.lepton;},"nearest eligible GenLepton row, or -1");
    addColumn<PhotonDressingRow,int>(*t,"nLeptonOptions",r,[](const auto&x){return x.nOptions;},"same-Z status-1 e/mu candidates inside dressing cone");
    addColumn<PhotonDressingRow,int>(*t,"nZOptions",r,[](const auto&x){return x.nZOptions;},"number of Higgs-associated Z ancestor chains");
    addColumn<PhotonDressingRow,int>(*t,"nHadronDecayAncestors",r,[](const auto&x){return x.nHadronAncestors;},"distinct non-beam hadron copy chains in decay-local ancestry");
    addColumn<PhotonDressingRow,int>(*t,"nIncomingBeamAncestors",r,[](const auto&x){return x.nBeamAncestors;},"distinct status-4 incoming beam copy chains in production ancestry");
    addColumn<PhotonDressingRow,int>(*t,"ancestryValid",r,[](const auto&x){return x.ancestryValid;},"all photon mother references resolve in mergedGenParticles");
    addColumn<PhotonDressingRow,int>(*t,"ancestryAmbiguous",r,[](const auto&x){return x.ancestryAmbiguous;},"photon copy chain or Higgs-associated Z ancestry is unresolved/ambiguous");
    addColumn<PhotonDressingRow,int>(*t,"isHadronDecayPhoton",r,[](const auto&x){return x.hadronDecay;},"a non-beam hadron copy chain occurs in decay-local ancestry");
    addColumn<PhotonDressingRow,int>(*t,"nominalAssigned",r,[](const auto&x){return x.nominalAssigned;},"assigned to nominal lepton dressing");
    addColumn<PhotonDressingRow,float>(*t,"deltaR",r,[](const auto&x){return x.dr;},"nearest lepton DeltaR, or -9999");
    e.put(std::move(t),"GenPhotonDressing");
  }

  void putRecoMatches(edm::Event& e, const std::vector<RecoMatchRow>& r) const {
    auto t = emptyTable("GenRecoLeptonMatch", r.size());
    addColumn<RecoMatchRow,int>(*t,"recoHiggsIdx",r,[](const auto&x){return x.higgs;},"best CtxHiggs row"); addColumn<RecoMatchRow,int>(*t,"recoLeptonIdx",r,[](const auto&x){return x.reco;},"CtxLepton row"); addColumn<RecoMatchRow,int>(*t,"genLeptonIdx",r,[](const auto&x){return x.genLepton;},"GenLepton row, or -1"); addColumn<RecoMatchRow,int>(*t,"genPartIdx",r,[](const auto&x){return x.gen;},"matched merged generator row, or -1"); addColumn<RecoMatchRow,int>(*t,"genZIdx",r,[](const auto&x){return x.z;},"matched GenZ row, or -1"); addColumn<RecoMatchRow,int>(*t,"matchValid",r,[](const auto&x){return x.matched;},"one-to-one flavor/charge/geometry match"); addColumn<RecoMatchRow,int>(*t,"matchAmbiguous",r,[](const auto&x){return x.ambiguous;},"multiple generator or reco options before one-to-one assignment"); addColumn<RecoMatchRow,int>(*t,"tauMediated",r,[](const auto&x){return x.tauMediated;},"matched generator lepton descends from tau"); addColumn<RecoMatchRow,int>(*t,"nGenOptions",r,[](const auto&x){return x.nGenOptions;},"generator candidates passing matching criteria for this reconstructed lepton"); addColumn<RecoMatchRow,int>(*t,"nRecoOptions",r,[](const auto&x){return x.nRecoOptions;},"matched generator's reco options, or maximum candidate option count if unmatched"); addColumn<RecoMatchRow,float>(*t,"deltaR",r,[](const auto&x){return x.dr;},"geometric matching deltaR"); addColumn<RecoMatchRow,float>(*t,"relativePtDifference",r,[](const auto&x){return x.relPt;},"abs(reco bare pt-gen bare pt)/gen bare pt");
    e.put(std::move(t),"GenRecoLeptonMatch");
  }

  void putSummary(edm::Event& e, const SummaryRow& r) const {
    auto t = std::make_unique<nanoaod::FlatTable>(1,"GenHiggsSummary",true,false);
#define SC(N,V,D) t->addColumn<int>(N,std::vector<int>{V},D)
    SC("inputMissingMask",r.inputMask,"bits: 0 merged gen, 1 reconstructed HZZ tables, 2 GV identity, 3 GVDaughters identity, 4 daughter match extension, 5 Seed, 6 LHEEventProduct, 7 track.hadidx table"); SC("genInputValid",r.genValid,"merged gen collection is present"); SC("recoInputValid",r.recoValid,"CtxHiggs/CtxZ/CtxLepton tables are present"); SC("gvInputValid",r.gvValid,"GV ROOT table GV has exact merged-gen indices"); SC("gvDaughtersInputValid",r.gvDaughtersValid,"GVDaughters has exact merged-gen indices"); SC("gvTrackMatchInputValid",r.gvTrackMatchValid,"GVDaughters extension has filtered track indices"); SC("seedInputValid",r.seedValid,"existing Seed table is present"); SC("lheInputValid",r.lheValid,"independent LHEEventProduct is present"); SC("trackHadidxInputValid",r.trackTruthValid,"existing track.hadidx table is present");
    SC("nGenParticles",r.nGenParticles,"input merged generator rows"); SC("nLHEParticles",r.nLHEParticles,"event LHE particle rows when available"); SC("nGenHiggs",r.nHiggs,"GenHiggs rows"); SC("nGenZ",r.nZ,"GenZ rows"); SC("nGenLepton",r.nLeptons,"GenLepton rows"); SC("nGenAssociatedCharm",r.nCharm,"GenAssociatedCharm rows"); SC("nGenCharmHadron",r.nCharmHadrons,"GenCharmHadron rows"); SC("nGenCharmAncestry",r.nCharmAssociations,"GenCharmAncestry rows"); SC("nGenCharmTrackLink",r.nCharmGVTracks,"GenCharmTrackLink rows"); SC("nGenCharmSeedLink",r.nCharmSeeds,"GenCharmSeedLink rows"); SC("nGenCharmHadronGV",r.nCharmHadronGV,"independent charm-hadron to GV rows"); SC("nGenCharmHadronCopies",r.nCharmHadronCopies,"charm-hadron copy identity rows"); SC("nGenAssociatedCharmHardCopies",r.nCharmHardCopies,"individual hard-process charm copy rows"); SC("nGenCharmSeedPair",r.nCharmSeedPairs,"seed pairs whose two endpoints share a charm-linked GV"); SC("nGenParticleMetadata",r.nGenParticleMetadata,"compact relevant merged generator rows"); SC("nGenParticleRelations",r.nGenParticleRelations,"saved mother/daughter edge rows"); SC("nGenCharmLHE",r.nCharmLHE,"LHE charm rows"); SC("nGenPhotonDressing",r.nPhotonDressing,"Higgs-Z stable photon diagnostic rows"); SC("nGenRecoLeptonMatch",r.nRecoMatches,"GenRecoLeptonMatch rows");
#undef SC
    e.put(std::move(t),"GenHiggsSummary");
  }

  const edm::EDGetTokenT<reco::GenParticleCollection> genToken_;
  const edm::EDGetTokenT<nanoaod::FlatTable> higgsToken_, zToken_, leptonToken_, gvToken_, gvDaughtersToken_, gvDaughterMatchesToken_, seedToken_, trackTruthToken_;
  const edm::EDGetTokenT<LHEEventProduct> lheToken_;
  const double maxDeltaR_, maxRelativePt_;
};

DEFINE_FWK_MODULE(GenHiggsContextProducer);
