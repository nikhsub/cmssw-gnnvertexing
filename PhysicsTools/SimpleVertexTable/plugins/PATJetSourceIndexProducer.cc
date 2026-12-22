#include <cstddef>
#include <memory>
#include <utility>

#include "DataFormats/PatCandidates/interface/Jet.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/Framework/interface/stream/EDProducer.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"

class PATJetSourceIndexProducer : public edm::stream::EDProducer<> {
public:
  explicit PATJetSourceIndexProducer(const edm::ParameterSet& config)
      : srcToken_(consumes<pat::JetCollection>(config.getParameter<edm::InputTag>("src"))) {
    produces<pat::JetCollection>();
  }

  void produce(edm::Event& event, const edm::EventSetup&) override {
    const auto source = event.getHandle(srcToken_);
    auto indexedJets = std::make_unique<pat::JetCollection>();
    indexedJets->reserve(source->size());
    for (std::size_t sourceIndex = 0; sourceIndex < source->size(); ++sourceIndex) {
      pat::Jet indexedJet((*source)[sourceIndex]);
      indexedJet.addUserInt("upartSourceJetIdx", static_cast<int>(sourceIndex));
      indexedJets->push_back(std::move(indexedJet));
    }
    event.put(std::move(indexedJets));
  }

private:
  edm::EDGetTokenT<pat::JetCollection> srcToken_;
};

DEFINE_FWK_MODULE(PATJetSourceIndexProducer);
