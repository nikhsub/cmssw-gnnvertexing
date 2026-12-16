#include "FWCore/Framework/interface/stream/EDProducer.h"
#include "FWCore/Framework/interface/Event.h"
#include "FWCore/Framework/interface/MakerMacros.h"
#include "FWCore/ParameterSet/interface/ParameterSet.h"
#include "FWCore/ParameterSet/interface/ParameterSetDescription.h"
#include "FWCore/ParameterSet/interface/ConfigurationDescriptions.h"
#include "FWCore/Utilities/interface/Exception.h"
#include "DataFormats/Common/interface/Handle.h"
#include "DataFormats/NanoAOD/interface/FlatTable.h"

#include <cmath>
#include <memory>
#include <vector>

class TrackGNND1SeedScoreProducer : public edm::stream::EDProducer<> {
public:
  explicit TrackGNND1SeedScoreProducer(const edm::ParameterSet&);
  void produce(edm::Event&, const edm::EventSetup&) override;
  static void fillDescriptions(edm::ConfigurationDescriptions&);

private:
  edm::EDGetTokenT<nanoaod::FlatTable> trackPairToken_;
  edm::EDGetTokenT<nanoaod::FlatTable> d1PredictionToken_;
  edm::EDGetTokenT<nanoaod::FlatTable> seedToken_;
};

TrackGNND1SeedScoreProducer::TrackGNND1SeedScoreProducer(const edm::ParameterSet& config)
    : trackPairToken_(consumes<nanoaod::FlatTable>(config.getParameter<edm::InputTag>("trackPairSrc"))),
      d1PredictionToken_(consumes<nanoaod::FlatTable>(config.getParameter<edm::InputTag>("d1PredictionSrc"))),
      seedToken_(consumes<nanoaod::FlatTable>(config.getParameter<edm::InputTag>("seedSrc"))) {
  produces<nanoaod::FlatTable>("Seed");
}

void TrackGNND1SeedScoreProducer::fillDescriptions(edm::ConfigurationDescriptions& descriptions) {
  edm::ParameterSetDescription desc;
  desc.add<edm::InputTag>("trackPairSrc", edm::InputTag("trackPairFeatures", "trackPair"));
  desc.add<edm::InputTag>("d1PredictionSrc", edm::InputTag("trackGNNSeederInferenceD1", "trackPair"));
  desc.add<edm::InputTag>("seedSrc", edm::InputTag("trackGNNSeedProducer", "Seed"));
  descriptions.add("trackGNND1SeedScore", desc);
}

void TrackGNND1SeedScoreProducer::produce(edm::Event& event, const edm::EventSetup&) {
  edm::Handle<nanoaod::FlatTable> pairs, predictions, seeds;
  event.getByToken(trackPairToken_, pairs);
  event.getByToken(d1PredictionToken_, predictions);
  event.getByToken(seedToken_, seeds);
  if (!pairs.isValid() || !predictions.isValid() || !seeds.isValid())
    throw cms::Exception("ProductNotFound") << "TrackGNND1SeedScoreProducer requires trackPair, D1 predictions, and frozen B0 Seed";
  if (pairs->size() != predictions->size())
    throw cms::Exception("TableSizeMismatch") << "D1 edge predictions do not align with trackPair rows";

  const auto edgeLogit = predictions->columnData<float>(predictions->columnIndex("d1SeederLogit"));
  const auto edgeValid = predictions->columnData<int>(predictions->columnIndex("d1SeederValid"));
  const auto edge12 = seeds->columnData<int>(seeds->columnIndex("edgeIdx12"));
  const auto edge21 = seeds->columnData<int>(seeds->columnIndex("edgeIdx21"));
  const std::size_t nSeeds = seeds->size();
  std::vector<float> logit12(nSeeds, -1.f), logit21(nSeeds, -1.f);
  std::vector<float> score12(nSeeds, -1.f), score21(nSeeds, -1.f);
  std::vector<int> valid12(nSeeds, 0), valid21(nSeeds, 0), valid(nSeeds, 0);
  std::vector<float> meanLogit(nSeeds, -1.f), score(nSeeds, -1.f);

  const auto sigmoid = [](float value) {
    if (value >= 0.f) return 1.f / (1.f + std::exp(-value));
    const float expValue = std::exp(value);
    return expValue / (1.f + expValue);
  };
  for (std::size_t row = 0; row < nSeeds; ++row) {
    const int indices[] = {edge12[row], edge21[row]};
    float* logits[] = {&logit12[row], &logit21[row]};
    float* scores[] = {&score12[row], &score21[row]};
    int* flags[] = {&valid12[row], &valid21[row]};
    for (int direction = 0; direction < 2; ++direction) {
      const int index = indices[direction];
      if (index < 0 || static_cast<std::size_t>(index) >= pairs->size()) continue;
      const float value = edgeLogit[index];
      if (edgeValid[index] != 1 || !std::isfinite(value)) continue;
      const float probability = sigmoid(value);
      if (!std::isfinite(probability)) continue;
      *logits[direction] = value;
      *scores[direction] = probability;
      *flags[direction] = 1;
    }
    if (!valid12[row] || !valid21[row]) continue;
    const double mean = 0.5 * (static_cast<double>(logit12[row]) + static_cast<double>(logit21[row]));
    const float meanFloat = static_cast<float>(mean);
    const float probability = sigmoid(meanFloat);
    if (!std::isfinite(meanFloat) || !std::isfinite(probability)) continue;
    meanLogit[row] = meanFloat;
    score[row] = probability;
    valid[row] = 1;
  }

  auto seedExtension = std::make_unique<nanoaod::FlatTable>(nSeeds, "Seed", false, true);
  seedExtension->addColumn<float>("d1Logit12", logit12, "D1 logit at frozen B0 Seed.edgeIdx12; -1 when invalid");
  seedExtension->addColumn<float>("d1Logit21", logit21, "D1 logit at frozen B0 Seed.edgeIdx21; -1 when invalid");
  seedExtension->addColumn<float>("d1Score12", score12, "sigmoid(D1 Seed edgeIdx12 logit); -1 when invalid");
  seedExtension->addColumn<float>("d1Score21", score21, "sigmoid(D1 Seed edgeIdx21 logit); -1 when invalid");
  seedExtension->addColumn<int>("d1Valid12", valid12, "1 when the frozen B0 forward edge has a valid D1 prediction");
  seedExtension->addColumn<int>("d1Valid21", valid21, "1 when the frozen B0 reciprocal edge has a valid D1 prediction");
  seedExtension->addColumn<float>("d1MeanLogit", meanLogit, "mean of reciprocal D1 logits; -1 unless both are valid");
  seedExtension->addColumn<float>("d1Score", score, "sigmoid of mean reciprocal D1 logits; -1 unless both are valid");
  seedExtension->addColumn<int>("d1Valid", valid, "1 when both reciprocal D1 predictions and aggregate score are valid");
  event.put(std::move(seedExtension), "Seed");
}

DEFINE_FWK_MODULE(TrackGNND1SeedScoreProducer);
