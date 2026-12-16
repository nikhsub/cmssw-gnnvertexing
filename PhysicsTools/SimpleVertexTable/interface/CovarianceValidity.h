#ifndef PhysicsTools_SimpleVertexTable_CovarianceValidity_h
#define PhysicsTools_SimpleVertexTable_CovarianceValidity_h

#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <initializer_list>

// PSD contract for the six float32 covariance components written to FlatTable.
// Principal minors are evaluated as exact dyadic rationals. This avoids a
// scale-dependent tolerance that can admit matrices with a real negative
// eigenvalue when the covariance scale is large.
namespace simplevertex {
namespace covariance_detail {
  struct Dyadic {
    std::uint32_t significand = 0;
    int exponent = 0;
    bool negative = false;
  };

  inline Dyadic asDyadic(float value) {
    if (value == 0.f) return {};
    int exponent = 0;
    const double fraction = std::frexp(std::abs(static_cast<double>(value)), &exponent);
    Dyadic result;
    result.significand = static_cast<std::uint32_t>(std::llround(std::ldexp(fraction, 24)));
    result.exponent = exponent - 24;
    result.negative = value < 0.f;
    return result;
  }

  struct ProductTerm {
    int sign;
    unsigned int coefficient;
    std::array<float, 3> factors;
    std::size_t nFactors;
  };

  // A product of three binary32 significands needs at most 73 bits (including
  // the determinant's factor of two). The full binary32 exponent span plus
  // that product fits in 1024 bits, including subnormal inputs.
  using BigUInt = std::array<std::uint32_t, 32>;
  struct ExactTerm {
    unsigned __int128 significand;
    int exponent;
    bool negative;
  };

  inline void addWord(BigUInt& value, std::size_t word, std::uint32_t addend) {
    std::uint64_t carry = addend;
    while (carry && word < value.size()) {
      const std::uint64_t sum = static_cast<std::uint64_t>(value[word]) + carry;
      value[word] = static_cast<std::uint32_t>(sum);
      carry = sum >> 32;
      ++word;
    }
  }

  inline void addShifted(BigUInt& value, unsigned __int128 significand, unsigned int shift) {
    const std::size_t baseWord = shift / 32;
    const unsigned int bitOffset = shift % 32;
    for (unsigned int i = 0; i < 4; ++i) {
      const auto chunk = static_cast<std::uint32_t>(significand >> (32 * i));
      if (!chunk) continue;
      const std::uint64_t shifted = static_cast<std::uint64_t>(chunk) << bitOffset;
      addWord(value, baseWord + i, static_cast<std::uint32_t>(shifted));
      if (bitOffset)
        addWord(value, baseWord + i + 1, static_cast<std::uint32_t>(shifted >> 32));
    }
  }

  inline int compare(const BigUInt& first, const BigUInt& second) {
    for (std::size_t i = first.size(); i-- > 0;) {
      if (first[i] != second[i]) return first[i] > second[i] ? 1 : -1;
    }
    return 0;
  }

  inline int exactSumSign(std::initializer_list<ProductTerm> terms) {
    std::array<ExactTerm, 5> exactTerms{};  // the 3x3 determinant has five terms
    std::size_t nTerms = 0;
    int minExponent = 0;
    bool hasNonzero = false;
    for (const auto& term : terms) {
      unsigned __int128 product = term.coefficient;
      int exponent = 0;
      bool negative = term.sign < 0;
      for (std::size_t i = 0; i < term.nFactors; ++i) {
        const auto factor = asDyadic(term.factors[i]);
        product *= factor.significand;
        exponent += factor.exponent;
        negative ^= factor.negative;
      }
      if (!product) continue;
      exactTerms[nTerms++] = {product, exponent, negative};
      if (!hasNonzero || exponent < minExponent) minExponent = exponent;
      hasNonzero = true;
    }
    if (!hasNonzero) return 0;

    BigUInt positive{}, negative{};
    for (std::size_t i = 0; i < nTerms; ++i) {
      const auto& term = exactTerms[i];
      auto& accumulator = term.negative ? negative : positive;
      addShifted(accumulator, term.significand, static_cast<unsigned int>(term.exponent - minExponent));
    }
    return compare(positive, negative);
  }
}  // namespace covariance_detail

// Components are ordered xx, xy, xz, yy, yz, zz. The exact principal-minor
// criterion is equivalent to PSD for a real symmetric 3x3 matrix, applied to
// the float32 values that NanoAOD persists.
inline bool covarianceIsPositiveSemidefinite(const std::array<float, 6>& c) {
  for (float value : c)
    if (!std::isfinite(value)) return false;

  using covariance_detail::ProductTerm;
  using covariance_detail::exactSumSign;
  const float xx = c[0], xy = c[1], xz = c[2];
  const float yy = c[3], yz = c[4], zz = c[5];
  if (xx < 0.f || yy < 0.f || zz < 0.f) return false;
  if (exactSumSign({{+1, 1, {{xx, yy, 0.f}}, 2}, {-1, 1, {{xy, xy, 0.f}}, 2}}) < 0 ||
      exactSumSign({{+1, 1, {{xx, zz, 0.f}}, 2}, {-1, 1, {{xz, xz, 0.f}}, 2}}) < 0 ||
      exactSumSign({{+1, 1, {{yy, zz, 0.f}}, 2}, {-1, 1, {{yz, yz, 0.f}}, 2}}) < 0)
    return false;
  return exactSumSign({{+1, 1, {{xx, yy, zz}}, 3},
                       {+1, 2, {{xy, xz, yz}}, 3},
                       {-1, 1, {{xx, yz, yz}}, 3},
                       {-1, 1, {{yy, xz, xz}}, 3},
                       {-1, 1, {{zz, xy, xy}}, 3}}) >= 0;
}
}  // namespace simplevertex

#endif
