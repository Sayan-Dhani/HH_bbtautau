#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <utility>

#include <Math/Vector4D.h>
#include <ROOT/RVec.hxx>

// Classical (cut-based) VBF jet pair, built from the anaTuple VBFJet collection as stored.
// All pairs (i < j) with |delta eta| >= min_deta are candidates; the one with the largest
// invariant mass is the VBF pair (the first pair found wins on an exact tie). Its two jets are
// ordered by pT: j1 = leading, j2 = subleading. Events without a candidate keep valid = false and
// the default value for every quantity (below the histogram axes, so it lands in the underflow).

struct VBFPairCandidate {
    static constexpr float default_value = -99999.f;
    bool valid = false;
    float mjj = default_value;
    float deta = default_value;
    float j1_pt = default_value;
    float j1_eta = default_value;
    float j2_pt = default_value;
    float j2_eta = default_value;
};

inline VBFPairCandidate FindVBFPair(const ROOT::RVec<float>& pt,
                                    const ROOT::RVec<float>& eta,
                                    const ROOT::RVec<float>& phi,
                                    const ROOT::RVec<float>& mass,
                                    float min_deta) {
    VBFPairCandidate result;
    const size_t n = std::min({pt.size(), eta.size(), phi.size(), mass.size()});
    float best_mjj = -1.f;
    size_t best_i = 0, best_j = 0;
    for (size_t i = 0; i < n; ++i) {
        for (size_t j = i + 1; j < n; ++j) {
            if (std::abs(eta[i] - eta[j]) < min_deta)
                continue;
            const ROOT::Math::PtEtaPhiMVector p4_i(pt[i], eta[i], phi[i], mass[i]);
            const ROOT::Math::PtEtaPhiMVector p4_j(pt[j], eta[j], phi[j], mass[j]);
            const float mjj = static_cast<float>((p4_i + p4_j).M());
            if (mjj > best_mjj) {
                best_mjj = mjj;
                best_i = i;
                best_j = j;
            }
        }
    }
    if (best_mjj < 0.f)
        return result;
    if (pt[best_j] > pt[best_i])
        std::swap(best_i, best_j);
    result.valid = true;
    result.mjj = best_mjj;
    result.deta = std::abs(eta[best_i] - eta[best_j]);
    result.j1_pt = pt[best_i];
    result.j1_eta = eta[best_i];
    result.j2_pt = pt[best_j];
    result.j2_eta = eta[best_j];
    return result;
}
