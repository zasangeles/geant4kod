#include "NeutrinoCrossSections.hh"
#include "G4SystemOfUnits.hh"
#include "Randomize.hh"
#include <cmath>

namespace {
    constexpr G4double kCCQE_norm_nu     = 1.20e-38;
    constexpr G4double kCCQE_norm_nubar  = 0.50e-38;
    constexpr G4double kCCQE_satScale    = 1.5;

    constexpr G4double kRES_norm_nu      = 0.65e-38;
    constexpr G4double kRES_norm_nubar   = 0.30e-38;
    constexpr G4double kRES_threshold    = 0.30;
    constexpr G4double kRES_satScale     = 1.2;

    constexpr G4double kDIS_slope_nu     = 0.677e-38;
    constexpr G4double kDIS_slope_nubar  = 0.334e-38;
    constexpr G4double kDIS_threshold    = 0.5;

    constexpr G4double kCoh_slope_nu     = 1.6e-40;
    constexpr G4double kCoh_threshold    = 0.4;

    constexpr G4double k2p2h_fraction    = 0.25;

    constexpr G4double kHyperon_fraction = 0.012;

    constexpr G4double kNC_CC_ratio_nu     = 0.31;
    constexpr G4double kNC_CC_ratio_nubar  = 0.36;
}

G4double NeutrinoCrossSections::SigmaCCQE(G4double Enu, G4bool isAntiNu)
{
    const G4double E = Enu / GeV;
    if (E < 0.10) return 0.0;
    const G4double effE = E - 0.10;
    const G4double saturation = 1.0 - std::exp(-kCCQE_satScale * effE);

    if (!isAntiNu) {
        return kAr40_N * kCCQE_norm_nu * saturation;
    } else {
        return kAr40_Z * kCCQE_norm_nubar * saturation;
    }
}

G4double NeutrinoCrossSections::SigmaCC2p2h(G4double Enu, G4bool isAntiNu)
{
    const G4double E = Enu / GeV;
    if (E < 0.20) return 0.0;
    const G4double rampUp = 1.0 / (1.0 + std::exp(-(E - 0.35) / 0.15));
    return k2p2h_fraction * SigmaCCQE(Enu, isAntiNu) * rampUp;
}

G4double NeutrinoCrossSections::SigmaCCRES(G4double Enu, G4bool isAntiNu)
{
    const G4double E = Enu / GeV;
    if (E < kRES_threshold) return 0.0;
    const G4double effE = E - kRES_threshold;
    const G4double rise = 1.0 - std::exp(-kRES_satScale * effE);
    const G4double norm = isAntiNu ? kRES_norm_nubar : kRES_norm_nu;
    const G4double targets = isAntiNu ? kAr40_Z : kAr40_N;
    return targets * norm * rise;
}

G4double NeutrinoCrossSections::SigmaCCDIS(G4double Enu, G4bool isAntiNu)
{
    const G4double E = Enu / GeV;
    if (E < kDIS_threshold) return 0.0;
    const G4double effE = E - kDIS_threshold;
    const G4double slope = isAntiNu ? kDIS_slope_nubar : kDIS_slope_nu;
    const G4double rampUp = 1.0 - std::exp(-effE / 0.4);
    return kAr40_A * slope * effE * rampUp;
}

G4double NeutrinoCrossSections::SigmaCCCoh(G4double Enu, G4bool isAntiNu)
{
    const G4double E = Enu / GeV;
    if (E < kCoh_threshold) return 0.0;
    const G4double effE = E - kCoh_threshold;
    const G4double A23 = std::pow(kAr40_A, 2.0/3.0);
    const G4double rampUp = 1.0 - std::exp(-effE / 0.5);
    G4double sigma = kCoh_slope_nu * effE * A23 * rampUp;
    if (isAntiNu) sigma *= 0.95;
    return sigma;
}

G4double NeutrinoCrossSections::SigmaCCHyperon(G4double Enu, G4bool isAntiNu)
{
    if (!isAntiNu) return 0.0;
    const G4double E = Enu / GeV;
    if (E < 0.30) return 0.0;
    return kHyperon_fraction * SigmaCCQE(Enu, isAntiNu);
}

G4double NeutrinoCrossSections::SigmaNCEL(G4double Enu, G4bool isAntiNu)
{
    const G4double ratio = isAntiNu ? kNC_CC_ratio_nubar : kNC_CC_ratio_nu;
    return ratio * SigmaCCQE(Enu, isAntiNu);
}

G4double NeutrinoCrossSections::SigmaNCRES(G4double Enu, G4bool isAntiNu)
{
    const G4double ratio = isAntiNu ? kNC_CC_ratio_nubar : kNC_CC_ratio_nu;
    return ratio * SigmaCCRES(Enu, isAntiNu);
}

G4double NeutrinoCrossSections::SigmaNCDIS(G4double Enu, G4bool isAntiNu)
{
    const G4double ratio = isAntiNu ? kNC_CC_ratio_nubar : kNC_CC_ratio_nu;
    return ratio * SigmaCCDIS(Enu, isAntiNu);
}

G4double NeutrinoCrossSections::SigmaNCCoh(G4double Enu, G4bool isAntiNu)
{
    return 2.0 * SigmaCCCoh(Enu, isAntiNu);
}

G4double NeutrinoCrossSections::SigmaCCTotal(G4double Enu, G4bool isAntiNu)
{
    return SigmaCCQE     (Enu, isAntiNu)
         + SigmaCC2p2h   (Enu, isAntiNu)
         + SigmaCCRES    (Enu, isAntiNu)
         + SigmaCCDIS    (Enu, isAntiNu)
         + SigmaCCCoh    (Enu, isAntiNu)
         + SigmaCCHyperon(Enu, isAntiNu);
}

G4double NeutrinoCrossSections::SigmaNCTotal(G4double Enu, G4bool isAntiNu)
{
    return SigmaNCEL (Enu, isAntiNu)
         + SigmaNCRES(Enu, isAntiNu)
         + SigmaNCDIS(Enu, isAntiNu)
         + SigmaNCCoh(Enu, isAntiNu);
}

NeutrinoCrossSections::CCChannel
NeutrinoCrossSections::SampleCCChannel(G4double Enu, G4bool isAntiNu)
{
    const G4double s_qe   = SigmaCCQE     (Enu, isAntiNu);
    const G4double s_2p2h = SigmaCC2p2h   (Enu, isAntiNu);
    const G4double s_res  = SigmaCCRES    (Enu, isAntiNu);
    const G4double s_dis  = SigmaCCDIS    (Enu, isAntiNu);
    const G4double s_coh  = SigmaCCCoh    (Enu, isAntiNu);
    const G4double s_hyp  = SigmaCCHyperon(Enu, isAntiNu);

    const G4double total = s_qe + s_2p2h + s_res + s_dis + s_coh + s_hyp;
    if (total <= 0.0) return kCCQE;

    const G4double r = G4UniformRand() * total;
    G4double acc = 0.0;
    acc += s_qe;   if (r < acc) return kCCQE;
    acc += s_2p2h; if (r < acc) return kCC2p2h;
    acc += s_res;  if (r < acc) return kCCRES;
    acc += s_dis;  if (r < acc) return kCCDIS;
    acc += s_coh;  if (r < acc) return kCCCoh;
                                return kCCHyperon;
}

NeutrinoCrossSections::NCChannel
NeutrinoCrossSections::SampleNCChannel(G4double Enu, G4bool isAntiNu)
{
    const G4double s_el   = SigmaNCEL (Enu, isAntiNu);
    const G4double s_res  = SigmaNCRES(Enu, isAntiNu);
    const G4double s_dis  = SigmaNCDIS(Enu, isAntiNu);
    const G4double s_coh  = SigmaNCCoh(Enu, isAntiNu);

    const G4double total = s_el + s_res + s_dis + s_coh;
    if (total <= 0.0) return kNCEL;

    const G4double r = G4UniformRand() * total;
    G4double acc = 0.0;
    acc += s_el;  if (r < acc) return kNCEL;
    acc += s_res; if (r < acc) return kNCRES;
    acc += s_dis; if (r < acc) return kNCDIS;
                               return kNCCoh;
}

G4bool NeutrinoCrossSections::SampleIsAntiNeutrino(G4double )
{
    return G4UniformRand() < kAntiNuFraction_BNB;
}
